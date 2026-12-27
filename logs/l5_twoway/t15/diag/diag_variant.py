"""T15v: web free-end variants of the production rotor operator (diagnosis only; every variant is applied to the mesher's raw arrays inside this script).

usage (through scripts/aeroenv.sh, PYTHONPATH = the frozen snapshot src of the pilot):
    python diag_variant.py <case/solid.yaml> <workdir> <out.json> --arrays <arrays_N.npz> --variant V0|V1a|V1b|V1c|V2a|V2b [--v3] [--steps 150] [--long-steps 1000]

What it builds is what diag_keff.py / diag_newmark.py build (FSIRunner steps 1-5 + ``_assemble_system_matrices(omega)``; A = K + K_G + K_SP on the free DOFs;
K_SP as ``rotor_physics::build_ksp_vals``), on the mesh of ``GmshBladeMesh._arrays`` (loaded from the npz written by prep_arrays.py, i.e. the same gmsh
arrays, with the variant applied before ``add_tip_cap`` / ``inset`` / the quality gate, which run unchanged).  Rayleigh etas are given (the production auto
routine of modes 1-2 is skipped: eta_k, eta_m of the baseline of that chord division, < 0.1 % apart between meshes; they only enter the Newmark runs).

Outputs per (configuration, variant): the mesh facts, total mass, inertia and lowest eigenvalues of A x = lambda M x (consistent M), where every negative mode
lives, the first flap / edge / torsion frequencies (with the true consistent mass), and the homogeneous Newmark runs (150 steps, dt 0.01, rng(1) 1e-6 m start,
same operators as diag_newmark.py) with (a) the true row-sum lumped mass and (b) the production m_diag; a stable (a) is extended to ``--long-steps``.
``--v3``: inertia and lowest eigenvalues of K, K + K_G, K + K_SP, K + K_G + K_SP (attribution).
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import diag_keff as DK  # noqa: E402
import diag_newmark as DN  # noqa: E402

FACTS: dict = {}  # filled by the patched _arrays: what the variant did to the arrays


# --------------------------------------------------------------------------------------------------------------------------------------------------------
# variants: transforms of the raw arrays (before add_tip_cap, inset, the quality gate)
# --------------------------------------------------------------------------------------------------------------------------------------------------------
FOAM = "medium_density_foam"
FULL_TOTAL_MM = None  # set from the data in web_reference()


def _tables(arrays):
    return json.loads(bytes(arrays["tables_json"]).decode())


def web_reference(arrays) -> dict:
    """Per web: the laminate at the start of the taper, from the data.

    foam_full = the most frequent foam thickness of the web (the constant-foam run; 20 mm in the yaml); ref = the outermost web element whose foam equals it:
    its layers (face plies at the value of the yaml where the taper to zero starts), its total and its top z.  Elements outboard of ref.z_top with a foam
    thinner than foam_full are the taper (``taper`` mask in the result, indexed by element id).
    """
    tables = _tables(arrays)
    surf = np.array([str(s) for s in arrays["surfaces"]])
    lid = np.asarray(arrays["layup_id"])
    nodes = np.asarray(arrays["nodes"], float)
    el = np.asarray(arrays["elements"])
    ref = {}
    for w in sorted(s for s in set(surf) if s.startswith("web")):
        ids = np.nonzero(surf == w)[0]
        foam = np.array([round(sum(t for m, t, _ in tables["layups"][int(lid[k])] if m == FOAM), 9) for k in ids])
        vals, cnt = np.unique(foam, return_counts=True)
        foam_full = float(vals[cnt.argmax()])
        ztop = np.array([nodes[el[k][el[k] >= 0], 2].max() for k in ids])
        cand = np.nonzero(foam == foam_full)[0]
        j = cand[np.argmax(ztop[cand])]
        k_ref = int(ids[j])
        layers = tables["layups"][int(lid[k_ref])]
        z_ref = float(ztop[j])
        taper = {int(k) for k, f, z in zip(ids, foam, ztop, strict=True) if f < foam_full and z > z_ref - 1e-9}
        ref[w] = {"layup": int(lid[k_ref]), "layers": layers, "total_m": sum(t for _, t, _ in layers), "foam_full_m": foam_full, "z_ref_top": z_ref, "taper": taper,
                  "n_taper_elements": len(taper)}
    return ref


def _retable(arrays, new_layers_per_elem: dict) -> dict:
    """Arrays whose elements in ``new_layers_per_elem`` {k: layers} carry that layup (new layup entries appended, deduplicated)."""
    tables = _tables(arrays)
    index = {json.dumps(l): i for i, l in enumerate(tables["layups"])}
    lid = np.array(arrays["layup_id"], dtype=np.int64)
    for k, layers in new_layers_per_elem.items():
        key = json.dumps(layers)
        if key not in index:
            index[key] = len(tables["layups"])
            tables["layups"].append(layers)
        lid[k] = index[key]
    out = dict(arrays)
    out["layup_id"] = lid
    out["tables_json"] = np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8)
    return out


def apply_thickness_floor(arrays, mode: str, floor_mm: float | None):
    """V1: web elements below the floor get a floored laminate.

    mode "faces": every non-foam ply keeps at least its full-laminate thickness (the web face plies do not taper; the foam does) -> total >= sum of the faces.
    mode "foam":  the foam ply is raised so that the total thickness is ``floor_mm`` (faces untouched, they keep tapering).
    Only elements whose total thickness is below the target are changed.
    """
    tables = _tables(arrays)
    surf = np.array([str(s) for s in arrays["surfaces"]])
    lid = np.asarray(arrays["layup_id"])
    ref = web_reference(arrays)
    new, changed = {}, []
    for k in np.nonzero(np.char.startswith(surf, "web"))[0]:
        if int(k) not in ref[surf[k]]["taper"]:
            continue
        layers = tables["layups"][int(lid[k])]
        total = sum(t for _, t, _ in layers)
        if mode == "faces":
            full = {i: t for i, (m, t, a) in enumerate(ref[surf[k]]["layers"])}
            nl = [[m, max(t, full[i]) if m != FOAM else t, a] for i, (m, t, a) in enumerate(layers)]
        else:
            tgt = floor_mm * 1e-3
            if total >= tgt:
                continue
            others = sum(t for m, t, _ in layers if m != FOAM)
            nl = [[m, (tgt - others) if m == FOAM else t, a] for m, t, a in layers]
        if nl != layers:
            new[int(k)] = [[m, round(float(t), 14), a] for m, t, a in nl]
            changed.append(int(k))
    out = _retable(arrays, new)
    FACTS.update({"mode": mode, "floor_mm": floor_mm, "n_web_elements_changed": len(changed), "web_reference": {w: {"layers_mm": [[m, round(t * 1e3, 5)] for m, t, _ in r["layers"]], "z_ref_top": r["z_ref_top"], "n_taper_elements": r["n_taper_elements"]} for w, r in ref.items()}})
    return out


def truncate_web(arrays, threshold_mm: float | None):
    """V2: web elements whose total thickness is below ``threshold_mm`` are removed (threshold None: below the full laminate, i.e. everything in the taper), with the
    nodes only they used and the layups only they used (as ``gmsh_blade.drop_webs`` does, for a subset of the web elements)."""
    tables = _tables(arrays)
    surf = np.array([str(s) for s in arrays["surfaces"]])
    lid = np.asarray(arrays["layup_id"])
    ref = web_reference(arrays)
    nodes = np.asarray(arrays["nodes"], float)
    el = np.asarray(arrays["elements"])
    drop = np.zeros(len(el), bool)
    per_web = {}
    for w, r in ref.items():
        ids = np.nonzero(surf == w)[0]
        tot = np.array([sum(t for _, t, _ in tables["layups"][int(lid[k])]) for k in ids])
        if threshold_mm is None:  # everything in the taper (foam thinner than the constant run, outboard of it)
            rm = np.array([int(k) in r["taper"] for k in ids])
            thr_txt = f"foam < {r['foam_full_m'] * 1e3:.4f} mm outboard of z {r['z_ref_top']:.4f}"
        else:
            rm = (tot < threshold_mm * 1e-3) & np.array([int(k) in r["taper"] for k in ids])  # outboard taper only (the thin inboard web start at z 9.5 is not touched)
            thr_txt = f"total < {threshold_mm} mm, outboard of z {r['z_ref_top']:.4f}"
        d = ids[rm]
        drop[d] = True
        kept = ids[~rm]
        zk = float(max(nodes[el[k][el[k] >= 0], 2].max() for k in kept))
        zd = float(min(nodes[el[k][el[k] >= 0], 2].min() for k in d)) if len(d) else None
        per_web[w] = {"elements_before": int(len(ids)), "elements_removed": int(len(d)), "z_last_kept_node": zk, "z_first_removed_node": zd, "rule": thr_txt,
                      "thickness_mm_of_thickest_removed": float(tot[rm].max() * 1e3) if rm.any() else None,
                      "thickness_mm_of_thinnest_kept": float(tot[~rm][np.argmax([nodes[el[k][el[k] >= 0], 2].max() for k in ids[~rm]])] * 1e3)}
    keep = ~drop
    used = np.zeros(len(nodes), bool)
    e2 = el[keep]
    used[e2[e2 >= 0]] = True
    new_id = np.cumsum(used) - 1
    remapped = np.where(e2 >= 0, new_id[np.where(e2 >= 0, e2, 0)], -1).astype(np.int64)
    lk = np.unique(lid[keep])
    dense = {int(o): i for i, o in enumerate(lk)}
    t2 = dict(tables)
    t2["layups"] = [tables["layups"][int(i)] for i in lk]
    out = {k: np.asarray(v)[keep] for k, v in arrays.items() if k in ("surfaces", "params", "normals", "offsets", "areas")}
    out.update(nodes=nodes[used], elements=remapped, layup_id=np.array([dense[int(i)] for i in lid[keep]], dtype=np.int64),
               tables_json=np.frombuffer(json.dumps(t2).encode(), dtype=np.uint8))
    FACTS.update({"threshold_mm": threshold_mm, "per_web": per_web, "n_elements_removed": int(drop.sum()), "n_nodes_removed": int((~used).sum())})
    return out


VARIANTS = {
    "V0": ("baseline (unchanged arrays)", lambda a: a),
    "V1a": ("web face plies held at their full thickness, foam keeps tapering", lambda a: apply_thickness_floor(a, "faces", None)),
    "V1b": ("web total thickness floor 1 mm (foam ply raised)", lambda a: apply_thickness_floor(a, "foam", 1.0)),
    "V1c": ("web total thickness floor 2 mm (foam ply raised)", lambda a: apply_thickness_floor(a, "foam", 2.0)),
    # T16 threshold sweep (floors between the 0.48 / 0.32 mm of the baseline last row and the 1 mm of V1b), same rule as V1b/V1c
    "V1d": ("web total thickness floor 0.5 mm (foam ply raised)", lambda a: apply_thickness_floor(a, "foam", 0.5)),
    "V1e": ("web total thickness floor 0.6 mm (foam ply raised)", lambda a: apply_thickness_floor(a, "foam", 0.6)),
    "V1f": ("web total thickness floor 0.75 mm (foam ply raised)", lambda a: apply_thickness_floor(a, "foam", 0.75)),
    "V1g": ("web total thickness floor 0.9 mm (foam ply raised)", lambda a: apply_thickness_floor(a, "foam", 0.9)),
    "V1h": ("web total thickness floor 0.65 mm (foam ply raised)", lambda a: apply_thickness_floor(a, "foam", 0.65)),
    "V1i": ("web total thickness floor 0.7 mm (foam ply raised)", lambda a: apply_thickness_floor(a, "foam", 0.7)),
    "V1j": ("web total thickness floor 0.85 mm (foam ply raised)", lambda a: apply_thickness_floor(a, "foam", 0.85)),
    # T16 item 3: the production path.  No array is patched: the mesh is the one GmshBladeMesh builds from the case yaml (``web_min_thickness`` in
    # the generator block, or absent = option off), through FSIRunner._setup_mesh exactly as the L5 run does.  ``--arrays`` is not read.
    "P": ("production path (mesh built by GmshBladeMesh from the case yaml, no script override)", lambda a: a),
    "V2a": ("web elements thinner than 2 mm removed", lambda a: truncate_web(a, 2.0)),
    "V2b": ("web elements inside the foam taper removed (web ends where the taper starts)", lambda a: truncate_web(a, None)),
}


def patch_mesher(arrays_npz: Path, variant: str) -> None:
    from aeroelast.core.mesh import gmsh_blade as GB  # noqa: PLC0415

    def _arrays(self):
        with np.load(arrays_npz) as z:
            arrays = {k: z[k] for k in z.files}
        self.numad_blade = None
        FACTS["variant"] = variant
        FACTS["description"] = VARIANTS[variant][0]
        FACTS["raw_elements_before"] = int(len(arrays["elements"]))
        out = VARIANTS[variant][1](arrays)
        FACTS["raw_elements_after"] = int(len(out["elements"]))
        FACTS["raw_nodes_after"] = int(len(out["nodes"]))
        return out

    GB.GmshBladeMesh._arrays = _arrays


# --------------------------------------------------------------------------------------------------------------------------------------------------------
# eigenvalue helpers
# --------------------------------------------------------------------------------------------------------------------------------------------------------
def negative_eigs(A, Mf, n_neg: int, extra_targets=(-3e3, -3e4, -3e5, -3e6, -3e7)):
    """The n_neg negative eigenvalues (with vectors) of A x = lambda M x: shift-invert at log-spaced negative targets until the inertia count is reached."""
    lam_all, vec_all = np.zeros(0), np.zeros((0, A.shape[0]))
    for tgt in extra_targets:
        if len(lam_all) >= n_neg:
            break
        lam, vec, _ = DK.eigs_near(A, Mf, min(n_neg - len(lam_all) + 2, 6), target=tgt, tol=1e-8, max_it=300)
        for l, v in zip(lam, vec, strict=True):
            if l < 0 and not np.any(np.isclose(lam_all, l, rtol=1e-6)):
                lam_all, vec_all = np.append(lam_all, l), np.vstack([vec_all, v])
    o = np.argsort(lam_all)
    return lam_all[o], vec_all[o]


def lowest(A, Mf, label: str) -> dict:
    """Inertia (negative eigenvalue count w.r.t. M) and the lowest eigenvalues of A x = lambda M x."""
    inert = DK.inertia(A)
    n_neg = inert["negative"]
    out = {"inertia": inert}
    if n_neg:
        lam, vec = negative_eigs(A, Mf, n_neg)
        out["negative_eigenvalues"] = lam.tolist()
        out["negative_found_of_count"] = [int(len(lam)), int(n_neg)]
        out["lowest"] = float(lam.min()) if len(lam) else None
        out["_vec"] = vec
        out["_lam"] = lam
    else:
        lam, _, _ = DK.eigs_near(A, Mf, 3, target=0.0, tol=1e-9)
        out["lowest_positive_eigenvalues"] = lam.tolist()
        out["lowest"] = float(lam.min())
    DK.stamp(f"[{label}] inertia {inert}; lowest {out['lowest']}; negative {out.get('negative_eigenvalues', [])}")
    return out


# --------------------------------------------------------------------------------------------------------------------------------------------------------
# homogeneous Newmark, same operators as diag_newmark.py, rate over the last third of the steps actually done
# --------------------------------------------------------------------------------------------------------------------------------------------------------
def newmark_run(A, D, G, eta_k, eta_m, dt, steps, u0, label):
    from petsc4py import PETSc  # noqa: PLC0415

    beta, gamma = 0.25, 0.5
    a0, a1 = 1 / (beta * dt * dt), gamma / (beta * dt)
    a2, a3, a4, a5 = 1 / (beta * dt), 1 / (2 * beta) - 1, gamma / beta - 1, dt * (gamma / (2 * beta) - 1)
    C = (eta_k * A + eta_m * D).tocsr()
    CG = (C + G).tocsr()
    Keff = (A + a0 * D + a1 * CG).tocsr()
    Kp = DK.petsc_aij(Keff)
    ksp = PETSc.KSP().create(PETSc.COMM_SELF)
    ksp.setOperators(Kp)
    ksp.setType("preonly")
    pc = ksp.getPC()
    pc.setType("lu")
    pc.setFactorSolverType("mumps")
    ksp.setUp()
    n = A.shape[0]
    u, v, acc = u0.copy(), np.zeros(n), np.zeros(n)
    b, x = Kp.createVecRight(), Kp.createVecRight()
    hist = []
    k = 0
    for k in range(1, steps + 1):
        b.setArray(D @ (a0 * u + a2 * v + a3 * acc) + CG @ (a1 * u + a4 * v + a5 * acc))
        ksp.solve(b, x)
        un = np.array(x.getArray(), float)
        an = a0 * (un - u) - a2 * v - a3 * acc
        vn = a1 * (un - u) - a4 * v - a5 * acc
        u, v, acc = un, vn, an
        if k <= 30 or k % 5 == 0:
            hist.append((k, float(np.abs(v).max()) if np.isfinite(v).all() else float("inf"), float(np.abs(u).max()) if np.isfinite(u).all() else float("inf"), int(np.argmax(np.abs(u))) if np.isfinite(u).all() else -1))
        if not np.isfinite(u).all() or np.abs(u).max() > 1e12:
            break
    ksp.destroy()
    Kp.destroy()
    t = np.array([h[0] for h in hist]) * dt
    mv = np.array([h[1] for h in hist])
    fin = np.isfinite(mv) & (mv > 0)
    sel = fin & (t >= t[-1] * 2 / 3)
    if sel.sum() < 3:
        sel = fin & (t >= t[max(0, len(t) - 4)])
    rate = float(np.polyfit(t[sel], np.log(mv[sel]), 1)[0]) if sel.sum() >= 2 else float("nan")
    diverged = (not np.isfinite(u).all()) or np.abs(u).max() > 1e12
    return {"label": label, "steps_requested": steps, "steps_done": int(k), "diverged_before_end": bool(diverged), "growth_rate_per_s_last_third": rate,
            "max_abs_v_start": float(mv[0]), "max_abs_v_end": float(mv[-1]), "max_abs_u_last": hist[-1][2], "node_dof_of_max_u_last": hist[-1][3],
            "stable": bool((not diverged) and rate < 0.0), "max_abs_v_history": [(h[0], h[1]) for h in hist][::6]}


# --------------------------------------------------------------------------------------------------------------------------------------------------------
def main() -> int:  # noqa: PLR0915
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("solid_yaml", type=Path)
    ap.add_argument("workdir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--arrays", type=Path, default=None, help="cached gmsh arrays (not used by --variant P)")
    ap.add_argument("--variant", choices=sorted(VARIANTS), required=True)
    ap.add_argument("--eta-k", type=float, required=True)
    ap.add_argument("--eta-m", type=float, required=True)
    ap.add_argument("--v3", action="store_true")
    ap.add_argument("--save-modes", type=Path, default=None, help="npz (outside the repo) with the eigenpairs nearest 0 for offline classification")
    ap.add_argument("--no-newmark", action="store_true", help="stop after the eigen-analysis (the V3 attribution job)")
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--long-steps", type=int, default=1000)
    ap.add_argument("--nmodes", type=int, default=24)
    ap.add_argument("--dt", type=float, default=0.01)
    a = ap.parse_args()
    logging.getLogger().setLevel(logging.WARNING)

    import aeroelast  # noqa: PLC0415
    from aeroelast.core.mesh.cone import cone_pivot, cone_rotation  # noqa: PLC0415
    from aeroelast.solvers.fsi.rotor import _per_node_translational_masses  # noqa: PLC0415
    from aeroelast.solvers.fsi.runner import FSIRunner  # noqa: PLC0415

    DK.stamp(f"aeroelast from {aeroelast.__file__}; variant {a.variant}: {VARIANTS[a.variant][0]}")
    if a.variant == "P":
        FACTS["variant"] = "P"
        FACTS["description"] = VARIANTS["P"][0]
    else:
        if a.arrays is None:
            ap.error("--arrays is required except for --variant P")
        patch_mesher(a.arrays, a.variant)
    a.workdir.mkdir(parents=True, exist_ok=True)
    runner = FSIRunner(str(a.solid_yaml), working_dir=str(a.workdir))
    mesh = runner._setup_mesh()
    runner.mesh = mesh
    gen = runner._mesh_generator
    describe = gen.describe()
    FACTS["web_floor_report"] = getattr(gen, "web_floor", None)  # None when the option is off (production path P)
    DK.stamp(f"{describe} -> nodes={mesh.node_count} elements={mesh.elements_count} (arrays from {a.arrays.name if a.arrays else 'GmshBladeMesh, no patch'}; renumber {runner.config.mesh.renumber})")
    DK.stamp(f"variant facts: {json.dumps(FACTS)[:1500]}")
    runner._material = runner._create_material()
    runner.solver = runner._create_solver(runner._build_model_config())
    runner._apply_boundary_conditions()
    s = runner.solver
    s._damping_enabled = False  # the etas are given (no Rayleigh auto solve)
    omega = float(s._resolve_restart_omega_state(None, float(s.solver_params.get("start_time", 0.0)))["assembly_omega"])
    (K_p, M_p), bc, KG_p = s._assemble_system_matrices(omega)
    DK.stamp(f"assembled K, M, K_G (omega {omega:.6f}); eta_k {a.eta_k:.6e} eta_m {a.eta_m:.6e} (given)")
    free = np.asarray(bc.free_dofs, dtype=np.int64)
    n_full = K_p.getSize()[0]
    dpn = s.domain.dofs_per_node
    n_nodes = n_full // dpn
    K, M, KG = DK.to_csr(K_p), DK.to_csr(M_p), DK.to_csr(KG_p)
    m_lump = np.asarray(abs(M).sum(axis=1)).ravel()
    axis = np.asarray(s._coord_transforms.axis, float)
    P = np.eye(3) - np.outer(axis, axis)
    rows, cols, vals = [], [], []
    for a_ in range(3):
        for b_ in range(3):
            if P[a_, b_] != 0.0:
                r = np.arange(n_nodes) * dpn + a_
                rows.append(r)
                cols.append(np.arange(n_nodes) * dpn + b_)
                vals.append(-(omega**2) * m_lump[r] * P[a_, b_])
    KSP = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_full, n_full))
    sub = lambda X: X[free][:, free].tocsr()  # noqa: E731
    Kf, Mf, KGf, KSPf = sub(K), sub(M), sub(KG), sub(KSP)
    sym = lambda X: ((X + X.T) * 0.5).tocsr()  # noqa: E731
    A = sym(Kf + KGf + KSPf)
    mass_x = float(m_lump[0::dpn].sum())
    mass_signed = float(np.asarray(M.sum(axis=1)).ravel()[0::dpn].sum())
    doc: dict = {"variant": a.variant, "description": VARIANTS[a.variant][0], "describe": describe, "arrays": a.arrays.name if a.arrays else None, "nodes": int(mesh.node_count), "elements": int(mesh.elements_count),
                 "n_free": int(len(free)), "omega": omega, "eta_k": a.eta_k, "eta_m": a.eta_m, "variant_facts": FACTS,
                 "mass_total_kg_abs_rowsum_x": mass_x, "mass_total_kg_signed_x": mass_signed}
    DK.stamp(f"free DOFs {len(free)}; total mass {mass_x:.6f} kg (abs row sum, x DOFs), {mass_signed:.6f} (signed)")

    # ---- geometry bookkeeping (node classes, blade-frame z) ----------------------------------------------------------------------------------------------
    Xc = np.asarray(mesh.coords_array, float)
    cone_deg = runner._structure_precone()
    center = np.asarray(cone_pivot(runner.config.bem.hub_radius, s._coord_transforms.center), float) if cone_deg else np.zeros(3)
    Xb = center + (Xc - center) @ cone_rotation(cone_deg) if cone_deg else Xc.copy()
    elems = list(mesh.elements)
    conn = [np.array([n.id for n in e.nodes], int) for e in elems]
    surf = np.array(["skin"] * len(elems), dtype=object)
    sections = {sx["elementSet"]: sx["layup"] for sx in gen.numad_mesh_data["sections"]}
    elem_layup = np.full(len(elems), "", dtype=object)
    for name, es in mesh.element_sets.items():
        ids = np.array(sorted(es.element_ids), int)
        if name == "TipCapEls":
            surf[ids] = "tip_cap"
        elif name.startswith("SEC"):
            elem_layup[ids] = name
        elif name not in ("allOuterShellEls", "allWebEls"):
            surf[ids] = name
    thick = np.array([sum(t for _, t, _ in sections[elem_layup[k]]) for k in range(len(elems))])
    n_skin = np.zeros(len(Xc), int)
    n_web = np.zeros(len(Xc), int)
    n_cap = np.zeros(len(Xc), int)
    for k, c in enumerate(conn):
        if surf[k] == "skin":
            n_skin[c] += 1
        elif surf[k] == "tip_cap":
            n_cap[c] += 1
        else:
            n_web[c] += 1
    ncls = np.where(n_cap > 0, "cap_ring", np.where((n_web > 0) & (n_skin == 0), "web_only", np.where((n_web > 0) & (n_skin > 0), "web_skin_joint", "skin")))
    webs = sorted(w for w in set(surf) if str(w).startswith("web"))
    web_info, end_nodes_all = {}, set()
    for w in webs:
        ids = np.nonzero(surf == w)[0]
        wn = np.unique(np.concatenate([conn[k] for k in ids]))
        wo = wn[n_skin[wn] == 0]
        zwo = float(Xb[wo, 2].max()) if len(wo) else float(Xb[wn, 2].max())
        endn = {int(i) for i in wo[Xb[wo, 2] >= zwo - 0.02]}
        end_nodes_all |= endn
        zs = np.array([Xb[conn[k], 2].max() for k in ids])
        last = ids[zs >= zs.max() - 1e-9]
        web_info[w] = {"n_elements": int(len(ids)), "z_end_any_node": float(Xb[wn, 2].max()), "z_end_web_only_nodes": zwo, "n_free_end_nodes": len(endn),
                       "last_row_n_elements": int(len(last)), "last_row_thickness_mm_min_max": [float(thick[last].min() * 1e3), float(thick[last].max() * 1e3)],
                       "n_elements_thinner_than_1mm": int((thick[ids] < 1e-3).sum()), "n_elements_thinner_than_2mm": int((thick[ids] < 2e-3).sum())}
    doc["web_info"] = web_info
    doc["surfaces"] = {str(k): int((surf == k).sum()) for k in sorted(set(surf))}
    DK.stamp(f"web info {json.dumps(web_info)[:900]}")
    zf = Xb[:, 2]

    def locate(lam, vec, tag):
        recs = []
        for l, phi in zip(lam, vec, strict=True):
            full = np.zeros(n_full)
            full[free] = phi
            P6 = full.reshape(-1, dpn)
            w = (P6**2).sum(1)
            order = np.argsort(-w)
            cum = np.cumsum(w[order]) / w.sum()
            k90 = int(np.searchsorted(cum, 0.9)) + 1
            sup = order[:k90]
            top = int(order[0])
            qM = float(phi @ (Mf @ phi))
            recs.append({"omega2": float(l), "top_node": top, "top_node_share": float(w[top] / w.sum()), "top_node_class": str(ncls[top]), "top_node_z": float(zf[top]),
                         "top_node_surface": ("web" if n_web[top] and not n_skin[top] else "skin" if n_skin[top] and not n_web[top] else "web/skin joint" if n_web[top] else str(ncls[top])),
                         "z_support_90_min_max": [float(zf[sup].min()), float(zf[sup].max())], "n_support_nodes_90": k90,
                         "rotation_fraction": float((P6[:, 3:] ** 2).sum() / (P6**2).sum()),
                         "share_web_only_nodes": float(w[ncls == "web_only"].sum() / w.sum()), "share_web_free_end_nodes": float(w[sorted(end_nodes_all)].sum() / w.sum()) if end_nodes_all else 0.0,
                         "share_skin_nodes": float(w[ncls == "skin"].sum() / w.sum()), "share_cap_ring": float(w[ncls == "cap_ring"].sum() / w.sum()),
                         "rayleigh_per_unit_mass": {n: float(phi @ (X @ phi)) / qM for n, X in (("K", Kf), ("K_G", KGf), ("K_SP", KSPf))}})
        return recs

    # ---- V3 attribution (baseline mesh) -----------------------------------------------------------------------------------------------------------------
    reuse = None
    if a.v3:
        doc["v3"] = {}
        for label, X in (("K", Kf), ("K+K_G", Kf + KGf), ("K+K_SP", Kf + KSPf), ("K+K_G+K_SP", Kf + KGf + KSPf)):
            r = lowest(sym(X), Mf, label)
            vec, lam = r.pop("_vec", None), r.pop("_lam", None)
            if lam is not None and len(lam) and label in ("K+K_G", "K+K_SP", "K+K_G+K_SP"):
                r["negative_modes"] = locate(lam, vec, label)
            if label == "K+K_G+K_SP":
                reuse = (r["inertia"], lam, vec)
            doc["v3"][label] = r
            a.out.parent.mkdir(parents=True, exist_ok=True)
            a.out.write_text(json.dumps(doc, indent=1) + "\n")

    # ---- eigen-analysis of A with the consistent M: negative modes + first modes --------------------------------------------------------------------------
    inert = reuse[0] if reuse else DK.inertia(A)
    doc["inertia_A"] = inert
    n_neg = inert["negative"]
    DK.stamp(f"inertia A = K + K_G + K_SP: {inert}")
    if reuse and reuse[1] is not None:
        neg_lam, neg_vec = reuse[1], reuse[2]
    else:
        neg_lam, neg_vec = (negative_eigs(A, Mf, n_neg) if n_neg else (np.zeros(0), np.zeros((0, A.shape[0]))))
    doc["negative_found_of_count"] = [int(len(neg_lam)), int(n_neg)]
    doc["negative_eigenvalues"] = neg_lam.tolist()
    doc["negative_modes"] = locate(neg_lam, neg_vec, "A") if len(neg_lam) else []
    nev = a.nmodes
    lam, vec, err = DK.eigs_near(A, Mf, nev, target=0.0, tol=1e-9, max_it=600)
    DK.stamp(f"eigenpairs near 0: converged {len(lam)} of {nev}; negative among them {(lam < 0).sum()}")
    doc["eigenvalues_nearest_zero"] = lam.tolist()
    if a.save_modes is not None:
        np.savez(a.save_modes, lam=lam, vec=vec, free=free, Xc=Xc, m_node=m_lump[0::dpn], dpn=dpn, axis=axis, neg_lam=neg_lam, neg_vec=neg_vec)
        DK.stamp(f"modes saved {a.save_modes}")
    # descriptors of the positive modes: flap (rotation-axis direction) / edge (axis x span) translation, torsion = rigid section rotation about the span
    span = np.array([0.0, 0.0, 1.0])
    e_f, e_e = axis, np.cross(axis, span) / np.linalg.norm(np.cross(axis, span))
    m_node = m_lump[0::dpn]
    bins = np.floor((Xc[:, 2] - Xc[:, 2].min()) / 0.5).astype(int)
    modes = []
    for l, phi in zip(lam, vec, strict=True):
        if l <= 0:
            continue
        full = np.zeros(n_full)
        full[free] = phi
        U = full.reshape(-1, dpn)[:, :3]
        tot_t = float((m_node * (U**2).sum(1)).sum())
        ef, ee = float((m_node * (U @ e_f) ** 2).sum()), float((m_node * (U @ e_e) ** 2).sum())
        et_tors, et_cm = 0.0, 0.0
        for bnum in np.unique(bins):
            idx = np.nonzero(bins == bnum)[0]
            if len(idx) < 4:
                continue
            mm = m_node[idx]
            cm = (mm[:, None] * Xc[idx]).sum(0) / mm.sum()
            r = Xc[idx] - cm
            r[:, 2] = 0.0
            ucm = (mm[:, None] * U[idx]).sum(0) / mm.sum()
            du = U[idx] - ucm
            I = float((mm * (r**2).sum(1)).sum())
            th = float((mm * (r[:, 0] * du[:, 1] - r[:, 1] * du[:, 0])).sum() / max(I, 1e-300))
            et_tors += I * th * th
            et_cm += float(mm.sum() * (ucm**2).sum())
        T = et_tors / max(et_tors + et_cm, 1e-300)
        modes.append({"omega2": float(l), "freq_hz": float(np.sqrt(l) / (2 * np.pi)), "flap_frac": ef / tot_t, "edge_frac": ee / tot_t, "torsion_frac": T,
                      "flap_over_flap_plus_edge": ef / max(ef + ee, 1e-300)})
    modes.sort(key=lambda m: m["omega2"])
    pick = {}
    for m in modes:
        if "flap" not in pick and m["torsion_frac"] < 0.5 and m["flap_over_flap_plus_edge"] > 0.5:
            pick["flap"] = m
        if "edge" not in pick and m["torsion_frac"] < 0.5 and m["flap_over_flap_plus_edge"] <= 0.5:
            pick["edge"] = m
        if "torsion" not in pick and m["torsion_frac"] >= 0.5:
            pick["torsion"] = m
    doc["modes_positive"] = modes
    doc["first_modes"] = {k: {"freq_hz": v["freq_hz"], "omega2": v["omega2"], "flap_over_flap_plus_edge": v["flap_over_flap_plus_edge"], "torsion_frac": v["torsion_frac"]} for k, v in pick.items()}
    DK.stamp(f"first modes (flap/edge/torsion): {json.dumps(doc['first_modes'])}; {len(modes)} positive modes classified")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")

    if a.no_newmark:
        DK.stamp(f"written {a.out} (no Newmark)")
        sys.stdout.flush()
        os._exit(0)
    # ---- Newmark: (a) true mass, (b) production m_diag ---------------------------------------------------------------------------------------------------
    ai, aj, av = M_p.getValuesCSR()
    mrows = np.repeat(np.arange(len(ai) - 1), np.diff(ai))
    dof_map = -np.ones(n_full, np.int64)
    dof_map[free] = np.arange(len(free))
    ok = (dof_map[mrows] >= 0) & (dof_map[aj] >= 0)
    mv_red = av[ok]
    n_free = len(free)
    m_diag = np.zeros(n_free)
    m_diag[: min(n_free, len(mv_red))] = np.abs(mv_red[:n_free])
    D_prod = sp.diags(m_diag).tocsr()
    D_true = sp.diags(m_lump[free]).tocsr()
    mr, mc, mv = s.domain._rust.assemble_m()
    node_m = _per_node_translational_masses(np.asarray(mr), np.asarray(mv), dpn, n_nodes, n_full)
    G = DN.coriolis(node_m, axis, omega, free, dpn, n_full)
    doc["m_diag_prod_translational_total_kg"] = float(m_diag[(free % dpn) < 3].sum())
    rng = np.random.default_rng(1)
    u0 = 1e-6 * rng.standard_normal(n_free)
    runs = {}
    for key, D_, label in (("true_mass", D_true, "(a) true row-sum lumped mass"), ("production_m_diag", D_prod, "(b) production m_diag")):
        r = newmark_run(A, D_, G, a.eta_k, a.eta_m, a.dt, a.steps, u0, label)
        r["node_of_max_u_last"] = int(free[r["node_dof_of_max_u_last"]] // dpn)
        r["z_of_max_u_node"] = float(zf[r["node_of_max_u_last"]])
        r["class_of_max_u_node"] = str(ncls[r["node_of_max_u_last"]])
        DK.stamp(f"[{label}] {r['steps_done']} steps: growth {r['growth_rate_per_s_last_third']:.4g} /s, stable {r['stable']}, max|u| {r['max_abs_u_last']:.3g} at node {r['node_of_max_u_last']} (z {r['z_of_max_u_node']:.3f}, {r['class_of_max_u_node']})")
        runs[key] = r
        doc["newmark"] = runs
        a.out.write_text(json.dumps(doc, indent=1) + "\n")
    if runs["true_mass"]["stable"]:
        r = newmark_run(A, D_true, G, a.eta_k, a.eta_m, a.dt, a.long_steps, u0, "(a) true row-sum lumped mass, extended")
        r["node_of_max_u_last"] = int(free[r["node_dof_of_max_u_last"]] // dpn)
        DK.stamp(f"[extended true mass] {r['steps_done']} steps: growth {r['growth_rate_per_s_last_third']:.4g} /s, stable {r['stable']}, |v| start {r['max_abs_v_start']:.3g} end {r['max_abs_v_end']:.3g}")
        runs["true_mass_extended"] = r
    doc["newmark"] = runs
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    DK.stamp(f"written {a.out}")
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(0)


if __name__ == "__main__":
    sys.exit(main())
