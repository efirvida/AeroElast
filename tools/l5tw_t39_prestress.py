"""L5 two-way T39 (S5 S6 S10 S15): is the growing trailing-edge-panel response the (near-)buckling of a thin prestressed panel?

T36 / T37: the aero-load TE-panel residual is amplified x1.97 / 2.04 / 2.24 (N20 / N30 / N40) by K_G + K_SP relative to K alone, the factor grows with refinement, and K_eff has a negative pivot at the web
free end at N40.  An amplification of about 2 that grows with the mesh is what a panel prestressed at about half its buckling load would show, ``1 / (1 - 1 / lambda_cr)``.  This tool tests it.

``fields``     (participant + shell, SLURM) the production operator split: K, K_G (the production centrifugal one, ``assemble_geometric_stiffness``), K_SP = K_eff - K - K_G (control: translational
               diagonal blocks only); the aero load of the T35 / T36 field ``s`` on K + K_G (tag ``g``) and on K + K_SP (``r``) written as proxy fields (``K`` = ``k`` and K_eff = ``a`` are the T36 fields).
``buckling``   (shell only, SLURM) (1) the prestress the production K_G uses: the centrifugal static solve ``K u = f_cf`` of ``assemble_geometric_stiffness``, the membrane resultants
               ``compute_prestress_field`` (section resultant / thickness, Pa, element local frame) rotated to the span / chord frame, per region (TE panel, caps, nose, webs) and z bin, with the closure
               against the hand estimate (the centrifugal pull of the mass outboard of the cut) and the control that these stresses reproduce the production K_G; (2) linear buckling,
               ``(K + K_SP + lambda K_G) phi = 0``, i.e. ``K_G phi = nu (K + K_SP) phi`` with ``lambda = -1 / nu`` for the most negative ``nu`` (SLEPc, GHEP, ``K + K_SP`` positive definite is checked by its
               negative pivots): restricted to z 88-100 m, to the TE-panel nodes of that band (everything else held), and global; mode location.
``yaml``       (login node) the TE-panel layers read directly from the windIO v2 yaml against the as-built layup of the mesh.
``table``      (login node) ``table.md``.

    fields    --run <run dir with case/> --tag <n20|n30|n40> --strips-from logs/l5_twoway/t28/means.npz [--like <means.npz>]
    buckling  --run <run dir with case/> --tag <n20|n30|n40>
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.sparse import csr_matrix

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402
import l5tw_t35_static_proxy as T35P  # noqa: E402
import l5tw_t36_te_mode as T36M  # noqa: E402

T39 = T33.T39
BAND = (88.0, 100.0)  # blade axis, m: the z bins of the T36 element statistics
BINS = ((88.0, 92.0), (92.0, 96.0), (96.0, 100.0))
CUTS = (89.0, 90.0, 91.0, 92.0, 93.0, 94.0, 95.0, 97.0, 99.0)  # z of the hand-estimate closure of the prestress
N_EIG = 6


def operators(asm, mesh):
    """``(K, K_G, K_SP, K_eff, free, f_cf)`` as csr (``K_SP = K_eff - K - K_G`` of the SAME ``bp.rotating_keff`` that the other tools use; ``K_G`` is the production call)."""
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5

    K_eff, free, f_cf = X5.rotating_system(asm, mesh, bp)
    K = T36M.stiffness_only(asm)
    kg = asm.assemble_geometric_stiffness(omega=bp.OMEGA, rotation_axis=bp.AXIS, rotation_center=np.array([0.0, 0.0, -X5.HUB]), free_dofs=free)
    ai, aj, av = kg.getValuesCSR()
    Kg = csr_matrix((av, aj, ai), shape=K.shape)
    return K, Kg, (K_eff - K - Kg).tocsr(), K_eff, free, f_cf


def sp_check(Ksp, dpn: int) -> dict:
    """K_SP is the spin softening ``-omega^2 m (I - a a^T)`` on the translational DOFs of each node: nothing outside the 3 x 3 node blocks."""
    c = Ksp.tocoo()
    off = (c.row // dpn != c.col // dpn) | (c.row % dpn >= 3) | (c.col % dpn >= 3)
    return {"max_abs": float(np.abs(c.data).max()), "max_abs_outside_translational_node_blocks": float(np.abs(c.data[off]).max()) if off.any() else 0.0, "nnz": int(c.nnz)}


def cmd_fields(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    case = T35P.build_case(a, stamp)
    asm = case.asm
    K, Kg, Ksp, _K_eff, free, _f_cf = operators(asm, case.mesh)
    stamp(f"operators assembled: K_G nnz {Kg.nnz}, K_SP check {sp_check(Ksp, asm.dofs_per_node)}")
    doc = {"tag": a.tag, "run": str(a.run), "K_SP": sp_check(Ksp, asm.dofs_per_node)}
    f_aero = T36M.dof_vector(asm, case.f_common)
    T39.mkdir(parents=True, exist_ok=True)
    ref = T33.T36 / f"var_{a.tag}k.npz"
    for name, op in (("k", K), ("g", K + Kg), ("r", K + Ksp)):
        sol = T36M.Solver(asm, op, free)
        u = T36M.node_field(asm, sol.solve(f_aero))
        doc[f"negative_pivots_{name}"] = sol.negative_pivots
        del sol
        if name == "k":
            doc["control_k_vs_t36"] = {"max_abs_dU_m": float(np.abs(u[case.order] - np.load(ref)["U"]).max())}
        else:
            T36M.save_field(case, a, T39 / f"var_{a.tag}{name}.npz", u, case.f_common, stamp)
        stamp(f"K{'' if name == 'k' else (' + K_G' if name == 'g' else ' + K_SP')} solved, negative pivots {doc[f'negative_pivots_{name}']}")
    doc["elapsed_s"] = time.time() - t0
    (T39 / f"fields_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


def light_case(mesh, asm, Xc: np.ndarray, span: np.ndarray) -> SimpleNamespace:
    """What ``l5tw_t36_te_mode.section_frame`` needs without a participant: coordinates, span direction, the web-junction nodes."""
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges

    web_elements = [e for name, m in mesh.element_sets.items() if name.endswith("_SW") or name == "allWebEls" for e in m.elements]
    return SimpleNamespace(prod=SimpleNamespace(_span_dir=span), Xc=Xc, web_nodes=np.unique(mesh_corner_edges(mesh, web_elements)), mesh=mesh, asm=asm)


def slab_frames(lc, outer_nodes: np.ndarray, zn: np.ndarray) -> dict:
    """Chord frame of every 1 m slab of the band (``section_frame`` of the outer-shell nodes of the slab)."""
    return {z0: T36M.section_frame(lc, outer_nodes[(zn >= z0) & (zn < z0 + 1.0)]) for z0 in np.arange(BAND[0], BAND[1], 1.0)}


def local_resultant(sigma: np.ndarray):
    """``resultant(i, e1, e2, h)`` of ``element_stress_table`` for the production prestress: ``compute_prestress_field`` (section resultant / thickness, element-local ``[sxx, syy, sxy]`` in Pa) times ``h``."""
    def resultant(i: int, e1: np.ndarray, e2: np.ndarray, h: float) -> np.ndarray:
        sxx, syy, sxy = sigma[i]
        return h * (sxx * np.outer(e1, e1) + syy * np.outer(e2, e2) + sxy * (np.outer(e1, e2) + np.outer(e2, e1)))

    return resultant


def element_stress_table(lc, asm, mesh, resultant, frames: dict) -> dict:
    """Membrane state of every shell element with its centroid in the band: region, thickness, the resultant tensor ``N`` (N/m, global frame; ``resultant(i, e1, e2, h)``, ``i`` = index in ``asm.elements``,
    ``e1`` / ``e2`` the element-local axes) rotated to the span / chord frame; sigma = N / h (Pa), N_ss = span-span component (N/m)."""
    span = lc.prod._span_dir
    layup = {s["elementSet"]: s["layup"] for s in mesh.numad_mesh_data["sections"]}
    sec_of = {e.id: n for n, m in mesh.element_sets.items() if n.startswith("SEC") for e in m.elements}
    web_ids = {e.id for e in mesh.element_sets["allWebEls"].elements}
    rows = []
    for i, e in enumerate(asm.elements):
        ids = [mesh.node_id_to_index[n] for n in e.node_ids]
        P = lc.Xc[ids]
        zc = float(P.mean(axis=0) @ span)
        if not (BAND[0] <= zc < BAND[1]) or e.id not in sec_of:
            continue
        e3 = np.cross(P[2] - P[0], P[3] - P[1]) if len(ids) == 4 else np.cross(P[1] - P[0], P[2] - P[0])
        area = 0.5 * np.linalg.norm(e3)
        e3 /= np.linalg.norm(e3)
        e1 = P[1] - P[0]
        e1 -= (e1 @ e3) * e3
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(e3, e1)
        s = span - (span @ e3) * e3
        s /= np.linalg.norm(s)
        c = np.cross(e3, s)
        h = sum(t for _, t, _ in layup[sec_of[e.id]])
        fr = frames.get(np.floor(zc))
        if e.id in web_ids:
            region = "web"
        elif fr is None:
            continue
        else:
            cc = float((P.mean(axis=0) - (P.mean(axis=0) @ span) * span) @ fr["e1"])
            region = str(T36M.region_of(np.array([cc]), fr)[0])
        N = resultant(i, e1, e2, h)
        corners = np.vstack([P, np.full((4 - len(P), 3), np.nan)])
        rows.append((zc, region, h, s @ N @ s / h, c @ N @ c / h, s @ N @ c / h, s @ N @ s, area, N, corners, e3))
    cols = ("z", "region", "h", "sigma_ss", "sigma_cc", "sigma_sc", "N_ss", "area", "N", "corners", "e3")
    return {k: np.array([r[j] for r in rows]) for j, k in enumerate(cols)}


def cut_force(tab: dict, span: np.ndarray, zc: float, regions: tuple = ("te", "cap", "le", "web")) -> dict:
    """Span-direction force [MN] carried through the plane z = zc, per region, summed over the elements it cuts.  In each cut element the plane meets two edges in p1, p2; with the in-surface normal
    nu = e3 x (p2 - p1) / |p2 - p1| (oriented outboard) the traction of the constant resultant N is N nu, and the force is |p2 - p1| (span . N nu).  Exact for the element-constant field, independent of
    the row structure of the mesh (a sum over a slab of element centroids is not: it divides by the slab width, not by the spanwise extent the selected elements cover)."""
    out = dict.fromkeys(regions, 0.0)
    cut_elements = 0
    for k in np.flatnonzero(np.abs(tab["z"] - zc) < 1.0):
        P = tab["corners"][k]
        P = P[~np.isnan(P[:, 0])]
        zz = P @ span - zc
        pts = [P[a] + (P[(a + 1) % len(P)] - P[a]) * (zz[a] / (zz[a] - zz[(a + 1) % len(P)])) for a in range(len(P)) if zz[a] * zz[(a + 1) % len(P)] < 0]
        if len(pts) != 2:
            continue
        seg = pts[1] - pts[0]
        length = float(np.linalg.norm(seg))
        nu = np.cross(tab["e3"][k], seg / length)
        nu *= np.sign(nu @ span)
        if tab["region"][k] in out:
            out[tab["region"][k]] += length * float(span @ tab["N"][k] @ nu) * 1e-6
        cut_elements += 1
    return {"by_region_MN": out, "section_force_MN": sum(out.values()), "cut_elements": cut_elements}


def prestress_report(tab: dict, f_cf: np.ndarray, lc, dpn: int, mesh) -> dict:
    """Statistics per z bin and region, and the closure of the section force against the centrifugal pull of the mass outboard of the cut (the same nodal ``f_cf`` as the production K_G)."""
    out = {"bins": {}, "closure": {}}
    for lo, hi in BINS:
        for reg in ("te", "cap", "le", "web"):
            m = (tab["z"] >= lo) & (tab["z"] < hi) & (tab["region"] == reg)
            if not m.any():
                continue
            out["bins"][f"{lo:.0f}-{hi:.0f} {reg}"] = {"n": int(m.sum()), "thickness_mm_median": float(np.median(tab["h"][m]) * 1e3), "sigma_ss_MPa_median": float(np.median(tab["sigma_ss"][m]) * 1e-6),
                                                      "sigma_cc_MPa_median": float(np.median(tab["sigma_cc"][m]) * 1e-6), "sigma_sc_MPa_median": float(np.median(tab["sigma_sc"][m]) * 1e-6),
                                                      "N_ss_kN_per_m_median": float(np.median(tab["N_ss"][m]) * 1e-3), "N_ss_kN_per_m_min_max": [float(tab["N_ss"][m].min() * 1e-3), float(tab["N_ss"][m].max() * 1e-3)],
                                                      "fraction_sigma_ss_negative": float((tab["sigma_ss"][m] < 0).mean()), "fraction_sigma_cc_negative": float((tab["sigma_cc"][m] < 0).mean()),
                                                      "sigma_cc_MPa_min": float(tab["sigma_cc"][m].min() * 1e-6)}
    span = lc.prod._span_dir
    zn = lc.Xc @ span
    for z in CUTS:
        m = np.abs(tab["z"] - z) < 0.25
        ring = float((tab["N_ss"][m] * tab["area"][m]).sum() / 0.5)  # section force = integral of N_ss over the arc = sum N A / slab width
        out["closure"][f"{z:.0f}"] = {"by_region_MN": {r: float((tab["N_ss"][m & (tab["region"] == r)] * tab["area"][m & (tab["region"] == r)]).sum() / 0.5 * 1e-6) for r in ("te", "cap", "le", "web")}, "section_force_MN": ring * 1e-6, "hand_estimate_MN": float(sum(f_cf[d::dpn][zn > z].sum() * span[d] for d in range(3))) * 1e-6, "slab_elements": int(m.sum())}
        out["closure"][f"{z:.0f}"]["ratio"] = out["closure"][f"{z:.0f}"]["section_force_MN"] / out["closure"][f"{z:.0f}"]["hand_estimate_MN"]
        out["closure"][f"{z:.0f}"]["cut"] = cut_force(tab, span, z)
        out["closure"][f"{z:.0f}"]["cut"]["ratio"] = out["closure"][f"{z:.0f}"]["cut"]["section_force_MN"] / out["closure"][f"{z:.0f}"]["hand_estimate_MN"]
    return out


def to_petsc(A: csr_matrix):
    from petsc4py import PETSc

    return PETSc.Mat().createAIJ(size=A.shape, csr=(A.indptr.astype(PETSc.IntType), A.indices.astype(PETSc.IntType), A.data), comm=PETSc.COMM_SELF)


def buckling(A: csr_matrix, B: csr_matrix, nev: int = N_EIG) -> tuple[np.ndarray, np.ndarray]:
    """Smallest real eigenvalues ``nu`` of ``B phi = nu A phi`` (A symmetric positive definite, B = K_G) and the eigenvector of the first one; ``lambda = -1 / nu`` for ``nu < 0``."""
    from petsc4py import PETSc
    from slepc4py import SLEPc

    Ap, Bp = to_petsc(((A + A.T) * 0.5).tocsr()), to_petsc(((B + B.T) * 0.5).tocsr())
    eps = SLEPc.EPS().create(PETSc.COMM_SELF)
    eps.setOperators(Bp, Ap)
    eps.setProblemType(SLEPc.EPS.ProblemType.GHEP)
    eps.setWhichEigenpairs(SLEPc.EPS.Which.SMALLEST_REAL)
    eps.setDimensions(nev, max(4 * nev, 30))
    eps.setTolerances(1e-7, 800)
    ksp = eps.getST().getKSP()
    ksp.setType("preonly")
    ksp.getPC().setType("cholesky")
    ksp.getPC().setFactorSolverType("mumps")
    eps.setFromOptions()
    eps.solve()
    n = eps.getConverged()
    vals = np.array([eps.getEigenvalue(i).real for i in range(n)])
    vec = Ap.createVecs()[0]
    if n:
        eps.getEigenvector(0, vec)
    return vals, vec.getArray().copy()


def lam(nu: np.ndarray) -> list:
    """Buckling load factors ``lambda = -1 / nu`` of the negative ``nu`` (ascending in ``lambda``); ``[]`` when K_G has no destabilising direction."""
    neg = nu[nu < 0]
    return sorted((-1.0 / neg).tolist())


def mode_report(phi: np.ndarray, sub: np.ndarray, lc, te_nodes: np.ndarray, te_pos: np.ndarray, dpn: int) -> dict:
    """Where the eigenvector lives: share of its translational energy in the TE nodes of the band, in the band, beyond z 110 m; z of its largest node and its energy-weighted mean; across the panel,
    ``te_pos`` = chord position of each TE node from the trailing edge (0) to the trailing web (1): the energy-weighted mean position and the share within 0.1 of the edge."""
    full = np.zeros(lc.Xc.shape[0] * dpn)
    full[sub] = phi
    t = (full.reshape(-1, dpn)[:, :3] ** 2).sum(axis=1)
    z = lc.Xc @ lc.prod._span_dir
    te_t = t[te_nodes]
    return {"te_position_energy_mean": float((te_t * te_pos).sum() / te_t.sum()) if te_t.sum() > 0 else None, "te_edge_strip_share": float(te_t[te_pos < 0.1].sum() / te_t.sum()) if te_t.sum() > 0 else None, "te_nodes_share": float(t[te_nodes].sum() / t.sum()), "band_share": float(t[(z >= BAND[0]) & (z < BAND[1])].sum() / t.sum()), "beyond_110_m_share": float(t[z >= 110.0].sum() / t.sum()),
            "z_of_largest_node": float(z[int(np.argmax(t))]), "z_energy_mean": float((t * z).sum() / t.sum())}


def te_node_set(lc, outer: np.ndarray, zn: np.ndarray, frames: dict) -> tuple[np.ndarray, np.ndarray]:
    """Outer-shell nodes behind the trailing web in every 1 m slab of the band and their chord position from the trailing edge (0) to the trailing web (1)."""
    nodes, pos = [], []
    for z0, fr in frames.items():
        if fr is None:
            continue
        slab = outer[(zn[outer] >= z0) & (zn[outer] < z0 + 1.0)]
        c = (lc.Xc[slab] - np.outer(zn[slab], lc.prod._span_dir)) @ fr["e1"]
        keep = c < fr["te_web"]
        nodes.append(slab[keep])
        pos.append((c[keep] - fr["cmin"]) / (fr["te_web"] - fr["cmin"]))
    return np.concatenate(nodes).astype(np.intp), np.concatenate(pos)


def buckling_sets(A: csr_matrix, Kg: csr_matrix, free: np.ndarray, lc, te_nodes: np.ndarray, te_pos: np.ndarray, zn: np.ndarray, dpn: int, stamp, save) -> dict:
    """``(A + lambda K_G) phi = 0`` on the TE nodes of the band, on all nodes of the band and globally (the rest held): lambda_cr, nu and the mode of the first; ``save(result)`` after each set."""
    in_band = (zn >= BAND[0]) & (zn < BAND[1])
    dof_of = lambda nodes: np.intersect1d(free, (nodes[:, None] * dpn + np.arange(dpn)).ravel())  # noqa: E731
    out: dict = {}
    for name, nodes in (("te_nodes_of_band", te_nodes), ("band_88_100", np.flatnonzero(in_band)), ("global", np.arange(lc.Xc.shape[0]))):
        sub = dof_of(nodes)
        nu, phi = buckling(A[sub][:, sub].tocsr(), Kg[sub][:, sub].tocsr())
        out[name] = {"dofs": int(len(sub)), "nu": nu.tolist(), "lambda_cr": lam(nu), "mode": mode_report(phi, sub, lc, te_nodes, te_pos, dpn) if len(nu) else None}
        stamp(f"buckling {name}: {len(sub)} dofs, nu {np.round(nu, 4).tolist()}, lambda {np.round(lam(nu), 3).tolist()}")
        save(out)
    return out


def cmd_buckling(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    T33.use_snapshot(a.snap)
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions

    mesh, asm, info = X5F.build_shell_from_run_case(a.run / "case/solid.yaml", X5F.CONE)
    dpn = asm.dofs_per_node
    Xc = np.asarray(mesh.coords_array, float)
    span = np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float)
    lc = light_case(mesh, asm, Xc, span)
    stamp(f"{info['describe']} -> shell nodes {info['nodes']}")
    K, Kg, Ksp, _K_eff, free, _ = operators(asm, mesh)
    doc = {"tag": a.tag, "mesh": info, "K_SP": sp_check(Ksp, dpn)}
    # 1. the prestress of the production K_G
    f_cf = asm.assemble_centrifugal_load(bp.OMEGA, bp.AXIS, np.array([0.0, 0.0, -X5.HUB]))
    sol = T36M.Solver(asm, K, free)
    u_pre = sol.solve(f_cf)
    del sol
    outer = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allOuterShellEls"].elements for n in e.node_ids])
    zn = Xc @ span
    frames = slab_frames(lc, outer, zn[outer])
    sigma = np.asarray(asm._rust.compute_prestress_field(u_pre))
    tab = element_stress_table(lc, asm, mesh, local_resultant(sigma), frames)
    rows, cols, vals = asm._rust.assemble_geometric_k(sigma)
    Kg_mine = csr_matrix((np.asarray(vals), (np.asarray(rows), np.asarray(cols))), shape=K.shape)
    doc["K_G_control"] = {"max_abs_diff_over_max_abs": float(abs(Kg_mine - Kg).max() / abs(Kg).max())}
    doc["prestress"] = prestress_report(tab, f_cf, lc, dpn, mesh)
    (T39 / f"buckling_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"prestress done; K_G control {doc['K_G_control']}")
    # 2. linear buckling
    A = (K + Ksp).tocsr()
    sol = T36M.Solver(asm, A, free)
    doc["negative_pivots_K_plus_K_SP"] = sol.negative_pivots
    del sol
    te_nodes, te_pos = te_node_set(lc, outer, zn, frames)
    doc["buckling"] = buckling_sets(A, Kg, free, lc, te_nodes, te_pos, zn, dpn, stamp, lambda b: (T39 / f"buckling_{a.tag}.json").write_text(json.dumps({**doc, "buckling": b}, indent=1) + "\n"))
    doc["elapsed_s"] = time.time() - t0
    (T39 / f"buckling_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
YAML_Z = (88.0, 90.0, 92.0, 93.0, 94.0, 95.0, 95.4, 95.6, 96.0, 98.0, 100.0)


def yaml_layers() -> dict:
    """The structure of the windIO v2 yaml read directly: layers (material, thickness over the blade, start / end arc, anchors resolved) and the web attachment arcs."""
    import yaml

    y = yaml.safe_load(YAML.read_text())
    st = y["components"]["blade"]["structure"]
    anchors = {a["name"]: a for a in st["anchors"]}
    for w in st["webs"]:
        anchors.update({a["name"]: a for a in w["anchors"]})

    def arc(spec: dict, eta: float) -> float:
        if "anchor" in spec:
            return arc(anchors[spec["anchor"]["name"]][spec["anchor"]["handle"]], eta)
        return float(np.interp(eta, spec["grid"], spec["values"]))

    return {"length": float(y["components"]["blade"]["reference_axis"]["z"]["values"][-1]), "layers": [layer for layer in st["layers"] if "web" not in layer], "webs": st["webs"], "arc": arc}


def layup_at(y: dict, eta: float, a: float) -> list:
    """Layers ``(name, thickness [m])`` of the yaml shell at span fraction ``eta`` and non-dimensional arc ``a`` (those whose arc range holds ``a`` and whose thickness is positive)."""
    return [(layer["name"], float(np.interp(eta, layer["thickness"]["grid"], layer["thickness"]["values"]))) for layer in y["layers"]
            if y["arc"](layer["start_nd_arc"], eta) <= a <= y["arc"](layer["end_nd_arc"], eta) and np.interp(eta, layer["thickness"]["grid"], layer["thickness"]["values"]) > 1e-6]


def yaml_panel(z: float, y: dict, n: int = 261) -> dict:
    """Laminate of the TE panel at blade axis ``z`` from the yaml: thickness (sum of the layers whose arc range holds the point) over the arcs behind the trailing web (web1), and the layers at three arcs."""
    eta = z / y["length"]
    web = y["webs"][1]
    lo, hi = y["arc"](web["start_nd_arc"], eta), y["arc"](web["end_nd_arc"], eta)
    arcs = np.concatenate([np.linspace(0.0, lo, n), np.linspace(hi, 1.0, n)])
    h = np.array([sum(t for _, t in layup_at(y, eta, a)) for a in arcs]) * 1e3
    return {"z": z, "web1_arcs": [lo, hi], "min_median_max_mm": [float(h.min()), float(np.median(h)), float(h.max())], "fraction_below_2mm": float((h < 2.0).mean()),
            "layers_at_arc": {str(a): [(nme, round(t * 1e3, 3)) for nme, t in layup_at(y, eta, a)] for a in (0.005, 0.05, 0.2)}}


def cmd_yaml(a) -> int:
    y = yaml_layers()
    doc = {"yaml": str(YAML.relative_to(REPO)), "blade_length_m": y["length"], "panel": [yaml_panel(z, y) for z in YAML_Z]}
    foam = next(layer for layer in y["layers"] if layer["name"] == "TE_SS_filler")
    uni = next(layer for layer in y["layers"] if layer["name"] == "TE_reinforcement_SS")
    doc["te_filler_mm"] = {str(z): float(np.interp(z / y["length"], foam["thickness"]["grid"], foam["thickness"]["values"]) * 1e3) for z in YAML_Z}
    doc["te_reinforcement_mm"] = {str(z): float(np.interp(z / y["length"], uni["thickness"]["grid"], uni["thickness"]["values"]) * 1e3) for z in YAML_Z}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(f"written {a.out}")
    return 0


def load(path: Path) -> dict | None:
    return json.loads(path.read_text()) if path.exists() else None


def cmd_table(a) -> int:
    meshes = [m for m in ("n20", "n30", "n40") if (T39 / f"buckling_{m}.json").exists() or (T39 / f"fields_{m}.json").exists()]
    out = ["# L5 T39: prestress, K_G / K_SP split and linear buckling of the trailing-edge panel (tools/l5tw_t39_prestress.py table; S5 S6 S10 S15)", ""]
    dirs = [d for d in sorted(T33.T36.glob("pair_*")) + sorted(T39.glob("pair_*")) if (d / "bem.json").exists()]
    out += ["## 1. Operator split: the aero load of the production field `s` alone on K, K + K_G, K + K_SP, K + K_G + K_SP", "",
            "TE residual of the strip ring at r/R 0.822 [mm], chord-line rotation [deg] at z 94 / 95 / 96 m, production twist [deg] at 0.8 / 0.95 R; `x K` = TE residual over the K-only one.", ""]
    rows, te = [], {}
    for m in meshes:
        for tag, what in (("k", "K"), ("g", "K + K_G"), ("r", "K + K_SP"), ("a", "K + K_G + K_SP")):
            try:
                d = T36M.pair_data(dirs, m + tag)
            except (KeyError, StopIteration, TypeError, FileNotFoundError):
                continue
            rr = d["ref_r"] / T33.R_ROTOR
            te[(m, tag)] = float(d["te_mm"][int(np.argmin(abs(rr - 0.822)))])
            rows.append([m.upper(), what, f"{te[(m, tag)]:.1f}", f"{te[(m, tag)] / te[(m, 'k')]:.2f}" if (m, "k") in te else "-", " / ".join(f"{T36M.at(d['chord_z'], d['chord_deg'], z):+.3f}" for z in (94.0, 95.0, 96.0)),
                         " / ".join(f"{T36M.at(rr, d['skin_arc'], x):+.4f}" for x in (0.8, 0.95)), f"{T36M.at(rr, d['box'], 0.8):+.4f}"])
    out += T33.md(rows, ["mesh", "operator", "TE residual [mm]", "x K", "chord line [deg]", "production twist 0.8 / 0.95 R", "box twist 0.8 R"])
    fl = {m: load(T39 / f"fields_{m}.json") for m in meshes}
    out += ["Controls: K only solved here against the T36 field `k` (max abs dU, m): " + "; ".join(f"{m.upper()} {d['control_k_vs_t36']['max_abs_dU_m']:.1e}" for m, d in fl.items() if d) + "; K_SP outside the translational node blocks (relative to its largest entry): "
            + "; ".join(f"{m.upper()} {d['K_SP']['max_abs_outside_translational_node_blocks'] / d['K_SP']['max_abs']:.1e}" for m, d in fl.items() if d) + "; negative pivots of K / K + K_G / K + K_SP: "
            + "; ".join(f"{m.upper()} {d['negative_pivots_k']} / {d['negative_pivots_g']} / {d['negative_pivots_r']}" for m, d in fl.items() if d) + ".", ""]
    bk = {m: load(T39 / f"buckling_{m}.json") for m in meshes}
    out += ["## 2. Prestress of the production K_G (centrifugal static solve, membrane resultant / thickness in Pa, rotated to span `ss` / chord `cc` / shear `sc`; N_ss = sigma_ss h)", ""]
    rows = []
    for m, d in bk.items():
        for k, v in (d or {}).get("prestress", {}).get("bins", {}).items():
            rows.append([m.upper(), k, v["n"], f"{v['thickness_mm_median']:.2f}", f"{v['sigma_ss_MPa_median']:+.2f}", f"{v['sigma_cc_MPa_median']:+.3f}", f"{v['sigma_sc_MPa_median']:+.3f}", f"{v['N_ss_kN_per_m_median']:+.2f}",
                         f"{v['fraction_sigma_ss_negative']:.2f} / {v['fraction_sigma_cc_negative']:.2f}", f"{v['sigma_cc_MPa_min']:+.2f}"])
    out += T33.md(rows, ["mesh", "z bin region", "elements", "h median [mm]", "sigma_ss median [MPa]", "sigma_cc median [MPa]", "sigma_sc median [MPa]", "N_ss median [kN/m]", "fraction sigma_ss < 0 / sigma_cc < 0", "min sigma_cc [MPa]"])
    out += ["Closure of the section force (sum of N_ss A / slab width over the elements of a 0.5 m slab, shells of the skin and the webs) against the centrifugal pull of the mass outboard of the cut (sum of the nodal `f_cf` along the span): "
            + "; ".join(f"{m.upper()} z {z}: {v['section_force_MN']:.3f} / {v['hand_estimate_MN']:.3f} MN = {v['ratio']:.3f}" for m, d in bk.items() if d for z, v in d["prestress"]["closure"].items()) + ". "
            + "K_G rebuilt from these stresses against the production K_G (max abs diff / max abs): " + "; ".join(f"{m.upper()} {d['K_G_control']['max_abs_diff_over_max_abs']:.1e}" for m, d in bk.items() if d) + ".", ""]
    out += ["## 3. Linear buckling, `(K + K_SP + lambda K_G) phi = 0` (smallest load factors lambda; `nu = -1/lambda` of `K_G phi = nu (K + K_SP) phi`)", ""]
    rows = []
    for m, d in bk.items():
        for name, v in ((d or {}).get("buckling", {})).items():
            md = v["mode"]
            rows.append([m.upper(), name, v["dofs"], " ".join(f"{x:.3f}" for x in v["lambda_cr"][:4]) or "none (no destabilising direction)", " ".join(f"{x:+.4f}" for x in v["nu"][:4]),
                         "-" if not md else f"TE nodes {md['te_nodes_share']:.2f}, band {md['band_share']:.2f}, z > 110 m {md['beyond_110_m_share']:.2f}, z of max {md['z_of_largest_node']:.1f}, z mean {md['z_energy_mean']:.1f}" + (f"; across the panel (0 edge, 1 web) mean {md['te_position_energy_mean']:.2f}, within 0.1 of the edge {md['te_edge_strip_share']:.2f}" if "te_position_energy_mean" in md and md["te_position_energy_mean"] is not None else "")])
    out += T33.md(rows, ["mesh", "set of free DOFs (everything else held)", "dofs", "lambda_cr (first four)", "nu (first four)", "first mode: share of its translational energy"])
    rows, ref = [], {}
    for m, d in bk.items():
        b = (d or {}).get("buckling", {})
        lp = (b.get("te_nodes_of_band", {}) or {}).get("lambda_cr") or []
        lg = (b.get("global", {}) or {}).get("lambda_cr") or []
        pred = 1.0 / (1.0 - 1.0 / lp[0]) if lp and lp[0] > 1 else float("nan")
        meas = te.get((m, "a"), np.nan) / te.get((m, "k"), np.nan)
        ref.setdefault("pred", pred)
        ref.setdefault("meas", meas)
        rows.append([m.upper(), f"{lp[0]:.3f}" if lp else "-", f"{pred:.2f} ({pred / ref['pred']:.2f})", f"{meas:.2f} ({meas / ref['meas']:.2f})", f"{lg[0]:.3f}" if lg else "-", (d or {}).get("negative_pivots_K_plus_K_SP", "-")])
    out += ["Does `1 / (1 - 1 / lambda_cr)` of the TE-panel mode reproduce the measured K_eff / K amplification of the TE residual (`x K` of K + K_G + K_SP above)? In brackets: relative to N20.", "",
            *T33.md(rows, ["mesh", "lambda_cr of the TE-panel mode (TE nodes of the band)", "1 / (1 - 1 / lambda_cr)", "measured TE residual factor", "global lambda_cr (web end)", "negative pivots of K + K_SP"])]
    out += ["## 4. As-built TE panel against the windIO v2 yaml read directly (`yaml.json`; arcs behind the trailing web `web1`, 261 arcs per side; mesh = T36 element statistics, TE region, 0.5 m bins)", ""]
    y = load(T39 / "yaml.json")
    if y:
        meshes36 = {m: load(T33.T36 / f"var_{m}.json") for m in ("n20", "n30", "n40")}
        rows = []
        for p in y["panel"]:
            z = p["z"]
            cells = []
            for d in meshes36.values():
                prof = d["elements"]["te_thickness_profile_mm"]
                k = min(range(len(prof["z"])), key=lambda i: abs(prof["z"][i] - z))
                cells.append("-" if abs(prof["z"][k] - z) > 0.26 or prof["median"][k] is None else f"{prof['median'][k]:.2f} / {prof['min'][k]:.2f}")
            rows.append([z, f"{p['min_median_max_mm'][0]:.2f} / {p['min_median_max_mm'][1]:.2f} / {p['min_median_max_mm'][2]:.2f}", f"{100 * p['fraction_below_2mm']:.1f} %", f"{y['te_filler_mm'][str(z)]:.2f}", f"{y['te_reinforcement_mm'][str(z)]:.2f}", *cells])
        out += T33.md(rows, ["z [m]", "yaml min / median / max [mm]", "yaml arcs < 2 mm", "yaml TE foam filler [mm]", "yaml TE reinforcement (glass_uni) [mm]", "mesh N20 median / min", "N30", "N40"])
        out += ["Layers of the yaml at three arcs: " + "; ".join(f"z {p['z']}: " + ", ".join(f"arc {a_}: {' + '.join(f'{n} {t}' for n, t in lay)}" for a_, lay in p["layers_at_arc"].items()) for p in y["panel"] if p["z"] in (93.0, 95.4, 97.0 if 97.0 in YAML_Z else 96.0)), ""]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\n".join(out) + "\n")
    print(f"written {a.out} ({len(out)} lines)")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fields", help="SLURM stage: the aero load on K + K_G and on K + K_SP")
    f.add_argument("--strips-from", type=Path, required=True)
    f.add_argument("--like", type=Path, default=None)
    f.set_defaults(fn=cmd_fields)
    b = sub.add_parser("buckling", help="SLURM stage: prestress of the production K_G and linear buckling")
    b.set_defaults(fn=cmd_buckling)
    y = sub.add_parser("yaml", help="login node: the TE-panel layup read from the windIO yaml")
    y.add_argument("--out", type=Path, required=True)
    y.set_defaults(fn=cmd_yaml)
    t = sub.add_parser("table", help="login node: table.md")
    t.add_argument("--out", type=Path, required=True)
    t.set_defaults(fn=cmd_table)
    for q in (f, b):
        q.add_argument("--run", type=Path, required=True)
        q.add_argument("--tag", choices=("n20", "n30", "n40"), required=True)
        q.add_argument("--snap", type=Path, default=T33.DEFAULT_SNAP)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
