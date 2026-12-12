"""L5 two-way T36 (S5 S6 S15): the CAUSE of the trailing-edge-panel mode that grows with refinement (T35: panel residual at r/R 0.822 141.8 -> 150.8 -> 181.0 mm on N20 / N30 / N40).

Four hypotheses, each with a variant of the static proxy of T35 (``tools/l5tw_t35_static_proxy.py``: production operator K + K_G + K_SP of the run's own coned mesh, centrifugal load, common strip loads
through the production projector; closes to 1e-5 against the coupled mean fields) and a number per mesh.  One SLURM job per mesh (``scripts/slurm/l5_t36_run.sbatch``) builds the case ONCE and does all of:

H1 load introduction.  ``shares``: per strip, the share of the strip force (along the resultant), of its moment about the strip centroid and of the nodes that the production (minimum-norm) projection puts on
   the trailing-edge panel (behind the trailing web), the caps (between the outer web junctions, junctions included) and the leading-edge nose, against the chordwise extent of the panel and against
   the thin-airfoil loading ``dp ~ sqrt((1 - s) / s)`` (an idealisation, not data).  Variant ``c``: the SAME strip force and moment about the strip centroid (read back from the production nodal field, so
   exactly conservative; both reported) redistributed by the same minimum-norm rule (``ForceProjector._distribute``) over the cap nodes only.
H2 operator.  ``f``: K_eff under the centrifugal load alone; ``a`` = ``s`` - ``f`` (aero alone, K_eff, linear); ``k``: K only under the aero load alone; negative pivots (inertia) of K_eff and K on the free
   DOFs (MUMPS LDL^T); local compliance of the operator under a unit patch pressure on the trailing-edge panel and on the caps of the strip at r/R 0.803, K and K_eff.
H3 panel model, H4 mesh anisotropy.  ``elements``: outer-shell elements of z 88-100 m by region: laminate thickness (sum of the layup), foam core, spanwise / chordwise size, aspect ratio, MITC4 warping.

   Variant ``d``: the same strip force and moment redistributed over ALL the strip's nodes with weights = tributary area (the production rule weighs every node equally, so a region is loaded in proportion to
   its NODE count, which the mesher's local sizing sets); unit weights reproduce the production field (control).
Fields written (the keys of the T35 proxy files, read by ``tools/l5tw_t33_twist_diag.py`` as ``<mesh>c`` ``<mesh>d`` ``<mesh>f`` ``<mesh>a`` ``<mesh>k``) and ``var_<mesh>.json`` go to ``logs/l5_twoway/t36``.

    variants --run <run dir with case/> --tag <n20|n30|n40> --strips-from logs/l5_twoway/t28/means.npz [--like <means.npz>]
    inertia --run <run dir with case/> --tag <n20|n30|n40>   where K_eff has its negative eigenvalue (bands of the blade; the shell mesh only)
    table --out logs/l5_twoway/t36/table.md          (login node: the jsons of the jobs, the pair reads of the T33 tool)
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402
import l5tw_t35_static_proxy as T35P  # noqa: E402

T36 = T33.T36
STATIONS_RR = (0.6, 0.743, 0.783, 0.803, 0.822, 0.842, 0.901, 0.941)  # strips whose shares are tabulated
PROBE_RR = 0.803  # strip of the local compliance probes
PROBE_FORCE_N = 1000.0
Z_BINS = ((88.0, 90.0), (90.0, 92.0), (92.0, 94.0), (94.0, 96.0), (96.0, 98.0), (98.0, 100.0))
WEB_GAP_M = 0.2  # the two webs are further apart than this along the chord; the junctions of one web are not


class Solver:
    """One LDL^T factorisation (PETSc ``cholesky`` through MUMPS) of the free-DOF block of ``K`` and any number of right-hand sides; ``negative_pivots`` = number of negative eigenvalues of that block
    (MUMPS ``INFOG(12)``)."""

    def __init__(self, asm, K, free):
        from petsc4py import PETSc

        coo = K.tocoo()
        Kp = asm._coo_to_petsc(np.asarray(coo.row, dtype=np.int64), np.asarray(coo.col, dtype=np.int64), np.asarray(coo.data, dtype=np.float64))
        self.free, self.n = free, asm.dofs_count
        is_free = PETSc.IS().createGeneral(free.astype(PETSc.IntType), comm=asm.comm)
        self.K_red = Kp.createSubMatrix(is_free, is_free)
        self.K_red.setOption(PETSc.Mat.Option.SYMMETRIC, True)
        self.ksp = PETSc.KSP().create(asm.comm)
        self.ksp.setOperators(self.K_red)
        self.ksp.setType("preonly")
        pc = self.ksp.getPC()
        pc.setType("cholesky")
        pc.setFactorSolverType("mumps")
        self.ksp.setFromOptions()
        pc.setUp()
        self.negative_pivots = int(pc.getFactorMatrix().getMumpsInfog(12))
        self.b, self.x = self.K_red.createVecs()

    def solve(self, f: np.ndarray) -> np.ndarray:
        self.b.setArray(f[self.free])
        self.ksp.solve(self.b, self.x)
        u = np.zeros(self.n)
        u[self.free] = self.x.getArray()
        return u


def stiffness_only(asm):
    """K (csr) of the shell assembler, as ``l5_oneway_bd_parity.rotating_keff`` assembles it before adding K_G and K_SP."""
    from scipy.sparse import coo_matrix

    r, c, v = asm._rust.assemble_k()
    return coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(asm.dofs_count, asm.dofs_count)).tocsr()


def dof_vector(asm, f3: np.ndarray) -> np.ndarray:
    f = np.zeros(asm.dofs_count)
    for d in range(3):
        f[d :: asm.dofs_per_node] = f3[:, d]
    return f


def node_field(asm, u: np.ndarray) -> np.ndarray:
    return np.column_stack([u[d :: asm.dofs_per_node] for d in range(3)])


def section_frame(case, nodes: np.ndarray) -> dict | None:
    """Chord frame of a band of shell nodes and the chord coordinates that bound the regions: ``e1`` (principal axis of the section-plane coordinates, leading edge toward +x), ``c`` of every node,
    ``te_web`` / ``le_web`` = the smallest chord coordinate of the trailing web's junctions and the largest of the leading web's (junction = node of the outer shell that a web element uses; the two
    webs are the two clusters of the junction chord coordinates).  ``None`` where the band has no two webs (the tip)."""
    span = np.asarray(case.prod._span_dir)
    P = case.Xc[nodes]
    q = P - np.outer(P @ span, span)
    e1 = np.linalg.eigh(np.cov(q.T))[1][:, -1]
    e1 = e1 if e1[0] >= 0.0 else -e1
    c = q @ e1
    cj = np.sort(c[np.isin(nodes, case.web_nodes)])
    if len(cj) < 4:
        return None
    k = int(np.argmax(np.diff(cj)))
    if np.diff(cj)[k] < WEB_GAP_M or k < 1 or k > len(cj) - 3:
        return None
    return {"e1": e1, "c": c, "cmin": float(c.min()), "cmax": float(c.max()), "te_web": float(cj[: k + 1].min()), "le_web": float(cj[k + 1 :].max())}


def region_of(c: np.ndarray, fr: dict) -> np.ndarray:
    """``te`` behind the trailing web, ``cap`` from the trailing web's first junction to the leading web's last (junctions included), ``le`` ahead of it."""
    return np.where(c < fr["te_web"], "te", np.where(c > fr["le_web"], "le", "cap"))


def thin_airfoil_share(f_te: float) -> float:
    """Share of the lift of a flat plate at small angle (``dp ~ sqrt((1 - s) / s)``, ``s`` from the leading edge) behind the chord fraction ``1 - f_te``: ``(theta - sin theta cos theta) / (pi / 2)``,
    ``cos^2 theta = 1 - f_te``."""
    th = np.arccos(np.sqrt(1.0 - f_te))
    return float((th - np.sin(th) * np.cos(th)) / (np.pi / 2.0))


def strip_regions(case) -> list[dict | None]:
    """Per production strip: shell indices of its nodes, chord frame, region of every node (``None`` for a strip without two webs)."""
    out = []
    for strip in case.prod._projector._strips:
        nodes = case.idx[strip.node_indices]
        fr = section_frame(case, nodes)
        out.append(None if fr is None else {"nodes": nodes, "frame": fr, "region": region_of(fr["c"], fr)})
    return out


def shares(case, regs: list[dict | None]) -> list[dict | None]:
    """H1: where the production projection puts each strip's force, moment and nodes (``f_common``), and what the chord geometry / a thin-airfoil loading would put there."""
    rows: list[dict | None] = []
    for k, (strip, reg) in enumerate(zip(case.prod._projector._strips, regs, strict=True)):
        if reg is None:
            rows.append(None)
            continue
        f = case.f_common[reg["nodes"]]
        F = f.sum(axis=0)
        M = np.cross(strip.offsets, f).sum(axis=0)
        fr = reg["frame"]
        span_c = fr["cmax"] - fr["cmin"]
        row = {"r_over_R": float(case.prod._ref_r[k] / T33.R_ROTOR), "f_te_chord_fraction": (fr["te_web"] - fr["cmin"]) / span_c, "force_N": float(np.linalg.norm(F)), "moment_Nm": float(np.linalg.norm(M)),
               "n_nodes": int(len(f)), "thin_airfoil_share": thin_airfoil_share((fr["te_web"] - fr["cmin"]) / span_c)}
        for name in ("te", "cap", "le"):
            sel = reg["region"] == name
            row[name] = {"node_share": float(sel.mean()), "force_share": float(f[sel].sum(axis=0) @ F / (F @ F)), "moment_share": float(np.cross(strip.offsets[sel], f[sel]).sum(axis=0) @ M / (M @ M)),
                         "mean_abs_f_over_all": float(np.linalg.norm(f[sel], axis=1).mean() / np.linalg.norm(f, axis=1).mean())}
        rows.append(row)
    return rows


def cap_loads(case, regs: list[dict | None]) -> tuple[np.ndarray, dict]:
    """H1 variant ``c``: the strip force and moment about the strip centroid of the production field redistributed by the production minimum-norm rule over the cap nodes of the strip (strips without
    webs keep the production loads).  Returns the nodal field (shell indexing) and the conservation check (largest relative deviation of the strip force and moment from the production ones)."""
    from aeroelast.solvers.bem.force_projection import ForceProjector

    f_new = case.f_common.copy()
    dF = dM = 0.0
    n_cap = []
    for strip, reg in zip(case.prod._projector._strips, regs, strict=True):
        if reg is None:
            continue
        f = case.f_common[reg["nodes"]]
        F, M = f.sum(axis=0), np.cross(strip.offsets, f).sum(axis=0)
        sel = reg["region"] == "cap"
        sub = dataclasses.replace(strip, node_indices=strip.node_indices[sel], offsets=strip.offsets[sel])
        g = ForceProjector._distribute(sub, F, M)
        f_new[reg["nodes"]] = 0.0
        f_new[reg["nodes"][sel]] = g
        dF = max(dF, float(np.linalg.norm(g.sum(axis=0) - F) / np.linalg.norm(F)))
        dM = max(dM, float(np.linalg.norm(np.cross(strip.offsets[sel], g).sum(axis=0) - M) / np.linalg.norm(M)))
        n_cap.append(int(sel.sum()))
    return f_new, {"max_rel_dev_force": dF, "max_rel_dev_moment": dM, "strips_redistributed": len(n_cap), "cap_nodes_min_max": [min(n_cap), max(n_cap)]}


def node_areas(case) -> np.ndarray:
    """Tributary area of every shell node: a quarter of the area of each outer-shell quad (half the cross product of its diagonals) to each of its corners."""
    mesh = case.mesh
    area = np.zeros(mesh.node_count)
    for e in mesh.element_sets["allOuterShellEls"].elements:
        if len(e.node_ids) != 4:
            continue
        ids = [mesh.node_id_to_index[n] for n in e.node_ids]
        P = case.Xc[ids]
        area[ids] += 0.25 * 0.5 * np.linalg.norm(np.cross(P[2] - P[0], P[3] - P[1]))
    return area


def weighted_min_norm(offsets: np.ndarray, w: np.ndarray, F: np.ndarray, M: np.ndarray) -> np.ndarray:
    """Nodal forces that carry force ``F`` and moment ``M`` about the point the ``offsets`` are measured from and minimise ``sum |f_j|^2 / w_j``: ``f_j = w_j (l_F - d_j x l_M)``.  With ``w = 1`` this is
    ``ForceProjector._distribute`` (the production rule: equal weight per node); with ``w`` = tributary area it is the same rule per unit area."""
    d = offsets
    G = np.zeros((6, 6))
    G[:3, :3] = w.sum() * np.eye(3)
    S = np.einsum("j,jab->ab", w, np.cross(d[:, None, :], np.eye(3)[None]))  # sum_j w_j [d_j]x transposed: [a, b] = sum_j w_j ([d_j]x)_{ba}
    G[3:, :3], G[:3, 3:] = S.T, S
    G[3:, 3:] = np.einsum("j,j->", w, np.einsum("ja,ja->j", d, d)) * np.eye(3) - np.einsum("j,ja,jb->ab", w, d, d)
    lam = np.linalg.solve(G, np.concatenate([F, M]))
    return w[:, None] * (lam[:3] - np.cross(d, lam[3:]))


def area_loads(case, area: np.ndarray) -> tuple[np.ndarray, dict]:
    """H1 variant ``d``: every strip's force and moment (read back from the production field) redistributed over all its nodes with weights = tributary area instead of 1 (the production rule is per node).
    Also the control that unit weights return the production field."""
    f_new = np.zeros_like(case.f_common)
    ctrl = 0.0
    for strip in case.prod._projector._strips:
        nodes = case.idx[strip.node_indices]
        f = case.f_common[nodes]
        F, M = f.sum(axis=0), np.cross(strip.offsets, f).sum(axis=0)
        f_new[nodes] = weighted_min_norm(strip.offsets, area[nodes], F, M)
        ctrl = max(ctrl, float(np.abs(weighted_min_norm(strip.offsets, np.ones(len(nodes)), F, M) - f).max() / np.abs(f).max()))
    return f_new, {"control_unit_weights_max_rel_dev": ctrl}


def patch_loads(case, regs: list[dict | None], k: int) -> dict[str, np.ndarray]:
    """H2 probes: ``PROBE_FORCE_N`` along the resultant direction of strip ``k``, shared equally by the nodes of its trailing-edge panel (``te``) or of its caps (``cap``)."""
    reg = regs[k]
    F = case.f_common[reg["nodes"]].sum(axis=0)
    out = {}
    for name in ("te", "cap"):
        sel = reg["nodes"][reg["region"] == name]
        f3 = np.zeros((case.mesh.node_count, 3))
        f3[sel] = (PROBE_FORCE_N / len(sel)) * F / np.linalg.norm(F)
        out[name] = f3
    return out


def compliance(asm, f3: np.ndarray, u: np.ndarray) -> dict:
    """Work-conjugate compliance of a probe, ``f.u / |F|^2`` [m/N], and its largest nodal displacement [mm]."""
    U = node_field(asm, u)
    return {"compliance_m_per_N": float(np.sum(f3 * U) / PROBE_FORCE_N**2), "max_abs_u_mm": float(1e3 * np.abs(U).max())}


def element_stats(case, regs: list[dict | None]) -> dict:
    """H3 / H4: outer-shell elements of z 88-100 m by region and z bin: laminate thickness, foam core, spanwise and chordwise size, aspect ratio, MITC4 warping."""
    mesh = case.mesh
    layup = {s["elementSet"]: s["layup"] for s in mesh.numad_mesh_data["sections"]}
    sec_of = {e.id: name for name, m in mesh.element_sets.items() if name.startswith("SEC") for e in m.elements}
    span = np.asarray(case.prod._span_dir)
    outer = [e for e in mesh.element_sets["allOuterShellEls"].elements if len(e.node_ids) == 4]
    ids = np.array([[mesh.node_id_to_index[n] for n in e.node_ids] for e in outer])
    P = case.Xc[ids]  # (n, 4, 3)
    zc = P.mean(axis=1) @ span
    frames, rows = {}, []
    for lo, hi in Z_BINS:
        for z0 in np.arange(lo, hi, 1.0):
            band = np.flatnonzero((case.Xc[case.idx] @ span >= z0) & (case.Xc[case.idx] @ span < z0 + 1.0))
            frames[z0] = section_frame(case, case.idx[band])
    edges = np.stack([P[:, (j + 1) % 4] - P[:, j] for j in range(4)], axis=1)  # (n, 4, 3)
    ln = np.linalg.norm(edges, axis=2)
    along = np.abs(edges @ span) / ln  # 1 = edge along the span
    ordr = np.argsort(-along, axis=1)
    size_s = np.take_along_axis(ln, ordr[:, :2], axis=1).mean(axis=1)
    size_c = np.take_along_axis(ln, ordr[:, 2:], axis=1).mean(axis=1)
    nrm = np.cross(P[:, 1] - P[:, 0], P[:, 3] - P[:, 0])
    warp = np.abs(np.einsum("ij,ij->i", nrm, P[:, 2] - P[:, 0])) / np.linalg.norm(nrm, axis=1) / ln.mean(axis=1)
    for i in np.flatnonzero((zc >= Z_BINS[0][0]) & (zc < Z_BINS[-1][1])):
        e = outer[i]
        z0 = np.floor(zc[i])
        fr = frames.get(z0)
        if fr is None:
            continue
        c = (P[i].mean(axis=0) - (P[i].mean(axis=0) @ span) * span) @ fr["e1"]
        lay = layup[sec_of[e.id]]
        rows.append((zc[i], str(region_of(np.array([c]), fr)[0]), sum(t for _, t, _ in lay), any("foam" in m for m, _, _ in lay), size_s[i], size_c[i], max(size_s[i], size_c[i]) / min(size_s[i], size_c[i]), warp[i]))
    arr = {"z": np.array([r[0] for r in rows]), "region": np.array([r[1] for r in rows]), "h": np.array([r[2] for r in rows]), "foam": np.array([r[3] for r in rows]), "ss": np.array([r[4] for r in rows]),
           "sc": np.array([r[5] for r in rows]), "ar": np.array([r[6] for r in rows]), "warp": np.array([r[7] for r in rows])}
    out = {}
    for lo, hi in Z_BINS:
        for reg in ("te", "cap", "le"):
            s = (arr["z"] >= lo) & (arr["z"] < hi) & (arr["region"] == reg)
            if not s.any():
                continue
            h, ar = arr["h"][s] * 1e3, arr["ar"][s]
            out[f"{lo:.0f}-{hi:.0f} {reg}"] = {"n": int(s.sum()), "thickness_mm": [float(h.min()), float(np.median(h)), float(h.max())], "foam_fraction": float(arr["foam"][s].mean()),
                                               "span_size_m_median": float(np.median(arr["ss"][s])), "chord_size_m_median": float(np.median(arr["sc"][s])), "aspect_median_max": [float(np.median(ar)), float(ar.max())],
                                               "warp_median_max": [float(np.median(arr["warp"][s])), float(arr["warp"][s].max())]}
    te = (arr["region"] == "te") & (arr["z"] >= 88.0) & (arr["z"] < 100.0)
    steps = np.arange(88.0, 100.0, 0.5)
    out["te_thickness_profile_mm"] = {"z": steps.tolist(), "median": [float(np.median(arr["h"][te & (arr["z"] >= z) & (arr["z"] < z + 0.5)]) * 1e3) if (te & (arr["z"] >= z) & (arr["z"] < z + 0.5)).any() else None for z in steps],
                                      "min": [float(arr["h"][te & (arr["z"] >= z) & (arr["z"] < z + 0.5)].min() * 1e3) if (te & (arr["z"] >= z) & (arr["z"] < z + 0.5)).any() else None for z in steps]}
    return out


def save_field(case, a, path: Path, U: np.ndarray, f3: np.ndarray, stamp) -> None:
    """A proxy-style field file (keys of ``means.npz`` in the node order of ``--like``, plus what the production participant feeds the BEM for it)."""
    import l5tw_t30_delta_split as T30

    order = case.order
    fields = {"X": case.Xc[order], "U": U[order], "F": f3[order], "strips": case.src["strips"], "strip_cols": case.src["strip_cols"], "times": case.src["times"]}
    np.savez(path, **fields)
    pb, r, tw, _info, _ = T30.f1_field(case.su, path)
    np.savez(path, **fields, prod_r=r, prod_twist=tw, prod_prebend=pb)
    stamp(f"written {path.name}")


def cmd_variants(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    case = T35P.build_case(a, stamp)
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges

    mesh, asm = case.mesh, case.asm
    web_elements = [e for name, m in mesh.element_sets.items() if name.endswith("_SW") or name == "allWebEls" for e in m.elements]
    case.web_nodes = np.unique(mesh_corner_edges(mesh, web_elements))
    regs = strip_regions(case)
    stamp(f"strips with two webs: {sum(r is not None for r in regs)} of {len(regs)}")
    doc = {"tag": a.tag, "run": str(a.run), "mesh": case.info, "shares": shares(case, regs)}
    f_cap, doc["cap_variant"] = cap_loads(case, regs)
    f_area, doc["area_variant"] = area_loads(case, node_areas(case))
    doc["elements"] = element_stats(case, regs)
    stamp("shares, cap loads and element statistics done")
    k_probe = int(np.argmin(np.abs(np.asarray(case.prod._ref_r) / T33.R_ROTOR - PROBE_RR)))
    probes = patch_loads(case, regs, k_probe)
    K_eff, free, f_cf = X5.rotating_system(asm, mesh, bp)
    stamp(f"K_eff assembled: {asm.dofs_count} dofs")
    f_aero, f_capd, f_aread = dof_vector(asm, case.f_common), dof_vector(asm, f_cap), dof_vector(asm, f_area)
    sol = Solver(asm, K_eff, free)
    doc["negative_pivots_K_eff"] = sol.negative_pivots
    u_s, u_f, u_c, u_d = sol.solve(f_aero + f_cf), sol.solve(f_cf), sol.solve(f_capd + f_cf), sol.solve(f_aread + f_cf)
    doc["probe_K_eff"] = {n: compliance(asm, p, sol.solve(dof_vector(asm, p))) for n, p in probes.items()}
    stamp(f"K_eff solves done, negative pivots {sol.negative_pivots}")
    ref = T35P.T35 / f"proxy_{a.tag}s.npz"
    if ref.exists():
        doc["control_s_vs_t35_proxy"] = {"max_abs_dU_m": float(np.abs(node_field(asm, u_s)[case.order] - np.load(ref)["U"]).max())}
    del sol
    sol = Solver(asm, stiffness_only(asm), free)
    doc["negative_pivots_K"] = sol.negative_pivots
    u_k = sol.solve(f_aero)
    doc["probe_K"] = {n: compliance(asm, p, sol.solve(dof_vector(asm, p))) for n, p in probes.items()}
    stamp(f"K solves done, negative pivots {sol.negative_pivots}")
    doc["probe_strip"] = {"index": k_probe, "r_over_R": float(case.prod._ref_r[k_probe] / T33.R_ROTOR), "force_N": PROBE_FORCE_N}
    zero = np.zeros_like(case.f_common)
    for suffix, u, f3 in (("c", u_c, f_cap), ("d", u_d, f_area), ("f", u_f, zero), ("a", u_s - u_f, case.f_common), ("k", u_k, case.f_common)):
        save_field(case, a, T36 / f"var_{a.tag}{suffix}.npz", node_field(asm, u), f3, stamp)
        doc[f"W_{suffix}_J"] = float(0.5 * np.sum(f3 * node_field(asm, u)))
    doc["elapsed_s"] = time.time() - t0
    T36.mkdir(parents=True, exist_ok=True)
    (T36 / f"var_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


def cmd_inertia(a) -> int:
    """H2: where the negative eigenvalue of K_eff lives.  Negative pivots (MUMPS LDL^T) of the principal sub-block of K_eff on the free DOFs whose node lies in a band of the blade axis (everything else
    held): by interlacing a band with a negative pivot contains a direction of negative curvature of K_eff.  Bands are split in four down to 1 m while the count stays in one child."""
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    T33.use_snapshot(a.snap)
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions

    mesh, asm, info = X5F.build_shell_from_run_case(a.run / "case/solid.yaml", X5F.CONE)
    K, free, _f_cf = X5.rotating_system(asm, mesh, bp)
    z = np.repeat(np.asarray(mesh.coords_array, float) @ cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], asm.dofs_per_node)[free]
    stamp(f"{info['describe']} -> shell nodes {info['nodes']}; K_eff assembled, {len(free)} free dofs, blade axis {z.min():.2f} to {z.max():.2f} m")
    tree: list[dict] = []

    def count(lo: float, hi: float) -> int:
        sel = free[(z >= lo) & (z < hi)]
        n = Solver(asm, K, sel).negative_pivots if len(sel) else 0
        tree.append({"z_from": lo, "z_to": hi, "dofs": int(len(sel)), "negative_pivots": n})
        stamp(f"band z {lo:.2f} - {hi:.2f} m: {len(sel)} dofs, {n} negative pivots")
        return n

    def split(lo: float, hi: float, n: int) -> None:
        if hi - lo <= 1.0:
            return
        edges = np.linspace(lo, hi, 5)
        kids = [count(edges[i], edges[i + 1]) for i in range(4)]
        if sum(kids) < n:
            return
        for i, k in enumerate(kids):
            if k:
                split(edges[i], edges[i + 1], k)

    lo, hi = float(np.floor(z.min())), float(np.ceil(z.max())) + 1e-6
    full = count(lo, hi)
    if full:
        split(lo, hi, full)
    doc = {"tag": a.tag, "mesh": info, "negative_pivots_K_eff": full, "bands": tree, "elapsed_s": time.time() - t0}
    (T36 / f"inertia_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


def at(x: np.ndarray, v: np.ndarray, x0: float) -> float:
    return float(np.interp(x0, x, v))


def pair_data(dirs: list[Path], tag: str) -> dict:
    """What the T33 pair reads in ``dirs`` hold for field ``tag``: trailing-edge residual rms of the strips (mm), chord-line rotation along z (deg), production / box twist (deg), static-BEM deltas."""
    dec = T33.merged(dirs, "decomp", "meshes")[tag]
    prof = T33.merged(dirs, "profiles", "meshes")[tag]
    chord = next((f["material_points"] for d in dirs for f in [json.loads((d / "field.json").read_text())] if tag in f["material_points"]["rot_deg"]), None)
    var = T33.merged(dirs, "bem", "variants")[f"{tag} field, {tag} production twist"]["delta_pct"]
    ref_r = np.array(dec["ref_r"])
    return {"ref_r": ref_r, "te_mm": np.array([s["regions"].get("te", {"rms_mm": np.nan})["rms_mm"] for s in dec["strips"]]), "chord_z": np.array(chord["z"]), "chord_deg": np.array(chord["rot_deg"][tag]["chord"]),
            "skin_arc": np.array(prof["strips"]["deg"]["skin_arc"]), "box": np.array(prof["strips"]["deg"]["box"]), "bem": var}


def cmd_table(a) -> int:
    meshes = [m for m in ("n20", "n30", "n40") if (T36 / f"var_{m}.json").exists()]
    docs = {m: json.loads((T36 / f"var_{m}.json").read_text()) for m in meshes}
    out = ["# L5 T36: the cause of the trailing-edge-panel mode (tools/l5tw_t36_te_mode.py table; S5 S6 S15)", ""]
    out += ["## H1 load introduction: where the production projection puts the strip loads (`f_common`, the common strip loads of T35)", "",
            ("`te` = behind the trailing web, `cap` = between the outer web junctions (junctions included), `le` = nose; the webs carry no load (only outer-shell nodes are coupled). "
             "chord extent = the fraction of the section chord behind the trailing web; thin airfoil = share of the lift of a flat plate at small angle behind the same chord fraction (idealisation); "
             "|f| ratio = mean nodal force magnitude of the region over that of the strip."), ""]
    rows = []
    for m, d in docs.items():
        for x in STATIONS_RR:
            r = min((s for s in d["shares"] if s), key=lambda s: abs(s["r_over_R"] - x))
            if abs(r["r_over_R"] - x) > 0.004:
                continue
            t = r["te"]
            rows.append([m.upper(), f"{r['r_over_R']:.3f}", f"{r['n_nodes']}", f"{r['f_te_chord_fraction']:.3f}", f"{t['node_share']:.3f}", f"{t['force_share']:.3f}", f"{r['thin_airfoil_share']:.3f}", f"{t['moment_share']:+.3f}",
                         f"{t['mean_abs_f_over_all']:.2f}", f"{r['cap']['force_share']:.3f} / {r['cap']['moment_share']:+.3f}", f"{r['le']['force_share']:.3f} / {r['le']['moment_share']:+.3f}"])
    out += T33.md(rows, ["mesh", "r/R", "strip nodes", "TE chord extent", "TE node share", "TE force share", "TE thin-airfoil share", "TE moment share", "TE |f| ratio", "cap force / moment share", "nose force / moment share"])
    out += ["Cap-only variant `c` (same strip force and moment about the strip centroid, minimum-norm over the cap nodes): largest relative deviation of the strip force / moment from the production ones, strips redistributed, cap nodes per strip: "
            + "; ".join(f"{m.upper()} {d['cap_variant']['max_rel_dev_force']:.1e} / {d['cap_variant']['max_rel_dev_moment']:.1e}, {d['cap_variant']['strips_redistributed']}, {d['cap_variant']['cap_nodes_min_max']}" for m, d in docs.items()) + ".", ""]
    out += ["## H2 operator: inertia and local compliance", "",
            "Negative eigenvalues (MUMPS LDL^T pivots) of the free-DOF block: " + "; ".join(f"{m.upper()} K_eff {d['negative_pivots_K_eff']}, K {d['negative_pivots_K']}" for m, d in docs.items())
            + f". Probe = {PROBE_FORCE_N:.0f} N along the strip resultant, shared equally by the nodes of the trailing-edge panel (te) or of the caps (cap) of the strip at r/R {PROBE_RR}; compliance f.u / F^2 [m/N], largest displacement [mm].", ""]
    rows = []
    for m, d in docs.items():
        for n in ("te", "cap"):
            ke, k = d["probe_K_eff"][n], d["probe_K"][n]
            rows.append([m.upper(), n, f"{k['compliance_m_per_N']:.4e}", f"{ke['compliance_m_per_N']:.4e}", f"{ke['compliance_m_per_N'] / k['compliance_m_per_N']:.4f}", f"{k['max_abs_u_mm']:.3f}", f"{ke['max_abs_u_mm']:.3f}"])
    out += T33.md(rows, ["mesh", "patch", "K only", "K + K_G + K_SP", "ratio", "max u K [mm]", "max u K_eff [mm]"])
    for m in meshes:
        if (T36 / f"inertia_{m}.json").exists():
            bands = json.loads((T36 / f"inertia_{m}.json").read_text())["bands"]
            out += [f"Bands of the blade axis holding the negative eigenvalue of K_eff, {m.upper()} (negative pivots of the principal sub-block, everything else held; bands split in four down to 1 m): "
                    + "; ".join(f"z {b['z_from']:.2f}-{b['z_to']:.2f} m: {b['negative_pivots']}" for b in bands) + ".", ""]
    out += ["## H3 / H4 outer-shell elements by region and z bin (thickness = sum of the layup; sizes in m; aspect = longer / shorter of the spanwise and chordwise mean edge; warp = distance of the 4th corner from the plane of the other three / mean edge)", ""]
    rows = []
    for m, d in docs.items():
        for k, v in d["elements"].items():
            if k.endswith(" te") or k.endswith(" cap"):
                rows.append([m.upper(), k, v["n"], " / ".join(f"{x:.2f}" for x in v["thickness_mm"]), f"{v['foam_fraction']:.2f}", f"{v['span_size_m_median']:.3f} x {v['chord_size_m_median']:.3f}", f"{v['aspect_median_max'][0]:.2f} / {v['aspect_median_max'][1]:.1f}",
                             f"{v['warp_median_max'][0]:.1e} / {v['warp_median_max'][1]:.1e}"])
    out += T33.md(rows, ["mesh", "z bin region", "elements", "thickness min / median / max [mm]", "foam fraction", "median span x chord size [m]", "aspect median / max", "warp median / max"])
    dirs = sorted(T36.glob("pair_*")) + [T33.T35 / "pair_n20s_n30s", T33.T35 / "pair_n30s_n40s"]
    out += ["## Variants over the meshes (T33 pair reads of the fields; `s` = production loads, the T35 field)", "",
            ("`c` cap-only load introduction, `d` the strip loads weighted by tributary area instead of per node, `k` K only under the aero load, `a` aero alone with K_eff, `f` centrifugal alone. Trailing-edge residual rms of the strip ring [mm] at r/R 0.783 / 0.803 / 0.822 / 0.842; "
             "chord-line rotation [deg] at z 93 / 94 / 95 / 96 m; production twist [deg] at 0.6 / 0.8 / 0.95 R; box twist at 0.8 R; static BEM flexible-minus-rigid thrust / power [% of rigid]."), ""]
    rows = []
    for v, what in (("s", "production loads"), ("d", "area-weighted loads"), ("c", "cap-only loads"), ("k", "K only, aero"), ("a", "K_eff, aero alone"), ("f", "K_eff, centrifugal alone")):
        for m in ("n20", "n30", "n40"):
            try:
                d = pair_data([x for x in dirs if (x / "bem.json").exists()], m + v)
            except (KeyError, StopIteration, TypeError, FileNotFoundError):
                continue
            rr = d["ref_r"] / T33.R_ROTOR
            rows.append([f"{m.upper()} {v}", what, " / ".join(f"{d['te_mm'][int(np.argmin(abs(rr - x)))]:.1f}" for x in (0.783, 0.803, 0.822, 0.842)), " / ".join(f"{at(d['chord_z'], d['chord_deg'], z):+.3f}" for z in (93, 94, 95, 96)),
                         " / ".join(f"{at(rr, d['skin_arc'], x):+.4f}" for x in (0.6, 0.8, 0.95)), f"{at(rr, d['box'], 0.8):+.4f}", f"{d['bem']['thrust']:+.3f} / {d['bem']['power']:+.3f}"])
    out += T33.md(rows, ["field", "loads / operator", "TE residual [mm]", "chord line [deg]", "production twist [deg]", "box 0.8 R", "BEM delta thrust / power"])
    quantities = {"TE residual r/R 0.822 [mm]": lambda d: float(d["te_mm"][int(np.argmin(abs(d["ref_r"] / T33.R_ROTOR - 0.822)))]), "chord line z 94 m [deg]": lambda d: at(d["chord_z"], d["chord_deg"], 94.0),
                  "chord line z 95 m [deg]": lambda d: at(d["chord_z"], d["chord_deg"], 95.0), "production twist 0.8 R [deg]": lambda d: at(d["ref_r"] / T33.R_ROTOR, d["skin_arc"], 0.8),
                  "production twist 0.95 R [deg]": lambda d: at(d["ref_r"] / T33.R_ROTOR, d["skin_arc"], 0.95), "BEM delta thrust [pp of rigid]": lambda d: d["bem"]["thrust"]}
    out += ["## Growth with refinement and the part load introduction explains", "",
            "Step of each quantity between consecutive meshes under the production loads (`s`) and under the cap-only loads (`c`); explained = 1 - step(c) / step(s) (100 % = the step vanishes when the load is introduced on the caps).", ""]
    rows = []
    for m0, m1 in (("n20", "n30"), ("n30", "n40")):
        try:
            ds = {v: (pair_data([x for x in dirs if (x / "bem.json").exists()], m0 + v), pair_data([x for x in dirs if (x / "bem.json").exists()], m1 + v)) for v in "sc"}
        except (KeyError, StopIteration, TypeError, FileNotFoundError):
            continue
        for name, q in quantities.items():
            step = {v: q(ds[v][1]) - q(ds[v][0]) for v in "sc"}
            rows.append([f"{m0.upper()} -> {m1.upper()}", name, f"{q(ds['s'][0]):+.3f} -> {q(ds['s'][1]):+.3f}", f"{step['s']:+.3f}", f"{q(ds['c'][0]):+.3f} -> {q(ds['c'][1]):+.3f}", f"{step['c']:+.3f}", f"{100.0 * (1.0 - step['c'] / step['s']):.0f} %"])
    out += T33.md(rows, ["meshes", "quantity", "s", "step s", "c", "step c", "explained"])
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\n".join(out) + "\n")
    print(f"written {a.out} ({len(out)} lines)")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("variants", help="SLURM stage: H1-H4 variants and statistics of one mesh")
    v.add_argument("--run", type=Path, required=True)
    v.add_argument("--tag", choices=("n20", "n30", "n40"), required=True)
    v.add_argument("--strips-from", type=Path, required=True)
    v.add_argument("--like", type=Path, default=None)
    v.add_argument("--snap", type=Path, default=T33.DEFAULT_SNAP)
    v.set_defaults(fn=cmd_variants)
    i = sub.add_parser("inertia", help="SLURM stage: bands of the blade that contain the negative eigenvalue of K_eff")
    i.add_argument("--run", type=Path, required=True)
    i.add_argument("--tag", choices=("n20", "n30", "n40"), required=True)
    i.add_argument("--snap", type=Path, default=T33.DEFAULT_SNAP)
    i.set_defaults(fn=cmd_inertia)
    t = sub.add_parser("table", help="table.md of the variants (login node)")
    t.add_argument("--out", type=Path, required=True)
    t.set_defaults(fn=cmd_table)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
