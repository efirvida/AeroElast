"""L5 two-way T56 follow-up F (README F.1 / F.2 / F.4): the centrifugal pre-stress field ours vs CalculiX, the linear buckling under it, and the K_G-scale scan of the TE_rot read.

One job on the N20 mesh of the T51 run (``l5tw_t5f_cross.build_shell_from_run_case``; no participant).  Pieces reused, not edited: ``l5tw_t39_prestress`` (``operators``, ``element_stress_table``, ``prestress_report``, ``mode_report``,
``te_node_set``), ``l5tw_t40_arbiter`` (``ours_prestress``, ``parse_ply_resultants``, ``_layups``), ``l5tw_t36_te_mode`` (``Solver``, ``region_of``).  Their module constants ``BAND`` / ``BINS`` / ``CUTS`` are widened at run time to the
window of the README (z 100-117.5 m: the 0.95 R strips are at z 109.8 / 112.2 m, T40 stopped at z 100); nothing in those files changes.  The ccx side of F.1 is the stored static CENTRIF step of T40
(``$SCRATCH/tmp/l5_t40/ccx_n20/t40.dat``; its deck is byte-identical to the T56 deck of this mesh, README F.0), so no ccx job runs here.

    scripts/aeroenv.sh python -u tools/l5tw_t56_kg.py run --run <T51 run dir> --like logs/l5_twoway/t51/means.npz --snap <snap> --t40-dat <t40.dat>

Writes ``logs/l5_twoway/t56/kg/kg_n20.json`` and the scan fields ``kg_n20_s<scale>.npz`` (aero increments on K + s K_G, keys of ``means.npz``, read by ``tools/l5tw_t56_reads.py``).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402
import l5tw_t36_te_mode as T36M  # noqa: E402
import l5tw_t39_prestress as T39P  # noqa: E402
import l5tw_t40_arbiter as T40  # noqa: E402
import l5tw_t56_core as C  # noqa: E402

OUT = REPO / "logs/l5_twoway/t56/kg"
WINDOW = (100.0, 117.5)
LAMBDA_CCX_STRIP = 1.059  # logs/l5_twoway/t40/ccx_n20.json, ccx_buckling[0] (z of largest node 112.236 m)
SCAN_FIXED = (1.0, 1.1, 1.2)
NEV = 8


def widen_t39() -> None:
    """Run-time widening of the T39 window constants (README F.1); the module file is not touched."""
    T39P.BAND = (88.0, 118.0)
    T39P.BINS = ((100.0, 105.0), (105.0, 110.0), (110.0, 114.0), (114.0, 118.0))
    T39P.CUTS = (101.0, 103.0, 105.0, 107.0, 109.0, 110.0, 111.0, 112.0, 113.0, 114.0)


def n_components(tab: dict) -> dict:
    """``N_ss`` / ``N_cc`` / ``N_sc`` [N/m] of an element table of ``l5tw_t39_prestress.element_stress_table`` (it stores sigma and h)."""
    return {"N_ss": tab["N_ss"], "N_cc": tab["sigma_cc"] * tab["h"], "N_sc": tab["sigma_sc"] * tab["h"]}


def f1(ours: dict, theirs: dict) -> dict:
    """README F.1: window comparison, all elements and the compressive subset, per region and per 2.5 m z bin."""
    zs = ours["z"]
    win = (zs >= WINDOW[0]) & (zs < WINDOW[1])
    no, nc = n_components(ours), n_components(theirs)
    pmin = lambda t: C.principal_min(t["sigma_ss"], t["sigma_cc"], t["sigma_sc"])  # noqa: E731
    comp = win & ((pmin(ours) < 0) | (pmin(theirs) < 0))
    out = {"window_m": list(WINDOW), "n_elements": int(win.sum()), "n_compressive": int(comp.sum()), "all": C.compare_prestress(no, nc, win), "compressive": C.compare_prestress(no, nc, comp),
           "by_region": {}, "by_z_bin": {}, "compressive_by_region": {}}
    out["verdict"] = C.f1_verdict(out["all"], out["compressive"])
    for reg in ("te", "cap", "le", "web"):
        m = win & (ours["region"] == reg)
        out["by_region"][reg] = C.compare_prestress(no, nc, m)
        out["compressive_by_region"][reg] = {"n_ours": int((win & (ours["region"] == reg) & (pmin(ours) < 0)).sum()), "n_ccx": int((win & (ours["region"] == reg) & (pmin(theirs) < 0)).sum())}
    for lo in np.arange(WINDOW[0], WINDOW[1], 2.5):
        m = (zs >= lo) & (zs < lo + 2.5)
        if m.any():
            out["by_z_bin"][f"{lo:.1f}-{lo + 2.5:.1f}"] = C.compare_prestress(no, nc, m)
    worst = {}
    for k in no:
        a, b = no[k][win], nc[k][win]
        peak = max(np.abs(a).max(), np.abs(b).max())
        i = int(np.argmax(np.abs(a - b)))
        idx = np.flatnonzero(win)[i]
        worst[k] = {"d": float(abs(a[i] - b[i]) / peak), "z": float(ours["z"][idx]), "region": str(ours["region"][idx]), "ours": float(a[i]), "ccx": float(b[i])}
    out["worst_element"] = worst
    return out


def local_te_stats(z, region, ours: dict, ccx: dict) -> dict:
    """Medians of ours / ccx N_ss / N_cc / N_sc [N/m] and of the signed relative difference per region and 2.5 m z bin from z 105 (the zone of the two strips bracketing 0.95 R and of the ccx lambda 1.059 mode)."""
    out = {}
    for reg in ("te", "cap", "le", "web"):
        for lo in (105.0, 107.5, 110.0, 112.5):
            m = (np.asarray(region) == reg) & (z >= lo) & (z < lo + 2.5)
            if not m.any():
                continue
            row = {"n": int(m.sum())}
            for k in ours:
                a, b = ours[k][m], ccx[k][m]
                row[k] = {"ours_median": float(np.median(a)), "ccx_median": float(np.median(b)), "median_diff": float(np.median(a - b)), "p10_ours": float(np.percentile(a, 10)), "p10_ccx": float(np.percentile(b, 10))}
            out[f"{reg} {lo:.1f}-{lo + 2.5:.1f}"] = row
    return out


def mode_summary(phi_full: np.ndarray, dpn: int, lc, frames: dict, outer: np.ndarray, zn: np.ndarray, te_nodes, te_pos) -> dict:
    """Where a buckling shape lives: T39 ``mode_report`` plus the span range of 90 % of its translational energy and the energy split over te / cap / le / web-junction / beyond-the-web-end (no slab frame) nodes."""
    t = (phi_full.reshape(-1, dpn)[:, :3] ** 2).sum(axis=1)
    rep = T39P.mode_report(phi_full, np.arange(phi_full.size), lc, te_nodes, te_pos, dpn)
    order = np.argsort(-t)
    keep = order[np.cumsum(t[order]) <= 0.9 * t.sum()]
    keep = order[: max(len(keep), 1)]
    region = np.full(len(t), "other", dtype=object)
    web = np.zeros(len(t), bool)
    web[lc.web_nodes] = True
    for z0, fr in frames.items():
        sel = outer[(zn[outer] >= z0) & (zn[outer] < z0 + 1.0)]
        if fr is None:
            region[sel] = "beyond_web_end"
            continue
        c = (lc.Xc[sel] - np.outer(zn[sel], lc.prod._span_dir)) @ fr["e1"]
        region[sel] = T36M.region_of(c, fr)
    region[web] = "web_junction"
    share = {r: float(t[region == r].sum() / t.sum()) for r in ("te", "cap", "le", "web_junction", "beyond_web_end", "other")}
    return {**rep, "z_range_90pct_energy": [float(zn[keep].min()), float(zn[keep].max())], "energy_share_by_region": share, "z_energy_mean": rep["z_energy_mean"]}


def eigen_modes(A, Kg, free, dpn: int, nev: int, summarise) -> dict:
    """The ``nev`` smallest real ``nu`` of ``K_G phi = nu A phi`` (A symmetric positive definite) with all converged eigenvectors (``l5tw_t39_prestress.buckling`` returns the first only); lambda = -1 / nu for nu < 0."""
    from petsc4py import PETSc
    from slepc4py import SLEPc

    sub = free
    Ap = T39P.to_petsc(((A[sub][:, sub] + A[sub][:, sub].T) * 0.5).tocsr())
    Bp = T39P.to_petsc(((Kg[sub][:, sub] + Kg[sub][:, sub].T) * 0.5).tocsr())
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
    vec = Ap.createVecs()[0]
    modes = []
    for i in range(n):
        nu = eps.getEigenvalue(i).real
        eps.getEigenvector(i, vec)
        full = np.zeros(dpn * (A.shape[0] // dpn))
        full[sub] = vec.getArray()
        modes.append({"nu": float(nu), "lambda": float(-1.0 / nu) if nu < 0 else None, **summarise(full)})
    return {"n_converged": int(n), "modes": modes}


def scan_fields(a, doc: dict, asm, mesh, Xc, K, Kg, free, scales: list, stamp, save, tag: str) -> dict:
    """README F.4: the aero increment of the T51 stored loads on ``K + s K_G`` for every ``s`` (the ccx perturbation operator), saved as ``kg_n20_s<s>.npz`` in the keys of ``means.npz``; control at s = 1 against the T56 twin ``og``."""
    from scipy.spatial import cKDTree

    like = np.load(a.like)
    dist, order = cKDTree(Xc).query(like["X"])
    if dist.max() > 1e-6 or len(np.unique(order)) != mesh.node_count:
        raise RuntimeError("--like is not a permutation of the shell mesh")
    f_o = np.zeros((mesh.node_count, 3))
    f_o[order] = like["F"]
    f_aero = T36M.dof_vector(asm, f_o)
    out = {}
    for s in scales:
        sol = T36M.Solver(asm, (K + s * Kg).tocsr(), free)
        u = T36M.node_field(asm, sol.solve(f_aero))
        neg = sol.negative_pivots
        del sol
        name = f"kg_n20_s{s:.4f}".rstrip("0").rstrip(".")
        np.savez(OUT / f"{name}.npz", X=Xc[order], U=u[order], F=f_o[order], strips=like["strips"], strip_cols=like["strip_cols"], times=like["times"])
        rec = {"file": f"{name}.npz", "negative_pivots": int(neg), "max_abs_U_m": float(np.abs(u).max())}
        if s == 1.0:
            ref = np.load(REPO / "logs/l5_twoway/t56/twin/var_n20og.npz")["U"]
            rec["control_rel_L2_vs_twin_og"] = C.rel_l2(u[order], ref)
        out[f"{s:.4f}"] = rec
        stamp(f"scan ({tag}) s={s:.4f}: negative pivots {neg}, max |U| {rec['max_abs_U_m']:.3f} m {rec.get('control_rel_L2_vs_twin_og', '')}")
        doc.setdefault("scan_" + tag.replace(" ", "_"), {})[f"{s:.4f}"] = rec
        save()
    return out


def cmd_run(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    T33.use_snapshot(a.snap)
    widen_t39()
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions
    from scipy.spatial import cKDTree

    mesh, asm, info = X5F.build_shell_from_run_case(a.run / "case/solid.yaml", X5F.CONE)
    dpn, Xc = asm.dofs_per_node, np.asarray(mesh.coords_array, float)
    span = np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float)
    lc = T39P.light_case(mesh, asm, Xc, span)
    stamp(f"{info['describe']} -> shell nodes {info['nodes']}")
    OUT.mkdir(parents=True, exist_ok=True)
    doc = {"mesh": info, "aeroelast": sys.modules["aeroelast"].__file__, "window_m": list(WINDOW), "ccx_dat": str(a.t40_dat)}

    def save():
        (OUT / ("kg_n20_scan.json" if a.scan_only else "kg_n20.json")).write_text(json.dumps(doc, indent=1) + "\n")

    if a.scan_only:
        K, Kg, _Ksp, _K_eff, free, _ = T39P.operators(asm, mesh)
        doc["F4_scan_only"] = {"scales": list(a.scales)}
        scan_fields(a, doc, asm, mesh, Xc, K, Kg, free, list(a.scales), stamp, save, tag="post hoc")
        doc["elapsed_s"] = time.time() - t0
        save()
        return 0
    # F.1: the pre-stress, ours (K u = f_cf, production compute_prestress_field) and ccx (T40 static CENTRIF step)
    K, Kg, free, f_cf, sigma, outer, zn, frames = T40.ours_prestress(asm, mesh, lc, Xc, span)
    _K, _Kg, Ksp, K_eff, _free, _ = T39P.operators(asm, mesh)
    tab = T39P.element_stress_table(lc, asm, mesh, T39P.local_resultant(sigma), frames)
    plies = {k + 1: [float(t) for _, t, _ in sec] for k, sec in enumerate(T40._layups(mesh))}
    resultants = T40.parse_ply_resultants(a.t40_dat, plies)
    label_of = {e.id: k + 1 for k, e in enumerate(mesh.elements)}
    theirs = T39P.element_stress_table(lc, asm, mesh, lambda i, _e1, _e2, _h: resultants[label_of[asm.elements[i].id]], frames)
    if not (np.array_equal(tab["z"], theirs["z"]) and np.array_equal(tab["region"], theirs["region"])):
        raise RuntimeError("the two element tables are not aligned")
    doc["F1"] = f1(tab, theirs)
    doc["F1"]["closure"] = {"ours": T39P.prestress_report(tab, f_cf, lc, dpn, mesh)["closure"], "ccx": T39P.prestress_report(theirs, f_cf, lc, dpn, mesh)["closure"]}
    no_, nc_ = n_components(tab), n_components(theirs)
    np.savez(OUT / "kg_n20_F1_elements.npz", z=tab["z"], region=tab["region"].astype(str), h=tab["h"], area=tab["area"], **{f"ours_{k}": v for k, v in no_.items()}, **{f"ccx_{k}": v for k, v in nc_.items()})
    doc["F1"]["local"] = local_te_stats(tab["z"], tab["region"], no_, nc_)
    stamp(f"F1: {doc['F1']['verdict']}; n {doc['F1']['n_elements']} (compressive {doc['F1']['n_compressive']}); max d all {[round(doc['F1']['all'][k]['max_d'], 4) for k in ('N_ss', 'N_cc', 'N_sc')]}")
    save()
    if a.f1_only:
        doc["elapsed_s"] = time.time() - t0
        save()
        return 0

    # F.2: linear buckling, whole blade, A = K and A = K + K_SP
    te_nodes, te_pos = T39P.te_node_set(lc, outer, zn, frames)
    summarise = lambda full: mode_summary(full, dpn, lc, frames, outer, zn, te_nodes, te_pos)  # noqa: E731
    doc["F2"] = {}
    for name, A in (("A_K", K), ("A_K_plus_KSP", (K + Ksp).tocsr())):
        res = eigen_modes(A, Kg, free, dpn, NEV, summarise)
        res["lambdas"] = [m["lambda"] for m in res["modes"] if m["lambda"] is not None]
        doc["F2"][name] = res
        stamp(f"F2 {name}: lambda {np.round(res['lambdas'], 3).tolist()}; z of largest node {[round(m['z_of_largest_node'], 1) for m in res['modes']]}")
        save()
    cls = {k: C.f2_class([{"lambda": m["lambda"], "z": m["z_energy_mean"]} for m in v["modes"] if m["lambda"] is not None]) for k, v in doc["F2"].items()}
    doc["F2_class"] = cls
    strip = [m for m in doc["F2"]["A_K"]["modes"] if m["lambda"] is not None and C.STRIP_ZONE_Z[0] <= m["z_energy_mean"] <= C.STRIP_ZONE_Z[1]]
    lam_strip = min(m["lambda"] for m in strip) if strip else None
    doc["F4"] = {"lambda_ours_strip_zone_A_K": lam_strip, "lambda_ccx_strip_zone": LAMBDA_CCX_STRIP}
    save()

    scales = list(SCAN_FIXED)
    if lam_strip:
        scales.append(C.s_star(lam_strip, LAMBDA_CCX_STRIP))
    doc["F4"]["scales"] = scales
    doc["F4"]["scan"] = scan_fields(a, doc, asm, mesh, Xc, K, Kg, free, scales, stamp, save, tag="F4")
    doc["elapsed_s"] = time.time() - t0
    save()
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--run", type=Path, required=True)
    r.add_argument("--like", type=Path, required=True)
    r.add_argument("--snap", type=Path, required=True)
    r.add_argument("--t40-dat", type=Path, required=True)
    r.add_argument("--scan-only", action="store_true", help="only the K_G-scale scan of --scales (post hoc extension of F.4)")
    r.add_argument("--scales", nargs="+", type=float, default=[1.24, 1.26, 1.28, 1.29, 1.30])
    r.add_argument("--f1-only", action="store_true", help="stop after the pre-stress comparison (re-run that only writes the element arrays and the local medians)")
    r.set_defaults(fn=cmd_run)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
