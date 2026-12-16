"""L5 two-way T56 (S5 S15 S16, S8 respected): the static twin of the T51 mean field and the load-application variants of the TE-panel diagnosis (README Part A).

Twin = the T35 proxy (``tools/l5tw_t35_static_proxy.py``: production operator K + K_G + K_SP of the run's own coned mesh, centrifugal load, clamped root, MUMPS) under frozen loads of the T51 run
(``logs/l5_twoway/t51/means.npz``).  Load sets (shell node indexing; strip force and moment are READ BACK from the base field so every variant is statically equivalent to it):

    o   the stored T51 nodal mean field (production as run; N20 only)                       A.4 (i)
    oc  o redistributed over the cap nodes of each strip (``l5tw_t36_te_mode.cap_loads``)      A.4 (ii)
    ow  o redistributed over the whole strip ring, tributary-area weights (T36 ``d``)          A.4 (iii)
    oq  o redistributed by the cambered pressure law (``l5tw_t37_load_intro`` q)               A.4 (iv, context)
    s   the T51 strips (Np, Tp, Mp) through the production projector of THIS mesh (T35 ``s``)  A.5
    sc  s redistributed over the cap nodes                                                      A.5
    ok  / og  (N20, o)  the aero load alone on K / on K + K_G (the ccx comparators of A.6)

Strips without two webs (the tip strips) keep the production loads in every variant.  Fields are written as ``var_<mesh><set>.npz`` (keys of ``means.npz`` + ``prod_*``) in ``--out-dir``, plus ``twin_<mesh>.json``
(gates, conservation, TE-panel force shares).  Total fields (o, oc, ow, oq, s, sc) include the centrifugal load; ``ok`` / ``og`` are aero increments.

    scripts/aeroenv.sh python -u tools/l5tw_t56_twin.py solve --run <run dir with case/> --tag n20|n30 --strips-from logs/l5_twoway/t51/means.npz --like <means.npz of the run> --snap $SCRATCH/tmp/l5_t51/snap
"""

from __future__ import annotations

import argparse
import copy
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402
import l5tw_t35_static_proxy as T35P  # noqa: E402
import l5tw_t36_te_mode as T36M  # noqa: E402
import l5tw_t37_load_intro as T37  # noqa: E402
import l5tw_t39_prestress as T39P  # noqa: E402
import l5tw_t56_core as C  # noqa: E402

OUT = REPO / "logs/l5_twoway/t56/twin"
STATION_RR = 0.95


def strip_nodes(case) -> list[np.ndarray]:
    return [case.idx[s.node_indices] for s in case.prod._projector._strips]


def variant_loads(case, regs, f_base: np.ndarray, with_q: bool) -> tuple[dict, dict]:
    """The redistributed fields of ``f_base`` (cap-only ``c``, area-weighted ``w``, and the pressure law ``q`` when asked) with the tip strips restored, and the size of each change."""
    view = copy.copy(case)
    view.f_common = f_base
    nodes, classified = strip_nodes(case), [r is not None for r in regs]
    area = T36M.node_areas(case)
    out, info = {}, {}
    out["c"], info["c"] = T36M.cap_loads(view, regs)
    f_w, info["w"] = T36M.area_loads(view, area)
    out["w"] = C.restore_unclassified(f_w, f_base, nodes, classified)
    if with_q:
        tgt = T37.strip_targets(view, regs)
        fq, info["q"] = T37.restore(view, regs, tgt, T37.law_field(view, regs, tgt, T37.element_arrays(case), True), area)
        out["q"] = C.restore_unclassified(fq, f_base, nodes, classified)
    return out, info


def shares_row(case, regs, f3: np.ndarray, lo: int, hi: int) -> dict:
    """TE-panel force / moment share per strip (``T36M.shares``) and its values at the two strips bracketing 0.95 R."""
    view = copy.copy(case)
    view.f_common = f3
    rows = T36M.shares(view, regs)
    pick = lambda k: None if rows[k] is None else {"r_over_R": rows[k]["r_over_R"], "te_force_share": rows[k]["te"]["force_share"], "te_moment_share": rows[k]["te"]["moment_share"], "te_node_share": rows[k]["te"]["node_share"]}  # noqa: E731
    return {"bracketing": [pick(lo), pick(hi)], "all_te_force_share": [None if r is None else r["te"]["force_share"] for r in rows]}


def cmd_solve(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    case = T35P.build_case(a, stamp)
    mesh, asm, Xc, order = case.mesh, case.asm, case.Xc, case.order
    a.out_dir.mkdir(parents=True, exist_ok=True)
    T33.use_snapshot(a.snap)
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges

    web_elements = [e for name, m in mesh.element_sets.items() if name.endswith("_SW") or name == "allWebEls" for e in m.elements]
    case.web_nodes = np.unique(mesh_corner_edges(mesh, web_elements))
    regs = T36M.strip_regions(case)
    strips = case.prod._projector._strips
    offs, nodes = [s.offsets for s in strips], strip_nodes(case)
    lo, hi, w_hi = C.bracket(np.asarray(case.prod._ref_r, float), STATION_RR * T33.R_ROTOR)
    stamp(f"strips with two webs {sum(r is not None for r in regs)} of {len(regs)}; 0.95 R between strips {lo} / {hi} (weight of the upper {w_hi:.3f})")
    f_s = case.f_common
    sets: dict[str, np.ndarray] = {"s": f_s}
    doc = {"tag": a.tag, "run": str(a.run), "aeroelast": case.su.aeroelast_file, "mesh": case.info, "strips_from": str(a.strips_from), "bracketing_strips": [lo, hi], "weight_upper": w_hi,
           "resultants": {"s": T35P.resultants(Xc, f_s)}, "conservation": {}, "info": {}, "te_shares": {}}
    f_c, info_c = variant_loads(case, regs, f_s, with_q=False)
    sets["sc"], doc["info"]["sc"] = f_c["c"], info_c["c"]
    like = None
    if a.tag == "n20":
        like = np.load(a.like)
        f_o = np.zeros((mesh.node_count, 3))
        f_o[order] = like["F"]
        sets["o"] = f_o
        doc["resultants"]["o"] = T35P.resultants(Xc, f_o)
        fv, info = variant_loads(case, regs, f_o, with_q=True)
        for k, f in fv.items():
            sets[f"o{k}"] = f
            doc["info"][f"o{k}"] = info[k]
        stamp("load variants built: " + ", ".join(sets))
    base_of = {"sc": f_s, "oc": sets.get("o"), "ow": sets.get("o"), "oq": sets.get("o")}
    for k, f in sets.items():
        if k in base_of:
            dF, dM = C.max_strip_deviation(offs, nodes, base_of[k], f)
            doc["conservation"][k] = {"max_rel_dev_force": dF, "max_rel_dev_moment": dM, "ok": C.conservation_ok(dF, dM)}
        doc["te_shares"][k] = shares_row(case, regs, f, lo, hi)
    stamp(f"conservation: { {k: (v['max_rel_dev_force'], v['max_rel_dev_moment']) for k, v in doc['conservation'].items()} }")
    if not all(v["ok"] for v in doc["conservation"].values()):
        (a.out_dir / f"twin_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
        stamp("CONSERVATION GATE FAILED (A.4): nothing solved")
        return 3
    K, Kg, _Ksp, K_eff, free, f_cf = T39P.operators(asm, mesh)
    stamp(f"operators assembled: {asm.dofs_count} dofs, {len(free)} free")
    sol = T36M.Solver(asm, K_eff, free)
    doc["negative_pivots_K_eff"] = sol.negative_pivots
    for k, f in sets.items():
        u = sol.solve(T36M.dof_vector(asm, f) + f_cf)
        U = T36M.node_field(asm, u)
        doc.setdefault("solve", {})[k] = {"W_J": float(0.5 * np.sum(f * U)), "max_abs_U_m": float(np.abs(U).max())}
        if k == "o":
            doc["gate_displacement"] = {"rel_L2_U_vs_run_mean": C.rel_l2(U[order], like["U"]), "max_abs_dU_m": float(np.abs(U[order] - like["U"]).max())}
        T36M.save_field(case, a, a.out_dir / f"var_{a.tag}{k}.npz", U, f, stamp)
    del sol
    if a.tag == "n20":
        for name, op in (("ok", K), ("og", K + Kg)):
            sol = T36M.Solver(asm, op, free)
            doc[f"negative_pivots_{name}"] = sol.negative_pivots
            u = T36M.node_field(asm, sol.solve(T36M.dof_vector(asm, sets["o"])))
            T36M.save_field(case, a, a.out_dir / f"var_{a.tag}{name}.npz", u, sets["o"], stamp)
            del sol
    doc["elapsed_s"] = time.time() - t0
    (a.out_dir / f"twin_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    stamp("done")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("solve", help="SLURM stage: the static twin and the load variants of one mesh")
    s.add_argument("--run", type=Path, required=True)
    s.add_argument("--tag", choices=("n20", "n30"), required=True)
    s.add_argument("--strips-from", type=Path, required=True)
    s.add_argument("--like", type=Path, required=True, help="a means.npz in the node order of the run (the N20 one also supplies the stored loads and displacement of the gate)")
    s.add_argument("--snap", type=Path, required=True)
    s.add_argument("--out-dir", type=Path, default=OUT)
    s.set_defaults(fn=cmd_solve)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
