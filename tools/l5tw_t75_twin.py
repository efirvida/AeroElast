"""L5 T75 (README logs/l5_twoway/t75/README.md 0.1, 1): the shell twin of run 11790528 under the load cases of ``tools/l5tw_t75_fields.py``, rotating (K_eff = K + K_G + K_SP, centrifugal load) and parked (K alone).

    # a job (scripts/slurm/l5_t75_twin.sbatch), imported from the run's own snapshot snap60 (import proof printed, exit 5 otherwise):
    scripts/aeroenv.sh python -u tools/l5tw_t75_twin.py solve --run <run 11790528> --snap $SCRATCH/tmp/l5_t64/snap60 --fields-dir $SCRATCH/l5_twoway/t75/fields --out logs/l5_twoway/t75/twin_records.json

The operator and the solver are the ones of ``tools/l5tw_t56_twin.py`` (T56 / T68: ``T39P.operators``, ``T36M.Solver``); the run's own case is built by ``T35P.build_case`` as there.  "rot/prod" and "rot/cf" are TOTAL fields (they carry the centrifugal
load, as the stored twin ``var_n20o``); every other rotating case and every parked case is an aero increment.  Gates G-R2 (the stored twin) and G-L1 (the components add up) are evaluated in the job on the displacement fields.
Records (``l5tw_t75_read.record``) go to the json; the displacement fields go to the scratch directory named in it.  Measurement only; nothing under ``src/`` is touched.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))

GATE_R2_STORED, GATE_R2_RUN, GATE_L1_REL = 1e-6, 1e-4, 1e-9
ROT_CASES = ("prod", "cf", "gx", "gy", "gz", "uflap", "uedge", "utors")
PARKED_CASES = ("prod", "gx", "gy", "gz", "uflap", "uedge", "utors")
STORED_TWIN = REPO / "logs/l5_twoway/t68/shell_twin/var_n20o.npz"
MEANS = REPO / "logs/l5_twoway/t64/long/means.npz"
OF_SETS = REPO / "logs/l5_twoway/t68/of_sets.json"


def plan() -> list[dict]:
    """The solves: 8 rotating (``prod`` and ``cf`` are totals with the centrifugal load, the rest increments) and 7 parked (increments)."""
    out = [{"state": "rot", "field": f, "with_cf": f in ("prod", "cf"), "field_file": None if f == "cf" else f"{f}.npz"} for f in ROT_CASES]
    out += [{"state": "parked", "field": f, "with_cf": False, "field_file": f"{f}.npz"} for f in PARKED_CASES]
    return out


def label(p: dict) -> str:
    return f"{p['state']}/{p['field']}"


def shell_record(X, U, kp) -> dict:
    """The record of one shell displacement field (T68's read, ``l5tw_t68_bd.cmd_read``): rigid-slab profiles of the straight-blade-frame field, tip by linear continuation to z = 117 m."""
    import l5tw_t5d_core as C
    import l5tw_t5d_defs as D
    import l5tw_t5f_core as F
    import l5tw_t68_span as SP
    import l5tw_t75_read as R

    sup = np.linalg.norm(U, axis=1) > 0.0
    xb, ub = F.blade_frame_fields(X[sup], U[sup], SP.PRECONE_DEG)
    pr = D.ours_profiles(xb, ub, kp)
    return R.record(pr["z"], pr["flap"], pr["edge"], pr["rot_deg"], C.extrapolate_to(pr["z"], pr["flap"], 117.0), C.extrapolate_to(pr["z"], pr["edge"], 117.0))


def cmd_solve(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    import l5tw_t68_span as SP

    proof = {m: SP.import_proof(m, str(a.snap / "src")) for m in ("aeroelast", "_aeroelast")}  # FIRST: the tools below edit sys.path
    import l5tw_t35_static_proxy as T35P
    import l5tw_t36_te_mode as T36M
    import l5tw_t39_prestress as T39P
    import l5tw_t75_core as K
    import l5tw_t75_read as R

    args = SimpleNamespace(run=a.run, snap=a.snap, strips_from=a.means, like=a.means, tag="n20", out_dir=a.out.parent)
    case = T35P.build_case(args, stamp)
    mesh, asm, order = case.mesh, case.asm, case.order
    like = np.load(a.means)
    kp = np.asarray(json.load(open(a.of))["sets"]["stored"]["flex"]["kp"])
    stamp(f"case built: {mesh.node_count} nodes, node order of means.npz identity {bool((order == np.arange(mesh.node_count)).all())}")
    Kmat, _Kg, _Ksp, K_eff, free, f_cf = T39P.operators(asm, mesh)
    stamp(f"operators assembled: {asm.dofs_count} dofs, {len(free)} free")
    solvers = {"rot": T36M.Solver(asm, K_eff, free), "parked": T36M.Solver(asm, Kmat, free)}
    doc = {"config": {"run": str(a.run), "snap": str(a.snap), "src": proof, "means": str(a.means), "fields_dir": str(a.fields_dir), "scratch_fields": str(a.scratch), "mesh": case.info,
                      "negative_pivots": {k: s.negative_pivots for k, s in solvers.items()}}, "records": {}, "gates": {}}
    a.scratch.mkdir(parents=True, exist_ok=True)
    U_all: dict[str, np.ndarray] = {}
    for p in plan():
        f_mesh = np.zeros((mesh.node_count, 3))
        if p["field_file"] is not None:
            f_mesh[order] = np.load(a.fields_dir / p["field_file"])["F"]
        rhs = T36M.dof_vector(asm, f_mesh) + (f_cf if p["with_cf"] else 0.0)
        U = T36M.node_field(asm, solvers[p["state"]].solve(rhs))[order]
        lab = label(p)
        U_all[lab] = U
        np.savez(a.scratch / f"{p['state']}_{p['field']}.npz", X=like["X"], U=U)
        doc["records"][lab] = shell_record(like["X"], U, kp)
        stamp(f"{lab}: tip flap {doc['records'][lab]['tip_flap']:+.4f} tip edge {doc['records'][lab]['tip_edge']:+.4f} max|U| {np.abs(U).max():.4f}")
    stored = np.load(STORED_TWIN)["U"]
    doc["gates"]["G-R2 twin reproduction"] = {"rel_L2_vs_stored_var_n20o": R.rel_l2(U_all["rot/prod"], stored), "limit_stored": GATE_R2_STORED, "rel_L2_vs_run_mean_U": R.rel_l2(U_all["rot/prod"], like["U"]), "limit_run": GATE_R2_RUN}
    g = doc["gates"]["G-R2 twin reproduction"]
    g["pass"] = bool(g["rel_L2_vs_stored_var_n20o"] <= GATE_R2_STORED and g["rel_L2_vs_run_mean_U"] <= GATE_R2_RUN)
    scale = float(max(np.abs(U_all["rot/prod"]).max(), np.abs(U_all["parked/prod"]).max()))
    rot_parts = [U_all["rot/cf"], U_all["rot/gx"], U_all["rot/gy"], U_all["rot/gz"]]
    par_parts = [U_all["parked/gx"], U_all["parked/gy"], U_all["parked/gz"]]
    doc["gates"]["G-L1 shell additivity rotating (cf + gx + gy + gz against prod)"] = K.additivity(rot_parts, U_all["rot/prod"], GATE_L1_REL)
    doc["gates"]["G-L1 shell additivity parked (gx + gy + gz against prod)"] = K.additivity(par_parts, U_all["parked/prod"], GATE_L1_REL)
    doc["gates"]["negative pivots (K_eff, K)"] = {"values": doc["config"]["negative_pivots"], "pass": bool(all(v == 0 for v in doc["config"]["negative_pivots"].values()))}
    doc["gates_ok"] = bool(all(v["pass"] for v in doc["gates"].values()))
    doc["max_abs_U_scale_m"] = scale
    doc["elapsed_s"] = time.time() - t0
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"gates {json.dumps({k: v['pass'] for k, v in doc['gates'].items()})} -> {a.out}")
    return 0 if doc["gates_ok"] else 3


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("solve", help="the shell twin under every load case (a job)")
    s.add_argument("--run", type=Path, required=True)
    s.add_argument("--snap", type=Path, required=True)
    s.add_argument("--fields-dir", type=Path, required=True)
    s.add_argument("--means", type=Path, default=MEANS)
    s.add_argument("--of", type=Path, default=OF_SETS)
    s.add_argument("--scratch", type=Path, required=True, help="where the displacement fields are written (outside the repository)")
    s.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return cmd_solve(a)


if __name__ == "__main__":
    sys.exit(main())
