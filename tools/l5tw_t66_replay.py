"""L5 T66 (odd/tasks/l5-two-way.md S5 S11): the production ``_compute_forces`` on STORED states of a coupled run, dumped bit-exactly, to compare the tree before T66 (``git archive HEAD src`` copy on
``PYTHONPATH``) with the tree after it, and to show that a state which really triggers the CCBlade root-search failure (L170: the start-up condition, a small positive relative axial speed at the
tip strips) is reported.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t66_replay.py --run $SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095 --out logs/l5_twoway/t66/replay_after.npz \\
        --head-engine <git archive HEAD src/aeroelast>/src/aeroelast/solvers/bem/engine.py --out-head logs/l5_twoway/t66/replay_head.npz
    scripts/aeroenv.sh python tools/l5tw_t66_replay.py --compare logs/l5_twoway/t66/replay_before.npz logs/l5_twoway/t66/replay_after.npz --out logs/l5_twoway/t66/bit_identity.json

Cases: ``reference`` (zero displacement), ``stored_t<t>`` (the run's own stored displacement and nodal velocity at t, no failure expected: L170), ``startup_s<s>`` (the stored t = 60 s state with
the t = 2 s displacement shape, normalised to a unit tip flap, as nodal velocity of ``s x 10.6`` m/s: the sweep of ``tools/l5tw_t62_startup.py``, failures at s ~ 0.96-1.0).  Per case every array
the participant returns is saved (``forces``, the ``BEMResult`` fields, ``applied_lengths``), plus ``printed_nan_lines`` (CCBlade's own ``NaNs at`` lines during the call) and, when the tree has them,
``failed_strips``, ``failed_sector_strips``, ``n_failed_evaluations``.  With ``--head-engine`` every case is evaluated twice on the SAME participant (one mesh build, one process):
with the working-tree engine and with the engine of the tree before T66 (that file loaded under another module name; the participant's ``BEMSolver`` and the reference solver's class are swapped
for the second pass, nothing else): two independent builds of the participant are not bit-identical (round-off in ``Np``, up to ~1e2 N in nodal forces: README of T66), so a cross-process
comparison would not isolate the engine.  Measurement only; ``src/`` is untouched.  ``compare`` is pure (``tools/tests/test_l5tw_t66_replay.py``).
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

RESULT_ARRAYS = ("Np", "Tp", "alpha", "cl", "cd", "a", "ap", "cm", "Mp", "cn", "ct", "W", "Re")
RESULT_SCALARS = ("thrust", "torque", "power", "CP", "CT", "CQ", "Mb")
T66_FIELDS = ("failed_strips", "failed_sector_strips", "n_failed_evaluations")
OBSERVABLE = "root_search_observable"  # False = the engine could not observe CCBlade's root search: the T66 failure fields are None (unavailable) and are not dumped


# ------------------------------------------------------------------------------------------------------------
# pure helper
# ------------------------------------------------------------------------------------------------------------
def compare(old: dict, new: dict) -> dict:
    """``old`` / ``new``: case -> field -> array.  Per case the fields that differ bit for bit (``array_equal`` with NaN equal NaN), the largest absolute difference of each, and the fields present on one side only
    (listed, not compared).  When BOTH sides of a case are unobservable (``root_search_observable`` False) their failure fields are not compared: the loads only.  ``bit_identical`` iff every case exists on both
    sides and no compared field differs."""
    missing = sorted(set(old) ^ set(new))
    cases = {}
    for c in sorted(set(old) & set(new)):
        o, n = old[c], new[c]
        common = sorted(set(o) & set(n))
        if OBSERVABLE in o and OBSERVABLE in n and not bool(o[OBSERVABLE]) and not bool(n[OBSERVABLE]):
            common = [k for k in common if k not in T66_FIELDS]
        diff, mx = [], {}
        for k in common:
            a, b = np.asarray(o[k]), np.asarray(n[k])
            if a.shape != b.shape or not np.array_equal(a, b, equal_nan=a.dtype.kind == "f" and b.dtype.kind == "f"):
                diff.append(k)
                mx[k] = float(np.nanmax(np.abs(a.astype(float) - b.astype(float)))) if a.shape == b.shape else float("inf")
        cases[c] = {"n_fields_compared": len(common), "differing_fields": diff, "max_abs_diff": mx, "only_in_old": sorted(set(o) - set(n)), "only_in_new": sorted(set(n) - set(o))}
    return {"bit_identical": bool(not missing and all(not v["differing_fields"] for v in cases.values())), "missing_cases": missing, "cases": cases}


# ------------------------------------------------------------------------------------------------------------
# the replay
# ------------------------------------------------------------------------------------------------------------
def dump(forces, res, part) -> dict:
    out = {"forces": np.asarray(forces, float), "applied_lengths": np.asarray(part._applied_lengths, float)}
    for k in RESULT_ARRAYS:
        v = getattr(res, k, None)
        if v is not None:
            out[k] = np.asarray(v, float)
    for k in RESULT_SCALARS:
        v = getattr(res, k, None)
        out[k] = np.asarray(np.nan if v is None else v, float)
    if hasattr(res, OBSERVABLE):
        out[OBSERVABLE] = np.asarray(bool(getattr(res, OBSERVABLE)))
    if getattr(res, OBSERVABLE, True):  # unobservable: the fields are None, never dumped as zeros
        for k in T66_FIELDS:
            if hasattr(res, k):
                out[k] = np.asarray(getattr(res, k), dtype=int)
    return out


def load_head_engine(path: Path):
    """The engine module of the tree before T66, loaded from ``path`` under the name ``engine_head`` (its ``BEMSolver`` / ``BEMResult`` are the old classes)."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("engine_head", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run(a, stamp) -> tuple[dict, dict]:
    import copy

    import l5tw_t58_axial as T58
    import l5tw_t62_replay as R62
    import l5tw_t62_startup as S62

    import aeroelast

    stamp(f"aeroelast imported from {Path(aeroelast.__file__).parent}")
    run_dir = Path(a.run)
    part, _cfg = T58.build_participant(run_dir)
    stamp("participant built")
    out: dict = {}
    out_head: dict = {}
    from aeroelast.solvers.bem import fsi_participant as fp

    head = load_head_engine(a.head_engine) if a.head_engine else None
    new_cls, new_solver = fp.BEMSolver, part._bem_solver
    if head is not None:
        head_solver = copy.copy(new_solver)
        head_solver.__class__ = head.BEMSolver  # same instance attributes (rotor, geometry), the old methods

    def evaluate(name, u, vel, angle_deg):
        for which, store in (("after", out), ("head", out_head)):
            if which == "head":
                if head is None:
                    continue
                fp.BEMSolver, part._bem_solver = head.BEMSolver, head_solver
            try:
                part._partner_theta = np.radians(angle_deg)
                buf = io.StringIO()
                with contextlib.redirect_stdout(buf):
                    forces, res = part._compute_forces(u, vel)
            finally:
                fp.BEMSolver, part._bem_solver = new_cls, new_solver
            d = dump(forces, res, part)
            d["printed_nan_lines"] = np.asarray(sum(1 for ln in buf.getvalue().splitlines() if ln.startswith("NaNs at")), dtype=int)
            store[name] = d
            if which == "after":
                report(name, d)

    def report(name, d):
        msg = f"{name}: thrust {float(d['thrust']):.6e}, printed NaNs-at lines {int(d['printed_nan_lines'])}"
        if "failed_strips" in d:
            msg += f", failed_strips {d['failed_strips'].tolist()}, sector {d['failed_sector_strips'].tolist()}, evaluations {int(d['n_failed_evaluations'])}"
        stamp(msg)

    def state(t):
        s = R62.read_state(run_dir, t)
        return s["U"][T58.match_nodes(part._ref_coords, s["X"])], s["VEL"][T58.match_nodes(part._ref_coords, s["X"])], s["angle_deg"]

    n_nodes = np.asarray(part._ref_coords).shape[0]
    evaluate("reference", np.zeros((n_nodes, 3)), np.zeros((n_nodes, 3)), state(a.times[0])[2])
    for t in a.times:
        u, v, ang = state(t)
        evaluate(f"stored_t{t:g}", u, v, ang)
    # start-up sweep: the t = 60 s state, unit flap shape (from the t = 2 s state) times s x 10.6 m/s
    import csv

    rows = list(csv.reader(open(run_dir / "bem_fsi_results" / "bem_report.csv")))
    h, d = rows[0], np.array(rows[1:], float)
    t_rep, y_rep = d[:, 0], d[:, h.index("Tip Disp Y [m]")]
    u2, _v2, _ = state(a.shape_time)
    z = np.asarray(part._ref_coords, float)[:, 2]
    cand = np.flatnonzero(z >= z.max() - 0.01)
    y2 = float(y_rep[int(np.argmin(np.abs(t_rep - a.shape_time)))])
    tip = int(cand[int(np.argmin(np.abs(u2[cand, S62.FLAP_AXIS] - y2)))])
    shape = S62.unit_shape(u2, tip)
    uw, _vw, angw = state(a.sweep_time)
    for s in a.sweep:
        evaluate(f"startup_s{s:g}", uw, shape * (s * a.sweep_vtip), angw)
    return out, out_head


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", type=Path)
    ap.add_argument("--times", type=float, nargs="*", default=[2.0, 20.0, 60.0])
    ap.add_argument("--shape-time", type=float, default=2.0)
    ap.add_argument("--sweep-time", type=float, default=60.0)
    ap.add_argument("--sweep-vtip", type=float, default=10.6)
    ap.add_argument("--sweep", type=float, nargs="*", default=[0.5, 0.96, 0.98, 1.0, 1.2, 1.5])
    ap.add_argument("--head-engine", type=Path, help="engine.py of the tree before T66: evaluate every case with it too (same participant)")
    ap.add_argument("--out-head", type=Path, help="npz of the --head-engine pass")
    ap.add_argument("--compare", type=Path, nargs=2, metavar=("OLD", "NEW"))
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    a.out.parent.mkdir(parents=True, exist_ok=True)
    if a.compare:
        loaded = []
        for p in a.compare:
            z = np.load(p)
            cases: dict = {}
            for key in z.files:
                case, field = key.split("/", 1)
                cases.setdefault(case, {})[field] = z[key]
            loaded.append(cases)
        doc = compare(*loaded)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")
        stamp(f"bit_identical {doc['bit_identical']}; cases {sorted(doc['cases'])}; differing {[(c, v['differing_fields']) for c, v in doc['cases'].items() if v['differing_fields']]}")
        return 0 if doc["bit_identical"] else 1
    if a.run is None:
        ap.error("--run is required unless --compare")
    if bool(a.head_engine) != bool(a.out_head):
        ap.error("--head-engine and --out-head go together")
    res, res_head = run(a, stamp)
    np.savez(a.out, **{f"{c}/{k}": v for c, d in res.items() for k, v in d.items()})
    stamp(f"wrote {a.out}")
    if a.out_head:
        np.savez(a.out_head, **{f"{c}/{k}": v for c, d in res_head.items() for k, v in d.items()})
        stamp(f"wrote {a.out_head}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
