"""L5 T62 (odd/tasks/l5-two-way.md S5 S11): the start-up replay and the structural-velocity sweep of README addendum A1 (``logs/l5_twoway/t62/README.md``, written BEFORE this tool ran).

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t62_startup.py --run $SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095 \\
        --census logs/l5_twoway/t62/census_t59.npz --out logs/l5_twoway/t62/startup_t59.json

Synthetic start-up state of window ``t_k``: the stored t = 2 s displacement shape normalised to a unit tip flap, times ``Y_tip(t_k)`` (displacement) and ``dY_tip/dt (t_k)`` (nodal velocity), both from the
6000-window ``bem_report.csv``, at the azimuth of ``rotor_performance.csv``; ``tools/l5tw_t62_replay.py`` evaluates the 17 CCBlade calls of the production ``_compute_forces`` on it.  Measurement only; ``src/`` is untouched.
The helpers at the top are pure (``tools/tests/test_l5tw_t62_startup.py``).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t62_census as CEN  # noqa: E402
import l5tw_t62_replay as R  # noqa: E402

FLAP_AXIS = 1  # the mesh y axis carries the flap deflection of the production blade (``normal_direction: [0, 1, 0]``, tip = (x, 13.8, z) in the log)


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def tip_kinematics(t, y, t_query) -> dict:
    """Tip flap ``y`` and its central-difference rate ``dy/dt`` (``np.gradient`` on the stored windows) at the requested times (nearest stored window)."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    v = np.gradient(y, t)
    idx = [int(np.argmin(np.abs(t - q))) for q in np.atleast_1d(t_query)]
    return {"y": [float(y[i]) for i in idx], "v": [float(v[i]) for i in idx]}


def unit_shape(U, tip_node: int, flap_axis: int = FLAP_AXIS) -> np.ndarray:
    """The displacement field normalised so that the tip node's flap component is 1; ``ValueError`` if that component is zero."""
    U = np.asarray(U, float)
    d = float(U[tip_node, flap_axis])
    if d == 0.0:
        raise ValueError("the tip flap component of the shape is zero")
    return U / d


def scaled_state(shape, y_tip: float, v_tip: float):
    """``(u, vel)`` = the unit shape times the tip displacement and times the tip velocity (new arrays; ``shape`` is not modified)."""
    shape = np.asarray(shape, float)
    return shape * y_tip, shape * v_tip


def separation(failing: dict, healthy: dict) -> dict:
    """Per strip: the largest ``Vx_eff`` among FAILING evaluations and the smallest among HEALTHY ones.  ``separable`` True iff ``max(failing) < min(healthy)`` (a threshold ``Vc`` exists between ``vc_low`` and
    ``vc_high``); False with the overlapping interval otherwise; ``None`` (no claim) when either set is empty."""
    out = {}
    for k in sorted(set(failing) | set(healthy)):
        f, h = list(failing.get(k, [])), list(healthy.get(k, []))
        if not f or not h:
            out[k] = {"separable": None, "n_failing": len(f), "n_healthy": len(h)}
            continue
        lo, hi = max(f), min(h)
        e = {"separable": bool(lo < hi), "vc_low": lo, "vc_high": hi, "n_failing": len(f), "n_healthy": len(h), "failing_min": min(f), "failing_max": lo,
             "n_healthy_inside_failing_range": int(sum(1 for x in h if min(f) <= x <= lo))}
        if lo >= hi:
            e["overlap"] = [hi, lo]
        out[k] = e
    return out


def match_windows(pred: dict, stored: dict) -> dict:
    """Gate G3: per window the predicted NaN-strip set against the stored census flag; judged = windows with a stored OR a predicted hit."""
    judged = [t for t in sorted(set(pred) | set(stored)) if pred.get(t) or stored.get(t)]
    bad = [t for t in judged if set(pred.get(t, ())) != set(stored.get(t, ()))]
    return {"n_judged": len(judged), "n_equal": len(judged) - len(bad), "mismatches": bad}


def predicted_lines(events_per_window: dict, iterations: dict) -> int:
    """Predicted ``NaNs at`` lines: for each window, the NaN events of its 17 calls times the iterations the window took (``KeyError`` if a window has no iteration count)."""
    return int(sum(n * iterations[w] for w, n in events_per_window.items()))


# ------------------------------------------------------------------------------------------------------------
# the run
# ------------------------------------------------------------------------------------------------------------
def vx_records(calls, lo: int, hi: int):
    """``(failing, healthy)``: strip -> list of ``Vx_eff`` over the given calls, for strips ``lo .. hi``."""
    failing: dict = {}
    healthy: dict = {}
    for _c, evs, ws in calls:
        for e in evs:
            if lo <= e["strip"] <= hi:
                failing.setdefault(e["strip"], []).append(e["Vx"])
        for w in ws:
            if lo <= w["strip"] <= hi:
                healthy.setdefault(w["strip"], []).append(w["Vx"])
    return failing, healthy


def run(a, stamp) -> dict:
    import csv

    import l5tw_t58_axial as T58

    run_dir = Path(a.run)
    rows = list(csv.reader(open(run_dir / "bem_fsi_results" / "bem_report.csv")))
    h, d = rows[0], np.array(rows[1:], float)
    t_rep, y_rep = d[:, 0], d[:, h.index("Tip Disp Y [m]")]
    import l5tw_t5_core as C5

    perf = C5.read_csv_columns(run_dir / "results" / "rotor_performance.csv")
    part, cfg = T58.build_participant(run_dir)
    stamp("participant built")
    cen = np.load(a.census)
    st2 = R.read_state(run_dir, a.shape_time)
    idx = T58.match_nodes(part._ref_coords, st2["X"])
    U2 = st2["U"][idx]
    z = np.asarray(part._ref_coords, float)[:, 2]
    cand = np.flatnonzero(z >= z.max() - 0.01)
    y2 = float(y_rep[int(np.argmin(np.abs(t_rep - a.shape_time)))])
    tip = int(cand[int(np.argmin(np.abs(U2[cand, FLAP_AXIS] - y2)))])
    shape = unit_shape(U2, tip)
    stamp(f"shape from t={a.shape_time}: tip node {tip}, U_y {U2[tip, FLAP_AXIS]:.4f} vs bem_report Y_tip {y2:.4f}")
    out: dict = {"run": str(run_dir), "shape_time": a.shape_time, "tip_node": tip, "tip_flap_state_vs_report": [float(U2[tip, FLAP_AXIS]), y2], "windows": {}, "sweep": {}}

    def evaluate(u, vel, angle, **kw):
        part._partner_theta = np.radians(angle)
        with R.Recorder(watch=tuple(range(44, 53)), **kw) as rec:
            _f, res = part._compute_forces(u, vel)
        return rec, res

    def angle_at(t):
        return float(perf["Angle [deg]"][int(np.argmin(np.abs(perf["Time [s]"] - t)))])

    times = [round(0.01 * k, 2) for k in range(1, int(round(a.t_max / 0.01)) + 1)]
    kin = tip_kinematics(t_rep, y_rep, times)
    pred, fail_all, healthy_all, ev_per_window = {}, {}, {}, {}
    for k, t in enumerate(times):
        u, vel = scaled_state(shape, kin["y"][k], kin["v"][k])
        rec, res = evaluate(u, vel, angle_at(t))
        nan_real = sorted({e["strip"] for c, evs, _ in rec.calls for e in evs if c == 0 and e["nan"]})
        pred[t] = set(nan_real)
        n_nan = sum(1 for _c, evs, _ in rec.calls for e in evs if e["nan"])
        ev_per_window[int(round(t / 0.01))] = n_nan
        f, hh = vx_records(rec.calls, 44, 52)
        for s_, v_ in f.items():
            fail_all.setdefault(s_, []).extend(v_)
        for s_, v_ in hh.items():
            healthy_all.setdefault(s_, []).extend(v_)
        w = {"y_tip": kin["y"][k], "v_tip": kin["v"][k], "summary": R.summarize_calls(rec.calls), "thrust": res.thrust, "torque": res.torque, "power": res.power}
        if n_nan:
            rc, rs = evaluate(u, vel, angle_at(t), repair="nan", tip_eps=1e-9)
            w["repaired_nan"] = {"n_repaired": len(rc.repaired), "n_unrepaired": len(rc.unrepaired), "thrust": rs.thrust, "torque": rs.torque, "power": rs.power}
        out["windows"][str(t)] = w
        if k % 10 == 0 or n_nan:
            stamp(f"t={t}: v_tip {kin['v'][k]:.2f} m/s, {w['summary']['n_events']} failures ({n_nan} NaN), real-azimuth NaN strips {nan_real}")
    stored = {}
    tt = np.asarray(cen["t"], float)
    for t in times:
        kk = int(np.argmin(np.abs(tt - t)))
        stored[t] = set(np.flatnonzero(cen["zeroed"][kk]).tolist())
    out["G3"] = match_windows(pred, stored)
    out["separation"] = separation(fail_all, healthy_all)
    out["vx_failing"] = {str(k): v for k, v in sorted(fail_all.items())}
    out["vx_healthy_summary"] = {str(k): {"n": len(v), "min": float(np.min(v)), "max": float(np.max(v)), "n_below_1": int(np.sum(np.asarray(v) < 1.0))} for k, v in sorted(healthy_all.items())}
    iters = {w: n for (w, _tot, n, _c) in CEN.parse_iterations((run_dir / "precice-Fluid-iterations.log").read_text())}
    out["predicted_lines"] = {"startup_windows_to": a.t_max, "lines": predicted_lines(ev_per_window, {w: iters[w] for w in ev_per_window}), "events_per_window": {str(k): v for k, v in ev_per_window.items() if v}}
    stamp(f"G3 {out['G3']['n_equal']}/{out['G3']['n_judged']} windows equal; predicted lines {out['predicted_lines']['lines']}")
    # ---- velocity sweep on the t = a.sweep_time state --------------------------------------------------------
    stw = R.read_state(run_dir, a.sweep_time)
    uw = stw["U"][T58.match_nodes(part._ref_coords, stw["X"])]
    for s in a.sweep:
        rec, res = evaluate(uw, shape * (s * a.sweep_vtip), stw["angle_deg"])
        f, hh = vx_records(rec.calls, 44, 52)
        real = {}
        for c, evs, ws in rec.calls:
            if c == 0:
                for e in evs:
                    real[e["strip"]] = {"Vx_eff": e["Vx"], "nan": e["nan"], "cls": e["cls"]}
        vx_real = {w["strip"]: w["Vx"] for c, evs, ws in rec.calls if c == 0 for w in ws}
        out["sweep"][str(s)] = {"v_tip": s * a.sweep_vtip, "n_failures": R.summarize_calls(rec.calls)["n_events"], "n_nan": R.summarize_calls(rec.calls)["n_events_nan"], "real_azimuth_failing": real,
                                "real_azimuth_healthy_Vx": vx_real, "classes": R.summarize_calls(rec.calls)["by_class"], "thrust": res.thrust}
        stamp(f"sweep s={s}: v_tip {s * a.sweep_vtip:.2f} m/s: {out['sweep'][str(s)]['n_failures']} failures, real-azimuth strips {sorted(real)}")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--shape-time", type=float, default=2.0)
    ap.add_argument("--t-max", type=float, default=0.7)
    ap.add_argument("--sweep-time", type=float, default=60.0)
    ap.add_argument("--sweep-vtip", type=float, default=10.6, help="tip flap velocity (m/s) at sweep scale 1")
    ap.add_argument("--sweep", type=float, nargs="*", default=[0, 0.5, 0.7, 0.8, 0.85, 0.9, 0.92, 0.94, 0.96, 0.98, 1.0, 1.02, 1.05, 1.1, 1.2, 1.3, 1.5])
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    doc = run(a, stamp)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1, default=lambda o: sorted(o) if isinstance(o, set) else float(o)) + "\n")
    stamp(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
