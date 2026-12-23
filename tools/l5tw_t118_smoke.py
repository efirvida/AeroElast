"""L5 T118 (odd/tasks/l5-two-way.md S20): the smoke gates S2-S6 of ``logs/l5_twoway/trigaux/STEP_B_PRESET.md`` section 9, evaluated on the two 0.4 s smoke runs.

    scripts/aeroenv.sh python -I tools/l5tw_t118_smoke.py --a $SCRATCH/l5_twoway/t118/smoke-n20-<jobA> --b $SCRATCH/l5_twoway/t118/smoke-n20_smoke_ctl-<jobB> --out logs/l5_twoway/trigaux/step_b/smoke_gates.json

A = the tilted-gravity case, B = the control (T32's untilted vector).  Gates (numbers fixed in the frozen pre-set, not here): S2 the gravity torque of A over B is the in-plane factor cos 6 deg (median in [0.99, 1.0]),
S3 rpm 6.45 and the TSR column of the wind 9 m/s, S4' the CCBlade root-failure recorder exists and observes (addendum 1; the literal S4 "header only" is reported as superseded information; no file = not observable, never zero), S5 the sign differential (A minus B tip flap at the last window is
positive; predicted +0.05 .. +0.45 m; <= 0 refutes the sign; below 0.02 or above 1.0 m is unexplained and blocks), S6 finite values.  S1 (exit codes, proof, case diff) is the job's own log.
Exit codes: 0 all gates pass; 6 a gate failed.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402

RPM = 6.45
WIND = 9.0
RATIO_WINDOW = (0.99, 1.0)  # |tau_g(A)| / |tau_g(B)|: cos 6 deg = 0.9945
RATIO_MIN_FRACTION = 0.05  # windows where |tau_g(B)| exceeds this fraction of its maximum
SPEED_TOL, TSR_TOL = 1e-9, 1e-6
S5_PREDICTED = (0.05, 0.45)  # m, [G] of the pre-set
S5_BLOCKING = (0.02, 1.0)  # m: outside this the smoke blocks the submission
EXIT_GATE_FAILED = 6


def _perf(run: Path) -> dict:
    return C5.read_csv_columns(Path(run) / "results" / "rotor_performance.csv")


def _bem(run: Path) -> dict:
    return C5.read_csv_columns(Path(run) / "bem_fsi_results" / "bem_report.csv")


def gravity_torque_gate(a: dict, b: dict) -> dict:
    ta, tb = np.asarray(a["Gravity Torque [Nm]"], float), np.asarray(b["Gravity Torque [Nm]"], float)
    m = (np.abs(tb) > RATIO_MIN_FRACTION * np.max(np.abs(tb))) & np.isfinite(ta) & np.isfinite(tb)
    ratio = float(np.median(ta[m] / tb[m])) if m.any() else float("nan")
    ok = bool(m.any() and np.any(ta != 0.0) and RATIO_WINDOW[0] - 1e-12 <= ratio <= RATIO_WINDOW[1] + 1e-12)
    return {"pass": ok, "median_ratio": ratio, "window": list(RATIO_WINDOW), "windows_used": int(m.sum())}


def rpm_wind_gate(perf: dict) -> dict:
    speed = np.asarray(perf["Speed [RPM]"], float)
    # the csv prints Omega with 4 decimals and TSR / Deformed Radius with 6: the expectation uses the exact requested speed, not the printed Omega column
    expect_tsr = (RPM * 2.0 * math.pi / 60.0) * np.asarray(perf["Deformed Radius [m]"], float) / WIND
    tsr_rel = np.asarray(perf["TSR"], float) / expect_tsr - 1.0
    ok = bool(np.max(np.abs(speed - RPM)) <= SPEED_TOL and np.max(np.abs(tsr_rel)) <= TSR_TOL)
    return {"pass": ok, "max_speed_error_rpm": float(np.max(np.abs(speed - RPM))), "max_tsr_relative_error": float(np.max(np.abs(tsr_rel)))}


def root_failure_gate(*runs: Path) -> dict:
    rows, unobservable, missing = 0, 0, False
    for run in runs:
        p = Path(run) / "bem_fsi_results" / "bem_root_failures.csv"
        if not p.exists():
            missing = True
            continue
        for ln in p.read_text().splitlines()[1:]:
            if ln.strip():
                rows += 1
                unobservable += ln.rstrip().endswith("not observable")
    if missing:
        return {"pass": False, "status": "not observable (no file)", "rows": rows}
    if unobservable:
        return {"pass": False, "status": "not observable (rows)", "rows": rows, "unobservable_rows": unobservable}
    return {"pass": rows == 0, "status": "recorded, none" if rows == 0 else "recorded, failures", "rows": rows}


def root_recorder_gate(a: Path, b: Path) -> dict:
    """S4' (addendum 1, user decision 2026-12-23): the recorder exists and observes (no missing file, no ``not observable`` rows); the start-up rows are INFORMATION.  The criterion that governs reading is
    the read-window rule (a converged failure inside the read window), evaluated on the coupled runs by ``tools/l5tw_t118_read.py gates``."""
    lit = root_failure_gate(a, b)
    ok = lit["status"] in ("recorded, none", "recorded, failures")
    info = {}
    for tag, run in (("A", a), ("B", b)):
        p = Path(run) / "bem_fsi_results" / "bem_root_failures.csv"
        lines = [ln.split(",") for ln in p.read_text().splitlines()[1:] if ln.strip()] if p.exists() else []
        info[f"rows_{tag}"] = len(lines)
        info[f"converged_rows_{tag}"] = sum(1 for c in lines if len(c) > 3 and c[3].strip() == "1")
        info[f"windows_{tag}"] = len({c[1] for c in lines if len(c) > 1})
    return {"pass": bool(ok), "status": lit["status"], **info}


def sign_gate(bem_a: dict, bem_b: dict) -> dict:
    ta, tb = np.asarray(bem_a["Time [s]"], float), np.asarray(bem_b["Time [s]"], float)
    if not math.isclose(float(ta[-1]), float(tb[-1]), abs_tol=1e-9):
        raise ValueError(f"the two smoke runs end at different times: {ta[-1]} and {tb[-1]}")
    d = float(np.asarray(bem_a["Tip Disp Y [m]"], float)[-1] - np.asarray(bem_b["Tip Disp Y [m]"], float)[-1])
    if d <= 0.0:
        return {"pass": False, "difference_m": d, "t_s": float(ta[-1]), "verdict": "SIGN REFUTED (difference <= 0)"}
    if d < S5_BLOCKING[0] or d > S5_BLOCKING[1]:
        return {"pass": False, "difference_m": d, "t_s": float(ta[-1]), "verdict": f"unexplained (outside {S5_BLOCKING[0]} .. {S5_BLOCKING[1]} m): blocks the submission"}
    inside = S5_PREDICTED[0] <= d <= S5_PREDICTED[1]
    return {"pass": True, "difference_m": d, "t_s": float(ta[-1]),
            "verdict": "sign confirmed, inside the predicted +0.05 .. +0.45 m" if inside else "sign confirmed, outside the predicted +0.05 .. +0.45 m (reported)"}


def finite_gate(*tables: dict) -> dict:
    bad = sorted({k for t in tables for k, v in t.items() if not np.all(np.isfinite(np.asarray(v, float)))})
    return {"pass": not bad, "non_finite_columns": bad}


def evaluate(a: Path, b: Path) -> dict:
    pa, pb, ba, bb = _perf(a), _perf(b), _bem(a), _bem(b)
    s3a, s3b = rpm_wind_gate(pa), rpm_wind_gate(pb)
    gates = {
        "S2_gravity_torque": gravity_torque_gate(pa, pb),
        "S3_rpm_wind": {"pass": bool(s3a["pass"] and s3b["pass"]), "A": s3a, "B": s3b},
        "S4prime_root_recorder": root_recorder_gate(a, b),
        "S5_sign_differential": sign_gate(ba, bb),
        "S6_finite": finite_gate(pa, pb, ba, bb),
    }
    # the literal S4 of the frozen pre-set ("header only"), kept as information: superseded by S4' (addendum 1)
    return {"a": str(a), "b": str(b), "gates": gates, "literal_S4_superseded": root_failure_gate(a, b), "pass": all(g["pass"] for g in gates.values())}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--a", type=Path, required=True, help="smoke run with the tilted gravity vector")
    ap.add_argument("--b", type=Path, required=True, help="smoke control run (untilted vector)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    rep = evaluate(a.a, a.b)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(rep, indent=1))
    for name, g in rep["gates"].items():
        print(f"{name}: {'PASS' if g['pass'] else 'FAIL'}  " + json.dumps({k: v for k, v in g.items() if k != "pass"})[:300])
    return 0 if rep["pass"] else EXIT_GATE_FAILED


if __name__ == "__main__":
    sys.exit(main())
