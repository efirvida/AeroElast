"""L5 T58 (odd/tasks/l5-two-way.md S5 S11): health of the short coupled run with ``bem.deformed_load_direction`` on, against the SAME windows of run 11786724 (T51); the verdict is the pre-set one of
``logs/l5_twoway/t58/README.md`` section 6.

    scripts/aeroenv.sh python -I tools/l5tw_t58_health.py --run <short run> --ref $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 --windows 1000 --out logs/l5_twoway/t58/health.json

Reads only ``precice-Solid-iterations.log``, ``bem_fsi_results/bem_report.csv``, ``solid.log`` and ``fluid.log`` of each run (the parse of ``logs/l5_twoway/t28/health_early.py``, the growth measure of
``logs/l5_twoway/t22/health.py`` evaluated on the span, not on 60 s).  Pre-set verdict HEALTHY: the run reached the span, every window converged (flag 1, below the cap), mean iterations per window <= 1.5 x the
reference's over the same windows, zero non-finite values.  The growth measure and the per-window differences are information.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

RATIO_LIMIT, CAP = 1.5, 30


def iteration_stats(rows) -> dict:
    """Rows ``(window, total, iterations, flag)`` -> counts: converged = flag 1 and iterations below the cap."""
    rows = np.asarray(rows, float).reshape(-1, 4)
    k, flag = rows[:, 2], rows[:, 3]
    conv = (flag == 1) & (k < CAP)
    return {"windows": int(len(rows)), "converged": int(conv.sum()), "at_cap": int((k >= CAP).sum()), "mean": float(k.mean()) if len(k) else float("nan"),
            "max": int(k.max()) if len(k) else 0, "non_converged_windows": [int(w) for w in rows[~conv, 0]]}


def verdict(new: dict, ref: dict, non_finite: int, expected: int) -> dict:
    """The pre-set reading (README 6)."""
    ratio = new["mean"] / ref["mean"]
    reached = new["windows"] == expected
    allc = new["converged"] == new["windows"] == expected
    return {"healthy": bool(reached and allc and non_finite == 0 and ratio <= RATIO_LIMIT), "reached_span": bool(reached), "all_converged": bool(allc), "non_finite": int(non_finite),
            "ratio": float(ratio), "ratio_limit": RATIO_LIMIT}


def growth(t, u) -> float:
    """Max ``|U|`` over the last 5 s of the span over the max of the previous 5 s (the measure of ``logs/l5_twoway/t22/health.py``, here on the span)."""
    t, u = np.asarray(t, float), np.asarray(u, float)
    return float(u[t > t[-1] - 5.0].max() / u[(t > t[-1] - 10.0) & (t <= t[-1] - 5.0)].max())


def read_iterations(run: Path, windows: int) -> np.ndarray:
    rows = []
    with open(run / "precice-Solid-iterations.log") as f:
        next(f)
        for ln in f:
            q = ln.split()
            if len(q) >= 4:
                rows.append((int(q[0]), int(q[1]), int(q[2]), int(q[3])))
            if len(rows) >= windows:
                break
    return np.array(rows, float).reshape(-1, 4)


def read_report(run: Path, windows: int):
    with open(run / "bem_fsi_results" / "bem_report.csv") as f:
        r = csv.reader(f)
        head = next(r)
        rows = [q for q in r if len(q) == len(head)][:windows]
    a = np.array([[float(x) for x in q] for q in rows]).reshape(-1, len(head))
    return {c: a[:, i] for i, c in enumerate(head)}, a


def log_hits(run: Path, name: str) -> int:
    p = run / name
    if not p.exists():
        return -1
    return sum(1 for ln in open(p, errors="replace") if re.search(r"\bnan\b|\binf\b", ln, re.I))


def one(run: Path, windows: int) -> tuple[dict, dict]:
    d, a = read_report(run, windows)
    it = read_iterations(run, windows)
    t = d["Time [s]"]
    out = {"run": str(run), "its": iteration_stats(it), "report_rows": int(len(t)), "t_end": float(t[-1]) if len(t) else float("nan"), "non_finite_cells": int((~np.isfinite(a)).sum()),
           "nan_inf_lines": {"solid.log": log_hits(run, "solid.log"), "fluid.log": log_hits(run, "fluid.log")}}
    if len(t) == windows:
        out["maxU_growth_last5s_over_prev5s_on_span"] = growth(t, d["Max Disp [m]"])
    return out, d


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--ref", type=Path, required=True)
    ap.add_argument("--windows", type=int, default=1000)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    new, dn = one(a.run, a.windows)
    ref, dr = one(a.ref, a.windows)
    nf = new["non_finite_cells"] + sum(max(v, 0) for v in new["nan_inf_lines"].values())
    v = verdict(new["its"], ref["its"], nf, a.windows)
    m = min(len(dn["Time [s]"]), len(dr["Time [s]"]))
    diff = {}
    for c in ("Tip Disp Y [m]", "Tip Disp X [m]", "Thrust [N]", "Torque [N.m]", "Power [W]"):
        rel = (dn[c][:m] - dr[c][:m]) / np.abs(dr[c][:m])
        diff[c] = {"last_window": float(rel[-1]), "max_abs": float(np.abs(rel).max()), "mean_last_20": float(rel[-20:].mean()), "new": float(dn[c][m - 1]), "ref": float(dr[c][m - 1])}
    info = {"ref_non_converged_in_span": ref["its"]["non_converged_windows"], "new_non_converged_in_span": new["its"]["non_converged_windows"],
            "window_44_among_new_non_converged": 44 in new["its"]["non_converged_windows"]}
    doc = {"windows_expected": a.windows, "new": new, "ref": ref, "verdict": v, "info": info, "per_window_difference_vs_ref": diff, "common_windows": int(m)}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"verdict": v, "new_its": new["its"], "ref_its": ref["its"], "growth_new": new.get("maxU_growth_last5s_over_prev5s_on_span"),
                      "growth_ref": ref.get("maxU_growth_last5s_over_prev5s_on_span"), "info": info}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
