"""L5 T61 (odd/tasks/l5-two-way.md S5 S11): health of the short coupled run with ``bem.twist_estimator: box_skin``, against the SAME windows of run 11786724 (T51); the verdict is the
pre-set "not worse than the reference" one of ``logs/l5_twoway/t61/README.md`` section 7 (NOT T58's "all windows converged", which the reference itself does not meet).

    scripts/aeroenv.sh python -I tools/l5tw_t61_health.py --run <short run> --ref $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 --windows 1000 --out logs/l5_twoway/t61/health.json

The parse (iteration log, report csv, non-finite count, growth on the span) is ``tools/l5tw_t58_health.py``'s, unchanged.  HEALTHY iff: the run reached the span; converged windows
(flag 1, below the cap) >= the reference's minus 1; mean iterations per window <= 1.5 x the reference's over the same windows; zero non-finite values; the growth measure
(max ``|U|`` of the last 5 s over the previous 5 s of the span) <= 1.001 (the T51 health limit).  The per-window differences to the reference are information.

T66 (CCBlade root-search failures): the participant writes ``bem_fsi_results/bem_root_failures.csv`` (one row per sub-iteration with a failed search, with the window end time and
whether the sub-iteration is the converged one).  The check FAILS (``healthy`` False, exit code 1) on any CONVERGED row inside the read window (``--read-window``, default 54 60 s,
ends included): the reported means would carry a zeroed strip.  Rows elsewhere (the start-up t = 0.14-0.48 s of L170, intermediate sub-iterations) are counted, not failed.  A run written
before T66 has no file: the count is ``None`` ("not recorded"), never 0, and the verdict is unchanged; a run whose engine could not observe CCBlade's root search writes ``not observable`` rows
and is read the same way (``status`` "not observable", count ``None`` when a converged such row lies in the read window, verdict unchanged unless an observed failure is also there); the unstamped ``NaNs at`` lines of its ``fluid.log`` are counted as information.

T127 (section-rotation estimator): the block ``twist_estimator`` says which estimator fed the BEM twist, why, and the strips that read the ring instead
(``twist_estimator_record``).  Information: the verdict does not read it.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t58_health as H58  # noqa: E402

RATIO_LIMIT = H58.RATIO_LIMIT
CONVERGED_MARGIN = 1  # converged windows >= the reference's minus this
GROWTH_LIMIT = 1.001  # logs/l5_twoway/t51/README.md section 2 (iv)
READ_WINDOW = (54.0, 60.0)  # s, the T51 read window (odd/tasks/l5-two-way.md L145)
ROOT_FAILURE_CSV = "bem_root_failures.csv"
NOT_OBSERVABLE = "not observable"  # ``Evaluations`` of a sub-iteration the engine could not observe (``fsi_participant._NOT_OBSERVABLE``)


def root_failure_check(run: Path, read_window: tuple[float, float] = READ_WINDOW) -> dict:
    """Count the CCBlade root-search failures a run recorded (T66).  ``status``: ``"not recorded"`` (no ``bem_root_failures.csv``: counts ``None``), ``"recorded"`` or
    ``"not observable"`` (the file has rows with ``Evaluations`` = ``not observable``: the engine could not see CCBlade's root search in those sub-iterations).

    ``read_window_converged`` = observed rows with ``Converged == 1`` and ``Time`` inside ``read_window`` (ends included): the number that fails the check.  It is ``None`` (like a run
    that was not recorded, never 0) when it is 0 but a converged ``not observable`` row lies inside the read window: nothing can be said there.  ``rows`` counts the observed
    failure rows only; ``unobservable_rows`` / ``unobservable_read_window_converged`` the ``not observable`` ones.
    """
    csv_path = run / "bem_fsi_results" / ROOT_FAILURE_CSV
    log = run / "fluid.log"
    nan_lines = sum(1 for ln in open(log, errors="replace") if ln.startswith("NaNs at")) if log.exists() else None
    if not csv_path.exists():
        return {"recorded": False, "status": "not recorded", "rows": None, "converged_rows": None, "windows_with_failure": None, "read_window_converged": None,
                "unobservable_rows": None, "unobservable_read_window_converged": None, "first_time": None, "last_time": None, "strips": None,
                "read_window": list(read_window), "fluid_log_nan_lines": nan_lines}
    all_rows = list(csv.DictReader(open(csv_path)))
    unobs = [r for r in all_rows if r["Evaluations"] == NOT_OBSERVABLE]
    rows = [r for r in all_rows if r["Evaluations"] != NOT_OBSERVABLE]
    lo, hi = read_window

    def in_window_converged(rs):
        return sum(1 for r in rs if int(r["Converged"]) == 1 and lo - 1e-9 <= float(r["Time [s]"]) <= hi + 1e-9)

    t = np.array([float(r["Time [s]"]) for r in rows])
    conv = np.array([int(r["Converged"]) == 1 for r in rows], dtype=bool)
    strips = sorted({int(x) for r in rows for k in ("Real-azimuth strips", "Sector strips") for x in r[k].split(";") if x})
    n_fail, n_unobs = in_window_converged(rows), in_window_converged(unobs)
    return {"recorded": True, "status": "not observable" if unobs else "recorded", "rows": len(rows), "converged_rows": int(conv.sum()),
            "windows_with_failure": len({int(r["Window"]) for r in rows}), "read_window_converged": None if (n_fail == 0 and n_unobs > 0) else n_fail,
            "unobservable_rows": len(unobs), "unobservable_read_window_converged": n_unobs,
            "first_time": float(t.min()) if len(t) else None, "last_time": float(t.max()) if len(t) else None,
            "strips": strips, "read_window": list(read_window), "fluid_log_nan_lines": nan_lines}


def twist_estimator_record(run: Path) -> dict:
    """Which section-rotation estimator fed the BEM twist of ``run`` (T127).  ``status``: ``"recorded"`` (``bem_fsi_results/bem_twist_estimator.json``, written since T127),
    ``"from fluid.log"`` (an older run whose log names ``flat_cut``, ``box_skin`` or ``box_cut``) or ``"not recorded"`` (neither: ``effective`` is ``None``; the participant before T127 logged
    nothing for ``ring``, so the run's own ``case/fluid.yaml`` and code revision decide, not this tool)."""
    path, log = run / "bem_fsi_results" / "bem_twist_estimator.json", run / "fluid.log"
    if path.exists():
        return {"status": "recorded", **json.loads(path.read_text())}
    out = {"status": "not recorded", "key": None, "effective": None, "reason": None, "fallback_strips": None, "n_strips": None}
    if log.exists():
        with open(log, errors="replace") as f:
            lines = [ln for ln in f if "BEM twist estimator" in ln]
        for ln in lines:
            if m := re.search(r"BEM twist estimator (flat_cut|box_skin|box_cut): (\d+) of (\d+) strips", ln):
                out.update(status="from fluid.log", effective=m[1], n_strips=int(m[3]), fallback_strips=[] if m[2] == m[3] else None)
            elif m := re.search(r"BEM twist estimator (?:flat_cut|box_skin|box_cut): .*?strips \[([0-9, ]+)\]", ln):
                out["fallback_strips"] = [int(x) for x in m[1].split(",")]
    return out


def verdict_not_worse(new: dict, ref: dict, non_finite: int, expected: int, growth_new: float | None, root_failures_read_window: int | None = None) -> dict:
    """The pre-set reading (README 7); ``new`` / ``ref`` are ``l5tw_t58_health.iteration_stats``.  ``root_failures_read_window`` (T66) is
    ``root_failure_check(...)["read_window_converged"]``: ``None`` (not recorded) leaves the verdict as it was, a positive count fails it."""
    ratio = new["mean"] / ref["mean"]
    reached = new["windows"] == expected
    converged_ok = new["converged"] >= ref["converged"] - CONVERGED_MARGIN
    growth_ok = growth_new is not None and bool(growth_new <= GROWTH_LIMIT)
    root_ok = None if root_failures_read_window is None else root_failures_read_window == 0
    return {
        "healthy": bool(reached and converged_ok and ratio <= RATIO_LIMIT and non_finite == 0 and growth_ok and root_ok is not False),
        "reached_span": bool(reached),
        "converged_ok": bool(converged_ok),
        "converged": int(new["converged"]),
        "converged_minimum": int(ref["converged"] - CONVERGED_MARGIN),
        "ratio": float(ratio),
        "ratio_limit": RATIO_LIMIT,
        "non_finite": int(non_finite),
        "growth_new": growth_new,
        "growth_limit": GROWTH_LIMIT,
        "growth_ok": growth_ok,
        "root_search_read_window": root_failures_read_window,
        "root_search_ok": root_ok,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--ref", type=Path, required=True)
    ap.add_argument("--windows", type=int, default=1000)
    ap.add_argument("--read-window", type=float, nargs=2, default=READ_WINDOW, metavar=("T0", "T1"), help="s; a converged root-search failure inside it fails the check")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    new, dn = H58.one(a.run, a.windows)
    ref, dr = H58.one(a.ref, a.windows)
    nf = new["non_finite_cells"] + sum(max(v, 0) for v in new["nan_inf_lines"].values())
    root = root_failure_check(a.run, tuple(a.read_window))
    twist = twist_estimator_record(a.run)
    v = verdict_not_worse(new["its"], ref["its"], nf, a.windows, new.get("maxU_growth_last5s_over_prev5s_on_span"), root["read_window_converged"])
    m = min(len(dn["Time [s]"]), len(dr["Time [s]"]))
    diff = {}
    for c in ("Tip Disp Y [m]", "Tip Disp X [m]", "Thrust [N]", "Torque [N.m]", "Power [W]"):
        rel = (dn[c][:m] - dr[c][:m]) / np.abs(dr[c][:m])
        diff[c] = {"last_window": float(rel[-1]), "max_abs": float(np.abs(rel).max()), "mean_last_20": float(rel[-20:].mean()), "new": float(dn[c][m - 1]), "ref": float(dr[c][m - 1])}
    info = {"ref_non_converged_in_span": ref["its"]["non_converged_windows"], "new_non_converged_in_span": new["its"]["non_converged_windows"],
            "ref_growth": ref.get("maxU_growth_last5s_over_prev5s_on_span")}
    doc = {"windows_expected": a.windows, "new": new, "ref": ref, "verdict": v, "root_search": root, "twist_estimator": twist, "info": info, "per_window_difference_vs_ref": diff, "common_windows": int(m)}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"verdict": v, "root_search": root, "twist_estimator": twist, "new_its": new["its"], "ref_its": ref["its"], "info": info}, indent=1))
    return 1 if v["root_search_ok"] is False else 0


if __name__ == "__main__":
    sys.exit(main())
