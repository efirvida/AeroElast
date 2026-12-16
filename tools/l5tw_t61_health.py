"""L5 T61 (odd/tasks/l5-two-way.md S5 S11): health of the short coupled run with ``bem.twist_estimator: box_skin``, against the SAME windows of run 11786724 (T51); the verdict is the
pre-set "not worse than the reference" one of ``logs/l5_twoway/t61/README.md`` section 7 (NOT T58's "all windows converged", which the reference itself does not meet).

    scripts/aeroenv.sh python -I tools/l5tw_t61_health.py --run <short run> --ref $SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724 --windows 1000 --out logs/l5_twoway/t61/health.json

The parse (iteration log, report csv, non-finite count, growth on the span) is ``tools/l5tw_t58_health.py``'s, unchanged.  HEALTHY iff: the run reached the span; converged windows
(flag 1, below the cap) >= the reference's minus 1; mean iterations per window <= 1.5 x the reference's over the same windows; zero non-finite values; the growth measure
(max ``|U|`` of the last 5 s over the previous 5 s of the span) <= 1.001 (the T51 health limit).  The per-window differences to the reference are information.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t58_health as H58  # noqa: E402

RATIO_LIMIT = H58.RATIO_LIMIT
CONVERGED_MARGIN = 1  # converged windows >= the reference's minus this
GROWTH_LIMIT = 1.001  # logs/l5_twoway/t51/README.md section 2 (iv)


def verdict_not_worse(new: dict, ref: dict, non_finite: int, expected: int, growth_new: float | None) -> dict:
    """The pre-set reading (README 7); ``new`` / ``ref`` are ``l5tw_t58_health.iteration_stats``."""
    ratio = new["mean"] / ref["mean"]
    reached = new["windows"] == expected
    converged_ok = new["converged"] >= ref["converged"] - CONVERGED_MARGIN
    growth_ok = growth_new is not None and bool(growth_new <= GROWTH_LIMIT)
    return {
        "healthy": bool(reached and converged_ok and ratio <= RATIO_LIMIT and non_finite == 0 and growth_ok),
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
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--ref", type=Path, required=True)
    ap.add_argument("--windows", type=int, default=1000)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    new, dn = H58.one(a.run, a.windows)
    ref, dr = H58.one(a.ref, a.windows)
    nf = new["non_finite_cells"] + sum(max(v, 0) for v in new["nan_inf_lines"].values())
    v = verdict_not_worse(new["its"], ref["its"], nf, a.windows, new.get("maxU_growth_last5s_over_prev5s_on_span"))
    m = min(len(dn["Time [s]"]), len(dr["Time [s]"]))
    diff = {}
    for c in ("Tip Disp Y [m]", "Tip Disp X [m]", "Thrust [N]", "Torque [N.m]", "Power [W]"):
        rel = (dn[c][:m] - dr[c][:m]) / np.abs(dr[c][:m])
        diff[c] = {"last_window": float(rel[-1]), "max_abs": float(np.abs(rel).max()), "mean_last_20": float(rel[-20:].mean()), "new": float(dn[c][m - 1]), "ref": float(dr[c][m - 1])}
    info = {"ref_non_converged_in_span": ref["its"]["non_converged_windows"], "new_non_converged_in_span": new["its"]["non_converged_windows"],
            "ref_growth": ref.get("maxU_growth_last5s_over_prev5s_on_span")}
    doc = {"windows_expected": a.windows, "new": new, "ref": ref, "verdict": v, "info": info, "per_window_difference_vs_ref": diff, "common_windows": int(m)}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"verdict": v, "new_its": new["its"], "ref_its": ref["its"], "info": info}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
