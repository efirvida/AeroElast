"""L5 T66 evidence: the per-window record of the short coupled start-up run against its own fluid.log, and the health check's reading of it.

    scripts/aeroenv.sh python -I logs/l5_twoway/t66/evidence_record.py <run dir> logs/l5_twoway/t66/record_summary.json

Reads <run>/bem_fsi_results/bem_root_failures.csv, <run>/fluid.log (``NaNs at`` lines and the ``root search failed`` WARNING lines) and calls ``tools/l5tw_t61_health.root_failure_check``.
The 0.6 s run is too short for the whole ``l5tw_t61_health`` verdict (its growth measure needs 10 s), so only the root-search check is read here.
"""

import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
import l5tw_t61_health as H  # noqa: E402

run, out = Path(sys.argv[1]), Path(sys.argv[2])
rows = list(csv.DictReader(open(run / "bem_fsi_results" / "bem_root_failures.csv")))
log = open(run / "fluid.log", errors="replace").read().splitlines()
warn = [ln for ln in log if "CCBlade root search failed" in ln]
printed = sum(1 for ln in log if ln.startswith("NaNs at"))
evals = sum(int(r["Evaluations"]) for r in rows)
conv = [r for r in rows if int(r["Converged"]) == 1]
t_conv = sorted({float(r["Time [s]"]) for r in conv})
real_conv = [r for r in conv if r["Real-azimuth strips"]]
doc = {
    "run": str(run),
    "csv_rows": len(rows), "warning_lines": len(warn), "rows_equal_warning_lines": len(rows) == len(warn),
    "sum_evaluations_csv": evals, "printed_NaNs_at_lines_fluid_log": printed,
    "converged_rows": len(conv), "converged_row_times_s": t_conv,
    "converged_rows_with_real_azimuth_strip": [(float(r["Time [s]"]), r["Real-azimuth strips"]) for r in real_conv],
    "windows_with_any_failure": len({int(r["Window"]) for r in rows}),
    "first_time_s": min(float(r["Time [s]"]) for r in rows), "last_time_s": max(float(r["Time [s]"]) for r in rows),
    "strips_seen": H.root_failure_check(run)["strips"],
    "health_default_read_window_54_60": H.root_failure_check(run),
    "health_read_window_0.10_0.60_would_fail": H.root_failure_check(run, (0.10, 0.60)),
    "verdict_fields_default": {k: v for k, v in H.verdict_not_worse({"mean": 1, "windows": 1, "converged": 1}, {"mean": 1, "converged": 1}, 0, 1, 1.0, H.root_failure_check(run)["read_window_converged"]).items() if k.startswith("root_search") or k == "healthy"},
    "verdict_fields_window_0.10_0.60": {k: v for k, v in H.verdict_not_worse({"mean": 1, "windows": 1, "converged": 1}, {"mean": 1, "converged": 1}, 0, 1, 1.0, H.root_failure_check(run, (0.10, 0.60))["read_window_converged"]).items() if k.startswith("root_search") or k == "healthy"},
}
# the warning lines carry the same fields as the csv rows (spot check of the first and last)
m = re.search(r"t=([0-9.]+) s \| window=(\d+) \| iteration=(\d+) \| converged=(\w+)", warn[-1])
doc["last_warning_matches_last_row"] = bool(m and float(m.group(1)) == float(rows[-1]["Time [s]"]) and int(m.group(2)) == int(rows[-1]["Window"]) and int(m.group(3)) == int(rows[-1]["Iteration"]) and (m.group(4) == "True") == (rows[-1]["Converged"] == "1"))
out.write_text(json.dumps(doc, indent=1) + "\n")
print(json.dumps({k: v for k, v in doc.items() if not k.startswith("health") and k != "converged_row_times_s"}, indent=1)[:3000])
