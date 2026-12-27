"""L5 T24: health of the twin runs from bem_report.csv alone: NaN count, last-vs-previous revolution drift of the means (794 windows = 7.94 s, T23 revolution), max |U| growth last/previous 5 s,
tip-flap peak-to-peak in the last revolution.   python -I logs/l5_twoway/t24/health.py kgu_true=<run> kgu_false=<run> [--json out]"""
import csv, json, sys
from pathlib import Path
import numpy as np
REV = 794
def one(run):
    with open(Path(run) / "bem_fsi_results" / "bem_report.csv") as fh:
        r = csv.reader(fh); h = next(r); a = np.array([[float(x) for x in row] for row in r])
    c = {n: i for i, n in enumerate(h)}
    t = a[:, c["Time [s]"]]
    out = {"windows": len(t), "t_end": float(t[-1]), "nan_or_inf_cells": int((~np.isfinite(a)).sum())}
    last, prev = slice(-REV, None), slice(-2 * REV, -REV)
    for k, n in (("power", "Power [W]"), ("thrust", "Thrust [N]"), ("torque", "Torque [N.m]"), ("tip_flap", "Tip Disp Y [m]"), ("tip_edge", "Tip Disp X [m]")):
        x = a[:, c[n]]; m1, m0 = x[last].mean(), x[prev].mean()
        out[f"{k}_mean_last_rev"] = float(m1); out[f"{k}_drift_last_vs_prev_rev"] = float((m1 - m0) / abs(m0))
    u = a[:, c["Max Disp [m]"]]
    out["maxU_growth_last5s_over_prev5s"] = float(u[(t > t[-1] - 5)].max() / u[(t > t[-1] - 10) & (t <= t[-1] - 5)].max())
    y = a[:, c["Tip Disp Y [m]"]][last]; out["tip_flap_pk_pk_last_rev_m"] = float(y.max() - y.min())
    return out
args = sys.argv[1:]; js = None
if "--json" in args:
    i = args.index("--json"); js = args[i + 1]; del args[i:i + 2]
res = {kv.split("=", 1)[0]: one(kv.split("=", 1)[1]) for kv in args}
for k, v in res.items(): print(k, json.dumps(v))
if js: Path(js).write_text(json.dumps(res, indent=1))
