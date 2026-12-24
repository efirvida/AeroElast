"""T121 post-hoc extras (written AFTER the read; description only, no criterion): realised row spacing of every level, strip z and flags, where the strips outside the band are, box reads on flagged strips."""
import json
import os
import sys

import numpy as np

sys.path[:0] = ["tools", "."]
os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
import l5tw_t121 as M  # noqa: E402
import l5tw_t121_read as R  # noqa: E402

a, b = R.load()
res = json.load(open("logs/l5_twoway/t121/result.json"))
out = {"spacing": {}, "strips": {}, "box_flagged": {}, "strip4": {}, "strips_used": {}}
for m in ("N20_S15", "N20_S20", "N20_S25", "N20_S30", "N20_S35", "N20_S40", "N30_S30", "N30_S35", "N30_S40"):
    raw, _ = M._raw(m)
    s = M.spacing_table(M.skin_rows_z(raw))
    out["spacing"][m] = {f: [round(v["chord_over_local_spacing"], 1), round(v["segment_spacing_m"], 4)] for f, v in s.items()}
    d = b.get((m, "K")) if m in M.OUT_OF_GATE else a[(m, "K")]
    out["strip4"][m] = [round(d["ring_z_blade_m"][k], 3) for k in (3, 4, 5)]
from l5tw_t53_core import station_value  # noqa: E402

rr = np.array(a[("N20_S30", "K")]["ref_r"])
for f in (0.6, 0.8, 0.95):
    _, lo, hi = station_value(rr, np.zeros(len(rr)), f * M.T112.R_ROTOR)
    out["strips_used"][str(f)] = [lo, hi]
_, lo, hi = station_value(rr, np.zeros(len(rr)), M.T112.z_of_eta(0.25) + M.D.HUB)
out["strips_used"]["eta025"] = [lo, hi]
for k, p in res["profile"].items():
    n, op, tag = k.split("|")
    q0, q1, q2, bnd = (np.array(p[c], float) for c in ("s30", "s35", "s40", "band"))
    fl = np.zeros(len(q0), bool)
    for s in ("35", "40"):
        fl |= np.array([x != "CLEAR" for x in b[(f"{n}_S{s}", op)]["strip_flags"]])
    bad = ~((abs(q1 - q0) <= bnd) & (abs(q2 - q0) <= bnd))
    out["strips"][k] = {"flagged_not_attributable": int(fl.sum()), "clear_within": int((~bad & ~fl).sum()), "clear_outside": int((bad & ~fl).sum()), "outside_strips": np.flatnonzero(bad).tolist(), "outside_flagged": np.flatnonzero(bad & fl).tolist()}
for k, r in res["locality"].items():
    out["box_flagged"][k] = {s: round(v, 4) for s, v in r["flagged_strip_minus_s30_deg"]["box"].items()}
out["box_fallback"] = {f"{m}": d["config"]["box_fallback_strips"] for (m, op), d in {**a, **b}.items() if op == "K"}
json.dump(out, open("logs/l5_twoway/t121/extras.json", "w"), indent=1)
for k, v in out.items():
    print(k)
    for i, j in v.items():
        print("  ", i, j)
