"""Arithmetic only (no BEM, no projector): the ratio of the two strip weightings on the AeroDyn station grid, for the loads of the stored run.out.
dr weighting = radial widths with half cells mirrored at the ends (aeroelast ``strip_edges`` convention, stated approximately here); L weighting = CCBlade path length trapezoid on [Rhub, r_1..r_n, Rtip] with zero end loads."""
import sys, json
import numpy as np
sys.path.insert(0, "tools")
import l5tw_t5d_defs as D
of = D.of_means(__import__("pathlib").Path("/scratch/leahk/eduardo.donestevez/l5_twoway/t5d/of_flex/run.out"))
ad = of["ad"]
z = np.array(ad["BlSpn"]); crv = np.array(ad["BlCrvAC"]); HUB = 3.97
r = z + HUB
Fx = np.array(ad["Fx"]); Fy = np.array(ad["Fy"])
rt = r[-1] + (r[-1] - r[-2]) / 2  # tip radius as the mirrored half cell (stated assumption)
# radial widths, mirrored half cells at both ends
e = np.concatenate([[r[0] - (r[1] - r[0]) / 2], (r[:-1] + r[1:]) / 2, [r[-1] + (r[-1] - r[-2]) / 2]])
w_dr = np.diff(e)
# CCBlade path trapezoid, hub node at precurve 0, tip node at the last station's precurve
rf = np.concatenate([[HUB], r, [rt]]); pf = np.concatenate([[0.0], crv, [crv[-1]]])
ds = np.sqrt(np.diff(pf) ** 2 + np.diff(rf) ** 2)
w_L = 0.5 * (ds[:-1] + ds[1:])
out = {"n": len(r), "r_first": float(r[0]), "r_last": float(r[-1]), "prebend_tip_m": float(crv[-1]),
       "sum_w_dr": float(w_dr.sum()), "sum_w_L": float(w_L.sum()),
       "ratio_Fx": float((Fx * w_L).sum() / (Fx * w_dr).sum()), "ratio_Fy": float((Fy * w_L).sum() / (Fy * w_dr).sum()),
       "ratio_Fx_path_only_interior": float(((Fx * 0.5 * (ds[:-1] + ds[1:])).sum()) / ((Fx * 0.5 * (np.diff(rf)[:-1] + np.diff(rf)[1:])).sum()))}
print(json.dumps(out, indent=1))
