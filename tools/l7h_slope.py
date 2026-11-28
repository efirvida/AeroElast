"""T64 (b): is the spanwise/flap load angle of the S40 rows the local prebend slope of the BeamDyn key-point curve?"""
import json, sys
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_oneway_bd_parity as p  # noqa: E402
import twist_p1 as tp  # noqa: E402

kp = tp.read_keypoints((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
d = json.loads((REPO / "logs/l3v2/p7h/rows_v2_v3.json").read_text())
r3 = np.array(d["rows_v3"]); z = np.array(d["z"])
print("kp BD x (flap) at tip", kp[-1, 0], "z", kp[-1, 2], " (x<0 = upwind prebend)")
slope = np.degrees(np.arctan2(np.gradient(kp[:, 0], kp[:, 2]), 1.0))
w = np.abs(r3[:, 1])
# force-weighted angle comparison over the loaded span
ang_rows = np.degrees(np.arctan2(r3[:, 3], r3[:, 1]))
ang_kp = np.interp(z, kp[:, 2], slope)
sel = z > 15
print("weighted mean angle rows %.3f deg, -slope(kp) %.3f deg (sign: Fax>0 outward needs kp slope<0)" % ((ang_rows[sel] * w[sel]).sum() / w[sel].sum(), -(ang_kp[sel] * w[sel]).sum() / w[sel].sum()))
bad = np.abs(ang_rows - (-ang_kp)) > 1.0
print("bins with |angle_rows + slope_kp| > 1 deg (z>15):", int((bad & sel & (w > 1e3)).sum()), "of", int((sel & (w > 1e3)).sum()))
for zz in (40, 60, 80, 100, 110, 116):
    i = np.argmin(abs(z - zz)); print(f"z {z[i]:7.2f}  rows angle (avg of +-3 bins) {np.degrees(np.arctan2(r3[i-3:i+4,3].sum(), r3[i-3:i+4,1].sum())):6.2f}   -kp slope {-ang_kp[i]:6.2f}")
