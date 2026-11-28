"""T64 (b): analytic estimate of the axial-load (curvature / P-delta) effect on tip flap, from the deck EI and the BD deflection.

M_y(s) = sum over outboard bins [(z'-z_s) F_x - (x'-x_s) F_z], x = prebend + deflection (BD frame, + downwind).  The F_z term with the
deflected shape is the axial load acting through the deflection.  Euler-Bernoulli cantilever tip flap = int M (L-s)/EI ds, calibrated
once against BD (tip flap load part of the v2 run) because the section axes are twisted and the beam is nonlinear.
"""
import json, sys
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_oneway_bd_parity as p  # noqa: E402
import twist_p1 as tp  # noqa: E402

kp = tp.read_keypoints((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
rows = json.loads((REPO / "logs/l3v2/p7h/rows_v2_v3.json").read_text())
r2, r3, zb = np.array(rows["rows_v2"]), np.array(rows["rows_v3"]), np.array(rows["z"])
bd = json.loads((REPO / "logs/l3v2/p7h/bd_variants.json").read_text())
case = sorted(Path("/scratch/leahk/eduardo.donestevez/tmp/p7h").glob("bd-*/up+0_v2/IEA-15-240-RWT_BeamDyn_blade.dat"))[-1]
st, K, _ = tp.parse_blade(case)
zs = np.interp(st * arc[-1], arc, kp[:, 2])
EI = np.interp(np.linspace(0, 1, 2001) * 117.0, zs, K[:, 4, 4])
zg = np.linspace(0, 117.0, 2001)
print("EI_flap(K44) root %.3e mid %.3e tip %.3e" % (EI[0], EI[1000], EI[-1]))

def moment(rowsA, w_of_z, zq, use_axial=True):
    """M_y at the grid sections from bins outboard; x of a point = prebend(z) + w(z)."""
    xb = np.interp(zb, kp[:, 2], kp[:, 0]) + np.interp(zb, zq, w_of_z)
    xg = np.interp(zg, kp[:, 2], kp[:, 0]) + np.interp(zg, zq, w_of_z)
    M = np.zeros_like(zg)
    for i, s in enumerate(zg):
        o = zb > s
        M[i] = np.sum((zb[o] - s) * rowsA[o, 1]) - (np.sum((xb[o] - xg[i]) * rowsA[o, 3]) if use_axial else 0.0)
    return M

def tip(M):
    return np.trapezoid(M * (zg[-1] - zg) / EI, zg)

for up in ("up+0",):
    base = bd[f"{up}/v3_noax"]; zq = np.array(base["z_qp"]); w = np.array(base["td"])[:, 0]
    M0 = moment(r2, w, zq, use_axial=False)
    c = (bd[f"{up}/v2"]["tip_flap_m"] - bd[f"{up}/v2"]["td"][0][0] * 0 - 0.4049) / tip(M0)  # BD load-induced flap vs EB, v2
    print(up, "EB tip(v2 loads, no axial) %.3f m; BD load-induced %.3f m; calibration c %.3f" % (tip(M0), bd[f"{up}/v2"]["tip_flap_m"] - 0.4049, c))
    Mfl = moment(r3, w, zq, use_axial=False)
    Max = moment(r3, w, zq, use_axial=True) - Mfl
    print(up, "root M_y: flap-only v2 %.2f  v3 %.2f  axial term %.3f MN m (%.2f%% of v2)" % (M0[0] / 1e6, Mfl[0] / 1e6, Max[0] / 1e6, 100 * Max[0] / M0[0]))
    print(up, "estimate  d(tip) from flap-force change: %+.3f m (BD v3_noax-v2: %+.3f)" % (c * (tip(Mfl) - tip(M0)), bd[f"{up}/v3_noax"]["tip_flap_m"] - bd[f"{up}/v2"]["tip_flap_m"]))
    print(up, "estimate  d(tip) from axial load x deflection: %+.3f m (BD v3-v3_noax: %+.3f; v2_axdelta-v2: %+.3f)" % (c * tip(Max), bd[f"{up}/v3"]["tip_flap_m"] - bd[f"{up}/v3_noax"]["tip_flap_m"], bd[f"{up}/v2_axdelta"]["tip_flap_m"] - bd[f"{up}/v2"]["tip_flap_m"]))
    print(up, "  of which prebend-only lever (w=0): %+.3f m" % (c * tip(moment(r3, 0 * w, zq) - Mfl)))
