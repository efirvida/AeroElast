"""T64 / L100: BeamDyn RootMyr (reaction, deformed geometry) vs the undeformed applied moment the shell reports.

Rebuilds BD's root flap moment (up+0, K the same as the run) from its own deflections: aero loads at deformed positions plus the
centrifugal force of the deflected mass (axis = BD x at up+0, hub 3.97), and compares each piece with the undeformed number.
"""
import json, sys
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_oneway_bd_parity as p  # noqa: E402
import twist_p1 as tp  # noqa: E402

OM = 7.56 * 2 * np.pi / 60
HUB = 3.97
kp = tp.read_keypoints((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
rows = json.loads((REPO / "logs/l3v2/p7h/rows_v2_v3.json").read_text())
zb = np.array(rows["z"])
bd = json.loads((REPO / "logs/l3v2/p7h/bd_variants.json").read_text())
case = sorted(Path("/scratch/leahk/eduardo.donestevez/tmp/p7h").glob("bd-*/up+0_v2/IEA-15-240-RWT_BeamDyn_blade.dat"))[-1]
st, K, M = tp.parse_blade(case)
for key, rk in (("up+0/v2", "rows_v2"), ("up+0/v3", "rows_v3")):
    r = np.array(rows[rk]); res = bd[key]
    td = np.array(res["td"]); zq = np.array(res["z_qp"])
    # undeformed reference: key-point curve at the load bins
    xb = np.interp(zb, kp[:, 2], kp[:, 0]); x0 = kp[0, 0]
    A = (np.sum(zb * r[:, 1]) - np.sum((xb - x0) * r[:, 3]) + r[:, 5].sum())
    ux = np.interp(zb, zq, td[:, 0]); uz = np.interp(zb, zq, td[:, 2])
    B = (np.sum((zb + uz) * r[:, 1]) - np.sum((xb + ux - x0) * r[:, 3]) + r[:, 5].sum())
    # centrifugal of the deflected mass (up+0: axis x, f_z = om^2 mu (HUB+z'), f_x = 0)
    s = np.linspace(0, arc[-1], 3000); zk = np.interp(s, arc, kp[:, 2]); xk = np.interp(s, arc, kp[:, 0])
    mu = np.interp(s / arc[-1], st, M[:, 0, 0])
    uxs = np.interp(zk, zq, td[:, 0]); uzs = np.interp(zk, zq, td[:, 2])
    C0 = np.trapezoid(-(xk - x0) * OM**2 * mu * (HUB + zk), s)
    C1 = np.trapezoid(-(xk + uxs - x0) * OM**2 * mu * (HUB + zk + uzs), s)
    print(f"{key}: BD RootMyr {res['root']['RootMyr']/1e6:.3f} | applied undeformed {A/1e6:.3f} | aero at deformed positions {B/1e6:.3f} (d {B/1e6-A/1e6:+.3f})"
          f" | centrifugal undeformed(prebend) {C0/1e6:+.3f} deformed mass {C1/1e6:+.3f} (d {C1/1e6-C0/1e6:+.3f}) | sum aero_def + centr_def {(B+C1)/1e6:.3f}")
