"""L5 T109 POST-HOC arithmetic on the stored products of the job (written AFTER the pre-set classes were issued; it enters no class, no verdict and no prediction score; no own test, declared in RESULT.md).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python logs/l5_twoway/t109/post_hoc.py > logs/l5_twoway/t109/post_hoc.out

Reads ``tb/report.json``, ``tb/bd.json``, ``tb/shell_*.json`` (this job), ``t98/result.json`` (stored) and the BeamDyn node map of the deck.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
os.environ.setdefault("IEA15_DECK_DIR", str(REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"))
import l5tw_t109 as T9  # noqa: E402

OUT = REPO / "logs/l5_twoway/t109"
rep = json.loads((OUT / "tb/report.json").read_text())
bd = json.loads((OUT / "tb/bd.json").read_text())
st98 = json.loads((REPO / "logs/l5_twoway/t98/result.json").read_text())["states"]
rows = [r for r in rep["rows"] if "P_bt" in r]
SEG = [T9.seg_key(lo, hi) for lo, hi in T9.SEGMENTS]
REST = rep["P_rest"]


def row(op, z, s):
    return next(r for r in rows if r["op"] == op and r["z_L"] == z and r["seg"] == s)


print("## 1. BeamDyn load node: the moment of z_L = 100 and 108 m lands on the same GLL node")
import l5_oneway_bd_parity as bp  # noqa: E402
import l7c_cone_beamdyn as L7C  # noqa: E402
import twist_p1 as tp  # noqa: E402

kp = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
arc /= arc[-1]
g = L7C.gll_eta(10)
zn = np.interp(g, arc, kp[:, 2])
print("GLL node heights [m]:", np.round(zn, 2).tolist())
for z in (100.0, 108.0, 113.0):
    k = int(np.argmin(abs(g - np.interp(z, kp[:, 2], arc))))
    print(f"  z_L {z:g}: node {k} at {zn[k]:.2f} m")
same = max(abs(bd["runs"][T9.run_key("on", "full", 100.0, "Myp")][k] - bd["runs"][T9.run_key("on", "full", 108.0, "Myp")][k]) for k in bd["runs"][T9.run_key("on", "full", 100.0, "Myp")])
print(f"  max |BD My+ (z 100) - BD My+ (z 108)| = {same:.2e} deg per M0 (identical: one node)")

print("\n## 2. Which model varies with the load level? (deg per M0, max over the usable segments, both axes)")
for op in ("Keff", "K"):
    ds, db = [], []
    for s in SEG[:4]:
        a, b = row(op, 113.0, s), row(op, 108.0, s)
        ds += [abs(x - y) for x, y in zip(a["t_shell"], b["t_shell"], strict=True)]
        db += [abs(x - y) for x, y in zip(a["t_bd"], b["t_bd"], strict=True)]
    print(f"  {op}: shell |t(113) - t(108)| max {max(ds):.4f}; BeamDyn node 9 - node 8 max {max(db):.4f}")

print("\n## 3. Coherent-node sums (one BeamDyn node for every segment) and the axis split; classes are INFORMATION only")
for op in ("Keff", "K"):
    for z in (113.0, 108.0):
        for tag, upto, eps, rk in (("W2", 0.8, T9.EPS["0.8"], "0.8"), ("W3", 0.9, T9.EPS["0.95"], "0.95")):
            segs = [s for s in SEG if float(s.split("-")[1]) <= upto + 1e-9]
            if any(not row(op, z, s)["usable"] for s in segs):
                continue
            A = sum(row(op, z, s)["P_bt"] for s in segs)
            A1 = sum(row(op, z, s)["P_u1"] for s in segs)
            A2 = sum(row(op, z, s)["P_u2"] for s in segs)
            c = T9.classify_row(A, REST[rk], eps)
            print(f"  {tag} {op:4s} z_L {z:g}: A {A:+.4f} = flap-axis {A1:+.4f} + edge-axis {A2:+.4f}; U {c['U']:+.4f}; rule-class {c['class']}{' (overshoot)' if c['overshoot'] else ''}")

print("\n## 4. The 0.7-0.8 segment (K_eff): quoted prediction and its parts")
for z in (113.0, 108.0):
    r = row("Keff", z, "0.7-0.8")
    print(f"  z_L {z:g}: P_bt {r['P_bt']:+.4f} (flap-axis {r['P_u1']:+.4f}, edge-axis {r['P_u2']:+.4f}); D_x {r['D'][0]:+.4f}, D_y {r['D'][1]:+.4f}; t_shell {np.round(r['t_shell'], 4).tolist()}, t_BD {np.round(r['t_bd'], 4).tolist()}; M_prod [MN m] {np.round(np.array(r['M_prod']) / 1e6, 3).tolist()}")

print("\n## 5. BeamDyn odd / even ratio by axis (usable segments' radii, full blade): P4 as pre-set takes the maximum over both axes")
for n in ("Mx", "My"):
    worst = 0.0
    for om in ("on", "off"):
        for z in (108.0, 113.0):
            pl, mi = bd["runs"][T9.run_key(om, "full", z, n + "p")], bd["runs"][T9.run_key(om, "full", z, n + "m")]
            worst = max([worst] + [T9.nonlinearity_ratio(pl[k], mi[k]) for k in ("0.4", "0.5", "0.6", "0.7", "0.8", "0.9")])
    odd = max(abs(T9.odd_even(bd["runs"][T9.run_key("on", "full", 113.0, n + "p")][k], bd["runs"][T9.run_key("on", "full", 113.0, n + "m")][k])[0]) for k in ("0.4", "0.5", "0.6", "0.7", "0.8", "0.9"))
    print(f"  {n}: max ratio over radii 0.4-0.9 {worst:.3f}; largest odd part (K_eff, node 9) {odd:.4f} deg per M0")

print("\n## 6. Superposition of the unit-moment responses against T98's stored bend STATES (segment increments 0.4-0.8, deg; K_eff, T5f loads)")
fr = ["0.4", "0.5", "0.6", "0.7", "0.8"]
t98_bd = [st98[fr[i + 1]]["BD0R"]["bend"] - st98[fr[i]]["BD0R"]["bend"] for i in range(4)]
t98_sh = [st98[fr[i + 1]]["shell"]["B_all"]["bend"] - st98[fr[i]]["shell"]["B_all"]["bend"] for i in range(4)]
print("  T98 BD bend state        ", np.round(t98_bd, 4).tolist())
print("  T98 shell B_all bend     ", np.round(t98_sh, 4).tolist())
for z in (113.0, 108.0):
    sbd = [float(np.array(row("Keff", z, s)["t_bd"]) @ np.array(row("Keff", z, s)["M_prod"]) / T9.M0) for s in SEG[:4]]
    ssh = [float(np.array(row("Keff", z, s)["t_shell"]) @ np.array(row("Keff", z, s)["M_prod"]) / T9.M0) for s in SEG[:4]]
    print(f"  z_L {z:g}: BD superposition   {np.round(sbd, 4).tolist()}   shell superposition {np.round(ssh, 4).tolist()}")
print("  (the T98 bend gap b = shell - BD per segment:", np.round(np.array(t98_sh) - np.array(t98_bd), 4).tolist(), ")")
