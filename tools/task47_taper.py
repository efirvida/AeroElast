"""Does the bend-twist term of the taper close the linear twist gap of the Task 47 runs?   scripts/aeroenv.sh python tools/task47_taper.py RUN_N20 RUN_N30

A flap force with lever L acts on a tapered section with an extra torque b L per unit force, so the extra twist is the integral of b M / GJ (M = flap bending moment of our own loads, GJ = SONATA 0R, other section forces free).
b per band, no fit to these runs: `geometry` = taper only (independent estimate, odd L309 of l5-two-way.md, 0.3 - 0.7 R); `unit loads` = shell minus BeamDyn under unit loads (T134, N20 / N30, box read).
The gap is read as an increment from 0.3 R (32.3 m from the root), where the bands start.
"""
import json
import sys
from pathlib import Path

import meshio
import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]
from l5tw_t133_split import BLADE_0R  # noqa: E402
from twist_p1 import parse_blade  # noqa: E402

B = {"geometry": {"n20": [0.0054, 0.0034, 0.0035, 0.0028], "n30": [0.0054, 0.0034, 0.0035, 0.0028]}, "unit loads": {"n20": [0.00523, 0.00202, 0.00262, 0.00335], "n30": [0.00542, 0.00202, 0.00266, 0.00332]}}
R, HUB = 120.97, 3.97
eta, K, _ = parse_blade(BLADE_0R.resolve())
gj = np.array([1 / np.linalg.inv((m + m.T) / 2)[5, 5] for m in K])
for n, run in zip(("n20", "n30"), sys.argv[1:3], strict=True):
    f = meshio.read(Path(run) / "results/60/fields.vtu")
    z, fy = f.points[:, 2] - f.point_data["U"][:, 2], f.point_data["F_AERO"][:, 1]
    g = np.arange(0.3 * R, 0.7 * R + 0.05, 0.1)
    moment = np.array([np.sum(fy * np.clip(z - (r - HUB), 0, None)) for r in g])
    stiff = np.exp(np.interp((g - HUB) / 117.0, eta, np.log(gj)))
    box, beam = json.load(open(REPO / f"logs/task47/box_{n}.json")), json.load(open(REPO / f"logs/task47/beam_{n}.json"))
    shell = np.interp(g, box["r_m"], -box["sense"] * np.array(box["box_skin"]))
    lin = np.interp(g, np.array(beam["z_m"]) + HUB, beam["linear"]["twist_deg"])
    gap = shell - lin
    print(n, "gap at 0.3 R (not explained by these bands): %+.3f deg; root flap moment %.2f MN m" % (gap[0], np.sum(fy * z) / 1e6))
    print("   r    gap since 0.3 R   taper, geometry   taper, unit loads")
    extra = {}
    for name, b in B.items():
        bz = np.array(b[n])[np.clip(((g / R - 0.3) / 0.1).astype(int), 0, 3)]
        y = np.degrees(bz * moment / stiff)
        extra[name] = np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * 0.1)])
    for r in (50, 60, 70, 80, 84.6):
        print(f" {r:5.1f}  {np.interp(r, g, gap) - gap[0]:+9.3f}   " + "   ".join(f"{np.interp(r, g, extra[m]):+12.3f}" for m in B))
