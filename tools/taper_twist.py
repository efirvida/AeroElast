"""How much of the twist that the beam lacks is the taper? (validation report, chapter 6)

Linear twist under the flapwise part of the mean load, shell (tools/shear_mechanism_check.py <n> ribs) minus beam, counted from 0.3 R.  The beam value is first scaled, band by
band, to the torsional stiffness of the shell, which the response to the pitching moment gives; what remains is the twist that a beam of untapered sections does not have.
It is set against an estimate from the inclination of the walls alone (b of entry L309 of odd/tasks/l5-two-way.md, in 1/m, for the four bands from 0.3 R to 0.7 R).

Usage: taper_twist.py        needs logs/l5_twoway/t133 loads; writes docs/validation-report/data/taper_twist.csv
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]
import l5tw_t5d_core as frame  # noqa: E402
import l5tw_t133_split as split  # noqa: E402
from shear_sign_shell import HUB, SHARE, R  # noqa: E402

LOGS = REPO / "logs/shell_shear_sign"
WALLS = np.array([0.0054, 0.0034, 0.0035, 0.0028])
EDGES = np.array([0.3, 0.4, 0.5, 0.6, 0.7])


def main():
    k = json.loads((REPO / "logs/sonata_style0/t2/products/sonata_style0_base_r1.json").read_text())
    gj = np.array([1 / np.linalg.inv((np.array(m) + np.array(m).T) / 2)[5, 5] for m in k["K"]])
    radius = np.arange(0.3 * R, 0.7 * R + 0.05, 0.1)
    stiff = np.exp(np.interp((radius - HUB) / 117.0, k["eta"], np.log(gj)))

    def steps(x, values):
        return np.diff(np.interp(EDGES, x, values))

    beam = {}
    for c in "FM":
        b = json.loads((LOGS / f"beam_w0_{c}.json").read_text())  # stored for the oscillating share of the load
        beam[c] = steps((np.array(b["z"]) + HUB) / R, np.array(b["rdzr"]["linear"]) / SHARE[c])
    rows = []
    for mesh in ("n20", "n30"):
        d = np.load(split._p(mesh)["loads"])
        z = frame.to_blade_frame_points(d["X"], split.PRECONE, (0, 0, -HUB))[:, 2]
        flap = frame.to_blade_frame_vectors(d["F"], split.PRECONE)[:, 1]
        moment = np.array([np.sum(flap * np.clip(z - z.min() - (r - HUB), 0, None)) for r in radius])
        rate = np.degrees(WALLS[np.clip(((radius / R - 0.3) / 0.1).astype(int), 0, 3)] * moment / stiff)
        walls = np.interp(EDGES * R, radius, np.r_[0, np.cumsum(0.5 * (rate[1:] + rate[:-1]) * 0.1)])
        shell = json.loads((LOGS / f"mechanism_ribs_{mesh}.json").read_text())
        out = {}
        for name, key in (("built", "as built"), ("held", "rigid")):
            softer = steps(shell["r_R"], shell[f"{key}|M"]["box"]) / beam["M"]
            out[name] = np.r_[0, np.cumsum(steps(shell["r_R"], shell[f"{key}|F"]["box"]) - softer * beam["F"])]
            out[name + "_softer"] = np.r_[0, softer]
        for i in range(1, 5):
            rows.append({"mesh": mesh.upper(), "station": f"{EDGES[i]:.1f}", "compliance": f"{out['held_softer'][i]:.2f}", "built": f"{out['built'][i]:+.2f}", "held": f"{out['held'][i]:+.2f}", "walls": f"{walls[i]:+.2f}"})
    with open(REPO / "docs/validation-report/data/taper_twist.csv", "w", newline="") as f:
        table = csv.DictWriter(f, rows[0], lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


if __name__ == "__main__":
    main()
