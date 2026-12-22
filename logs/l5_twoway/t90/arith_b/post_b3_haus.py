"""T90b: where does the Hausdorff distance between the replica outline and SONATA's real outline sit (chordwise position, side)?  Diagnostic of the pre-set check G-2' (<= 0.003 chord)."""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[3]
sys.path.insert(0, str(REPO / "tools")); sys.path.insert(0, str(HERE.parent / "arith"))
import l5tw_t90_blend as TB90, t90_common as C
blade = C.load_blade(); o = C.load_json(REPO / "logs/l5_twoway/t90/sonata/outline_A.json")
for eta in C.ETAS4:
    real, chord = TB90.unit_chord_frame(np.asarray(o["stations"][f"{eta:.6f}"]["outline"]))
    real = real * np.array([1.0, -1.0])  # the mirror post_b2 selects (best Hausdorff)
    rep, _ = TB90.unit_chord_frame(C.sonata_airfoil(blade, eta))
    rd, rr = TB90._densify(real), TB90._densify(rep)
    d_rr, i = cKDTree(rr).query(rd); d_rd, j = cKDTree(rd).query(rr)
    print(f"eta {eta}: real->replica max {d_rr.max():.5f} at x={rd[np.argmax(d_rr),0]:.3f},y={rd[np.argmax(d_rr),1]:+.3f}; replica->real max {d_rd.max():.5f} at x={rr[np.argmax(d_rd),0]:.3f},y={rr[np.argmax(d_rd),1]:+.3f}")
    for lo, hi in ((0, .02), (.02, .1), (.1, .5), (.5, .9), (.9, .98), (.98, 1.1)):
        m = (rd[:, 0] >= lo) & (rd[:, 0] < hi); print(f"    x in [{lo},{hi}): max real->replica {d_rr[m].max() if m.any() else float('nan'):.5f}")
    print("    real x range", rd[:,0].min(), rd[:,0].max(), "replica x range", rr[:,0].min(), rr[:,0].max(), "n real", len(real), "ends real", real[0], real[-1], "ends replica", rep[0], rep[-1])
