"""T70 / S47 probe: in which frame does the BeamDyn 5.0 driver read point loads for a coned root (GlbRotBladeT0 False, RootOri = D)?

Single point loads at omega 0, gravity 0, the same physical load (a blade-frame force or moment at eta) applied to ``up`` 0 and ``up`` 4 models, with the
rows (a) as they are ("raw"), (b) rotated by D^T ("global", the T55-T67 harness), (c) rotated by D.  Prints tip flap / edge / twist so a candidate frame can be
read off the invariance.  Scratch exploration; the closed-form RED/GREEN case is ``tools/l7m_frame.py``.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7c_cone_beamdyn as C  # noqa: E402
import l7l_bd as B  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--order", type=int, default=10)
    ap.add_argument("--refine", type=int, default=2)
    ap.add_argument("--ntasks", type=int, default=8)
    a = ap.parse_args()
    C.LEGACY["on"] = True  # these probes characterise the pre-fix (T55-T67) driver mapping; the fixed one is tools/l7m_frame.py
    d = {"quadrature": 2, "order_elem": a.order, "refine": a.refine}
    unit = {"Fx": (1, 1e4), "Fy": (2, 1e4), "Fz": (3, 1e4), "Mx": (4, 1e5), "My": (5, 1e5), "Mz": (6, 1e5)}
    specs, keys = [], []
    for eta in (1.0, 0.7):
        for name, (col, mag) in unit.items():
            for up, frame in ((0.0, "raw"), (4.0, "raw"), (4.0, "global"), (4.0, "Dmat")):
                r = np.zeros((1, 7))
                r[0, 0] = eta
                r[0, col] = mag
                if frame == "global":
                    r = C.rows_rotated_by_cone_legacy(r, up)
                elif frame == "Dmat":
                    r = C.rows_rotated_by_cone_legacy(r, -up)
                specs.append((f"pr_{name}_eta{eta:g}_up{up:g}_{frame}", up, r, 0.0, d, "deck"))
                keys.append((eta, name, up, frame))
    res = B.run_batch(a.work, specs, a.ntasks)
    print("RESULT eta load up frame flap edge twist")
    for k, r in zip(keys, res, strict=True):
        print("RESULT", *k, "ERR" if "error" in r else f"{r['tip_flap_m']:.6f} {r['tip_edge_m']:.6f} {r['tip_twist_deg']:.6f}")


if __name__ == "__main__":
    main()
