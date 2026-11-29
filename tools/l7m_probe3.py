"""T70 probe 3: GlbRotBladeT0 True (GlbRot = RootOri = D, the BeamDyn-documented route) with rows in the GLOBAL frame (rotated by D^T) vs the T0 False harness."""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7c_cone_beamdyn as C  # noqa: E402
import l7l_bd as B  # noqa: E402
import l5_oneway_bd_parity as p  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--order", type=int, default=10)
    ap.add_argument("--omega", type=float, default=0.0)
    a = ap.parse_args()
    C.LEGACY["on"] = True  # these probes characterise the pre-fix (T55-T67) driver mapping; the fixed one is tools/l7m_frame.py
    d = {"quadrature": 2, "order_elem": a.order, "refine": 2}
    cases = []
    for eta in (1.0, 0.648):
        for name, col, mag in (("Fx", 1, 1e4), ("Fy", 2, 1e4), ("Fz", 3, 1e4), ("Mz", 6, 1e5)):
            for up, t0, frame in ((0.0, "False", "raw"), (4.0, "False", "raw"), (4.0, "True", "raw"), (4.0, "True", "global"), (4.0, "True", "Dmat")):
                r = np.zeros((1, 7))
                r[0, 0], r[0, col] = eta, mag
                if frame == "global":
                    r = C.rows_rotated_by_cone_legacy(r, up)
                elif frame == "Dmat":
                    r = C.rows_rotated_by_cone_legacy(r, -up)
                case = B.write_case(a.work, f"p3_{name}_eta{eta:g}_up{up:g}_t0{t0}_{frame}", up, r, a.omega, d, "deck")
                drv = case / "bd_driver.inp"
                drv.write_text(drv.read_text().replace("False   GlbRotBladeT0", f"{t0}   GlbRotBladeT0"))
                cases.append(((eta, name, up, t0, frame), case, d))
    procs = [(k, c, dd, subprocess.Popen([p.BEAMDYN, "bd_driver.inp"], cwd=c, stdout=open(c / "stdout.txt", "w"), stderr=subprocess.STDOUT)) for k, c, dd in cases]
    for k, c, dd, pr in procs:
        pr.wait()
        try:
            r = B.parse_case(c, dd)
            print("RESULT", *k, f"{r['tip_flap_m']:.6f} {r['tip_edge_m']:.6f} {r['tip_twist_deg']:.6f}")
        except Exception as e:  # noqa: BLE001
            print("RESULT", *k, "ERR", str(e)[:60], (c / "stdout.txt").read_text()[-200:].replace("\n", " | "))


if __name__ == "__main__":
    main()
