"""T70 probe 5: coned blade as a TILTED ROTATION AXIS about a STRAIGHT root (RootOri = I): loads in the blade frame == the driver's frame by construction, no D anywhere."""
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


def setup(case, t0, rootvel):
    drv = case / "bd_driver.inp"
    lines = drv.read_text().splitlines()
    i = next(k for k, ln in enumerate(lines) if "GlbRotBladeT0" in ln)
    lines[i - 3:i] = ["1 0 0", "0 1 0", "0 0 1"]
    lines[i] = f"{t0}   GlbRotBladeT0"
    j = next(k for k, ln in enumerate(lines) if "RootVel(4)" in ln)
    for k in range(3):
        lines[j + k] = f"{rootvel[k]:.17g}   RootVel({k + 4})"
    drv.write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--order", type=int, default=10)
    a = ap.parse_args()
    d = {"quadrature": 2, "order_elem": a.order, "refine": 2}
    om, u = C.OMEGA, np.radians(4.0)
    prod = B.production_rows()
    cases = []
    for tag, t0, rv in (("tilt_T0True", "True", (om * np.cos(u), 0, -om * np.sin(u))), ("tilt_T0False", "False", (om * np.cos(u), 0, -om * np.sin(u))),
                        ("tilt_T0True_sign", "True", (om * np.cos(u), 0, om * np.sin(u)))):
        for kind in ("noload", "x0.01"):
            rows = None if kind == "noload" else B.scaled_rows(prod, 0.01, 4.0)
            case = B.write_case(a.work, f"p5_{tag}_{kind}", 0.0, rows, om, d, "deck")
            setup(case, t0, rv)
            cases.append((tag, kind, case))
    # reference: D-rotated root as in the shipped harness
    for kind in ("noload", "x0.01"):
        rows = None if kind == "noload" else B.scaled_rows(prod, 0.01, 4.0)
        case = B.write_case(a.work, f"p5_Drot_{kind}", 4.0, rows, om, d, "deck")
        cases.append(("Drot_T0True", kind, case))
    procs = [(t, k, c, subprocess.Popen([p.BEAMDYN, "bd_driver.inp"], cwd=c, stdout=open(c / "stdout.txt", "w"), stderr=subprocess.STDOUT)) for t, k, c in cases]
    for t, k, c, pr in procs:
        pr.wait()
        try:
            r = B.parse_case(c, d)
            print("RESULT", t, k, f"{r['tip_flap_m']:.6f} {r['tip_edge_m']:.6f} {r['tip_twist_deg']:.6f} RootMyr {r['root']['RootMyr']/1e6:.4f}")
        except Exception as e:  # noqa: BLE001
            print("RESULT", t, k, "ERR", str(e)[:60], (c / "stdout.txt").read_text()[-250:].replace("\n", " | "))


if __name__ == "__main__":
    main()
