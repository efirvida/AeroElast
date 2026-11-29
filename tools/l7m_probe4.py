"""T70 probe 4: rated no-load state of the coned blade, T0 False (T55-T67 harness) vs GlbRotBladeT0 True with candidate GlbPos / RootVel."""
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


def variant(case, t0, glbpos, rootvel):
    drv = case / "bd_driver.inp"
    t = drv.read_text().replace("False   GlbRotBladeT0", f"{t0}   GlbRotBladeT0")
    lines = t.splitlines()
    i = next(k for k, ln in enumerate(lines) if "GlbPos(1)" in ln)
    for k in range(3):
        lines[i + k] = f"{glbpos[k]:.17g}   GlbPos({k + 1})"
    i = next(k for k, ln in enumerate(lines) if "RootVel(4)" in ln)
    for k in range(3):
        lines[i + k] = f"{rootvel[k]:.17g}   RootVel({k + 4})"
    drv.write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--order", type=int, default=10)
    a = ap.parse_args()
    C.LEGACY["on"] = True  # these probes characterise the pre-fix (T55-T67) driver mapping; the fixed one is tools/l7m_frame.py
    d = {"quadrature": 2, "order_elem": a.order, "refine": 2}
    om = C.OMEGA
    hub = C.HUB
    u = np.radians(4.0)
    D = C.blade_dcm(4.0)
    cands = {
        "T0False_as_run": ("False", (0, 0, hub), (om, 0, 0)),
        "T0True_z": ("True", (0, 0, hub), (om, 0, 0)),
        "T0True_Drow3": ("True", tuple(hub * D[2]), (om, 0, 0)),
        "T0True_Dcol3": ("True", tuple(hub * D[:, 2]), (om, 0, 0)),
    }
    cases = []
    for tag, (t0, gp, rv) in cands.items():
        for kind in ("noload",):
            case = B.write_case(a.work, f"p4_{tag}", 4.0, None, om, d, "deck")
            variant(case, t0, gp, rv)
            cases.append((tag, case))
    procs = [(t, c, subprocess.Popen([p.BEAMDYN, "bd_driver.inp"], cwd=c, stdout=open(c / "stdout.txt", "w"), stderr=subprocess.STDOUT)) for t, c in cases]
    for t, c, pr in procs:
        pr.wait()
        try:
            r = B.parse_case(c, d)
            print("RESULT", t, f"{r['tip_flap_m']:.6f} {r['tip_edge_m']:.6f} {r['tip_twist_deg']:.6f} RootMyr {r['root']['RootMyr']/1e6:.4f} RootMxr {r['root']['RootMxr']/1e6:.4f}")
        except Exception as e:  # noqa: BLE001
            print("RESULT", t, "ERR", str(e)[:60], (c / "stdout.txt").read_text()[-200:].replace("\n", " | "))


if __name__ == "__main__":
    main()
