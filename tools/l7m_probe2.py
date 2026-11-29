"""T70 probe 2: is the interior-load non-invariance a lever-arm effect?  Fy / Fx / Mz at a GLL node eta (zero lever) vs at off-node eta, raw rows, up 0 vs 4."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial import legendre as Lg

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7c_cone_beamdyn as C  # noqa: E402
import l7l_bd as B  # noqa: E402


def gll(p):
    c = np.zeros(p + 1)
    c[p] = 1.0
    return np.concatenate([[-1.0], np.sort(Lg.legroots(Lg.legder(c))), [1.0]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--order", type=int, default=10)
    a = ap.parse_args()
    C.LEGACY["on"] = True  # these probes characterise the pre-fix (T55-T67) driver mapping; the fixed one is tools/l7m_frame.py
    d = {"quadrature": 2, "order_elem": a.order, "refine": 2}
    nodes = (gll(a.order) + 1) / 2
    j = int(np.argmin(abs(nodes - 0.7)))
    etas = [("node", nodes[j]), ("node+0.5m", nodes[j] + 0.5 / 117.0), ("node+2m", nodes[j] + 2.0 / 117.0), ("node-2m", nodes[j] - 2.0 / 117.0)]
    specs, keys = [], []
    for tag, eta in etas:
        for name, col, mag in (("Fx", 1, 1e4), ("Fy", 2, 1e4), ("Fz", 3, 1e4)):
            for up in (0.0, 4.0):
                r = np.zeros((1, 7))
                r[0, 0], r[0, col] = eta, mag
                specs.append((f"p2_{tag}_{name}_up{up:g}", up, r, 0.0, d, "deck"))
                keys.append((tag, f"eta={eta:.6f}", name, up))
    for k, r in zip(keys, B.run_batch(a.work, specs, 8), strict=True):
        print("RESULT", *k, f"{r['tip_flap_m']:.6f} {r['tip_edge_m']:.6f} {r['tip_twist_deg']:.6f}")


if __name__ == "__main__":
    main()
