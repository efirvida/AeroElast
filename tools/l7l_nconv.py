"""T67 / S47 (1) rule 9: convergence of the shell compliance quantities over the chord division N (``logs/l3v2/p7l67/comp_N<N>.json`` of ``tools/l7l_comp.py``).

Prints, per N (K0 non-rotating and K2 rated, conj read): tip flap / edge / cross terms, remote cross terms (tip flap force -> edge at z_r, tip edge force -> flap at z_r), the local cross
ratio rho(z) = u_e'' / u_f'' (tip flap force, 3-station stencil) and the relative change between consecutive N.   Run: python tools/l7l_nconv.py <dir> 15,20,30
"""
import json
import sys
from pathlib import Path

import numpy as np


def d2(z, v):
    (z0, z1, z2), (v0, v1, v2) = z, v
    return 2.0 * ((v2 - v1) / (z2 - z1) - (v1 - v0) / (z1 - z0)) / (z2 - z0)


def quantities(path, state):
    sh = json.loads(Path(path).read_text())
    zs = np.array(sh["stations_zbar"])
    t = len(zs) - 1
    C = np.array(sh["states"][state]["conj"])
    q = {"nodes": sh["n_nodes"], "tip Cff": C[t, 0, t, 0], "tip Cee": C[t, 1, t, 1], "tip Cfe": C[t, 1, t, 0]}
    for r in (4, 5, 6, 7):  # z ~ 70, 85, 100, 110
        q[f"z{zs[r]:.0f} Cfe(tipFf)"] = C[r, 1, t, 0]
        q[f"z{zs[r]:.0f} Cef(tipFe)"] = C[r, 0, t, 1]
        q[f"z{zs[r]:.0f} Cff(tipFf)"] = C[r, 0, t, 0]
        q[f"z{zs[r]:.0f} Cee(tipFe)"] = C[r, 1, t, 1]
    for k in range(2, t - 2):
        ks = (k - 1, k, k + 1)
        zz = [zs[i] for i in ks]
        q[f"rho z{zs[k]:.0f}"] = d2(zz, [C[i, 1, t, 0] for i in ks]) / d2(zz, [C[i, 0, t, 0] for i in ks])
    return q


def main():
    d, Ns = Path(sys.argv[1]), [int(x) for x in sys.argv[2].split(",")]
    for state in ("K0", "K2"):
        qs = [quantities(d / f"comp_N{N}.json", state) for N in Ns]
        print(f"== {state}: " + "  ".join(f"N{N} ({int(q['nodes'])} nodes)" for N, q in zip(Ns, qs)))
        for key in qs[0]:
            if key == "nodes":
                continue
            vals = [q[key] for q in qs]
            ch = ["%+.2f%%" % (100 * (b / a - 1)) for a, b in zip(vals[:-1], vals[1:])]
            print(f"  {key:18s} " + "  ".join(f"{v:12.4e}" if abs(v) < 1e-2 else f"{v:12.4f}" for v in vals) + "   change: " + " ".join(ch))


if __name__ == "__main__":
    main()
