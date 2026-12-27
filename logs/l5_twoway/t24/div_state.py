"""L5 T24 divergence diagnostic, hypothesis 6a: where in the structure do A and B differ (read only).

usage: div_state.py
From results/<t>/fields.vtu (t = 2, 4, 6 s for all runs; 8..60 s for A and B) takes the nodal U (displacement
in the reference-node frame as saved), VEL, and F_AERO.  For each pair (first - second): relative norm
||dU||/||U||, the scalar a minimising ||dU - a U_second|| (an amplitude difference of the same shape) and the
residual fraction, the largest |dU| and where (reference span z), and the span profile of |dU| (z bins).
Also the same for VEL and for the total aero force.
"""
import os
import sys

import meshio
import numpy as np

R = os.path.join(os.environ["SCRATCH"], "l5_twoway")
RUNS = {"A": "t20/n20_sv_on-11778983", "B": "t24/n20_sv_kgu0-11779467",
        "C": "t24/n20_sv_kgu0_repeat-11779716", "D": "t24/n20_sv_kgu1_t22snap-11779762"}


def load(k, t):
    m = meshio.read(os.path.join(R, RUNS[k], "results", str(t), "fields.vtu"))
    U = m.point_data["U"]
    return dict(X0=m.points - U, U=U, V=m.point_data["VEL"], F=m.point_data["F_AERO"], FT=m.point_data["F_TOTAL"])


def cmp(a, b, name):
    d = a - b
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    alpha = float((d * b).sum() / (b * b).sum())
    res = np.linalg.norm(d - alpha * b) / np.linalg.norm(d) if np.linalg.norm(d) > 0 else 0.0
    return f"{name}: ||d||/||b|| = {np.linalg.norm(d)/nb:.3e}, alpha = {alpha:+.3e}, residual after alpha*b = {res:.2f}"


def main():
    pairs = [("A", "B"), ("B", "C"), ("B", "D"), ("A", "D")]
    for t in (2, 4, 6):
        S = {k: load(k, t) for k in RUNS}
        print(f"\n===== t = {t} s")
        for a, b in pairs:
            print(f"  {a}-{b}: " + " | ".join(cmp(S[a][q], S[b][q], q) for q in ("U", "V", "F")))
        z = S["B"]["X0"][:, 2]
        bins = np.linspace(z.min(), z.max(), 9)
        for a, b in pairs[:2]:
            d = np.linalg.norm(S[a]["U"] - S[b]["U"], axis=1)
            prof = [d[(z >= bins[i]) & (z <= bins[i + 1])].max() for i in range(8)]
            print(f"  max|dU| per span octant {a}-{b} (root->tip): " + " ".join(f"{p:.2e}" for p in prof)
                  + f" ; at tip node dU = {(S[a]['U'] - S[b]['U'])[np.argmax(z)]}")
    print("\n===== A-B at later times (from results/<t>)")
    for t in (8, 12, 20, 30, 40, 50, 60):
        a, b = load("A", t), load("B", t)
        print(f"  t={t:2d}: " + " | ".join(cmp(a[q], b[q], q) for q in ("U", "V")))


if __name__ == "__main__":
    sys.exit(main())
