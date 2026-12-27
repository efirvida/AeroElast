"""L5 T24 divergence diagnostic, hypothesis 5: timing of the A-vs-B departure (read only).

usage: div_timing.py   (no arguments; paths below).  Reads bem_report.csv, precice-Solid-iterations.log,
precice-Solid-convergence.log, fluid.log (coupling iter lines) of the four runs; writes nothing but stdout.

Runs: A t20/n20_sv_on-11778983, B t24/n20_sv_kgu0-11779467, C t24/n20_sv_kgu0_repeat-11779716,
D t24/n20_sv_kgu1_t22snap-11779762 (under $SCRATCH/l5_twoway).
"""
import csv
import os
import re
import sys

import numpy as np

R = os.path.join(os.environ["SCRATCH"], "l5_twoway")
RUNS = {
    "A": "t20/n20_sv_on-11778983",
    "B": "t24/n20_sv_kgu0-11779467",
    "C": "t24/n20_sv_kgu0_repeat-11779716",
    "D": "t24/n20_sv_kgu1_t22snap-11779762",
}
COLS = ["Thrust [N]", "Torque [N.m]", "Tip Disp Y [m]", "Tip Disp X [m]", "Tip Disp Z [m]", "Max Disp [m]", "Mb [N.m]"]


def bem(k):
    with open(os.path.join(R, RUNS[k], "bem_fsi_results", "bem_report.csv")) as f:
        rd = csv.reader(f)
        h = next(rd)
        rows = [r for r in rd]
    a = np.array([[float(x) for x in r] for r in rows])
    return {c: a[:, h.index(c)] for c in h}


def iters(k):
    d = []
    with open(os.path.join(R, RUNS[k], "precice-Solid-iterations.log")) as f:
        next(f)
        for ln in f:
            p = ln.split()
            if len(p) >= 3:
                d.append((int(p[0]), int(p[2]), int(p[4]) if len(p) > 4 else -1))
    return np.array(d)  # window, iterations, QNcolumns


def conv(k):
    """dict window -> list of (it, resRel Displacement, resRel Force)"""
    out = {}
    with open(os.path.join(R, RUNS[k], "precice-Solid-convergence.log")) as f:
        next(f)
        for ln in f:
            p = ln.split()
            if len(p) >= 4:
                out.setdefault(int(p[0]), []).append((int(p[1]), float(p[2]), float(p[3])))
    return out


FLRE = re.compile(r"coupling iter: window=(\d+) iteration=(\d+) \| geometry=(\w+) \| max_disp=(\S+) m \| \|\|F\|\|=(\S+) N \| .F_iter=(\S+) N")


def fluid(k):
    d = {}
    with open(os.path.join(R, RUNS[k], "fluid.log"), errors="replace") as f:
        for ln in f:
            m = FLRE.search(ln)
            if m:
                d[(int(m.group(1)), int(m.group(2)))] = (float(m.group(4)), float(m.group(5)), float(m.group(6)))
    return d


def rel(x, y):
    return (x - y) / np.where(np.abs(y) > 0, np.abs(y), 1.0)


def first_over(r, tol):
    i = np.where(np.abs(r) > tol)[0]
    return int(i[0]) + 1 if len(i) else None


def main():
    B = {k: bem(k) for k in RUNS}
    pairs = [("A", "B"), ("B", "C"), ("B", "D"), ("C", "D"), ("A", "C"), ("A", "D")]
    print("== bem_report.csv: first window where |rel diff| (first minus second) exceeds a tolerance")
    for a, b in pairs:
        n = min(len(B[a]["Step"]), len(B[b]["Step"]), 662)
        print(f"{a}-{b} (windows 1..{n})")
        for c in COLS:
            r = rel(B[a][c][:n], B[b][c][:n])
            print(f"   {c:16s} first >0: {first_over(r, 0.0)}  >1e-9: {first_over(r, 1e-9)}  >1e-6: {first_over(r, 1e-6)}"
                  f"  >1e-5: {first_over(r, 1e-5)}  >1e-4: {first_over(r, 1e-4)}")
    print("\n== windows 1-100: mean rel diff in 10-window blocks")
    for c in ["Tip Disp Y [m]", "Thrust [N]"]:
        for a, b in [("A", "B"), ("B", "C"), ("B", "D")]:
            r = rel(B[a][c][:100], B[b][c][:100])
            print(f"  {c:15s} {a}-{b}: " + " ".join(f"{r[i:i+10].mean():+.1e}" for i in range(0, 100, 10)))
    I = {k: iters(k) for k in RUNS}
    print("\n== precice-Solid-iterations.log: iterations per window")
    for a, b in pairs:
        n = min(len(I[a]), len(I[b]), 662)
        da = I[a][:n, 1] - I[b][:n, 1]
        nd = int((da != 0).sum())
        w1 = int(np.where(da != 0)[0][0]) + 1 if nd else None
        print(f"  {a} vs {b}: windows 1..{n}: n differing = {nd}, first differing window = {w1}; "
              f"mean its {a}={I[a][:n,1].mean():.4f} {b}={I[b][:n,1].mean():.4f}")
    w = slice(0, 100)
    print("  windows 1-100 iteration counts A:", " ".join(str(int(x)) for x in I["A"][w, 1]))
    print("  windows 1-100 iteration counts B:", " ".join(str(int(x)) for x in I["B"][w, 1]))
    d = I["A"][:100, 2] - I["B"][:100, 2]
    print("  windows 1-100 QN columns A vs B first differing window:", int(np.where(d != 0)[0][0]) + 1 if (d != 0).any() else None)
    Cn = {k: conv(k) for k in RUNS}
    print("\n== precice-Solid-convergence.log: first (window, iteration) where the residuals differ")
    for a, b in pairs:
        for tol in (0.0, 1e-6):
            first = None
            for wdw in range(1, 663):
                la, lb = Cn[a].get(wdw), Cn[b].get(wdw)
                if la is None or lb is None:
                    break
                for x, y in zip(la, lb):
                    for u, v in ((x[1], y[1]), (x[2], y[2])):
                        if abs(u - v) > tol * max(abs(v), 1e-300):
                            first = (wdw, x[0], u, v)
                            break
                    if first:
                        break
                if not first and len(la) != len(lb):
                    first = (wdw, "n_its", len(la), len(lb))
                if first:
                    break
            print(f"  {a} vs {b}: first residual diff > {tol:g} rel at (window, iteration, vA, vB) = {first}")
    F = {k: fluid(k) for k in RUNS}
    print("\n== fluid.log coupling iter lines, key = (window0, iteration): first difference")
    for a, b in pairs:
        keys = sorted(k for k in set(F[a]) & set(F[b]) if k[0] <= 662)
        print(f"  {a} vs {b} ({len(keys)} common iterations):")
        for j, nm in enumerate(["max_disp", "||F||", "dF_iter"]):
            for tol in (0.0, 1e-9, 1e-6):
                ff = None
                for kk in keys:
                    u, v = F[a][kk][j], F[b][kk][j]
                    if abs(u - v) > tol * max(abs(v), 1e-300):
                        ff = (kk, u, v)
                        break
                print(f"     {nm:9s} tol {tol:g}: {ff}")


if __name__ == "__main__":
    sys.exit(main())
