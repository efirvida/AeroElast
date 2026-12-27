"""L5 T24 divergence diagnostic, hypotheses 2/3: first-window fingerprints (read only).
Compares row 1..3 of results/rotor_performance.csv and results/structural_report.csv (all numeric columns:
inertial torque, aero torque, thrust, max displacement, max velocity/acceleration, applied force, ...) of A, B, C, D."""
import csv, os
import numpy as np
R = os.path.join(os.environ["SCRATCH"], "l5_twoway")
RUNS = {"A": "t20/n20_sv_on-11778983", "B": "t24/n20_sv_kgu0-11779467", "C": "t24/n20_sv_kgu0_repeat-11779716", "D": "t24/n20_sv_kgu1_t22snap-11779762"}
for fn in ("rotor_performance.csv", "structural_report.csv"):
    T = {}
    for k in RUNS:
        with open(os.path.join(R, RUNS[k], "results", fn)) as f:
            rd = csv.reader(f); h = next(rd); rows = [r for r in rd][:3]
        T[k] = (h, rows)
    h = T["B"][0]
    num = [j for j, c in enumerate(h) if all(_isnum(r[j]) for r in T["B"][1]) ] if False else None
    cols = []
    for j, c in enumerate(h):
        try:
            [float(r[j]) for r in T["B"][1]]; cols.append(j)
        except ValueError:
            pass
    print(f"== {fn}: {len(cols)} numeric columns, rows 1-3 (windows 1-3); max |rel diff| over rows and columns")
    for a, b in (("A", "B"), ("B", "C"), ("B", "D"), ("A", "D")):
        worst = []
        for j in cols:
            x = np.array([float(r[j]) for r in T[a][1]]); y = np.array([float(r[j]) for r in T[b][1]])
            rel = np.abs(x - y) / np.maximum(np.abs(y), 1e-300)
            rel[(x == y)] = 0
            worst.append((rel.max(), h[j]))
        worst.sort(reverse=True)
        print(f"  {a}-{b}: max {worst[0][0]:.2e} ({worst[0][1]}); top3 " + "; ".join(f"{n}={v:.1e}" for v, n in worst[:3]))
    if fn == "rotor_performance.csv":
        for c in ("Inertial Torque [Nm]", "Non-Aero Torque [Nm]", "Total Torque [Nm]"):
            if c in h:
                j = h.index(c)
                print(f"  row1 {c}: " + "  ".join(f"{k}={T[k][1][0][j]}" for k in RUNS))
