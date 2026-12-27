"""L5 T24 divergence diagnostic: which channel carries the offset (read only).
For every key-true / key-false run, windows 301-400: mean (run - B) of tip X / Y / Z displacement, thrust, torque, root moment Mb
(absolute and relative to B).  Tip X/Y/Z are the participant-frame components saved in bem_report.csv."""
import csv, os
import numpy as np
R = os.path.join(os.environ["SCRATCH"], "l5_twoway")
RUNS = {"B(kgu0)": "t24/n20_sv_kgu0-11779467", "C(kgu0)": "t24/n20_sv_kgu0_repeat-11779716", "D(kgu1,T22)": "t24/n20_sv_kgu1_t22snap-11779762",
        "A(kgu1,T20)": "t20/n20_sv_on-11778983", "R1(kgu1,T20)": "t24diag/n20_sv_Arep1-11779809", "R2(kgu1,T20)": "t24diag/n20_sv_Arep2-11779810",
        "R3(kgu1,T22)": "t24diag/n20_sv_kgu1_Drep1-11779832", "R4(kgu1,T22)": "t24diag/n20_sv_kgu1_Drep2-11779833"}
COLS = ["Tip Disp X [m]", "Tip Disp Y [m]", "Tip Disp Z [m]", "Thrust [N]", "Torque [N.m]", "Mb [N.m]"]
def bem(p):
    with open(os.path.join(R, p, "bem_fsi_results", "bem_report.csv")) as f:
        rd = csv.reader(f); h = next(rd); a = np.array([[float(x) for x in r] for r in rd])
    return {c: a[:, i] for i, c in enumerate(h)}
B = {k: bem(p) for k, p in RUNS.items()}
ref = B["B(kgu0)"]
sl = slice(300, 400)
print("windows 301-400: run - B, mean absolute (and relative to B); reference means: " + ", ".join(f"{c}={ref[c][sl].mean():.5g}" for c in COLS))
print(f"{'run':14s} " + " ".join(f"{c[:11]:>22s}" for c in COLS))
for k in RUNS:
    print(f"{k:14s} " + " ".join(f"{(B[k][c][sl]-ref[c][sl]).mean():+11.3e} ({(B[k][c][sl]-ref[c][sl]).mean()/abs(ref[c][sl].mean()):+.1e})" for c in COLS))
