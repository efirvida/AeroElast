"""L5 T24 divergence diagnostic, hypothesis 6b: is the A-B tip-Y difference the response to a kick near windows 22-24 (read only).
Prints the absolute tip-Y difference (m) per window for windows 15..45 and the max |d| / mean d per block for A-B, A-D, B-C, B-D;
and the per-window tip-Y differences of the structure (Max Disp) at the glitch."""
import csv, os
import numpy as np
R = os.path.join(os.environ["SCRATCH"], "l5_twoway")
RUNS = {"A": "t20/n20_sv_on-11778983", "B": "t24/n20_sv_kgu0-11779467", "C": "t24/n20_sv_kgu0_repeat-11779716", "D": "t24/n20_sv_kgu1_t22snap-11779762"}
def bem(k):
    with open(os.path.join(R, RUNS[k], "bem_fsi_results", "bem_report.csv")) as f:
        rd = csv.reader(f); h = next(rd); a = np.array([[float(x) for x in r] for r in rd])
    return {c: a[:, i] for i, c in enumerate(h)}
B = {k: bem(k) for k in RUNS}
y = {k: B[k]["Tip Disp Y [m]"][:700] for k in RUNS}
pairs = [("A", "B"), ("A", "D"), ("B", "C"), ("B", "D")]
print("tip-Y difference (first - second) in m at windows 15..45 step 2")
print("window  " + "  ".join(f"{a}-{b:>1}" .rjust(10) for a, b in pairs))
for w in range(15, 46, 2):
    print(f"{w:5d}   " + "  ".join(f"{y[a][w-1]-y[b][w-1]:+10.2e}" for a, b in pairs))
print("\nblocks of 50 windows: [max |d| (m)] / [mean d (m)]")
for i in range(0, 700, 50):
    sl = slice(i, i + 50)
    print(f"w{i+1:4d}-{i+50:4d}  " + "  ".join(f"{a}-{b}: {np.abs(y[a][sl]-y[b][sl]).max():.2e}/{(y[a][sl]-y[b][sl]).mean():+.2e}" for a, b in pairs))
