"""L5 T24: the K_G(u) run rebuilt K_G once after step 1 (step 663); before it the two runs apply the same K_G (def_ratio 4.8e-8 at step 1), so bem_report.csv must agree window by window until step 663.
Reports the largest relative difference of each column over windows 1..662 and the first window with relative difference > 1e-9 of Tip Disp Y.
   python -I logs/l5_twoway/t24/early_identity.py <run kgu_true> <run kgu_false>"""
import csv, sys
from pathlib import Path
import numpy as np
def load(r):
    with open(Path(r) / "bem_fsi_results" / "bem_report.csv") as fh:
        rd = csv.reader(fh); h = next(rd); return h, np.array([[float(x) for x in row] for row in rd])
h, a = load(sys.argv[1]); _, b = load(sys.argv[2])
sc = np.abs(a).max(axis=0) + 1e-300
for cut in (662, 663, 664, 700, 800, 1000, 3000, 6000):
    d = np.abs(a[:cut] - b[:cut]).max(axis=0) / sc
    print(f"windows 1..{cut}: max |diff|/max|col| over columns (without Time/Step):", f"{d[2:].max():.3e}", "worst:", h[2 + int(d[2:].argmax())])
y = h.index("Tip Disp Y [m]"); rel = np.abs(a[:, y] - b[:, y]) / np.abs(a[:, y]).max()
idx = np.where(rel > 1e-9)[0]; print("first window with |dY|/max|Y| > 1e-9:", int(a[idx[0], 1]) if len(idx) else None, "t =", a[idx[0], 0] if len(idx) else None)
