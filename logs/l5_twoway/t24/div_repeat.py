"""L5 T24 divergence diagnostic, step 6: replicate runs of the A configuration (read only).
usage: div_repeat.py <run dir> [<run dir> ...]   (run dirs under $SCRATCH/l5_twoway, e.g. t24diag/n20_sv_Arep1-11779809)
For each replicate and for A, B, C, D over the windows both runs reached (<= 500): relative tip-Y / thrust
difference to B (block means: windows 51-100, 101-200, 201-300, 301-400, 401-500), iteration counts of
windows 22-30 (the key-true glitch) and the windows >= 9 iterations."""
import csv, os, sys
import numpy as np
R = os.path.join(os.environ["SCRATCH"], "l5_twoway")
RUNS = {"A": "t20/n20_sv_on-11778983", "B": "t24/n20_sv_kgu0-11779467", "C": "t24/n20_sv_kgu0_repeat-11779716", "D": "t24/n20_sv_kgu1_t22snap-11779762"}
for i, d in enumerate(sys.argv[1:], 1):
    RUNS[f"R{i}"] = d
def bem(p):
    with open(os.path.join(R, p, "bem_fsi_results", "bem_report.csv")) as f:
        rd = csv.reader(f); h = next(rd); a = np.array([[float(x) for x in r] for r in rd])
    return {c: a[:, i] for i, c in enumerate(h)}
def its(p):
    out = {}
    with open(os.path.join(R, p, "precice-Solid-iterations.log")) as f:
        next(f)
        for ln in f:
            q = ln.split()
            if len(q) >= 3: out[int(q[0])] = int(q[2])
    return out
Bm = {k: bem(p) for k, p in RUNS.items()}
n = min(len(Bm[k]["Step"]) for k in RUNS); n = min(n, 500)
print(f"common windows: {n}")
blocks = [(51, 100), (101, 200), (201, 300), (301, 400), (401, 500)]
blocks = [b for b in blocks if b[1] <= n] + ([(max(401, 0), n)] if n % 100 and n > 400 else [])
for col in ("Tip Disp Y [m]", "Thrust [N]"):
    print(f"\n{col}: mean relative difference to B (run - B) per block")
    print("run   " + " ".join(f"w{a}-{b}".rjust(11) for a, b in blocks))
    for k in RUNS:
        x, y = Bm[k][col][:n], Bm["B"][col][:n]
        print(f"{k:4s}  " + " ".join(f"{((x[a-1:b]-y[a-1:b])/np.abs(y[a-1:b])).mean():+11.2e}" for a, b in blocks))
print("\niteration counts, windows 20-30:")
I = {k: its(p) for k, p in RUNS.items()}
for k in RUNS:
    print(f"{k:4s}  " + " ".join(str(I[k].get(w, '-')) for w in range(20, 31)) + f"   windows>=9 its (21..{n}): " + " ".join(f"{w}({c})" for w, c in sorted(I[k].items()) if 21 <= w <= n and c >= 9))
