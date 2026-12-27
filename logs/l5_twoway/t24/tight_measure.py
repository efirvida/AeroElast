"""L5 T24 option C (L75): tight-convergence runs against the L73 replicates, read only.
usage: scripts/aeroenv.sh python -I logs/l5_twoway/t24/tight_measure.py
Same definition as div_repeat.py: relative tip-Y difference (run - ref)/|ref| per window, block mean over windows a..b, ref = 11779467 (B).
Only the first 500 windows (5 s) of every run are used (A and B are 60 s runs). Also pairwise offsets, iterations per window
(precice-Solid-iterations.log), non-converged windows (Convergence column 0 / Iterations 30), K_G rebuilds (solid.log), health."""
import csv, os, re, subprocess
import numpy as np
R = os.path.join(os.environ["SCRATCH"], "l5_twoway")
N = 500
# name: (dir, job, key, limit, snapshot)
RUNS = {
    "B ref":  ("t24/n20_sv_kgu0-11779467", 11779467, False, "1e-4", "T22"),
    "C":      ("t24/n20_sv_kgu0_repeat-11779716", 11779716, False, "1e-4", "T22"),
    "Frep3":  ("t24diag/n20_sv_Frep3-11780169", 11780169, False, "1e-4", "T22"),
    "Frep4":  ("t24diag/n20_sv_Frep4-11780170", 11780170, False, "1e-4", "T22"),
    "Ftight1": ("t24diag/n20_sv_Ftight1-11780168", 11780168, False, "1e-6", "T22"),
    "D":      ("t24/n20_sv_kgu1_t22snap-11779762", 11779762, True, "1e-4", "T22"),
    "R3":     ("t24diag/n20_sv_kgu1_Drep1-11779832", 11779832, True, "1e-4", "T22"),
    "R4":     ("t24diag/n20_sv_kgu1_Drep2-11779833", 11779833, True, "1e-4", "T22"),
    "R1":     ("t24diag/n20_sv_Arep1-11779809", 11779809, True, "1e-4", "T20"),
    "R2":     ("t24diag/n20_sv_Arep2-11779810", 11779810, True, "1e-4", "T20"),
    "A":      ("t20/n20_sv_on-11778983", 11778983, True, "1e-4", "T20"),
    "Ttight1": ("t24diag/n20_sv_Ttight1-11780166", 11780166, True, "1e-6", "T22"),
    "Ttight2": ("t24diag/n20_sv_Ttight2-11780167", 11780167, True, "1e-6", "T22"),
}
BLOCKS = [(101, 200), (201, 300), (301, 400), (401, 500)]

def cfg(p):
    x = open(os.path.join(R, p, "case/precice-config.xml")).read()
    lim = sorted(set(re.findall(r'relative-convergence-measure limit="([^"]+)"', x)))
    mx = re.findall(r'<max-iterations value="(\d+)"', x)
    y = open(os.path.join(R, p, "case/solid.yaml")).read()
    key = re.findall(r"kg_use_deformed_coords:\s*(\w+)", y)
    return lim, mx, key

def bem(p):
    with open(os.path.join(R, p, "bem_fsi_results", "bem_report.csv")) as f:
        rd = csv.reader(f); h = next(rd); a = np.array([[float(x) for x in r] for r in rd])
    return {c: a[:, i] for i, c in enumerate(h)}, a

def its(p):
    rows = {}
    with open(os.path.join(R, p, "precice-Solid-iterations.log")) as f:
        next(f)
        for ln in f:
            q = ln.split()
            if len(q) >= 4: rows[int(q[0])] = (int(q[2]), int(q[3]))   # iterations, convergence flag
    return rows

def kg(p):
    steps, nan = [], 0
    with open(os.path.join(R, p, "solid.log"), errors="replace") as f:
        for ln in f:
            m = re.search(r"K_G rebuilt at step (\d+)", ln)
            if m: steps.append(int(m.group(1)))
            if re.search(r"\bnan\b|\binf\b|NaN", ln, re.I): nan += 1
    return steps, nan

def wall(job):
    o = subprocess.run(["sacct", "-j", str(job), "-X", "-n", "-o", "State,Elapsed"], capture_output=True, text=True).stdout.split()
    return " ".join(o[:2]) if o else "?"

D, A_, I, K, W = {}, {}, {}, {}, {}
for k, (p, job, key, lim, snap) in RUNS.items():
    l, mx, ky = cfg(p)
    assert l == [lim] and ky == [str(key).lower()] and mx == ["30"], (k, l, mx, ky)   # stated limit / key / max-iterations confirmed
    D[k], A_[k] = bem(p); I[k] = its(p); K[k] = kg(p); W[k] = wall(job)
    assert len(D[k]["Step"]) >= N, (k, len(D[k]["Step"]))
print("config check (limit, key, max-iterations 30) passed for", len(RUNS), "runs\n")

def off(x, y, col, a, b):
    u, v = D[x][col][:N], D[y][col][:N]
    return float(((u[a-1:b] - v[a-1:b]) / np.abs(v[a-1:b])).mean())

for col in ("Tip Disp Y [m]", "Thrust [N]", "Torque [N.m]"):
    print(f"{col}: block-mean relative difference to B (run - B)")
    print("run      key  limit  " + " ".join(f"w{a}-{b}".rjust(10) for a, b in BLOCKS))
    for k, (p, job, key, lim, snap) in RUNS.items():
        print(f"{k:8s} {str(key)[0]:>3s}  {lim:>5s}  " + " ".join(f"{off(k, 'B ref', col, a, b):+10.2e}" for a, b in BLOCKS))
    print()

print("pairwise tip-Y offset w301-400 (row - col), relative to col:")
names = [k for k in RUNS]
print(" " * 8 + " ".join(f"{n:>8s}" for n in names))
for x in names:
    print(f"{x:8s}" + " ".join(f"{off(x, y, 'Tip Disp Y [m]', 301, 400):+8.1e}" if x != y else "       0" for y in names))
print()

print("iterations per window, windows 15-40 (| = convergence flag 0)")
for k in RUNS:
    print(f"{k:8s} " + " ".join(f"{I[k][w][0]}{'|' if I[k][w][1] == 0 else ''}" for w in range(15, 41)))
print()
print("run       key limit  w22 w23 w24  max(w15-40)@  max(1-500)@        >=9 windows (1-500)                    nonconv/it=30   mean its(1-500)  sum its  K_G rebuilds(steps)  nan-cells nan-lines wall")
for k, (p, job, key, lim, snap) in RUNS.items():
    it = {w: I[k][w] for w in range(1, N + 1)}
    a = np.array([it[w][0] for w in range(1, N + 1)])
    m1 = max(range(15, 41), key=lambda w: it[w][0]); m2 = int(np.argmax(a)) + 1
    big = [f"{w}({it[w][0]})" for w in range(1, N + 1) if it[w][0] >= 9]
    nc = [w for w in range(1, N + 1) if it[w][1] == 0 or it[w][0] >= 30]
    ks = [s for s in K[k][0] if s <= N]; kall = K[k][0]
    nanc = int((~np.isfinite(D[k][next(iter(D[k]))][:N])).sum()) if False else int(sum((~np.isfinite(v[:N])).sum() for v in D[k].values()))
    print(f"{k:8s} {str(key)[0]:>3s} {lim:>5s}  {it[22][0]:3d} {it[23][0]:3d} {it[24][0]:3d}  {it[m1][0]:2d}@{m1:<3d}      {a.max():2d}@{m2:<4d}      {' '.join(big)}"
          f"   {nc}   {a.mean():.3f}  {a.sum()}  {len(ks)}{ks}{'(run total ' + str(len(kall)) + ': ' + str(kall) + ')' if kall != ks else ''}  {nanc}  {K[k][1]}  {W[k]}")
print()
print("last window (500) per run: t, Max Disp, tip Y, thrust")
for k in RUNS:
    d = D[k]; print(f"{k:8s} t={d['Time [s]'][N-1]:.3f} maxU={d['Max Disp [m]'][N-1]:.5f} tipY={d['Tip Disp Y [m]'][N-1]:.5f} T={d['Thrust [N]'][N-1]:.6e}")

# group statistics, w301-400 tip Y vs B
def grp(names, ref="B ref", a=301, b=400):
    v = np.array([off(n, ref, "Tip Disp Y [m]", a, b) for n in names]); return v
print("\ngroup statistics, tip-Y offset to B (w301-400):")
for lab, g in (("key false 1e-4 (C, Frep3, Frep4; B itself = 0 excluded)", ["C", "Frep3", "Frep4"]),
               ("key false 1e-4 incl. B as 0 (n=4)", ["B ref", "C", "Frep3", "Frep4"]),
               ("key true 1e-4 (D, R3, R4, R1, R2, A; n=6)", ["D", "R3", "R4", "R1", "R2", "A"]),
               ("key true 1e-6 (Ttight1, Ttight2)", ["Ttight1", "Ttight2"])):
    v = grp(g); print(f"{lab}: values {np.array2string(v, precision=2)} mean {v.mean():+.2e} sd {v.std(ddof=1) if len(v) > 1 else float('nan'):.2e} range {v.min():+.2e}..{v.max():+.2e}")
# pairwise spread within the key-false 1e-4 family (reference independent)
fm = ["B ref", "C", "Frep3", "Frep4"]
pp = [abs(off(x, y, "Tip Disp Y [m]", 301, 400)) for i, x in enumerate(fm) for y in fm[i+1:]]
print("key-false 1e-4 pairwise |offset| w301-400 (6 pairs): max %.2e mean %.2e" % (max(pp), np.mean(pp)))
for lim, g in (("1e-4 key false (4 runs)", fm),):
    for a, b in BLOCKS:
        v = np.array([off(n, "B ref", "Tip Disp Y [m]", a, b) for n in g]); print(f"  w{a}-{b}: max |offset to B| over C, Frep3, Frep4 = {abs(v).max():.2e}")
print("Ftight1 (1e-6, key false) vs each 1e-4 key-false run, tip Y w301-400 (Ftight1 - run):",
      {n: f"{off('Ftight1', n, 'Tip Disp Y [m]', 301, 400):+.2e}" for n in fm})
print("Ttight1 - Ftight1 / Ttight2 - Ftight1 / Ttight1 - Ttight2 (w301-400):",
      f"{off('Ttight1','Ftight1','Tip Disp Y [m]',301,400):+.2e} {off('Ttight2','Ftight1','Tip Disp Y [m]',301,400):+.2e} {off('Ttight1','Ttight2','Tip Disp Y [m]',301,400):+.2e}")
