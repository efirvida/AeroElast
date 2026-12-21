"""sonata-style0-adoption T2 (record, read-only): the outcomes of station eta 0.1 style 0 mesh 400 of T2's replicates beside T1's 16 files and T84's stored file, clustered at 1e-9 (the T1 rule).

    scripts/aeroenv.sh python logs/sonata_style0/t2/eta01_clusters.py > logs/sonata_style0/t2/eta01_clusters.out
"""
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import twist_p1 as tp  # noqa: E402

T1 = REPO / "logs/sonata_style0/t1"
T2 = REPO / "logs/sonata_style0/t2"
F = "eta_0.100000/IEA-15-240-RWT_BeamDyn_Blade.dat"
SRC = {"T84_stored": REPO / "logs/l5_twoway/t84/sonata_style0" / F, "gate_a": T1 / "gate_a" / F}
SRC.update({k: T1 / "diag" / k / F for k in ("a1", "a2", "a3", "b", "c")})
SRC.update({k: T1 / "diag2" / k / F for k in ("p1", "p2", "p3", "h1", "h2", "h3", "t1", "t2", "t3")})
SRC.update({f"T2_r{j}": T2 / "base" / f"r{j}" / F for j in (1, 2, 3)})
KM = {k: tp.parse_blade(p)[1:] for k, p in SRC.items()}


def rel(a, b):
    return float(np.abs(a - b).max() / np.abs(b).max())


def dist(a, b):
    return max(max(rel(KM[a][i][0], KM[b][i][0]), rel(KM[b][i][0], KM[a][i][0])) for i in (0, 1))


names = list(SRC)
clusters = []
for n in names:
    for c in clusters:
        if dist(n, c[0]) <= 1e-9:
            c.append(n)
            break
    else:
        clusters.append([n])
print(f"{len(names)} style-0 station-0.1 files (mesh 400): T84 stored, T1 gate_a, T1 diag a1-a3 b c, T1 diag2 p/h/t 1-3, T2 replicates 1-3; clusters at <= 1e-9 (K and M, symmetric metric, first member = representative):")
for c in clusters:
    print("  ", c)
agree = sum(dist(a, b) <= 1e-9 for i, a in enumerate(names) for b in names[i + 1:])
print(f"pairs agreeing at <= 1e-9: {agree} of {len(names) * (len(names) - 1) // 2}")
reps = [c[0] for c in clusters]
print("distances between representatives (max of K, M):")
print(" " * 12 + " ".join(f"{r:>10s}" for r in reps))
for a in reps:
    print(f"{a:12s}" + " ".join(f"{dist(a, b):10.2e}" for b in reps))
print("\nT2 replicates, station 0.1, pairwise (K, M):")
for a, b in (("T2_r1", "T2_r2"), ("T2_r1", "T2_r3"), ("T2_r2", "T2_r3"), ("T2_r1", "T84_stored"), ("T2_r2", "T84_stored"), ("T2_r3", "T84_stored")):
    print(f"  {a} vs {b}: K {max(rel(KM[a][0][0], KM[b][0][0]), rel(KM[b][0][0], KM[a][0][0])):.3e}  M {max(rel(KM[a][1][0], KM[b][1][0]), rel(KM[b][1][0], KM[a][1][0])):.3e}")
