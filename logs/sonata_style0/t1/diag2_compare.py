"""sonata-style0-adoption T1 diag2 (README.md section 6): group-wise agreement of the station-0.1 files of the pinned runs, by the rule fixed before the job.

    scripts/aeroenv.sh python logs/sonata_style0/t1/diag2_compare.py > logs/sonata_style0/t1/diag2_compare.out
"""
import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import twist_p1 as tp  # noqa: E402

TOL = 1e-9  # README.md section 3, not changed
T = REPO / "logs/sonata_style0/t1"
F = "eta_0.100000/IEA-15-240-RWT_BeamDyn_Blade.dat"
GROUPS = {"P (hash seed + thread pins)": ["p1", "p2", "p3"], "H (hash seed only)": ["h1", "h2", "h3"], "T (thread pins only)": ["t1", "t2", "t3"]}
REF = {"T84_stored": REPO / "logs/l5_twoway/t84/sonata_style0" / F, "gate_a": T / "gate_a" / F, **{k: T / "diag" / k / F for k in ("a1", "a2", "a3")}}
SRC = {**REF, **{r: T / "diag2" / r / F for g in GROUPS.values() for r in g}}
KM = {k: tp.parse_blade(p)[1:] for k, p in SRC.items() if p.exists()}
sha = {k: hashlib.sha256(p.read_bytes()).hexdigest()[:12] for k, p in SRC.items() if p.exists()}
print("present:", len(KM), "missing:", sorted(set(SRC) - set(KM)))
rel = lambda a, b: float(np.abs(a - b).max() / np.abs(b).max())  # noqa: E731


def pair(a, b):
    return rel(KM[a][0][0], KM[b][0][0]), rel(KM[a][1][0], KM[b][1][0])


report = {"tolerance": TOL, "groups": {}}
for g, runs in GROUPS.items():
    prs = {f"{a}-{b}": pair(a, b) for a, b in combinations(runs, 2)}
    worst = max(max(v) for v in prs.values())
    byte_equal = len({sha[r] for r in runs}) == 1
    det = worst <= TOL
    report["groups"][g] = {"pairs_K_M": prs, "worst": worst, "byte_identical": byte_equal, "deterministic_at_1e-9": det}
    print(f"{g:30s} worst pair {worst:.3e}  byte-identical {byte_equal}  deterministic(<=1e-9): {det}")
    for k, (a, b) in prs.items():
        print(f"    {k}: K {a:.3e}  M {b:.3e}")
allruns = [r for g in GROUPS.values() for r in g]
print("\nall pairs among the nine pinned runs and the references (K / M):")
for a, b in combinations(allruns + list(REF), 2):
    if a in KM and b in KM:
        k, m = pair(a, b)
        print(f"  {a:10s} {b:10s} {k:11.3e} {m:11.3e}" + ("   <= 1e-9" if max(k, m) <= TOL else ""))
print("\nsha256[:12] of the station files:", sha)
report["sha"] = sha
(T / "diag2_report.json").write_text(json.dumps(report, indent=1) + "\n")
