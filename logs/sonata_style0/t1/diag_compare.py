"""sonata-style0-adoption T1 diagnosis (README.md section 5): pairwise max |dK| / max |K|, max |dM| / max |M| of the station-0.1 files of the diagnosis runs, the gate run and T84's store.

    scripts/aeroenv.sh python logs/sonata_style0/t1/diag_compare.py > logs/sonata_style0/t1/diag_compare.out
"""
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import twist_p1 as tp  # noqa: E402

T = REPO / "logs/sonata_style0/t1"
F = "eta_0.100000/IEA-15-240-RWT_BeamDyn_Blade.dat"
SRC = {"T84_stored": REPO / "logs/l5_twoway/t84/sonata_style0" / F, "gate_a": T / "gate_a" / F, **{k: T / "diag" / k / F for k in ("a1", "a2", "a3", "b", "c")}}
KM = {k: tp.parse_blade(p)[1:] for k, p in SRC.items() if p.exists()}
print("present:", sorted(KM), " missing:", sorted(set(SRC) - set(KM)))
rel = lambda a, b: float(np.abs(a - b).max() / np.abs(b).max())  # noqa: E731
print("%-22s %12s %12s" % ("pair", "K", "M"))
for a, b in combinations(sorted(KM), 2):
    print("%-22s %12.3e %12.3e" % (f"{a} vs {b}", rel(KM[a][0], KM[b][0]), rel(KM[a][1], KM[b][1])))
