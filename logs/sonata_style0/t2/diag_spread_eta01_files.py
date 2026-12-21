"""sonata-style0-adoption T2 post-hoc (verifier defect A2, record, read-only): per-diagonal relative spread of station eta 0.1 over the 19 style-0 mesh-400 files (T84 stored, T1 gate_a / diag / diag2, T2 replicates 1-3)
with the function of tools/sonata_style0_t2.py.   scripts/aeroenv.sh python logs/sonata_style0/t2/diag_spread_eta01_files.py > logs/sonata_style0/t2/diag_spread_eta01_files.out"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import sonata_style0_t2 as S  # noqa: E402
import twist_p1 as tp  # noqa: E402

T1 = REPO / "logs/sonata_style0/t1"
F = "eta_0.100000/IEA-15-240-RWT_BeamDyn_Blade.dat"
SRC = {"T84_stored": REPO / "logs/l5_twoway/t84/sonata_style0" / F, "gate_a": T1 / "gate_a" / F}
SRC.update({k: T1 / "diag" / k / F for k in ("a1", "a2", "a3", "b", "c")})
SRC.update({k: T1 / "diag2" / k / F for k in ("p1", "p2", "p3", "h1", "h2", "h3", "t1", "t2", "t3")})
SRC.update({f"T2_r{j}": S.T2 / "base" / f"r{j}" / F for j in (1, 2, 3)})
reps = {}
for name, p in SRC.items():
    _, k, m = tp.parse_blade(p)
    reps[name] = {0.1: (k[0], m[0])}
for label, sel in (("all 19 style-0 files", list(SRC)), ("T2 replicates 1-3", ["T2_r1", "T2_r2", "T2_r3"])):
    r = S.diag_spread({n: reps[n] for n in sel}, [0.1])["0.100000"]
    print(f"eta 0.1, {label}: per-diagonal relative spread (max pairwise) and the 1e-3 normalised bound expressed in that diagonal")
    for q in S.QUANTITIES:
        print(f"  {q}: spread {r[q]['spread']:.2e}   1e-3 normalised = {r[q]['bound_as_relative']:.2%} of {q}")
