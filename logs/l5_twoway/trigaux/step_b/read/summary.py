"""T118 read: prints what rows.json / verdicts.json hold, plus the outboard ring-twist profile. No new definition, no verdict."""
import json, os, sys
from pathlib import Path
import numpy as np
D = Path(__file__).resolve().parent
v = json.loads((D / "verdicts.json").read_text())["rows"]
for r, x in v.items():
    for w in ("vs_0R_n20", "vs_0R_n30", "vs_paper_n20", "vs_paper_n30"): print(r, w, {k: (round(z, 5) if isinstance(z, float) else z) for k, z in x[w].items()})
DIM = {"TG4": -8.703332939910691, "TG5": -1.1112532732531544}
N1 = {"TG4": -9.649768631992995, "TG5": -2.136392915940055}
for n in (20, 30):
    d = json.loads((D / f"n{n}/rows.json").read_text()); r = d["rows"]
    print("== N", n, "axial tip", d["tip_axial_m"], "area", r["area"], "power identity", d["recorded_no_pre_set_limit"])
    print({k: r[k]["value"] for k in v})
    for k in ("TG3", "TG4", "TG5", "TG6", "TG7"): print(k, r[k]["diagnostic"])
    for k in DIM: print(k, "gap dim", r[k]["diagnostic"]["dimensional"] - DIM[k], "gap area term", r[k]["diagnostic"]["area_term"] - (N1[k] - DIM[k]), "0R area term", N1[k] - DIM[k])
    print(json.dumps(d["gates"], default=str)[:2500])
    rig = json.loads((D.parent / f"rigid_n{n}.json").read_text())["record"]
    import csv
    rad = np.array(rig["r_m"])
    sys.path.insert(0, str(D.parents[4] / "tools"))
    import l5tw_t118_read as T
    tw = T.twist_rows(Path(d["run"]), {"record": rig}, T.T_END, T.T_REV)
    print("ring twist outboard r, deg:", " ".join(f"{a:.2f}:{b:.3f}" for a, b in zip(rad[-14:], tw["profile"][-14:])), "n windows", tw["n_windows"])
