"""Our coupled runs of IEA Wind Task 47 case V2.2 against OpenFAST and the published codes, read as logs/task47/PRESET.md fixes it.

    python tools/task47_read.py N20_RUN N30_RUN      -> logs/task47/result.json
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "logs/task47"
STATIONS = (60, 70, 80, 90, 100, 110)
of = json.load(open(OUT / "openfast.json"))["cases"]
gate = json.load(open(OUT / "gate.json"))
published = json.load(open(OUT / "digitised.json"))["stations"]
result = {}
for name, run in zip(("n20", "n30"), sys.argv[1:3], strict=True):
    results = Path(run) / "bem_fsi_results"
    rigid = json.load(open(OUT / f"rigid_{name}.json"))
    turn = 60 / 5.33
    with open(results / "bem_report.csv") as fh:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]
    last = [r for r in rows if r["Time [s]"] > rows[-1]["Time [s]"] - turn]
    mean = lambda k: float(np.mean([r[k] for r in last]))  # noqa: E731
    twists = []
    for d in results.iterdir():
        if d.is_dir() and float(d.name) > rows[-1]["Time [s]"] - turn and (d / "bem_sectional.csv").exists():
            twists.append(np.genfromtxt(d / "bem_sectional.csv", delimiter=",", skip_header=1)[:, 3])
    twist = np.array(rigid["twist_ref_deg"]) - np.mean(twists, axis=0)  # nose-down negative, as the report and openfast.json (rigid minus flexible blade angle)
    r = np.array(rigid["r_m"])
    result[name] = {
        "sections_averaged": len(twists),
        "twist_variation_deg": float(np.ptp(twists, axis=0).max()),
        "flap_m": mean("Tip Disp Y [m]"),
        "edge_m": mean("Tip Disp X [m]"),
        "thrust_change_pct": 100 * (mean("Thrust [N]") / rigid["thrust_N"] - 1),
        "power_change_pct": 100 * (mean("Power [W]") / rigid["power_W"] - 1),
        "thrust_rigid_N": rigid["thrust_N"], "power_rigid_W": rigid["power_W"],
        "r_m": r.tolist(), "twist_deg": twist.tolist(),
        "stations": {str(s): float(np.interp(s, r, twist)) for s in STATIONS},
    }
flex = of["flex"]
print("quantity            N20      N30     OpenFAST")
for key, ref in (("flap_m", flex["flap"]), ("edge_m", flex["edge"]), ("thrust_change_pct", flex["thrust_change_pct"]), ("power_change_pct", flex["power_change_pct"])):
    print(f"{key:18s} {result['n20'][key]:+8.3f} {result['n30'][key]:+8.3f} {ref:+8.3f}")
print("r [m]   N20     N30    OpenFAST(ours) | published flexible: smallest, largest, all")
for s in STATIONS:
    values = sorted(v[0] for v in published[str(s)] if v[0] < -0.05)
    o = next(q[1] for q in gate["deg"] if q[0] == s)
    a, b = (result[k]["stations"][str(s)] for k in ("n20", "n30"))
    lo, hi = values[-1], values[0]
    cls = lambda t: "WRONG SIGN" if t > 0 else "INSIDE" if hi - 0.01 <= t <= lo + 0.01 else "OUTSIDE"  # noqa: E731
    result.setdefault("classes", {})[str(s)] = [cls(a), cls(b), lo, hi]
    print(f"{s:4d} {a:+7.3f} {b:+7.3f} {o:+7.3f} | {lo:+.3f} {hi:+.3f} | {cls(a)}, {cls(b)} | {values}")
json.dump(result, open(OUT / "result.json", "w"), indent=1)
