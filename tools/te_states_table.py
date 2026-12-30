"""Torsional stiffness of the trailing-edge study, every model read the same way: torque over twist rate with all other section forces zero, 1 / (K^-1)_66.

    python tools/te_states_table.py        (needs numpy only; writes logs/te_states/table.json)
"""
import glob
import json
import re

import numpy as np

Z = {0.5: 58.5, 0.6: 70.2, 0.7: 81.9, 0.8: 93.6, 0.9: 105.3}


def free_gj(k):
    k = np.asarray(k, float)
    return float(1.0 / np.linalg.inv(0.5 * (k + k.T))[5, 5])


def beamdyn_k(path):
    rows = [[float(x) for x in line.split()] for line in open(path) if len(line.split()) == 6 and re.match(r"^\s*[-\d]", line)]
    return rows[1:7]  # the first six-column row is the damping


table = {}
for state, name in (("C", "base"), ("A", "noadh")):
    d = json.load(open(f"logs/sonata_style0/t2/products/sonata_style0_{name}_r1.json"))
    for e, k in zip(d["eta"], d["K"], strict=True):
        if round(e, 3) in Z:
            table.setdefault(Z[round(e, 3)], {})[f"sonata_{state}"] = free_gj(k)
            table[Z[round(e, 3)]][f"sonata_{state}_K66"] = k[5][5]
for path in glob.glob("logs/te_states/sonata_B/eta_*/*Blade.dat"):
    e = round(float(re.search(r"eta_([\d.]+)", path).group(1)), 3)
    if e in Z:
        table[Z[e]]["sonata_B"] = free_gj(beamdyn_k(path))
for path in glob.glob("logs/te_states/res/*.json"):
    z, s = re.search(r"z([\d.]+)_(\w+)\.json", path).groups()
    table[float(z)][f"solid_{s}"] = json.load(open(path))["mid_third/area"]["GJ_eff"]
for path in glob.glob("logs/te_states/shell/*_n*.json"):
    d = json.load(open(path))
    z, t = np.array(d["z"]), np.array(d["twist_per_Nm"])
    for z0 in table:
        m = abs(z - z0) <= 3.0
        table[z0][f"shell_{d['state']}_n{d['chord_divisions']:g}"] = float(1.0 / np.polyfit(z[m], t[m], 1)[0])
json.dump(table, open("logs/te_states/table.json", "w"), indent=1, sort_keys=True)
pct = lambda a, b: f"{100 * (a / b - 1):+6.1f}" if a and b else "   -  "  # noqa: E731
print("z      SONATA C   K66/GJ  B/C    A/C    | against SONATA C, %: solid C, solid B, shell N30, glued shell N30 | shell N30 against solid B, glued against C, %")
for z0, r in sorted(table.items()):
    g = r.get
    c = r["sonata_C"]
    print(f"{z0:6.1f} {c:.4e} {r['sonata_C_K66'] / c:.3f}  {r['sonata_B'] / c:.3f}  {r['sonata_A'] / c:.3f} | {pct(g('solid_C'), c)} {pct(g('solid_B'), c)} {pct(g('shell_base_n30'), c)} {pct(g('shell_glue_n30'), c)} | {pct(g('shell_base_n30'), g('solid_B'))} {pct(g('shell_glue_n30'), g('solid_C'))}")
