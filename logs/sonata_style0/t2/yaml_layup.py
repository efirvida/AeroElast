"""sonata-style0-adoption T2 part B (record, read-only): the yaml layup at the stations of the mid-span test: per layer thickness and arc anchors at eta, and the thickness grid
points between eta 0.45 and 0.65.  scripts/aeroenv.sh python logs/sonata_style0/t2/yaml_layup.py"""
from pathlib import Path

import numpy as np
import yaml

REPO = Path(__file__).resolve().parents[3]
y = yaml.safe_load((REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml").read_text())
st = y["components"]["blade"]["structure"]
anchors = {a["name"]: a for a in st["anchors"]} if isinstance(st["anchors"], list) else st["anchors"]
anchors.update({a["name"]: a for w in st["webs"] for a in w.get("anchors", [])})
ETAS = [0.45, 0.50, 0.55, 0.555, 0.60, 0.65]


def val(spec, eta, handle=None):
    if "grid" in spec:
        return float(np.interp(eta, spec["grid"], spec["values"]))
    a = spec["anchor"]
    return val(anchors[a["name"]][a["handle"]], eta)


mats = {m["name"]: m for m in y["materials"]}
print("materials density:", {n: m.get("rho") for n, m in mats.items()})
print("\nper layer: thickness t [mm] (and start_nd_arc, end_nd_arc) at the stations")
print(f"{'layer':26s} {'material':14s} " + " ".join(f"{e:>24g}" for e in ETAS))
for L in st["layers"]:
    row = []
    for e in ETAS:
        t = val(L["thickness"], e)
        row.append(f"{t * 1e3:7.2f} {val(L['start_nd_arc'], e):5.3f}-{val(L['end_nd_arc'], e):5.3f}" if t > 1e-9 else f"{'-':>24s}")
    print(f"{L['name']:26s} {L['material']:14s} " + " ".join(f"{r:>24s}" for r in row))
print("\ngrid points of each thickness grid inside 0.45 <= eta <= 0.65 (eta: t [mm]); layers whose thickness is a constant are shown as 'constant'; the grid spacing is 1/49 = 0.0204 for all:")
for L in st["layers"]:
    s = L["thickness"]
    g, v = np.asarray(s["grid"], float), np.asarray(s["values"], float)
    sel = (g >= 0.45) & (g <= 0.65)
    if not sel.any():
        print(f"{L['name']:26s} no grid point in 0.45-0.65 (grid of {len(g)} points, linear between {g[g < 0.45].max():.3f} and {g[g > 0.65].min():.3f}: {np.interp(0.45, g, v) * 1e3:.2f} -> {np.interp(0.65, g, v) * 1e3:.2f} mm)")
    elif np.ptp(v[sel]) < 1e-12:
        print(f"{L['name']:26s} constant {v[sel][0] * 1e3:.2f} mm")
    else:
        print(f"{L['name']:26s} " + " ".join(f"{a:.4f}:{b * 1e3:.2f}" for a, b in zip(g[sel], v[sel], strict=True)))
print("\nwebs:")
for w in st["webs"]:
    print(w["name"], {e: (round(val(w["start_nd_arc"], e), 4), round(val(w["end_nd_arc"], e), 4)) for e in ETAS})
