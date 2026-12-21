"""sonata-style0-adoption T2 mass probe (record, STORED products only, no SONATA, no yaml integral run): the arithmetic the README reasons from.
    scripts/aeroenv.sh python logs/sonata_style0/t2/massprobe/seen_first.py > logs/sonata_style0/t2/massprobe/seen_first.out
(1) is the 'yaml mass' of l5tw_t84_gate.yaml_mass the deck's mass column?  (2) T79's independent per-material yaml areas and mass against SONATA at the six mesh05 stations (mesh 400);
(3) the style-0-minus-style-2 mass difference: carbon alone (stored areas) against the measured M11 difference, and the whole difference by material; (4) the analytic end wedge of a style-2 layer end."""
import json
import sys
from pathlib import Path

import numpy as np
import yaml

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t84_cap as CAP  # noqa: E402
import l5tw_t84_gate as G  # noqa: E402
import twist_p1 as tp  # noqa: E402

y = yaml.safe_load(G.YAML.read_text()) if hasattr(G, "YAML") else yaml.safe_load((REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml").read_text())
rho = {m["name"]: float(m["rho"]) for m in y["materials"]}
eta, Kd, Md = tp.parse_blade(G.DECK)
ym = G.yaml_mass(y, eta)
print(f"(1) deck M11 / yaml inertia_matrix.mass - 1 over the 26 deck stations: max |.| = {np.abs(Md[:, 0, 0] / ym - 1).max():.1e} (the yaml's mass column IS the deck's mass column)")

t79 = json.loads((REPO / "logs/l5_twoway/t79/clt_stations.json").read_text())
areas = json.loads((REPO / "logs/sonata_style0/t2/mesh05/areas.json").read_text())
print("\n(2) T79 thin-wall yaml integral (variant a; independent of SONATA and of the deck) against the deck and SONATA, mass [kg/m] and per-material area ratio SONATA mesh 400 / T79")
print("eta | deck | T79 | T79/deck | style0/T79 | style2/T79 | per material style 0 / T79: " + " ".join(["CarbonUD", "glass_uni", "glass_triax", "glass_biax", "foam", "Gelcoat"]))
for e in (0.45, 0.5, 0.55, 0.6, 0.65):
    i = t79["etas"].index(e)
    c = t79["clt"][i]["a"]
    ab = c["area_by_name"]
    r0 = areas[f"s0/m400/{e:g}"]
    r2 = areas.get(f"s2/m400/{e:g}")
    row = f"{e:.2f} | {t79['yaml_mass'][i]:.2f} | {c['mass']:.2f} | {c['mass'] / t79['yaml_mass'][i]:.4f} | {r0['M11'] / c['mass']:.4f} | " + ("n/a (style 2 fails at 0.55)" if r2 is None else f"{r2['M11'] / c['mass']:.4f}") + " | "
    row += " ".join(f"{r0['areas'].get(k, 0) / ab[k]:.3f}" for k in ("CarbonUD", "glass_uni", "glass_triax", "glass_biax", "medium_density_foam", "Gelcoat"))
    print(row)
    # variants: spread of the reference's own mass
    v = [t79["clt"][i][k]["mass"] for k in ("a", "a_notrunc", "a_webfull", "a_teopen", "a_teclose", "b")]
    print(f"      T79 mass over its variants a / notrunc / webfull / teopen / teclose / b: {min(v):.2f} .. {max(v):.2f} ({(max(v) / min(v) - 1) * 100:.2f} % wide)")

print("\n(3) style 0 minus style 2 (mesh 400, stored areas): mass difference by material [kg/m] against the measured M11 difference")
for e in (0.45, 0.5, 0.555, 0.6, 0.65):
    r0, r2 = areas[f"s0/m400/{e:g}"], areas[f"s2/m400/{e:g}"]
    by = {k: rho[k] * (r0["areas"].get(k, 0) - r2["areas"].get(k, 0)) for k in rho if k in r0["areas"] or k in r2["areas"]}
    tot = r0["M11"] - r2["M11"]
    st = CAP.station_caps(y, e)
    t = st["caps"][0]["t"]
    wedge = 2 * 0.867 * t * t  # L19 / T84 README: style 2 loses 0.867 t^2 per cap (both ends); two caps
    print(f"{e:g}: measured dM11 {tot:.2f} = " + " ".join(f"{k} {v:+.2f}" for k, v in by.items() if abs(v) > 0.005) + f" | carbon area diff {(r0['areas']['CarbonUD'] - r2['areas']['CarbonUD']):.5f} m2 (analytic 2 x 0.867 t^2 = {wedge:.5f}); carbon mass {by['CarbonUD']:.2f} = {by['CarbonUD'] / tot * 100:.0f} % of dM11")
