"""sonata-style0-adoption T2 closing step (record, stored files only): the tables of README.md section 3.   scripts/aeroenv.sh python logs/sonata_style0/t2/screen/analyze.py > logs/sonata_style0/t2/screen/analyze.out

Reads layers_s0/eta_*.json (reader of job 11794912, unchanged), t79_areas.json, massprobe/layers3_s0 (G-1), base/r1 station files (G-2).  Writes gates.json, stations.md, beyond.md, summary.json.
"""
import json
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t84_gate as G  # noqa: E402
import sonata_style0_t2 as S  # noqa: E402
import twist_p1 as tp  # noqa: E402

D = Path(__file__).parent
ETAS = [float(e) for e in tp.parse_blade(G.DECK)[0]]
PROBED = (0.4, 0.45, 0.5, 0.55, 0.6, 0.65)
SCALE, SCALE_INNER_SKIN = 4.0, 6.0  # README section 3 (c)
y = yaml.safe_load(S.YAML.read_text())
rho = {m["name"]: float(m["rho"]) for m in y["materials"]}
t79 = json.loads((D / "t79_areas.json").read_text())["stations"]


def key(e):
    return f"{e:g}"


data = {e: json.loads((D / "layers_s0" / f"eta_{e:.6f}.json").read_text()) for e in ETAS}
status = json.loads((D / "layers_s0" / "status.json").read_text())
print("built:", sum(1 for e in ETAS if e in data), "of", len(ETAS), "failed:", [k for k, v in status["status"].items() if v.startswith("FAILED")])

# ---- gates
g1, g2, g2b = {}, {}, {}
for e in PROBED:
    old = json.loads((REPO / "logs/sonata_style0/t2/massprobe/layers3_s0" / f"eta_{e:.6f}.json").read_text())
    new = data[e]
    worst = 0.0
    assert [L["id"] for L in old["layers"]] == [L["id"] for L in new["layers"]]
    for a, b in zip(old["layers"], new["layers"], strict=True):
        for k in ("cells_area", "region_area"):
            worst = max(worst, abs(b[k] / a[k] - 1.0))
    for m, v in old["total_area_by_material"].items():
        worst = max(worst, abs(new["total_area_by_material"][m] / v - 1.0))
    g1[key(e)] = {"max_rel_diff": worst, "class": S.classify(worst)}
for e in ETAS:
    d = data[e]
    mass = sum(rho[k] * a for k, a in d["total_area_by_material"].items())
    stored = S.load_station_dir(S.T2 / "base/r1", [e])[e][1][0, 0]
    g2[key(e)] = {"rel": mass / stored - 1.0, "class": S.classify(abs(mass / stored - 1.0))}
    g2b[key(e)] = (sum(L["cells_area"] for L in d["layers"]) + sum(v["area"] for v in d["core_cells"].values())) / sum(d["total_area_by_material"].values()) - 1.0
gates = {"G1_vs_job_11794912": g1, "G2_sumrhoA_vs_stored_M11": g2, "G2b_layers_plus_core_equal_total": g2b}
(D / "gates.json").write_text(json.dumps(gates, indent=1) + "\n")
print("G-1 classes:", {c: sum(1 for v in g1.values() if v["class"] == c) for c in ("reproducible", "scattered-accepted", "finding")}, "max", max(v["max_rel_diff"] for v in g1.values()))
print("G-2 classes:", {c: sum(1 for v in g2.values() if v["class"] == c) for c in ("reproducible", "scattered-accepted", "finding")}, "max |rel| %.2e" % max(abs(v["rel"]) for v in g2.values()), "; non-reproducible:", {k: f"{v['rel']:.2e}" for k, v in g2.items() if v["class"] != "reproducible"})
print("G-2b max |.| %.2e" % max(abs(v) for v in g2b.values()))

# ---- per station
rows, beyond, summ = [], [], {}
head = ("| eta | layers | M11 [kg/m] | largest abs(cells/region - 1): layer (material, t mm) | ratio | mass equiv [kg/m] | % of M11 | net mesh excess [kg/m] | % of M11 | layers beyond scale | T79 reference | M11 / T79 - 1 |")
rows += [head, "|---|---|---|---|---|---|---|---|---|---|---|---|"]
for e in ETAS:
    d = data[e]
    m11 = sum(rho[k] * a for k, a in d["total_area_by_material"].items())
    two_webs = max(L["segment"] for L in d["layers"]) >= 5
    lay = []
    n_none = 0
    for L in d["layers"]:
        r = S.layer_row({"id": L["id"], "segment": L["segment"], "matid": L["matid"], "material": L["material"], "thickness": L["thickness"], "cells_area": L["cells_area"], "n_cells": L["n_cells"],
                         "region_area": L.get("region_area")}, d["minLen"], rho[L["material"]])
        if r["ratio"] is None:
            n_none += 1
            beyond.append(f"| {key(e)} | {L['id']} | {L['material']} | {L['thickness'] * 1e3:.2f} | not computed | | | |")
            continue
        scale = SCALE_INNER_SKIN if (L["id"] == 12 and two_webs) else SCALE
        r["scale"] = scale
        lay.append(r)
        if abs(r["excess_cell_equivalents"]) > scale:
            beyond.append(f"| {key(e)} | {L['id']} | {L['material']} | {L['thickness'] * 1e3:.2f} | {r['ratio']:.4f} | {r['excess_cell_equivalents']:+.1f} (scale {scale:g}) | {r['excess_mass']:+.3f} | {r['excess_mass'] / m11 * 100:+.3f} % |")
    top = max(lay, key=lambda r: abs(r["ratio"] - 1.0))
    reg_mass = sum(rho[r["material"]] * r["region_area"] for r in lay) + sum(rho[k] * v["area"] for k, v in d["core_cells"].items())
    # layers without a region are excluded from the topology mass: add their cell mass so that the net excess is not biased
    reg_mass += sum(rho[L["material"]] * L["cells_area"] for L in d["layers"] if L.get("region_area") is None)
    net = m11 - reg_mass
    nb = [r for r in lay if abs(r["excess_cell_equivalents"]) > r["scale"]]
    t = t79[key(e)]
    cls = t["class"]
    tr = f"{(m11 / t['a']['mass'] - 1) * 100:+.2f} %" if "a" in t else "-"
    rows.append(f"| {key(e)} | {len(d['layers'])}{f' ({n_none} no region)' if n_none else ''} | {m11:.2f} | {top['id']} ({top['material']}, {top['thickness'] * 1e3:.2f}) | {top['ratio']:.4f} | {top['excess_mass']:+.3f} | {top['excess_mass'] / m11 * 100:+.3f} % | "
                f"{net:+.2f} | {net / m11 * 100:+.2f} % | {len(nb)} | {cls} | {tr} |")
    summ[key(e)] = {"M11": m11, "top_layer": top["id"], "top_ratio": top["ratio"], "top_mass_equiv": top["excess_mass"], "net_excess": net, "net_pct": net / m11 * 100, "n_beyond": len(nb), "beyond": [(r["id"], r["material"], r["excess_cell_equivalents"], r["excess_mass"]) for r in nb],
                    "t79_class": cls, "t79_ratio": None if "a" not in t else m11 / t["a"]["mass"] - 1, "n_layers": len(d["layers"]), "minLen": d["minLen"], "two_webs": two_webs}
(D / "stations.md").write_text("\n".join(rows) + "\n")
(D / "beyond.md").write_text("| eta | id | material | t [mm] | cells/region | n_eq | excess [kg/m] | % of M11 |\n|---|---|---|---|---|---|---|---|\n" + "\n".join(beyond) + "\n")
(D / "summary.json").write_text(json.dumps(summ, indent=1) + "\n")
print("\n".join(rows))
print("\nlayers beyond their scale:", len(beyond))
print((D / "beyond.md").read_text())
