"""sonata-style0-adoption T2 mass probe (record, stored files only): the tables of README.md sections 2-3.   scripts/aeroenv.sh python logs/sonata_style0/t2/massprobe/analyze.py > logs/sonata_style0/t2/massprobe/analyze.out

Reads layers3_s{0,2}/eta_*.json (reader `layer_read.py`), t79_areas.json (`t79_reference.py`), the stored M11 of base/r1 and of the stored style-2 stations, `mesh05/areas.json`.
Writes gates.json, materials.md, decomposition.md, layers.md, flagged.md, profile.md, style_diff.md, summary.json.
"""
import json
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
import sonata_style0_t2 as S  # noqa: E402

D = Path(__file__).parent
STYLES = (0, 2)
ETAS = (0.4, 0.45, 0.5, 0.53, 0.54, 0.55, 0.555, 0.56, 0.57, 0.58, 0.6, 0.65)
DECK = (0.4, 0.45, 0.5, 0.55, 0.6, 0.65)  # the probe stations that are stations of the adopted (deck-grid) table
REGULAR = 4.0  # README 1.3: 2 ends + 2 corners, one cell-equivalent (t x minLen) each; a reading aid, not a band
y = yaml.safe_load(S.YAML.read_text())
rho = {m["name"]: float(m["rho"]) for m in y["materials"]}
t79 = json.loads((D / "t79_areas.json").read_text())["stations"]
mesh05 = json.loads((REPO / "logs/sonata_style0/t2/mesh05/areas.json").read_text())


def key(e):
    return f"{e:g}"


data = {}
status = {}
for st in STYLES:
    status[st] = json.loads((D / f"layers3_s{st}" / "status.json").read_text())
    for e in ETAS:
        f = D / f"layers3_s{st}" / f"eta_{e:.6f}.json"
        data[(st, e)] = json.loads(f.read_text()) if f.exists() else None
built = {k: v for k, v in data.items() if v is not None}
print("built:", {st: [e for e in ETAS if data[(st, e)] is not None] for st in STYLES})
print("failed:", {st: [k for k, v in status[st]["status"].items() if v.startswith("FAILED")] for st in STYLES})

# ---- gates
gates = {"G1a_vs_mesh05_areas": {}, "G1b_sumrhoA_vs_stored_M11": {}, "G1c_layers_plus_core_equal_total": {}}
for (st, e), d in built.items():
    ref = mesh05.get(f"s{st}/m400/{key(e)}")
    if ref:
        gates["G1a_vs_mesh05_areas"][f"s{st}/{key(e)}"] = max(abs(d["total_area_by_material"].get(k, 0.0) / v - 1) for k, v in ref["areas"].items())
    lay = sum(L["cells_area"] for L in d["layers"]) + sum(v["area"] for v in d["core_cells"].values())
    gates["G1c_layers_plus_core_equal_total"][f"s{st}/{key(e)}"] = lay / sum(d["total_area_by_material"].values()) - 1
    mass = sum(rho[k] * a for k, a in d["total_area_by_material"].items())
    stored = None
    refs = [S.T2 / "base/r1"] if st == 0 else [REPO / "logs/l3v2/p7n71/sonata", REPO / "logs/l3v2/p7n71/sonata_extra"]
    for r in refs:
        try:
            stored = S.load_station_dir(r, [e])[e][1][0, 0]
            break
        except FileNotFoundError:
            continue
    if stored is not None:
        gates["G1b_sumrhoA_vs_stored_M11"][f"s{st}/{key(e)}"] = mass / stored - 1
for g, v in gates.items():
    print(g, "max |.| = %.2e over %d stations" % (max(abs(x) for x in v.values()), len(v)))
(D / "gates.json").write_text(json.dumps(gates, indent=1) + "\n")

# ---- per-material comparison and mass decomposition
mats = ["CarbonUD", "glass_uni", "glass_triax", "glass_biax", "medium_density_foam", "Gelcoat", "adhesive"]
lines = ["| style | eta | M cells [kg/m] | T79 a [kg/m] | cells/T79 | " + " | ".join(f"{m[:10]} cells/T79" for m in mats[:-1]) + " | adhesive area [m2] |", "|---|---|---|---|---|" + "---|" * len(mats)]
dec = ["| style | eta | cells - T79 [kg/m] | " + " | ".join(f"{m[:10]}" for m in mats) + " | T79 variants width [%] |", "|---|---|---|" + "---|" * (len(mats) + 1)]
for (st, e), d in built.items():
    t = t79[key(e)]
    a = t["a"]["area_by_name"]
    cm = d["total_area_by_material"]
    mass = sum(rho[k] * v for k, v in cm.items())
    tm = t["a"]["mass"]
    vv = [t[k]["mass"] for k in ("a", "a_notrunc", "a_webfull")]
    lines.append(f"| {st} | {key(e)} | {mass:.2f} | {tm:.2f} | {mass / tm:.4f} | " + " | ".join(f"{cm.get(m, 0.0) / a[m]:.3f}" for m in mats[:-1]) + f" | {cm.get('adhesive', 0.0):.5f} |")
    dec.append(f"| {st} | {key(e)} | {mass - tm:+.2f} | " + " | ".join(f"{rho[m] * (cm.get(m, 0.0) - a.get(m, 0.0)):+.2f}" for m in mats) + f" | {(max(vv) / min(vv) - 1) * 100:.2f} |")
(D / "materials.md").write_text("\n".join(lines) + "\n")
(D / "decomposition.md").write_text("\n".join(dec) + "\n")

# ---- per layer
rows = {}
head = "| style | eta | seg | id | material | t [mm] | cells [m2] | n tri | region [m2] | cells/region | region/(t L_b) | n_eq | excess [kg/m] |"
ll = [head, "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
flag = [head, "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for (st, e), d in built.items():
    for L in d["layers"]:
        r = S.layer_row({"id": L["id"], "segment": L["segment"], "matid": L["matid"], "material": L["material"], "thickness": L["thickness"], "cells_area": L["cells_area"], "n_cells": L["n_cells"],
                         "region_area": L.get("region_area")}, d["minLen"], rho[L["material"]])
        r["L_b"] = L.get("L_b")
        r["L_a"] = L.get("L_a")
        rows[(st, e, L["id"])] = r
        if r["ratio"] is None:
            cell = f"| {st} | {key(e)} | {L['segment']} | {L['id']} | {L['material']} | {L['thickness'] * 1e3:.2f} | {L['cells_area']:.6f} | {L['n_cells']} | none | | | | |"
        else:
            tb = L["thickness"] * L["L_b"]
            cell = (f"| {st} | {key(e)} | {L['segment']} | {L['id']} | {L['material']} | {L['thickness'] * 1e3:.2f} | {L['cells_area']:.6f} | {L['n_cells']} | {L['region_area']:.6f} | {r['ratio']:.4f} | "
                    f"{L['region_area'] / tb:.4f} | {r['excess_cell_equivalents']:+.1f} | {r['excess_mass']:+.3f} |")
            if abs(r["excess_cell_equivalents"]) > REGULAR and L["material"] != "CarbonUD":
                flag.append(cell)
        ll.append(cell)
(D / "layers.md").write_text("\n".join(ll) + "\n")
(D / "flagged.md").write_text("\n".join(flag) + "\n")
print(f"layers: {len(ll) - 2} rows; |n_eq| > {REGULAR:g} (non-carbon): {len(flag) - 2}")

# ---- profile of every layer that is flagged anywhere
ids = sorted({k[2] for k, r in rows.items() if r["ratio"] is not None and abs(r["excess_cell_equivalents"]) > REGULAR and r["material"] != "CarbonUD"} | {1001, 3001, 3002, 5001})
pl = []
for st in STYLES:
    pl += [f"### style {st}: n_eq (excess in cells of t x minLen) / excess mass [kg/m] of the layers flagged anywhere or of web-skin type", "", "| id | material | " + " | ".join(key(e) for e in ETAS) + " |", "|---|---|" + "---|" * len(ETAS)]
    for i in ids:
        mat = next((r["material"] for k, r in rows.items() if k[2] == i), "")
        cells = []
        for e in ETAS:
            r = rows.get((st, e, i))
            cells.append("-" if r is None or r["ratio"] is None else f"{r['excess_cell_equivalents']:+.0f} / {r['excess_mass']:+.2f}")
        pl.append(f"| {i} | {mat} | " + " | ".join(cells) + " |")
    pl.append("")
(D / "profile.md").write_text("\n".join(pl) + "\n")

# ---- style 0 minus style 2 per layer against the analytic end wedge 2 x 0.4335 t^2 (open layers)
sd = ["| eta | id | material | t [mm] | closed | cells s0 - s2 [m2] | analytic 2 x 0.4335 t^2 [m2] | mass [kg/m] |", "|---|---|---|---|---|---|---|---|"]
tot = {}
for e in ETAS:
    if data[(0, e)] is None or data[(2, e)] is None:
        continue
    t_c = t_o = 0.0
    for L0 in data[(0, e)]["layers"]:
        L2 = next((x for x in data[(2, e)]["layers"] if x["id"] == L0["id"]), None)
        if L2 is None:
            continue
        dA = L0["cells_area"] - L2["cells_area"]
        closed = bool(L0.get("closed"))
        pred = 0.0 if closed else 2 * 0.4335 * L0["thickness"] ** 2
        m = rho[L0["material"]] * dA
        if L0["material"] == "CarbonUD":
            t_c += m
        else:
            t_o += m
        if abs(m) > 0.1 or L0["material"] == "CarbonUD":
            sd.append(f"| {key(e)} | {L0['id']} | {L0['material']} | {L0['thickness'] * 1e3:.2f} | {closed} | {dA:+.6f} | {pred:.6f} | {m:+.2f} |")
    tot[key(e)] = {"carbon": t_c, "rest": t_o}
(D / "style_diff.md").write_text("\n".join(sd) + "\n")
print("style 0 - style 2 mass difference [kg/m]: carbon vs everything else", {k: (round(v["carbon"], 2), round(v["rest"], 2)) for k, v in tot.items()})

# ---- summary used by RESULT: per probe station, style 0: nominal (region) mass, cells mass, excess by layer class, T79
summ = {}
for (st, e), d in built.items():
    cells_mass = sum(rho[k] * v for k, v in d["total_area_by_material"].items())
    reg_mass = sum(rho[L["material"]] * L["region_area"] for L in d["layers"] if L.get("region_area") is not None) + sum(rho[k] * v["area"] for k, v in d["core_cells"].items())
    ex = [(r["excess_mass"], i, r["material"], r["excess_cell_equivalents"]) for (s2, e2, i), r in rows.items() if s2 == st and e2 == e and r["excess_mass"] is not None]
    pos = sum(x[0] for x in ex if x[0] > 0 and x[2] != "CarbonUD")
    summ[f"s{st}/{key(e)}"] = {"cells_mass": cells_mass, "region_mass_plus_core": reg_mass, "t79_mass": t79[key(e)]["a"]["mass"], "positive_noncarbon_excess_kg_per_m": pos,
                              "largest_excess": sorted(ex, reverse=True)[:3], "core": d["core_cells"]}
(D / "summary.json").write_text(json.dumps(summ, indent=1, default=str) + "\n")
print("station | cells mass | regions+core mass | T79 | largest layer excess (kg/m, id, material, n_eq)")
for k, v in summ.items():
    print(k, f"{v['cells_mass']:.2f} {v['region_mass_plus_core']:.2f} {v['t79_mass']:.2f}", [(round(a, 2), i, m[:6], round(n)) for a, i, m, n in v["largest_excess"]])
