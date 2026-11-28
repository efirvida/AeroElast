"""T64 (c): shell (logs/l3v2/p7g/rated.json) vs BeamDyn nonlinear (x1) and BeamDyn linearised about the centrifugal state (x0.01, x100).

BD: p7c (v2, L95 loads, rev 3289464) and p7g (v3, S40 loads) ``cone_beamdyn.json``, ``prod`` set.  Shell: straight <-> up+0,
coned <-> up+4 (precone -4), ``total`` = centrifugal + aero.  BD linearised total = noload + 100 (x0.01 - noload).
"""
import json
from pathlib import Path
R = Path(__file__).resolve().parents[1] / "logs/l3v2"
v2 = json.load(open(R / "p7c/cone_beamdyn.json"))["cases"]; v3 = json.load(open(R / "p7g/cone_beamdyn.json"))["cases"]
sh = json.load(open(R / "p7g/rated.json"))["variants"]
M = (("tip_flap_m", "flap"), ("tip_edge_m", "edge"), ("tip_twist_deg", "twist"))
out = {}
def pct(a, b): return 100 * (a - b) / abs(b)
for up, shk in (("up+0", "straight"), ("up+4", "coned")):
    s = sh[shk]["total"]; sa = sh[shk]["aero"]; sc = sh[shk]["centrifugal_only"]
    shv = {"tip_flap_m": s["tip_flap_blade_m"], "tip_edge_m": s["tip_edge_x_m"], "tip_twist_deg": s["tip_twist_mesh_deg"]}
    sav = {"tip_flap_m": sa["tip_flap_blade_m"], "tip_edge_m": sa["tip_edge_x_m"], "tip_twist_deg": sa["tip_twist_mesh_deg"]}
    scv = {"tip_flap_m": sc["tip_flap_blade_m"], "tip_edge_m": sc["tip_edge_x_m"], "tip_twist_deg": sc["tip_twist_mesh_deg"]}
    print(f"== {shk} shell vs BD {up}")
    for k, name in M:
        row = {}
        for tag, c in (("v2", v2), ("v3", v3)):
            n0 = c[up]["noload"][k]; x1 = c[up]["prod_x1"][k]; xl = c[up]["prod_x0.01"][k]
            row[tag] = {"noload": n0, "nonlinear": x1, "lin_total": n0 + 100 * (xl - n0), "lin_aero": 100 * (xl - n0), "nl_aero": x1 - n0}
        out[f"{up}/{name}"] = {"shell_total": shv[k], "shell_aero": sav[k], "shell_cf": scv[k], **row}
        v = row["v3"]
        print(f"{name:5s} shell tot {shv[k]:8.4f} aero {sav[k]:8.4f} cf {scv[k]:7.4f} | BD v3 nonlin tot {v['nonlinear']:8.4f} ({pct(shv[k], v['nonlinear']):+6.2f}%) "
              f"lin tot {v['lin_total']:8.4f} ({pct(shv[k], v['lin_total']):+6.2f}%) | aero: BD nl {v['nl_aero']:7.4f} lin {v['lin_aero']:7.4f} shell {sav[k]:7.4f} (vs lin {pct(sav[k], v['lin_aero']):+6.2f}%) "
              f"| cf: BD {v['noload']:.4f} shell {scv[k]:.4f} ({pct(scv[k], v['noload']):+5.1f}%)")
        w = row["v2"]
        print(f"      v2->v3 BD nonlinear {pct(v['nonlinear'], w['nonlinear']):+6.2f}%  BD linear total {pct(v['lin_total'], w['lin_total']):+6.2f}%  (aero part {pct(v['lin_aero'], w['lin_aero']):+6.2f}%)")
json.dump(out, open(R / "p7h/compare.json", "w"), indent=1)
