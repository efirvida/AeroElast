"""sonata-style0-adoption T7: the pre-stated expectation (README section 5), arithmetic ONLY on stored files (read-only; no run, no new measurement).

Tag D = arithmetic on stored numbers with the stated assumption; tag G = analogy.  Assumption (stated, not tested): the Zhou-configuration OpenFAST response to the style-0 blade scales
as T84's q0 response (tilt -6 / precone -4, DT -> 0, Richardson) did, row by row.  Order of magnitude only.
Usage: python3 logs/sonata_style0/t7/prediction.py   (from the repository root)
"""
import json
import numpy as np

R = lambda p: json.load(open(p))  # noqa: E731
m = R("logs/l5_twoway/t38/means.json")
fl, rg = m["flex_bem_lc"]["last"], m["rigid_bem_lc"]["last"]
q0 = {r["id"]: (r["q0_old"], r["q0_new"]) for r in R("logs/l5_twoway/t84/of_style0/q0_table.json")["rows"]}
ratio = {k: q0[k][1] / q0[k][0] for k in ("P1", "P2", "P3", "F1", "E1", "W1", "W2", "W3")}
print("T84 q0 style-0 / old ratios:", {k: round(v, 5) for k, v in ratio.items()})
ours = {z["q"]: z["ours"] for z in R("logs/l5_twoway/t71/zhou.json")["rows"]}
zh = {"D3": -13.043478260869552, "D1": -8.379888268156423}
o_D = {"D3": ours["flex-minus-rigid thrust % of rigid"], "D1": ours["flex-minus-rigid power % of rigid"]}
d = lambda f, r: 100 * (f / r - 1)  # noqa: E731
old = {"D3": d(fl["thrust_MN"], rg["thrust_MN"]), "D1": d(fl["power_MW"], rg["power_MW"])}
new = {"D3": d(fl["thrust_MN"] * ratio["P3"], rg["thrust_MN"]), "D1": d(fl["power_MW"] * ratio["P1"], rg["power_MW"])}
print("\nOpenFAST loose BEM flexible-minus-rigid D (pp of rigid), rigid_bem_lc unchanged (to be measured):")
for k, nm in (("D3", "thrust (Z5)"), ("D1", "power (Z6)")):
    print(f"  {nm}: old {old[k]:+.3f}  expected style 0 {new[k]:+.3f}  (change {new[k]-old[k]:+.3f})")
    print(f"     ours (T71, N20) minus OpenFAST: old {o_D[k]-old[k]:+.3f} -> {o_D[k]-new[k]:+.3f};  OpenFAST minus Zhou: old {old[k]-zh[k]:+.3f} -> {new[k]-zh[k]:+.3f}")
tip = {"flap": (fl["tip_flap_m"], fl["tip_flap_m"] * ratio["F1"]), "edge": (fl["tip_edge_m"], fl["tip_edge_m"] * ratio["E1"]), "twist": (fl["tip_twist_deg"], fl["tip_twist_deg"] * ratio["W3"])}
print("\nOpenFAST tips (old -> expected): " + "; ".join(f"{k} {a:+.4f} -> {b:+.4f}" for k, (a, b) in tip.items()))
print(f"ours (T71, axis read z 117 / production tip strip): flap {ours['tip flap m, BeamDyn-like axis read z 117']:+.4f}, edge {ours['tip edge m, axis read z 117 (BD frame)']:+.4f}, twist {ours['tip torsion deg, production tip strip (r 120.97)']:+.4f}")
# C07 band swaps
t86 = {r["id"]: r["effect"]["D3"] for r in R("logs/l5_twoway/t86/table.json")["rows"]}
b = R("logs/l5_twoway/t86/bands.json")["bands"]
rr, band, valid = np.array(b["strip_rR"]), np.array(b["strip_band"]), np.array(b["valid_strip"], bool)
om_of, om_ours = np.array(b["om_of_deg"]), np.array(b["ours_omega_deg"])
inc_old = om_of - om_ours
rw = np.interp(rr, [0.6, 0.8, 0.95], [ratio["W1"], ratio["W2"], ratio["W3"]])  # constant outside 0.6..0.95
inc_new = om_of * rw - om_ours
names = np.array(["inboard", "W1", "W2", "W3"])
flap_old = tip["flap"][0] - ours["tip flap m, BeamDyn-like axis read z 117"]
flap_new = tip["flap"][1] - ours["tip flap m, BeamDyn-like axis read z 117"]
print(f"\nC07 expected band effects on D3 (pp), crude: effect x mean(increment new)/mean(increment old) over the valid strips of the band; flap x (tip new - ours)/(tip old - ours) = {flap_new:+.3f}/{flap_old:+.3f} m")
exp = {"F1 flap": t86["F1"] * flap_new / flap_old}
for nm, rid in (("inboard", "inboard"), ("W1", "W1"), ("W2", "W2"), ("W3", "W3")):
    mk = (band == nm) & valid if band.dtype.kind in "US" else (band == list(names).index(nm)) & valid
    exp[rid] = t86[rid] * inc_new[mk].mean() / inc_old[mk].mean()
    print(f"  {rid}: mean increment old {inc_old[mk].mean():+.3f} deg -> new {inc_new[mk].mean():+.3f} deg; effect old {t86[rid]:+.4f} -> expected {exp[rid]:+.4f}")
print(f"  F1 flap: old {t86['F1']:+.4f} -> expected {exp['F1 flap']:+.4f};  W1+W2: old {t86['W1']+t86['W2']:+.4f} -> expected {exp['W1']+exp['W2']:+.4f}")

# C06 (T73 recipe, q0 configuration, coned, N20 production field of run 11790528): the same crude scaling with the stored production values of T84's rows
rows = {r["id"]: r for r in R("logs/l5_twoway/t84/of_style0/q0_table.json")["rows"]}
t73 = {"F1": {"nodal": -0.238, "ccb": -0.3055}, "E1": {"nodal": -0.022, "ccb": -0.0223}, "W1": {"nodal": -0.840, "ccb": -0.8456}, "W2": {"nodal": -0.493, "ccb": -0.4973}, "W3": {"nodal": 0.766, "ccb": 0.7724}}  # D3, T86 README 4 (T73 table)
print("\nC06 expected D3 effects (pp), crude: effect x (q0 corrected - ours)/(q0 old - ours), ours = production value of the N20 run 11790528 (T84 table):")
for k in ("F1", "E1", "W1", "W2", "W3"):
    r = rows[k]
    o = r["variants"]["production"]["ours"]
    f = (r["q0_new"] - o) / (r["q0_old"] - o)
    print(f"  {k}: ours {o:+.4f}, q0 {r['q0_old']:+.4f} -> {r['q0_new']:+.4f}, gap factor {f:+.3f}; D3 effect nodal {t73[k]['nodal']:+.3f} -> {t73[k]['nodal']*f:+.3f}, CCBlade {t73[k]['ccb']:+.4f} -> {t73[k]['ccb']*f:+.4f}")
