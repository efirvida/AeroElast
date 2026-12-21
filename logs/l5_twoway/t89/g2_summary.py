"""L5 T89 G2: reads patch_ar135.json (this unit) and the stored T85 patch_p{20,30,40}.json (read-only) and applies the README section-4 rules as written (bounds inclusive, no tolerance)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
T85 = HERE.parent / "t85"
g2 = json.loads((HERE / "patch_ar135.json").read_text())
ref = {n: json.loads((T85 / f"patch_p{n}.json").read_text()) for n in (20, 30, 40)}


def fam(d, f):
    c = [m for m in d["modes"]["modes"] if m.get("family") == f and m.get("lambda") is not None]
    return min(c, key=lambda m: m["lambda"]) if c else None


def amp(lam):
    return 1.0 / (1.0 - 1.0 / lam) if lam > 1.0 else float("nan")


L20, L30, L40 = (fam(ref[n], "te_95")["lambda"] for n in (20, 30, 40))
te = fam(g2, "te_95")
L = te["lambda"]
D = 100.0 * (L / L30 - 1.0)
D40 = 100.0 * (L40 / L30 - 1.0)
d1, d2 = L20 - L30, L30 - L
print(f"te_95 lowest-family lambda: N20 {L20:.6f} | N30 {L30:.6f} | N40 AR1 {L40:.6f} | N40 AR1.35 {L:.6f} (mode z of largest node {te['z_of_largest_node']:.3f} m, lobe peak z {te['lobe']['peak_node_z']:.3f} m)")
print(f"D = 100 (lambda_G2 / lambda_30 - 1) = {D:+.4f} %   (N30 -> N40 AR1 step: {D40:+.4f} %; N20 -> N30: {100 * (L30 / L20 - 1):+.4f} %)")
print(f"lambda_G2 vs lambda_40(AR1): {100 * (L / L40 - 1):+.4f} %   (topology threshold 1.02 x lambda_40 = {1.02 * L40:.5f}); d1 = {d1:.5f}, d2 = {d2:.5f}, d2/d1 = {d2 / d1:.4f}   (d2/d1 < 1 <=> lambda_G2 > {L30 - d1:.5f})")
print("pre-written statements, as numeric intervals, each as written:")
clauses = {"chord-only plate-like  -2 <= D <= -1": -2.0 <= D <= -1.0, "span-dominated  -0.5 <= D <= 0": -0.5 <= D <= 0.0, "chord-dominated  D <= -3": D <= -3.0,
           "mesher topology  lambda_G2 >= 1.02 lambda_40 AND d2/d1 < 1": (L >= 1.02 * L40) and (d2 / d1 < 1.0)}
for k, v in clauses.items():
    print(f"  {k}: {'MET' if v else 'not met'}")
print(f"  met: {[k for k, v in clauses.items() if v]}; D in an unclassified gap (-1,-0.5) | (-3,-2) | >0: {(-1.0 < D < -0.5) or (-3.0 < D < -2.0) or D > 0.0}")
share = D / D40
print(f"STUDY.md 169 question, arithmetic only (premise: the AR 1.35 mesh differs from N30 in the chord size only): chord-alone share of the N30 -> N40(AR1) step = {D:.4f} / {D40:.4f} = {100 * share:.1f} %; remainder (row doubling + strip, by that premise) = {100 * (1 - share):.1f} % = {D40 - D:+.4f} pp")
print()
print("other quantities (no pre-written rule):")
for lab, d in (("N20 AR1", ref[20]), ("N30 AR1", ref[30]), ("N40 AR1", ref[40]), ("N40 AR1.35", g2)):
    tip, we = fam(d, "tip_skin"), fam(d, "web_end")
    k, ke = d["panel_traction"]["K"], d["panel_traction"]["K_eff"]
    lob = fam(d, "te_95")["lobe"]
    low = d["modes"]["modes"][0]
    print(f"  {lab:11s} nodes {d['mesh']['nodes']:6d} el {d['mesh']['elements']:6d} | lambda te_95 {fam(d, 'te_95')['lambda']:.4f} tip_skin {tip['lambda']:.4f} web_end {we['lambda'] if we else float('nan'):.4f} | lowest {low['lambda']:.4f} ({low['family']}, z {low['z_of_largest_node']:.3f}) "
          f"| A_K {k['rel_max_abs_mm']:.2f} A_Keff {ke['rel_max_abs_mm']:.2f} mm ratio {d['panel_traction']['K_eff_over_K_rel']:.4f} peak z {ke['rel_z_of_max']:.2f} | amplifier {amp(fam(d, 'te_95')['lambda']):.4f} "
          f"| te_95 lobe {lob['span_extent_m']:.2f} x {lob['chord_extent_m']:.2f} m, median edges span {lob['median_edge_span_m']:.4f} chord {lob['median_edge_chord_m']:.4f} (span/chord {lob['median_edge_span_m'] / lob['median_edge_chord_m']:.3f}), el/half-wave {lob['elements_per_half_wave_span']:.1f} x {lob['elements_per_half_wave_chord']:.1f} | elapsed {d['elapsed_s']:.0f} s")
print()
for q, key in (("A_K", "K"), ("A_Keff", "K_eff")):
    a = {n: ref[n]["panel_traction"][key]["rel_max_abs_mm"] for n in (20, 30, 40)}
    v = g2["panel_traction"][key]["rel_max_abs_mm"]
    print(f"{q}: G2 {v:.2f} mm = {100 * (v / a[30] - 1):+.2f} % vs N30, {100 * (v / a[40] - 1):+.2f} % vs N40 AR1 (N30 -> N40 AR1: {100 * (a[40] / a[30] - 1):+.2f} %; N20 -> N30: {100 * (a[30] / a[20] - 1):+.2f} %)")
rk = g2["panel_traction"]["K_eff_over_K_rel"]
print(f"A_Keff / A_K: G2 {rk:.4f} | N30 {ref[30]['panel_traction']['K_eff_over_K_rel']:.4f} | N40 AR1 {ref[40]['panel_traction']['K_eff_over_K_rel']:.4f}")
for f in ("tip_skin",):
    t = {n: fam(ref[n], f)["lambda"] for n in (20, 30, 40)}
    tg = fam(g2, f)["lambda"]
    print(f"{f} lowest lambda: N20 {t[20]:.4f} N30 {t[30]:.4f} N40 AR1 {t[40]:.4f} | G2 {tg:.4f} = {100 * (tg / t[30] - 1):+.2f} % vs N30 (N30 -> N40 AR1 {100 * (t[40] / t[30] - 1):+.2f} %)")
print("all modes of the G2 patch (lambda, family, z of largest node):", [(round(m['lambda'], 4), m['family'], round(m['z_of_largest_node'], 2)) for m in g2["modes"]["modes"]])
print(f"mesh: {g2['mesh']['describe']}; nodes {g2['mesh']['nodes']} elements {g2['mesh']['elements']}; elapsed in the tool {g2['elapsed_s']:.0f} s")
