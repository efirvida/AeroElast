"""T90 step 2: read the step0 / step1 products and the stored tables; print the tables of RESULT.md (arithmetic on products already written; nothing is integrated here)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t90_common as C  # noqa: E402
from t90_common import TB  # noqa: E402

here = Path(__file__).resolve().parent
ALL = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75]
FOUR = C.ETAS4
MASTERS = [0.0, 0.02, 0.15, 0.24517031675566095, 0.3288439506472435, 0.4391793464459161, 0.5376714071084352, 0.6382076569163737, 0.7717438522715817, 1.0]
S0, S2, DK, SH = (TB.load(p) for p in (C.STYLE0, C.STYLE2, C.DECK, C.SHELL))
t79 = C.load_json(C.T79)
step0 = C.load_json(here / "step0_gate_A.json")
areas0 = C.load_json(C.AREAS0)["stations"]
R = {e: C.load_json(here / f"step1_{e:.2f}.json") for e in ALL}
lines = []


def P(s=""):
    lines.append(s)
    print(s)


def stored(tab, eta):
    i = C.idx(tab, eta)
    K, M = tab["K"][i], tab["M"][i]
    return {"flap": K[4, 4], "edge": K[3, 3], "EA": K[2, 2], "M44": M[4, 4], "M33": M[3, 3], "mass": M[0, 0], "offset_c": K[3, 2] / K[2, 2], "offset_h": K[4, 2] / K[2, 2],
            "mass_c": -M[0, 5] / M[0, 0], "mass_h": -M[1, 5] / M[0, 0], "K": K, "dec": TB.decompose(K)}


P("## 1. EI_flap: stored style 0 / T79 (a), replica D / a, residual (arithmetic on step1 + stored table)")
P("| eta | nearest master (distance) | rthick yaml | SONATA blend t/c | T79 outline t/c | blend / rthick | S0 / a (stored) | D / a | residual (S0/a)/(D/a)-1 | style 0 stored vs prediction (t_S/t_T)^2 |")
P("|---|---|---|---|---|---|---|---|---|---|")
res_flap = {}
for e in ALL:
    r = R[e]
    s = stored(S0, e)
    a, d = r["a"]["K"]["flap"], r["D"]["K"]["flap"]
    near = min(MASTERS, key=lambda m: abs(m - e))
    tt = r["thickness_over_chord"]
    S_a, D_a = s["flap"] / a, d / a
    res_flap[e] = (S_a, D_a, S_a / D_a - 1)
    P(f"| {e:.2f} | {near:.3f} ({e - near:+.3f}) | {tt['rthick_yaml']:.4f} | {tt['SONATA_blend']:.4f} | {tt['T79_outline']:.4f} | {tt['SONATA_blend'] / tt['rthick_yaml']:.4f} | {S_a:.3f} | {D_a:.3f} | {100 * (S_a / D_a - 1):+.2f} % | {(tt['SONATA_blend'] / tt['T79_outline']) ** 2:.3f} |")

P("\n## 2. EI_edge: stored style 0 / a, replica D / a, DB / a (blend + converter_WT trim), DBw / a (+ adhesive wedge), residuals")
P("| eta | S0 / a (stored) | D / a | DB / a | DBw / a | residual after D | residual after DBw | M33: S0 / a(rho) stored | D / a |")
P("|---|---|---|---|---|---|---|---|---|")
res_edge = {}
for e in ALL:
    r = R[e]
    s = stored(S0, e)
    a = r["a"]["K"]["edge"]
    S_a = s["edge"] / a
    D_a = r["D"]["K"]["edge"] / a
    db = r["DB"]["K"]["edge"] / a if "DB" in r else float("nan")
    dbw = r["DBw"]["K"]["edge"] / a if "DBw" in r else float("nan")
    m33 = s["M33"] / r["a"]["M_I_cc"]
    m33d = r["D"]["M_I_cc"] / r["a"]["M_I_cc"]
    res_edge[e] = (S_a, D_a, db, dbw)
    P(f"| {e:.2f} | {S_a:.3f} | {D_a:.3f} | {db:.3f} | {dbw:.3f} | {100 * (S_a / D_a - 1):+.2f} % | {100 * (S_a / dbw - 1) if dbw == dbw else float('nan'):+.2f} % | {m33:.3f} | {m33d:.3f} |")

P("\n## 3. The discriminator of README 3.1: stored M44 / M33 against the density-weighted T79 integral (a)")
P("| eta | r_K flap = K44_S / K44_a | r_M flap = M44_S / M44_a(rho) | lever prediction 1 + (s_M/s_K)(r_K - 1) | D replica r_M = M44_D / M44_a | mass S0 / a(rho) | M44_S / M44_D | K44_S / K44_D |")
P("|---|---|---|---|---|---|---|---|")
for e in ALL:
    r = R[e]
    s = stored(S0, e)
    rK = s["flap"] / r["a"]["K"]["flap"]
    rM = s["M44"] / r["a"]["M_I_hh"]
    st0 = next((x for x in step0["stations"] if abs(x["eta"] - e) < 1e-9), None)
    pred = 1 + (st0["s_M_flap"] / st0["s_K_flap"]) * (rK - 1) if st0 else float("nan")
    P(f"| {e:.2f} | {rK:.3f} | {rM:.3f} | {pred:.3f} | {r['D']['M_I_hh'] / r['a']['M_I_hh']:.3f} | {s['mass'] / r['a']['M_mass']:.3f} | {s['M44'] / r['D']['M_I_hh']:.3f} | {s['flap'] / r['D']['K']['flap']:.3f} |")

P("\n## 4. G-2: stored SONATA offsets against the replicas (T79 sign convention: offset_h = K[4,2]/EA as in `table_row`; mass_c = -M[0,5]/m, mass_h = -M[1,5]/m, the sign map fixed by the 14-station comparison below)")
P("| eta | quantity | stored S0 | a | D | DE | |a - S0| | |D - S0| | |DE - S0| | limit 0.02 m |")
P("|---|---|---|---|---|---|---|---|---|---|")
g2 = {}
for e in FOUR:
    r, s = R[e], stored(S0, e)
    for q, key_k in (("offset_c", "offset_c"), ("offset_h", "offset_h"), ("mass_c", "mass_c"), ("mass_h", "mass_h")):
        va = r["a"]["K"][key_k] if q.startswith("offset") else r["a"][q]
        vd = r["D"]["K"][key_k] if q.startswith("offset") else r["D"][q]
        ve = r["DE"]["K"][key_k] if q.startswith("offset") else r["DE"][q]
        g2[(e, q)] = (s[q], va, vd, ve)
        P(f"| {e:.2f} | {q} | {s[q]:+.4f} | {va:+.4f} | {vd:+.4f} | {ve:+.4f} | {abs(va - s[q]):.4f} | {abs(vd - s[q]):.4f} | {abs(ve - s[q]):.4f} | {'D ok' if abs(vd - s[q]) <= 0.02 else 'D FAIL'}, {'a ok' if abs(va - s[q]) <= 0.02 else 'a FAIL'}, {'DE ok' if abs(ve - s[q]) <= 0.02 else 'DE FAIL'} |")
signs = [(np.sign(stored(S0, e)["mass_h"]) == np.sign(t79["clt"][t79["etas"].index(e)]["a"]["mass_h"])) for e in t79["etas"]]
P(f"\nSign map check over the 14 T79 stations: stored (-M[1,5]/m) has the sign of the T79 mass_h at {sum(signs)} of 14 stations (with +M[1,5]/m it would be {14 - sum(signs)}).")

P("\n## 5. G-1: SONATA's stored cell areas per material (style 0, mesh 400) against the replicas (limit 1.5 % per material)")
P("| eta | material | SONATA | a | D | DB | (S - D)/D | (S - DB)/DB | D within 1.5 % | DB within 1.5 % |")
P("|---|---|---|---|---|---|---|---|---|---|")
for e in FOUR:
    r = R[e]
    sa = areas0[f"{e:.6f}"]["areas"]
    for mat in ("Gelcoat", "glass_triax", "glass_uni", "CarbonUD", "medium_density_foam", "glass_biax"):
        d_, db_ = r["D"]["areas"].get(mat, 0.0), r["DB"]["areas"].get(mat, 0.0)
        P(f"| {e:.2f} | {mat} | {sa[mat]:.5f} | {r['a']['areas'].get(mat, 0.0):.5f} | {d_:.5f} | {db_:.5f} | {100 * (sa[mat] / d_ - 1):+.2f} % | {100 * (sa[mat] / db_ - 1):+.2f} % | {'yes' if abs(sa[mat] / d_ - 1) <= 0.015 else 'no'} | {'yes' if abs(sa[mat] / db_ - 1) <= 0.015 else 'no'} |")

P("\n## 6. Style 2 and the deck: replica of the cap loss (row F)")
P("| eta | cap2 / a (flap) | style 2 / a stored | D x cap2 | style 2 residual vs D x cap2 | deck / a stored | deck vs cap2 / a (pp) | shell / a stored (T79 diag flap) |")
P("|---|---|---|---|---|---|---|---|")
for e in FOUR:
    r = R[e]
    a = r["a"]["K"]["flap"]
    c2 = r["cap2"]["K"]["flap"] / a
    s2 = stored(S2, e)["flap"] / a
    dk = stored(DK, e)["flap"] / a
    sh = stored(SH, e)["flap"] / a
    d_a = r["D"]["K"]["flap"] / a
    P(f"| {e:.2f} | {c2:.3f} | {s2:.3f} | {d_a * c2:.3f} | {100 * (s2 / (d_a * c2) - 1):+.2f} % | {dk:.3f} | {100 * (dk - c2):+.2f} | {sh:.3f} |")

P("\n## 7. Other rows of README 3 (stored products and closed forms)")
# G: zero shear-bending blocks of the stored style-0 K
blk = [float(np.max(np.abs(np.asarray(S0["K"][i])[0:2, 3:5]))) / float(np.asarray(S0["K"][i])[4, 4]) for i in range(len(S0["eta"]))]
P(f"* G (Timoshenko blocks): max |K[0:2, 3:5]| / K[4,4] over the 26 stored style-0 stations = {max(blk):.2e} (pre-set: zero; limit 1e-3).")
# H: frame rotation, stored principal angles vs a
P("* H (frame): K44(alpha) = lo cos^2 + hi sin^2; Delta_H(flap) = (hi/lo - 1)(sin^2 alpha_S - sin^2 alpha_a), alpha from `decompose` (S0 stored) and `reduce_bending` (a, step1):")
for e in FOUR:
    r, s = R[e], stored(S0, e)
    aS, aT = np.radians(s["dec"]["angle_deg"]), np.radians(r["a"]["K"]["angle_deg"])
    ratio = r["a"]["K"]["hi"] / r["a"]["K"]["lo"]
    P(f"    eta {e:.2f}: alpha_S0 {np.degrees(aS):+.2f} deg, alpha_a {np.degrees(aT):+.2f} deg, hi/lo(a) {ratio:.2f}, Delta_H = {100 * (ratio - 1) * (np.sin(aS) ** 2 - np.sin(aT) ** 2):+.2f} %")
# J: hoop constrained
P("* J (hoop-constrained modulus, stored T79 `a_hoopc` / `a`): " + ", ".join(f"{e:.2f}: flap {100 * (t79['clt'][t79['etas'].index(e)]['a_hoopc']['flap'] / t79['clt'][t79['etas'].index(e)]['a']['flap'] - 1):+.2f} % edge {100 * (t79['clt'][t79['etas'].index(e)]['a_hoopc']['edge'] / t79['clt'][t79['etas'].index(e)]['a']['edge'] - 1):+.2f} %" for e in FOUR))
# L: cut plane
ra = C.load_blade().raw["components"]["blade"]["reference_axis"]
g = np.asarray(ra["z"]["grid"], float)
xs, ys, zs = (np.interp(g, ra[k]["grid"], ra[k]["values"]) for k in "xyz")
sl = np.hypot(np.gradient(xs, g), np.gradient(ys, g)) / np.gradient(zs, g)
P("* L (cut plane normal to the reference-axis tangent): slope = |d(x,y)|/dz of the yaml reference axis: " + ", ".join(f"{e:.2f}: {np.interp(e, g, sl):.4f} (cos^2 = {1 / (1 + np.interp(e, g, sl) ** 2):.5f})" for e in FOUR))
# C, E, D-pchip: stored T79 sensitivities at the four stations
for lab, var in (("C (web full length, untrimmed)", "a_webfull"), ("C (web ends re-fitted on the yaml planes)", "a_webplane"), ("arcs / thicknesses PCHIP instead of linear", "a_pchip"), ("no TE wedge truncation", "a_notrunc")):
    P(f"* {lab}, stored T79 `{var}` / `a`: " + ", ".join(f"{e:.2f}: flap {100 * (t79['clt'][t79['etas'].index(e)][var]['flap'] / t79['clt'][t79['etas'].index(e)]['a']['flap'] - 1):+.3f} % edge {100 * (t79['clt'][t79['etas'].index(e)][var]['edge'] / t79['clt'][t79['etas'].index(e)]['a']['edge'] - 1):+.3f} %" for e in FOUR))
P("* E (arcs from the list START, T79 geometry), step1 E / a: " + ", ".join(f"{e:.2f}: flap {100 * (R[e]['E']['K']['flap'] / R[e]['a']['K']['flap'] - 1):+.3f} % edge {100 * (R[e]['E']['K']['edge'] / R[e]['a']['K']['edge'] - 1):+.3f} %" for e in FOUR))
P("* B alone on T79 geometry (no blend, no wedge), step1 B / a: " + ", ".join(f"{e:.2f}: flap {100 * (R[e]['B']['K']['flap'] / R[e]['a']['K']['flap'] - 1):+.3f} % edge {100 * (R[e]['B']['K']['edge'] / R[e]['a']['K']['edge'] - 1):+.2f} %" for e in FOUR))
P("* D alone, step1 D / a: " + ", ".join(f"{e:.2f}: flap {100 * (R[e]['D']['K']['flap'] / R[e]['a']['K']['flap'] - 1):+.2f} % edge {100 * (R[e]['D']['K']['edge'] / R[e]['a']['K']['edge'] - 1):+.2f} %" for e in FOUR))
P("* M33 (chordwise mass moment) stored S0 / a(rho) vs replica DBw / a(rho): " + ", ".join(f"{e:.2f}: {stored(S0, e)['M33'] / R[e]['a']['M_I_cc']:.3f} vs {R[e]['DBw']['M_I_cc'] / R[e]['a']['M_I_cc']:.3f} (D: {R[e]['D']['M_I_cc'] / R[e]['a']['M_I_cc']:.3f})" for e in FOUR))
# F: s_cap x stored area change
P("* F (style 0 cap area, closed form): s_K x stored CarbonUD area change = " + ", ".join(f"{st0['eta']:.2f}: {100 * st0['s_K_flap'] * d:+.2f} %" for st0, d in zip(step0["stations"], (-0.0001, +0.0009, -0.0020, -0.0027))) + "  (s_K from step0).")
P("* A / H0: size of (1 - t_cap / (2 h))^2 with h the rms carbon lever (step0): " + ", ".join(f"{x['eta']:.2f}: t_cap {x['t_cap_m']:.4f} m, h {x['h_rms_carbon_m']:.3f} m, factor {x['H0_factor']:.4f}" for x in step0["stations"]))
P("* A / sign check (step0, step0b): " + json.dumps(step0["shell_inset_sign"]))
(here / "step2_summary.md").write_text("\n".join(lines) + "\n")

P("\n## 8. G-2 diagnostic on the full replica (NOT the pre-set gate, which is D alone): mass_c, mass_h, offset_c, offset_h of DBw (blend + trim + wedge) against the stored style 0")
P("| eta | quantity | stored S0 | D | DBw | |D - S0| | |DBw - S0| |")
P("|---|---|---|---|---|---|---|")
for e in FOUR:
    r, s = R[e], stored(S0, e)
    for q in ("offset_c", "offset_h", "mass_c", "mass_h"):
        vd = r["D"]["K"][q] if q.startswith("offset") else r["D"][q]
        vb = r["DBw"]["K"][q] if q.startswith("offset") else r["DBw"][q]
        P(f"| {e:.2f} | {q} | {s[q]:+.5f} | {vd:+.5f} | {vb:+.5f} | {abs(vd - s[q]):.5f} | {abs(vb - s[q]):.5f} |")
(here / "step2_summary.md").write_text("\n".join(lines) + "\n")

P("\n## 9. Row I (elastic-centre offset in EI_edge about the reference axis, closed form with stored offsets): Delta = EA_a (x_S0^2 - x_a^2) / EI_edge_a")
for e in FOUR:
    r, s = R[e], stored(S0, e)
    xa = r["a"]["K"]["offset_c"]
    P(f"* eta {e:.2f}: x_S0 {s['offset_c']:+.4f}, x_a {xa:+.4f}, Delta_I = {100 * r['a']['K']['EA'] * (s['offset_c'] ** 2 - xa ** 2) / r['a']['K']['edge']:+.2f} % (a consequence of D and B moving the elastic centre, not an independent difference; shown only against the pre-set bound |Delta| <= 2 %)")
(here / "step2_summary.md").write_text("\n".join(lines) + "\n")
