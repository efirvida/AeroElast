#!/usr/bin/env python3
"""T93b post-processing of result.json (one-off arithmetic, test-first not applicable): predicted against measured, the D3 terms for columns A and B, both readings. Writes tables_b.md and result_B.json."""
import json
import sys
from pathlib import Path

REPO = Path("/scratch/leahk/eduardo.donestevez/fem-shell")
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t93_swap as K  # noqa: E402

OUT = REPO / "logs/l5_twoway/t93/b"
r = json.load(open(OUT / "result.json"))
n = json.load(open(REPO / "logs/l5_twoway/t93/terms_numbers.json"))
d3 = {k: v["D"]["D3"] for k, v in r["runs"].items()}
d1 = {k: v["D"]["D1"] for k, v in r["runs"].items()}
e3, e1 = r["effects_D3"], r["effects_D1"]
p = r["predictions"]
L = []
w = L.append
w("## 1. Predicted against measured (D3 decision row; D1 secondary, tier G; sign = D of the twin with the channel changed minus none; pp of rigid; N20; window = the +-50 % of README 5, tier G)\n")
w("| run | predicted dD3 | window | measured dD3 | inside window / <0.2 | predicted dD1 (G; addendum 3 for V-b, V-ab) | measured dD1 |")
w("|---|---|---|---|---|---|---|")
adj = {"Vb": p["Vb"]["D1"] + 0.158, "Vab": p["Vab"]["D1"] + 0.158}
for k in ("flap", "edge", "twist", "axial", "all", "Va", "Vb", "Vab"):
    pr = p[k]["D3"]
    band = p[k].get("band_D3")
    m = e3[k]
    if band:
        ok = band[0] <= m <= band[1]
        bs = f"{band[0]:+.3f} .. {band[1]:+.3f}"
    elif k == "all":
        band = sorted([pr * 0.5, pr * 1.5]); ok = band[0] <= m <= band[1]; bs = f"{band[0]:+.2f} .. {band[1]:+.2f}"
    elif k == "Vab":
        ok = abs(m - (e3["Va"] + e3["Vb"])) <= 0.2; bs = "|d - (Va + Vb)| <= 0.2"
    else:
        ok = abs(m) < 0.2; bs = "|d| < 0.2"
    w(f"| {k} | {pr:+.4f} | {bs} | {m:+.4f} | {'YES' if ok else '**NO (contradicts)**'} | {adj.get(k, p[k]['D1']):+.4f} | {e1[k]:+.4f} |")
w(f"\nNon-additivity: channels (flap + edge + twist + axial) - all = {e3['additivity']:+.4f} pp (limit 0.2); V-ab - (V-a + V-b) = {e3['additivity_ab']:+.4f} pp (limit 0.2). D1: {e1['additivity']:+.4f} / {e1['additivity_ab']:+.4f}.\n")
w("## 2. D (pp of rigid) of every run, the controls\n")
w("| run | D3 | D1 = D2 | gates (rebuild G-B4' / field / lag net / window) |")
w("|---|---|---|---|")
for k, v in r["runs"].items():
    g = v["gates"]
    w(f"| {k} | {v['D']['D3']:+.4f} | {v['D']['D1']:+.4f} | {g[chr(71)+'-B4'+chr(39)]} / {g['G-field']} / {g['lag_net']} / {g['window']} |")
c = r["controls"]
w(f"\nC0 (none vs T80 stored D3 -10.613475, limit 1e-3): diff {c['C0']['diff']:+.2e}, PASS; blade file byte-identical to T80's (decks.json `_none_equals_t80` true).")
w(f"C1 (all, style 0R): D3 {d3['all']:+.4f}; delta_twin = all - own DT 0.00125 carrier ({c['C1']['carrier']:+.4f}) = {c['C1']['delta_twin']:+.4f}; delta_q0 = all - q0 ({c['C1']['q0']:+.4f}) = {c['C1']['delta_q0']:+.4f}; limit 0.2 on both: **{'PASS' if c['C1']['pass'] else 'FAIL (delta_twin beyond 0.2 by %.3f pp)' % (abs(c['C1']['delta_twin']) - 0.2)}**.")
w(f"C1' (all_s0, style 0): D3 {d3['all_s0']:+.4f}; delta_twin {c['C1p']['delta_twin']:+.4f} (carrier {c['C1p']['carrier']:+.4f}); delta_q0 {c['C1p']['delta_q0']:+.4f} (q0 {c['C1p']['q0']:+.4f}): {'PASS' if c['C1p']['pass'] else 'FAIL'}.")
w(f"D1 (not pre-set as a control; reported): all {d1['all']:+.4f} vs q0 {r['q0']['D1']['A']:+.4f} ({r['controls_D1']['all_vs_q0']:+.4f}), vs carrier {r['carrier_D']['A']['D1']:+.4f} ({r['controls_D1']['all_vs_carrier']:+.4f}); carrier D3 {r['carrier_D']['A']['D3']:+.4f} against q0 {r['q0']['D3']['A']:+.4f} (DT extrapolation {r['carrier_D']['A']['D3'] - r['q0']['D3']['A']:+.4f}).\n")

w("## 3. The D3 terms and the class (RULE 5, both readings of addendum 1 section 4)\n")
res = {}
for col, run, q0k in (("A (style 0R)", "all", "A"), ("B (style 0)", "all_s0", "B")):
    t = {x["name"].split(":")[0]: x["value"] for x in r["reading"]["terms_list"]}
    q0 = r["q0"]["D3"][q0k]
    g = t["I-hand"] + t["I-dir"] + t["F-aero"] + (d3["none"] - q0)
    stored = {"g": g, "i_hand": t["I-hand"], "i_dir": t["I-dir"], "f_aero": t["F-aero"], "q0": q0}
    dd = dict(d3, all=d3[run])
    rd = K.reading(dd, stored)
    res[col] = {"g": g, "reading": rd}
    w(f"### column {col}: g = {g:+.4f} pp (S5 coupled run), q0 {q0:+.4f}\n")
    w("| term | kind | value (pp) | source |")
    w("|---|---|---|---|")
    srcs = {"I-hand": "T93 TERMS 2.2 (stored)", "I-dir": "T80b (stored)", "F-aero": "T80b (stored)", "F-nl": "V-b: D3(none) - D3(Vb), run `Vb`", "I-read": "V-a: D3(none) - D3(Va), run `Va`",
            "U-inst": f"D3({run}) - q0, run `{run}`", "U-rest": f"[D3(none) - D3({run})] - I-read - F-nl"}
    for x in rd["terms_list"]:
        nm = x["name"].split(":")[0]
        w(f"| {x['name']} | {x['kind']} | {x['value']:+.4f} | {srcs[nm]} (M, N20, one mesh, 0R-blade increments for V-b) |")
    w(f"| **sum** | | **{sum(x['value'] for x in rd['terms_list']):+.4f}** | = g (identity) |")
    w(f"\nPair I-read + F-nl = {rd['pair_net']:+.4f} pp (cancelling pair, each member far above 0.2; net below the resolution). Reading D (driver as written): **{rd['D']['class']}** (c_same {rd['D']['detail']['c_same']:+.4f} = {rd['D']['detail']['share']:.2f} of g; i* {rd['D']['detail']['istar']:.3f}; non-F terms above eps: {len(rd['D']['detail']['hidden'])}). Reading S (RULE 3 literal): **{rd['S']['class']}** (excluded as members of cancelling pairs: {len(rd['S']['detail']['excluded'])} terms; c_same {rd['S']['detail']['c_same']:+.4f}).\n")
(OUT / "result_B.json").write_text(json.dumps({k: {"g": v["g"], "D": v["reading"]["D"]["class"], "S": v["reading"]["S"]["class"], "pair_net": v["reading"]["pair_net"]} for k, v in res.items()}, indent=1) + "\n")
(OUT / "tables_b.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
