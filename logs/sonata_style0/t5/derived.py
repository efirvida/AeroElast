"""T5 derived numbers (label D: arithmetic on the measured outputs of this unit and on stored numbers; read-only). Run: scripts/aeroenv.sh python logs/sonata_style0/t5/derived.py"""
import json
from pathlib import Path
import numpy as np
T5 = Path(__file__).resolve().parent
d20 = json.loads((T5 / "d20.json").read_text())
print("TE closure share = 1 - noadh/base, shear-free GJ (L23 metric) and raw K66; stations 0.50 0.65 0.80 0.85")
for st in ("s2", "s0"):
    sf = [1 - d20["shear_free_over_deck"][e][f"{st}_noadh"]["GJ"] / d20["shear_free_over_deck"][e][st]["GJ"] for e in ("0.50", "0.65", "0.80", "0.85")]
    raw = [1 - d20["noadh_over_base"][e][st]["GJ"] for e in ("0.50", "0.65", "0.80", "0.85")]
    print(f"  {st}: shear-free " + " ".join(f"{100*x:5.1f} %" for x in sf) + " | raw K66 " + " ".join(f"{100*x:5.1f} %" for x in raw))
print("noadh / base EI_edge (shear-free EI_max) per style:", {st: [round(d20["shear_free_over_deck"][e][f"{st}_noadh"]["EI_max"] / d20["shear_free_over_deck"][e][st]["EI_max"], 4) for e in ("0.50", "0.65", "0.80", "0.85")] for st in ("s2", "s0")})
d23 = json.loads((T5 / "d23.json").read_text())
z = d23["zlist"]
solid_closed = {55: 0.068, 70: 0.083, 85: 0.161, 100: 0.147}  # L118 (l3-v2-closure.md:2066): solid closed TE (SONATA adhesive), CalculiX C3D20R, own mesh
solid_asw = {70: 0.083, 85: 0.176, 100: 0.198}              # L118: solid yaml as written (55: 0.40 not length-converged)
bd = d23["bd_rows"]
s2 = np.array(bd["control"]["son_full"])[:, 0]; s0 = np.array(bd["style0"]["son_full"])[:, 0]
n2 = np.array(bd["control"]["noadh_full"])[:, 0]; n0 = np.array(bd["style0"]["noadh_full"])[:, 0]
print("D_F BD son_full - solid closed TE (z 55 70 85 100): style 2", [round(s2[z.index(k)] - v, 3) for k, v in solid_closed.items()], " style 0", [round(s0[z.index(k)] - v, 3) for k, v in solid_closed.items()])
print("D_F BD noadh_full - solid as written (z 70 85 100):  style 2", [round(n2[z.index(k)] - v, 3) for k, v in solid_asw.items()], " style 0", [round(n0[z.index(k)] - v, 3) for k, v in solid_asw.items()])
print("D_F style 0 - style 2 (BD son_full, z 40..100):", np.round(s0 - s2, 3).tolist(), " noadh:", np.round(n0 - n2, 3).tolist())
print("recon D_F style 0 - style 2 (z 40..100):", np.round(np.array(d23["recon_D_F"]["s0"]) - np.array(d23["recon_D_F"]["s2"]), 3).tolist(), "; recon - BD, style 2 son_full:", np.round(np.array(d23["recon_D_F"]["s2"]) - s2, 3).tolist(), " style 0:", np.round(np.array(d23["recon_D_F"]["s0"]) - s0, 3).tolist())
sh = np.array(bd["stored"]["shell N20 eq"])[:, 0]
print("shell N20 eq - BD son_full: style 2", np.round(sh - s2, 3).tolist(), " style 0", np.round(sh - s0, 3).tolist())
# T73: recon at the window centre 76 (lever 0) = D_F(tip) - gap_F(tip) of the 71-81 window, shell N20 mean
import re
for k in ("s2", "s2_noadh", "s0", "s0_noadh"):
    txt = (T5 / f"d24_{k}.txt").read_text()
    blk = txt.split("=== window z 71-81")[1]
    for name in ("shell N20 mean", "solid t1_base area", "solid t1_base oml"):
        ln = next(l for l in blk.splitlines() if l.startswith(name))
        aF = float(re.search(r"a_F ([+-][0-9.]+)", ln).group(1)); dtip = float(re.search(r"D_F\(tip\) ([+-][0-9.]+)", ln).group(1)); gtip = float(re.search(r"gap_F\(tip\) ([+-][0-9.]+)", ln).group(1)); ga = float(re.search(r"gap b_F [+-][0-9.]+ a ([+-][0-9.]+)", ln).group(1)); bF = float(re.search(r"b_F ([+-][0-9.]+)", ln).group(1))
        print(f"  T73 71-81 {k:9s} {name:20s} b_F {bF:+.5f} a_F {aF:+.4f}  recon at lever 0 = a_F - gap a = {aF - ga:+.4f}; tip lever: recon {dtip - gtip:+.4f}, gap_F(tip) {gtip:+.4f}")
d22 = json.loads((T5 / "d22.json").read_text())
c, n = d22["control"], d22["style0"]
print("D22: son_full - deck (pp)  style 2 %.2f  style 0 %.2f ; noadh_full - deck: style 2 %.2f style 0 %.2f ; son_full - son_noSC: style 2 %.2f style 0 %.2f ; deck - deck_noSC %.2f" % (100*(c['bd']['son_full']-c['bd']['deck']), 100*(n['bd']['son_full']-n['bd']['deck']), 100*(c['bd']['noadh_full']-c['bd']['deck']), 100*(n['bd']['noadh_full']-n['bd']['deck']), 100*(c['bd']['son_full']-c['bd']['son_noSC']), 100*(n['bd']['son_full']-n['bd']['son_noSC']), 100*(c['bd']['deck']-c['bd']['deck_noSC'])))
print("D22 derived GJ-only estimate of the inventory: 1.0066/1.0136 =", round(1.0066/1.0136, 4), " measured style 0:", round(n['bd']['son_full'], 4), "; K66-integral ratio style0/style2:", round(n['oneD']['sonata_K66'] / c['oneD']['sonata_K66'], 4), "vs 1/1.0136 =", round(1/1.0136, 4))
d21 = json.loads((T5 / "d21.json").read_text())["rows"]
r = {k: {x["variant"]: x["twist_deg"] for x in v} for k, v in d21.items()}
for tag in ("stored", "style0"):
    t = r[tag]; deck = t["deck"]
    pp = lambda a, b: round(100 * (t[a] - t[b]) / abs(deck), 2)
    print(f"D21 {tag}: C = son_full-deck {pp('son_full','deck')} % ; SC (deck_sonSC-deck) {pp('deck_sonSC','deck')} ; mass (son_full-son_K) {pp('son_full','son_K')} ; other couplings (son_deckSC-deck) {pp('son_deckSC','deck')} ; diagonals (son_diag-deck) {pp('son_diag','deck')} ; as written (noadh_full-deck) {pp('noadh_full','deck')}")
    for lab, s in (("wf/eq -3.0827", -3.0827), ("wf/skin -3.0506", -3.0506), ("mn/eq -3.6658", -3.6658)):
        print(f"   shell {lab}: shell-BDson = {100*(s - t['son_full'])/abs(deck):+.2f} % of |deck|, shell/BDson {s/t['son_full']:.3f}")
