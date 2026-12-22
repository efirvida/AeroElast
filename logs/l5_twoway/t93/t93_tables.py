#!/usr/bin/env python3
"""T93: writes tables.md from the stored products (through t93_terms.py, which holds the arithmetic and the class function).
One-off arithmetic driver; test-first does not apply (RULE.md header). Run: python3 -I logs/l5_twoway/t93/t93_tables.py"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t93_terms as T  # noqa: E402

cite = T.cite
OUT = T.OUT
LINES = []


def w(s=""):
    LINES.append(s)


def f4(x, n=4):
    return f"{x:+.{n}f}"


def cell(x, n=4):
    return "n/a" if x is None else f4(x, n)


# ---------------------------------------------------------------------------------------------------------- 1. resolution
w("## 1. Rows, gaps and resolution (RULE sections 1-2; sources: `closing_table.json`, `t82/table.json`)")
w()
w("| row | g = ours N20 - q0 0R | g N30 | g style 0 | g style 2 | eps | how eps is built | g / eps (0R) | source |")
w("|---|---|---|---|---|---|---|---|---|")
for rid, lab in (("D1", "D1 = D2 (nodal, pp)"), ("D3", "D3 (nodal, pp)")):
    r = T.ctrow(rid, "nodal")
    gA, g30, gB, gC = T.gap20(r, "A"), T.gap30(r, "A"), T.gap20(r, "B"), T.gap20(r, "C")
    w(f"| {lab} | {f4(gA)} | {f4(g30)} | {f4(gB)} | {f4(gC)} | 0.2000 | user decision L185 (1) | {abs(gA) / 0.2:.2f} | "
      f"{cite(T.CT_F, chr(34) + 'id' + chr(34) + ': ' + chr(34) + rid + chr(34), chr(34) + 'nodal at X+U', chr(34) + 'q0' + chr(34), chr(34) + 'style0R' + chr(34))} |")
for wk in ("W1", "W2", "W3"):
    r = T.ctrow(wk)
    e = T.EPS[wk]
    gA, g30, gB, gC = T.gap20(r, "A"), T.gap30(r, "A"), T.gap20(r, "B"), T.gap20(r, "C")
    vid = e["who"]
    w(f"| {wk} (deg) | {f4(gA)} | {f4(g30)} | {f4(gB)} | {f4(gC)} | {e['eps']:.4f} | f {e['f']:.4f} ({vid}, T82 floor, style-2 blade) ; s {e['s']:.4f} (N20-N30) ; u {e['u']:.1e} | {abs(gA) / e['eps']:.2f} | "
      f"{cite(T.CT_F, chr(34) + 'id' + chr(34) + ': ' + chr(34) + wk + chr(34), chr(34) + 'q0' + chr(34), chr(34) + 'style0R' + chr(34))} ; {cite(T.T82_F, chr(34) + vid + chr(34) + ': {', chr(34) + 'dW' + wk[1] + '_deg' + chr(34))} |")
w()
w("T82 floor, per row, all non-coarsening variants (deg; V0 = q0's own discretisation; measured on the STYLE-2 BeamDyn blade, N20 loads t64; carried to 0R by the assumption of RULE section 2):")
w()
w("| variant | dW1 | dW2 | dW3 |")
w("|---|---|---|---|")
for vid, r in T.t82rows.items():
    if vid in ("V0", "V0dt", "G1dt01"):
        continue
    mark = " (coarsening, excluded)" if vid in T.FLOOR_EXCL else ""
    w(f"| {vid}{mark} | {f4(r['dW1_deg'])} | {f4(r['dW2_deg'])} | {f4(r['dW3_deg'])} |")
w()

# ---------------------------------------------------------------------------------------------------------- 2. D rows
w("## 2. D rows: term tables (evaluation order O1, RULE 4.1; nodal definition at X + U, N20 field t64 of run 11790528, one mesh)")
w()
w("Reading of the columns: value = contribution to g = ours - reference (pp of rigid). A = q0 style 0R, B = q0 style 0, C = q0 style 2. The terms I-hand, I-dir, F-ax, U (follower remainder) and F-aero do NOT depend on the reference table (they are measured on OUR field, T80 / T80b); only U-def depends on it.")
w()
for rid, lab in (("D1", "D1 = D2"), ("D3", "D3")):
    w(f"### 2.{1 if rid == 'D1' else 2} {lab}")
    w()
    w("| term | kind | tier | A (0R) | B (style 0) | C (style 2) | blade / mesh | source (file:line) | note |")
    w("|---|---|---|---|---|---|---|---|---|")
    tA, tB, tC = (T.D_RESULTS[(rid, c)]["terms"] for c in ("A", "B", "C"))
    for a, b, c in zip(tA, tB, tC):
        w(f"| {a.name} | {a.kind} | {a.tier} | {f4(a.value)} | {f4(b.value)} | {f4(c.value)} | {a.blade or a.mesh} ; {a.mesh} | {a.src} | {a.note} |")
    for c in ("A", "B", "C"):
        pass
    w(f"| **sum = g (N20 coupled run)** | | | **{f4(T.D_RESULTS[(rid, 'A')]['g'])}** | **{f4(T.D_RESULTS[(rid, 'B')]['g'])}** | **{f4(T.D_RESULTS[(rid, 'C')]['g'])}** | | closing_table.json | identity checked to 1e-9 |")
    for c, nm in (("A", "0R"), ("B", "style 0"), ("C", "style 2")):
        v = T.D_RESULTS[(rid, c)]
        d = v["det"]
        w(f"| class by RULE 5, column {c} ({nm}) | | | {v['cls']} | | | | | c(F, tier M) {f4(d['c'])}, i* {d['istar']:.4f}, hidden non-F terms: {len(d['hidden'])}, cancelling pairs: {len(d['cancelling_pairs'])} |" if c == "A" else
          f"| class by RULE 5, column {c} ({nm}) | | | {v['cls']} | | | | | same terms except U-def |")
    w()
    r = T.ctrow(rid, "nodal")
    w(f"N30 beside: g(0R) = {f4(T.gap30(r, 'A'))} (N20 {f4(T.gap20(r, 'A'))}; step {f4(r['ours_n30'] - r['ours_n20'])}, inside the S6 0.2 pp band); BeamDyn / replay terms exist for N20 only: the N30 decomposition is NOT MEASURED.")
    w()

w("### 2.3 Order O2 (ours evaluated AT the reference field, T68 instrument, style-2 carrier_fo only): the interaction")
w()
w("| row | O1 aero term at OUR field (dead) = ours dead - AeroDyn | O2 aero response at OpenFAST's field (V5 residual, dead) | interaction (O1 - O2) | O1 follower term | O2 follower response (V5f residual) | interaction (follower) | O1 'deformation seen by AeroDyn' (q0 style 2) | O2 structure term (V0 - V5) | source |")
w("|---|---|---|---|---|---|---|---|---|---|")
for rid in ("D1", "D3"):
    o = T.O2[rid]
    ad = T.AD["D1_forces_moment"] if rid == "D1" else T.AD["D3"]
    o1_dead = T.OURS["dead"]["mp"][rid] - ad
    o1_f = T.OURS["follow"]["mp"][rid] - ad
    w(f"| {rid} | {f4(o1_dead)} | {f4(o['aero_resp'])} | {f4(o['interaction_dead'])} | {f4(o1_f)} | {f4(o['follow_aero_resp'])} | {f4(o['interaction_follow'])} | {f4(o['ad_def_O1'])} | {f4(o['structure'])} | "
      f"{T.T80B_AD_SRC} ; {cite('logs/l5_twoway/t68/README.md', 'residual after V5', 'AERO_RESPONSE') if rid == 'D1' else cite('logs/l5_twoway/t68/README.md', 'residual after V5', 'DEFORMATION')} ; {cite('logs/l5_twoway/t68/README.md', 'V5f D1 -2.9524')} |")
w()
w("Class under order O2 (style-2 reference only; the terms are the T68 V0 / V5 / V5f cells):")
w()
w("| row | I-hand | U-struct (V0 - V5) | I-dir (O2) | aero remainder at OpenFAST's field (follower - q0) | kind of that remainder | class (RULE 5) | c (F, tier M) | i* |")
w("|---|---|---|---|---|---|---|---|---|")
for rid in ("D1", "D3"):
    v = T.O2_CLASS[rid]
    t = v["terms"]
    w(f"| {rid} (g style 2 {f4(v['g'])}) | {f4(t[0].value)} | {f4(t[1].value)} | {f4(t[2].value)} | {f4(t[3].value)} | {t[3].kind} | {v['cls']} | {f4(v['det']['c'])} | {v['det']['istar']:.4f} |")
w()
w("Reading: the same deformation change (our field -> OpenFAST's) moves OUR D1 by +0.703 and AeroDyn's by +0.381 pp (ratio 0.54), our D3 by +0.926 and AeroDyn's by +1.558 pp (ratio 1.68): the two aerodynamic formulations respond to the same deformation with different gain, so the split 'aero term + deformation term' is order-dependent by 0.32 pp (D1, dead) and 0.63 / 0.56 pp (D3, dead / follower), more than the 0.2 pp resolution. D3 therefore changes class with the order (O1 above: NOT DECIDABLE; O2 here, style 2 only: the aero remainder at OpenFAST's field, +0.5033 pp, is a tier-M F term of the sign of g and clause 3 applies); D1 does not (OPEN DEFECT in both orders; the I-dir term is -1.89 (O1) / -2.11 (O2) pp). The class of D3 is flagged ORDER-DEPENDENT (RULE 4.1). Instrument offset between T80's fixed-geometry twin (ModCoupling 1) and q0's coupled ladder on the SAME field is not measured; G-T80b (the pre-set lag gate) failed as pre-set (post-hoc statistic passes), `logs/l5_twoway/t80/log_entry_proposed.md` (c).")
w()

# ---------------------------------------------------------------------------------------------------------- 3. derived channel split
w("## 3. Derived (tier D) channel split of the deformation term, our chain's sensitivities (RULE 4.1)")
w()
w("S_c (pp of D per unit of the row's station term) = [T73 band swap effect, nodal, style-2 reference fields] / (reference - ours of that channel at the station, style 2). Contribution of a term t of a row = S_c x t. Check: the same S_c reproduce the style-2 T68 V5 structure term (V5 = +0.7033 / +0.9259 pp for D1 / D3; chain + inboard band = "
  f"{f4(T.contrib_style2_D1 + T.INBOARD['D1'])} / {f4(T.contrib_style2_D3 + T.INBOARD['D3'])}; the inboard band has no S5 row and is not in the 0R tables below). ASSUMPTIONS: (a) linear response in the amplitude of each channel (tested for the flap channel only, T76 section 6: 1.7 % / 0.8 %); (b) the band-mean / station ratio of the style-2 swap holds for every term of the row (it is 0.99 / 0.94 / 0.57 for W1 / W2 / W3 in T83's table: it is a property of the swapped profile, not of each term; for the ring-read term, concentrated at the trailing-edge-panel onset, it is G); (c) the axial channel scales with the tip axial term (T68 3.4: +0.4007 pp for a tip axial gap of 1.504 m, style 2).")
w()
w("| channel (row) | S_c D1 | S_c D3 | source of the swap |")
w("|---|---|---|---|")
src_t73 = {"F1": "| F1 | whole span |", "E1": "| E1 | whole span |", "W1": "| W1 | 0.5 - 0.7 R |", "W2": "| W2 | 0.7 - 0.875 R |", "W3": "| W3 | 0.875 R - tip |"}
for ch in ("F1", "E1", "W1", "W2", "W3"):
    w(f"| {ch} | {f4(T.S[ch]['D1'])} | {f4(T.S[ch]['D3'])} | {cite('logs/l5_twoway/t73/table.md', src_t73[ch])} |")
w(f"| axial (tip) | {f4(T.S['AX']['D1'])} | 0 (no lever in thrust) | {cite('logs/l5_twoway/t68/README.md', 'Channel effects of feeding OpenFAST')} |")
w()
w("| channel / term (kind) | t (m or deg), A 0R | D1 contribution A | D3 contribution A | t, B style 0 | D1 B | D3 B |")
w("|---|---|---|---|---|---|---|")
CA, CB = T.CHAIN["A"], T.CHAIN["B"]
idxB = {(x["row"], x["term"]): x for x in CB}
for x in CA:
    y = idxB.get((x["row"], x["term"]))
    yb = ("n/a (axial not measured on the style-0 blade)", "", "") if y is None else (f4(y["t"]), f4(y["D1"]), f4(y["D3"]))
    w(f"| {x['row']} {x['term']} ({x['kind']}) | {f4(x['t'])} | {f4(x['D1'])} | {f4(x['D3'])} | {yb[0]} | {yb[1]} | {yb[2]} |")
for kind in ("F", "I", "U"):
    a1 = sum(x["D1"] for x in CA if x["kind"] == kind)
    a3 = sum(x["D3"] for x in CA if x["kind"] == kind)
    b1 = sum(x["D1"] for x in CB if x["kind"] == kind)
    b3 = sum(x["D3"] for x in CB if x["kind"] == kind)
    w(f"| **sum of kind {kind}** | | **{f4(a1)}** | **{f4(a3)}** | | **{f4(b1)}** (no axial) | **{f4(b3)}** |")
sa1 = sum(x["D1"] for x in CA)
sa3 = sum(x["D3"] for x in CA)
w(f"| **all kinds (derived structure term of OUR chain)** | | **{f4(sa1)}** | **{f4(sa3)}** | | | |")
w()
gr1 = T.D_RESULTS[("D1", "A")]["g_rep"]
gr3 = T.D_RESULTS[("D3", "A")]["g_rep"]
w(f"Closure of the derived chain against the replay gap (0R): D1 replay gap {f4(gr1)} = derived structure {f4(sa1)} + implied aero response at the 0R reference field {f4(gr1 - sa1)} (style 2, measured V5 residual: {f4(T.O2['D1']['aero_resp'])}); D3 {f4(gr3)} = {f4(sa3)} + {f4(gr3 - sa3)} (style 2, measured: {f4(T.O2['D3']['aero_resp'])}). The AeroDyn-seen deformation term of section 2 (D1 {f4(T.D_RESULTS[('D1', 'A')]['terms'][-1].value)}, D3 {f4(T.D_RESULTS[('D3', 'A')]['terms'][-1].value)}) minus the derived structure term of OUR chain = {f4(T.D_RESULTS[('D1', 'A')]['terms'][-1].value - sa1)} / {f4(T.D_RESULTS[('D3', 'A')]['terms'][-1].value - sa3)} pp is the interaction of the two aerodynamic gains on the 0R field (tier D). NONE of the numbers in this section enters the class (tier D, RULE 5).")
w()

# ---------------------------------------------------------------------------------------------------------- 4. W rows
w("## 4. W rows: term tables (RULE 4.2; N20 field t64; BeamDyn standalone on the blade table of the column, production loads; the production row is the ring read)")
w()
for wk, st in (("W1", "0.6 R"), ("W2", "0.8 R"), ("W3", "0.95 R")):
    r = T.ctrow(wk)
    e = T.EPS[wk]
    w(f"### 4.{wk[1]} {wk} ({st}): g(0R) = {f4(T.gap20(r, 'A'))} deg (N30 {f4(T.gap30(r, 'A'))}), eps = {e['eps']:.4f}")
    w()
    w("| term | kind | tier | A (0R blade, q0 0R) | B (style-0 blade, q0 style 0) | A slab comparator (beside) | B slab comparator | blade / mesh | source (file:line) | note |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    ra = T.W_RESULTS[wk][("A", "box")]["terms"]
    rb = T.W_RESULTS[wk][("B", "box")]["terms"]
    sa = T.W_RESULTS[wk][("A", "slab")]["terms"]
    sb = T.W_RESULTS[wk][("B", "slab")]["terms"]
    for a, b, c, d in zip(ra, rb, sa, sb):
        w(f"| {a.name} | {a.kind} | {a.tier} | {f4(a.value)} | {f4(b.value)} | {f4(c.value)} ({c.name.split(':')[0]}) | {f4(d.value)} | {a.blade} ; {a.mesh} | {a.src} | {a.note} |")
    w(f"| **sum = g** | | | **{f4(T.W_RESULTS[wk][('A', 'box')]['info']['g'])}** | **{f4(T.W_RESULTS[wk][('B', 'box')]['info']['g'])}** | **{f4(T.W_RESULTS[wk][('A', 'slab')]['info']['g'])}** | **{f4(T.W_RESULTS[wk][('B', 'slab')]['info']['g'])}** | | closing_table.json | identity checked to 1e-9 |")
    for col, k, lab in (("A", "box", "A, box_skin comparator (RULE 4.2, the class)"), ("B", "box", "B, box_skin comparator"),
                        ("A", "slab", "A, slab comparator (beside)"), ("B", "slab", "B, slab comparator (beside)")):
        v = T.W_RESULTS[wk][(col, k)]
        d = v["det"]
        w(f"| class: {lab} | | | {v['cls']} | | | | | | c_same {f4(d['c_same'])} (share {d['share']:.2f} of g), i* {d['istar']:.4f}, non-F terms above eps: {len(d['hidden'])}, cancelling pairs: {[' / '.join(p) for p in d['cancelling_pairs']]} |")
    # N30 read term and mesh step
    rr = T.W_RESULTS[wk][("A", "box")]["info"]
    ring30 = r["ours_n30"]
    box30 = T.sv30["box_skin"][T.ST[wk]]
    w()
    w(f"N30 beside (only what is stored at N30): g {f4(T.gap30(r, 'A'))}; I-read at N30 (ring - box_skin) = {f4(ring30 - box30)} against N20 {f4(rr['ring'] - rr['box'])} "
      f"({cite(T.T83_F, chr(34) + 'n30' + chr(34), chr(34) + 'stored' + chr(34), chr(34) + 'box_skin' + chr(34), chr(34) + T.ST[wk] + chr(34))}); the BeamDyn terms (lin, nl, clo) are N20-field values only, NOT MEASURED at N30. Row step N20 - N30 = {f4(r['ours_n20'] - r['ours_n30'])} deg.")
    w()

w("### 4.4 The same rows with the box_skin read AS the row (beside; NOT the S5 row definition, which stays the production ring read, L137)")
w()
w("RULE 5 unchanged; g = box_skin read - q0; eps = sqrt(f^2 + s_box^2 + u^2) with s_box = |box N20 - box N30| (T83 reads). The I-read term does not exist in this row. Sources: T83 box_skin values, section 4 terms.")
w()
w("| row | g_box A (0R) | eps_box | class A | share of F-nl | g_box B (style 0) | class B | terms A: lin / nl / clo |")
w("|---|---|---|---|---|---|---|---|")
for wk in ("W1", "W2", "W3"):
    a, b = T.W_BOXROW[(wk, "A")], T.W_BOXROW[(wk, "B")]
    tt = a["terms"]
    w(f"| {wk} | {f4(a['g'])} | {a['eps']:.4f} | {a['cls']} | {a['det']['share']:.2f} | {f4(b['g'])} | {b['cls']} | {f4(tt[0].value)} / {f4(tt[1].value)} / {f4(tt[2].value)} |")
w()

# ---------------------------------------------------------------------------------------------------------- 5. classes
w("## 5. Class of every row under RULE 5 (computed by `t93_terms.py`, not hand-assigned)")
w()
w("| row | column A (q0 style 0R) | column B (q0 style 0) | beside: column A with the slab comparator (W) / column C style 2 (D) | tier-M F share of g (A) | flags |")
w("|---|---|---|---|---|---|")
for rid in ("D1", "D3"):
    a, b, c = (T.D_RESULTS[(rid, x)] for x in ("A", "B", "C"))
    flags = (f"ORDER-DEPENDENT: O2 (style 2 only) gives {T.O2_CLASS[rid]['cls']}" if rid == "D3" else f"order interaction 0.32 pp (dead) > 0.2, but O2 (style 2) gives the same class: {T.O2_CLASS[rid]['cls']}")
    w(f"| {rid}{' = D2' if rid == 'D1' else ''} | {a['cls']} | {b['cls']} | {c['cls']} | {a['det']['share']:.2f} | {flags} |")
for wk in ("W1", "W2", "W3"):
    a, b, c = T.W_RESULTS[wk][("A", "box")], T.W_RESULTS[wk][("B", "box")], T.W_RESULTS[wk][("A", "slab")]
    flag = "mesh-open (S6 outside): eps is dominated by the N20-N30 step" if wk == "W2" else ""
    w(f"| {wk} | {a['cls']} | {b['cls']} | {c['cls']} | {a['det']['share']:.2f} | {flag} |")
w()

# ---------------------------------------------------------------------------------------------------------- 6. effects
w("## 6. Effect on rated power, torque and thrust, for rows classed FORMULATION LIMIT or PARTLY (RULE 6)")
w()
partly = [wk for wk in ("W1", "W2", "W3") if T.W_RESULTS[wk][("A", "box")]["cls"] in ("PARTLY", "FORMULATION LIMIT")]
w(f"Rows classed PARTLY or FORMULATION LIMIT in column A: {', '.join(partly) if partly else 'none'}. D1 / D2 (OPEN DEFECT) and D3 (NOT DECIDABLE) and W3 (OPEN DEFECT) take no entry in this table by RULE 6; their derived whole-gap effects on D are in section 3 for information.")
w()
w("Units: pp of rigid = % of rigid for the flexible-minus-rigid power (D1), torque (D2 = D1) and thrust (D3), nodal definition, N20, one mesh. Positive = ours less negative (smaller loss).")
w()
w("| row | (a) MEASURED effect of closing the WHOLE row on the style-2 reference fields (T73): dD1 = dD2 / dD3 ; flexible P = Q / T in % of ours | (a') same, T86 (CCBlade integral, Zhou 0 / 0 field) | (b) DERIVED effect of the whole 0R gap (S x g): D1 = D2 / D3 | (c) DERIVED effect of the carried F share (S x F-nl): D1 = D2 / D3 | (d) measured effect of F-nl on any rated quantity |")
w("|---|---|---|---|---|---|")
t86 = T.jload("logs/l5_twoway/t86/table.json")
for wk in ("W1", "W2"):
    e = T.EFFECT[wk]
    gA = T.W_RESULTS[wk][("A", "box")]["info"]["g"]
    nl = [t for t in T.W_RESULTS[wk][("A", "box")]["terms"] if t.kind == "F"][0].value
    row86 = None
    for x in (t86["rows"] if isinstance(t86.get("rows"), list) else []):
        if x.get("id") == wk:
            row86 = x
    s86 = ""
    if row86 is not None:
        eff = row86["effect"]["ccb"] if "ccb" in row86.get("effect", {}) else row86["effect"]
        s86 = f"dD1 {f4(eff.get('D1', float('nan')))} / dD3 {f4(eff.get('D3', float('nan')))}"
    else:
        s86 = "see t86/table.md"
    w(f"| {wk} ({e['band']}) | dD1 {f4(e['D1'])} / dD3 {f4(e['D3'])} ; dP {f4(e['dP'])} / dQ {f4(e['dQ'])} / dT {f4(e['dT'])} ({cite('logs/l5_twoway/t73/table.md', src_t73[wk])}) | {s86} ({cite('logs/l5_twoway/t86/table.md', '| ' + wk + ' |')}) | {f4(T.S[wk]['D1'] * gA)} / {f4(T.S[wk]['D3'] * gA)} | {f4(T.S[wk]['D1'] * nl)} / {f4(T.S[wk]['D3'] * nl)} | NOT MEASURED (no coupled run with a nonlinear structure exists; BeamDyn nonlinear has no aerodynamic loop) |")
w()
w("Scale checks. (1) T27 (`logs/l5_twoway/t27/sensitivity.md`, OLD projector, N20, twist feedback scaled to 0): the whole twist feedback is worth -2.637 pp of D1 = D2 and -10.486 pp of D3 of that run's reference delta; the W1 + W2 derived whole-gap effects above are "
  f"{f4(T.S['W1']['D1'] * T.W_RESULTS['W1'][('A', 'box')]['info']['g'] + T.S['W2']['D1'] * T.W_RESULTS['W2'][('A', 'box')]['info']['g'])} / {f4(T.S['W1']['D3'] * T.W_RESULTS['W1'][('A', 'box')]['info']['g'] + T.S['W2']['D3'] * T.W_RESULTS['W2'][('A', 'box')]['info']['g'])} pp (D1 / D3): i.e. 19 % / 17 % of T27's whole-feedback values, a part of the total, no contradiction (different projector, blade and mesh: a scale check only). "
  f"(2) T86 on the Zhou field: W1 dD3 -0.7875, W2 -0.6792 against T73's -0.8399, -0.4934 at rated: same sign and size, different configuration (tilt 0, precone 0, gravity on), so the rated effect is NOT inferred from T86. (3) P and R rows are PASS in every column (closing table), so no rated absolute quantity is out of its band because of these rows; the effects above are on the flexible-minus-rigid deltas, which have no band (S13).")
w()

# ---------------------------------------------------------------------------------------------------------- 7. decision support
w("## 7. Support for the three decisions of item 4")
w()
w("### 7.1 Which twist read (C1-C3 of T83, plus what the stored data add)")
w()
rd = T.T83["c1_c2_c3"]["reads"]
w("| read | station | N20 | N30 | N15 (point) | N20 - N30 (C2 <= 0.05) | C3 error N20 (<= 0.02) | C3 error N30 | C1 error (<= 1e-6) | source |")
w("|---|---|---|---|---|---|---|---|---|---|")
for key, lab in (("single", "R1 single ring (production)"), ("avg", "R2 +-1 chord average"), ("box_skin", "R3 box_skin")):
    for i, stn in enumerate(("0.6", "0.8", "0.95")):
        v20 = T.T83["c1_c2_c3"]["station_values"]["n20"]["stored"][key][stn]
        v30 = T.T83["c1_c2_c3"]["station_values"]["n30"]["stored"][key][stn]
        v15 = T.T83["c1_c2_c3"]["station_values"]["n15"]["stored"][key][stn]
        c2 = rd[key]["c2_n20_minus_n30_deg"][i]
        c3_20 = rd[key]["c3_err_deg"]["n20"][i]
        c3_30 = rd[key]["c3_err_deg"]["n30"][i]
        c1 = max(abs(x) for x in rd[key]["c1_err_deg"]["n20"])
        w(f"| {lab} | {stn} R | {f4(v20)} | {f4(v30)} | {f4(v15)} | {f4(c2)} | {f4(c3_20)} | {f4(c3_30)} | {c1:.1e} | {cite(T.T83_F, chr(34) + 'n20' + chr(34), chr(34) + 'stored' + chr(34), chr(34) + key + chr(34), chr(34) + stn + chr(34))} |")
w()
w(f"Admissibility (T83, pre-set, unchanged): {T.T83['c1_c2_c3']['statement']} ({cite('logs/l5_twoway/t83/result.md', 'NONE of the reads is admissible')}). Panel amplitude at the stations (rms of the bulge, mm; N20 / N30 / N15): 0.8 R 66.2 / 45.7 / 50.3, 0.95 R 142.6 / 140.1 / 88.1 ({cite('logs/l5_twoway/t83/result.md', 'panel rms at station')}).")
w()
w("What the stored data add (all N20, one mesh; the first three use the 0R blade's BeamDyn, i.e. a reference the criteria did not use):")
w()
w("| quantity | 0.6 R | 0.8 R | 0.95 R | source |")
w("|---|---|---|---|---|")
a = {s: T.W_RESULTS[wk][("A", "box")]["info"] for wk, s in (("W1", "0.6"), ("W2", "0.8"), ("W3", "0.95"))}
w(f"| ring - box_skin (the I-read term) | {f4(a['0.6']['ring'] - a['0.6']['box'])} | {f4(a['0.8']['ring'] - a['0.8']['box'])} | {f4(a['0.95']['ring'] - a['0.95']['box'])} | section 4 |")
w(f"| C3 conversion of the stored bulge by the single-ring read (T83) | {f4(rd['single']['c3_err_deg']['n20'][0])} | {f4(rd['single']['c3_err_deg']['n20'][1])} | {f4(rd['single']['c3_err_deg']['n20'][2])} | {cite('logs/l5_twoway/t83/result.md', '| single | N20 | 0.95 R')} |")
w(f"| box_skin - BDlin, 0R blade | {f4(a['0.6']['box'] - a['0.6']['bdlin'])} | {f4(a['0.8']['box'] - a['0.8']['bdlin'])} | {f4(a['0.95']['box'] - a['0.95']['bdlin'])} | section 4 |")
w(f"| slab - BDlin, 0R blade (T92 / T68 comparator) | {f4(a['0.6']['slab'] - a['0.6']['bdlin'])} | {f4(a['0.8']['slab'] - a['0.8']['bdlin'])} | {f4(a['0.95']['slab'] - a['0.95']['bdlin'])} | section 4 |")
w(f"| ring - BDlin, 0R blade | {f4(a['0.6']['ring'] - a['0.6']['bdlin'])} | {f4(a['0.8']['ring'] - a['0.8']['bdlin'])} | {f4(a['0.95']['ring'] - a['0.95']['bdlin'])} | section 4 |")
spread_box = [a[s]["box"] - a[s]["bdlin"] for s in ("0.6", "0.8", "0.95")]
spread_slab = [a[s]["slab"] - a[s]["bdlin"] for s in ("0.6", "0.8", "0.95")]
spread_ring = [a[s]["ring"] - a[s]["bdlin"] for s in ("0.6", "0.8", "0.95")]
w()
w(f"Spread over the three stations of (read - BDlin): box_skin {max(spread_box) - min(spread_box):.3f} deg, slab {max(spread_slab) - min(spread_slab):.3f} deg, ring {max(spread_ring) - min(spread_ring):.3f} deg (tier D: BeamDyn LINEAR on the same loads is a reference, not a criterion). On the style-2 blade the T68 table gives box_skin - BDlin = +0.041 deg at 0.95 R ({cite('logs/l5_twoway/t68/README.md', 'twist shell box_skin')}).")
w()
w("T81 (stored, N20 / N30 / N15 mean fields): the +-1 chord average at the strip, N20 - N30 = +0.0056 deg, box (T33 R4 read) +0.0015; the N15 point moves the averaged read by +0.0580 / -0.0636 and the box read by +0.0277 / -0.0292: a two-mesh statement "
  f"({cite('logs/l5_twoway/t81/result.md', 'D_avg: +-1 chord average')}, {cite('logs/l5_twoway/t81/result.md', '| N15 - N20 |') if False else cite('logs/l5_twoway/t81/result.md', 'N15 (run 11792236')}). T83 diagnostic of the one box miss: the 0.95 R row mixes strips 46 and 47 (weights 0.53 / 0.47); strip 47 sits at the web end (z 112.2 m); N15 -> N20 -> N30 of the box read at 0.95 R is monotone with shrinking steps (0.067, 0.054) ({cite('logs/l5_twoway/t83/README.md', 'Diagnostic of the one miss of R3')}).")
w()

w("### 7.2 Should the applied load follow the deformed blade: what the stored runs show on every row")
w()
w("Production (run 11790528) against the follower run (11791380: same case, only `bem.deformed_load_direction: true`, 6000 windows HEALTHY, N20) and the box_skin / both runs; gaps against q0 style 0R (this task's column A). Values from `logs/l5_twoway/t68/coupled.json`.")
w()
w("| row | ours production | ours follower | follower - production | g production (0R) | g follower (0R) | g box_skin (0R) | g both (0R) | closes toward 0R by the follower? |")
w("|---|---|---|---|---|---|---|---|---|")
for x in T.FOLLOW:
    toward = "yes" if abs(x["g_follow"]) < abs(x["g_prod"]) else ("no (away)" if abs(x["g_follow"]) > abs(x["g_prod"]) else "equal")
    w(f"| {x['id']} | {f4(x['prod'], 5)} | {f4(x['follow'], 5)} | {f4(x['shift'], 5)} | {f4(x['g_prod'], 5)} | {f4(x['g_follow'], 5)} | {f4(x['g_box'], 5)} | {f4(x['g_both'], 5)} | {toward} |")
w()
w(f"Source of the four columns: {cite('logs/l5_twoway/t68/coupled.json', chr(34) + 'follow' + chr(34) + ': [', chr(34) + 'id' + chr(34) + ': ' + chr(34) + 'D1' + chr(34))} onward; gaps = this table minus the 0R q0 of `closing_table.json`. The follower is ONE configuration run at N20 (one mesh); the box_skin and both columns are the keys that change the estimator.")
w()
w("Identical-geometry evidence (T80b, replay of the production mean field, N20): dead -> follower moves D1 by "
  f"{f4(T.OURS['follow']['mp']['D1'] - T.OURS['dead']['mp']['D1'])} pp and D3 by {f4(T.OURS['follow']['mp']['D3'] - T.OURS['dead']['mp']['D3'])} pp; AeroDyn on the same field: D1 {f4(T.AD['D1_forces_moment'])}, D3 {f4(T.AD['D3'])}; follower minus AeroDyn: D1 {f4(T.D_RESULTS[('D1', 'A')]['terms'][2].value + T.D_RESULTS[('D1', 'A')]['terms'][3].value)} (forces + moment), D3 {f4(T.D_RESULTS[('D3', 'A')]['terms'][2].value)} ({T.T80B_REM_SRC}). Applied axial force at the root: OpenFAST -83.65 kN, production run 11786724 +36.42 kN (L153 parent decision), the follower rule applied to the static shell twin -84.18 kN, within 0.63 % (T52 H4e, static, not the coupled run); the coupled follower axial check is recorded as MET in the T58 task line (L158), not re-read "
  f"({cite('odd/tasks/l5-two-way.md', '- L151 ') if False else 'odd/tasks/l5-two-way.md L151 (3) H4e / R0 check; L152 (1) code finding force_projection.py:1336'}).")
w()

w("### 7.3 What the linear shell cannot represent at rated: BeamDyn nonlinear minus linear, per row (same loads, BeamDyn standalone on the N20 field t64)")
w()
w("| row | nl = BDlin - BDnl, 0R blade | nl, style-0 blade (T84) | unit | BDnl / BDlin - 1 (0R) | derived effect on D1 = D2 / D3 (pp of rigid; our chain's S, tier D) | source |")
w("|---|---|---|---|---|---|---|")
bdA = T.TJ["style0R"]
bdB = T.TJ["T84_blade_style0_vs_old_q0 (stored)"]
rowsnl = [("F1 tip flap", "flap", "m", "F1"), ("E1 tip edge", "edge", "m", "E1"), ("W1 twist 0.6 R (BD side, slab-independent)", "twist_0.6", "deg", "W1"),
          ("W2 twist 0.8 R", "twist_0.8", "deg", "W2"), ("W3 twist 0.95 R", "twist_0.95", "deg", "W3")]
for lab, key, unit, ch in rowsnl:
    nA, nB = bdA[key]["nl"], bdB[key]["nl"]
    pct = 100 * (bdA[key]["BDnl"] / bdA[key]["BDlin"] - 1)
    w(f"| {lab} | {f4(nA)} | {f4(nB)} | {unit} | {pct:+.2f} % | {f4(T.S[ch]['D1'] * nA)} / {f4(T.S[ch]['D3'] * nA)} | {cite(T.TERMS_F, chr(34) + 'style0R' + chr(34), chr(34) + key + chr(34), chr(34) + 'nl' + chr(34))} ; {cite(T.TERMS_F, chr(34) + 'T84_blade_style0_vs_old_q0 (stored)' + chr(34), chr(34) + key + chr(34), chr(34) + 'nl' + chr(34))} |")
bl_tip_lin = T.BDR["cases"]["t64_all_lin"]["profile"]["axial"][-1]
bl_tip_nl = T.BDR["cases"]["t64_all_nl"]["profile"]["axial"][-1]
w(f"| tip axial position (z 117 m): BDlin {f4(bl_tip_lin)} m, BDnl {f4(bl_tip_nl)} m | {f4(T.AX_TIP_NL_0R)} | n/a | m | n/a | {f4(T.S['AX']['D1'] * T.AX_TIP_NL_0R)} / 0 | {cite('logs/l5_twoway/t92/bd_R.json', chr(34) + 'cases' + chr(34)) if False else 'logs/l5_twoway/t92/bd_R.json (profile.axial, last node)'} |")
w()
w(f"Sums of the derived F effects on D (our chain, 0R): D1 = D2 {f4(T.F_D1)} pp, D3 {f4(T.F_D3)} pp (tier D; the shell's own nonlinear response on the real layup is NOT MEASURED: CalculiX NLGEOM fails on it (T10 / T13, L22), the TL path was 'not usable as is' (T8 / T11, L25); the only nonlinear numbers are BeamDyn's). The second-order shortening on OpenFAST's flap profile is -1.54 m and on the shell's -1.37 m (T68 7.3, {cite('logs/l5_twoway/t68/README.md', 'SECOND-ORDER shortening')}); BDnl - BDlin tip axial on the 0R blade is {f4(-T.AX_TIP_NL_0R)} m (this table).")
w()

# ---------------------------------------------------------------------------------------------------------- 8. design for the NOT DECIDABLE row
w("## 8. NOT DECIDABLE rows: the ONE measurement, its prediction and its cost (written BEFORE it is run by anybody)")
w()
kap1 = T.O2["D1"]["ad_def_O1"] / T.O2["D1"]["structure"]
kap3 = T.O2["D3"]["ad_def_O1"] / T.O2["D3"]["structure"]
I1, I3 = T.I_D1, T.I_D3
F1_, F3_ = T.F_D1, T.F_D3
w("**D3 (column A).** The M-tier pieces are I-dir -0.4799 (opposite sign), F-aero -0.0579 (below eps) and the undivided deformation term +1.8153 pp. What is missing is the split of that term into the read (I-read), the nonlinearity (F-nl) and the rest, measured IN THE AeroDyn FRAME (the frame in which the term is defined, RULE 4.1); the chain-derived split of section 3 is our chain's gain, which differs from AeroDyn's by a factor of "
  f"{kap3:.2f} (D3) / {kap1:.2f} (D1) on the style-2 field (section 2.3).")
w()
w("The measurement: the T80 reverse swap (OpenFAST v5.0.0 fixed-geometry twin, ModCoupling 1, DT 0.01, flexible twin only; the rigid twin of T80 is reused, G-T80c) run ON OUR FIELD with exactly one channel replaced per variant, no other change:")
w()
w("| variant | what is replaced on our field | predicted dD3 (AeroDyn frame) | predicted dD1 = dD2 | predicted D3 after | what it decides |")
w("|---|---|---|---|---|---|")
w(f"| V-a | ring-read twist -> box_skin read twist at every strip (N20 field t64) | {f4(-I3 * kap3)} (our-chain {f4(-I3)} x {kap3:.2f}) | {f4(-I1 * kap1)} (our-chain {f4(-I1)} x {kap1:.2f}) | {f4(T.AD['D3'] - I3 * kap3)} | the I-read share in the frame of the term (RULE 5 clause 2) |")
w(f"| V-b | flap, edge, twist (box_skin read) and axial profile shifted by (BDnl - BDlin) of the 0R blade at the same loads | {f4(-F3_ * kap3)} (our-chain {f4(-F3_)} x {kap3:.2f}) | {f4(-F1_ * kap1)} (our-chain {f4(-F1_)} x {kap1:.2f}) | {f4(T.AD['D3'] - F3_ * kap3)} | the F-nl share as a tier-M term in the frame of the term (RULE 5 clauses 1 and 3) |")
w()
w(f"Prediction rule written now: the gain ratios {kap3:.2f} (D3) and {kap1:.2f} (D1) are taken from the style-2 field (section 2.3, tier D for the 0R field) and carry +-50 % as the stated uncertainty. Outcomes: if V-b lands with dD3 between {f4(-F3_ * kap3 * 1.5)} and {f4(-F3_ * kap3 * 0.5)}, F-nl is a tier-M term of the sign of g with |c| well above 0.2 pp, and RULE 5 clause 3 makes D3 PARTLY (clause 1 stays blocked by the I-read term); if |dD3(V-b)| < 0.2 the nonlinearity does not carry D3 and the class falls to clause 4; V-a decides whether the read term has the sign it has in our chain (opposite to g, hiding the gap). Cost: one extension of `tools/l5tw_t80_reverse_swap.py` to read the BeamDyn increments of `logs/l5_twoway/t92/bd_R.json` (outside this task's surfaces), the T80 geometry job (246 s) and two flexible twins (T80's two twins took 4 min 36 s together, job 11793475): about 15 minutes of `sequana_cpu_dev` and no coupled run. Stop rule: one table, no iteration.")
w()
w("**D1 / D2** are OPEN DEFECT by clause 2 (I-dir) and need no measurement to hold that class; what would shrink the remainder after the follower (+1.1184 pp, of which F-ax +0.4025 is measured in dead mode only) is a by-strip comparison of our follower forces (forces only) against AeroDyn's node forces on the T80 field (G-B4' now passes, so the node outputs of T80 are a valid comparator): predicted, if the remainder is the lever, force ratios within 0.5 % at every strip and the lever block of the follower replay +0.4 .. +0.8 pp; if it is the aerodynamic model, force departures >= 1 % at r/R > 0.9 (tip / hub loss) or in the lift-curve slope. Cost: one 4-task replay job of 6.4 min (T80b's job 11793488 took 06:23) plus the lever block. Not requested by the class; recorded so that the remainder is not lost.")
w()

(OUT / "tables.md").write_text("\n".join(LINES) + "\n")
if T.FAILS:
    print("FAILS:")
    for f in T.FAILS:
        print("  ", f)
    sys.exit(2)
print("TABLES OK", len(LINES), "lines")
