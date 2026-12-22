#!/usr/bin/env python3
"""T93 one-off arithmetic driver (reasoning task: reads STORED json / md under logs/l5_twoway/, no run, no solver).

Implements section 4-6 of RULE.md literally (the class function is section 5). Test-first does not apply to a one-off
arithmetic driver; its checks are the identities of RULE.md section 8, and it exits non-zero when one fails.
Run:  python3 -I logs/l5_twoway/t93/t93_terms.py        (from the repository root; seconds)
Writes: logs/l5_twoway/t93/{terms_numbers.json, tables.md, terms_run.out is the caller's redirect}
"""
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path("/scratch/leahk/eduardo.donestevez/fem-shell")
L5 = ROOT / "logs/l5_twoway"
OUT = L5 / "t93"
FAILS = []


def rel(p):
    return str(Path(p).relative_to(ROOT))


def cite(path, *anchors):
    """file:line of the line holding the LAST anchor, searched sequentially (each anchor after the previous one)."""
    p = ROOT / path
    lines = p.read_text().splitlines()
    pos = 0
    for a in anchors:
        for i in range(pos, len(lines)):
            if a in lines[i]:
                pos = i
                break
        else:
            FAILS.append(f"cite: anchor {a!r} not found in {path} after line {pos + 1}")
            return f"{path}:??"
    return f"{path}:{pos + 1}"


def jload(path):
    return json.loads((ROOT / path).read_text())


def check(name, value, expect, tol):
    ok = abs(value - expect) <= tol
    if not ok:
        FAILS.append(f"check {name}: {value!r} vs {expect!r} (tol {tol})")
    return ok


# ----------------------------------------------------------------------------------------------- stored inputs
CT_F = "logs/l5_twoway/t92/closing_table.json"
CT = jload(CT_F)["rows"]
TERMS_F = "logs/l5_twoway/t92/terms.json"
TJ = jload(TERMS_F)
T83_F = "logs/l5_twoway/t83/result.json"
T83 = jload(T83_F)
T82_F = "logs/l5_twoway/t82/table.json"
T82 = jload(T82_F)
T80B_F = "logs/l5_twoway/t80/t80b.json"
T80B = jload(T80B_F)
T73 = jload("logs/l5_twoway/t73/table.json")
BDR = jload("logs/l5_twoway/t92/bd_R.json")
INSTR = jload("logs/l5_twoway/t68/instrument_reading.json")
INSTR_F = jload("logs/l5_twoway/t68/follow_replay/instrument_reading.json")
COUP = jload("logs/l5_twoway/t68/coupled.json")["rows"]


def ctrow(rid, definition_prefix=None):
    for r in CT:
        if r["id"] == rid and (definition_prefix is None or r["definition"].startswith(definition_prefix)):
            return r
    raise KeyError(rid)


COLS = {"A": ("style0R", "style 0R"), "B": ("style0", "style 0"), "C": ("style2", "style 2")}


def q0(r, col):
    return r["q0"][COLS[col][0]]


def gap20(r, col):
    return r["ours_n20"] - q0(r, col)


def gap30(r, col):
    return r["ours_n30"] - q0(r, col)


# ----------------------------------------------------------------------------------------------- class function (RULE.md section 5)
class Term:
    def __init__(self, name, kind, tier, value, src, note="", blade="", mesh="N20"):
        self.name, self.kind, self.tier, self.value = name, kind, tier, float(value)
        self.src, self.note, self.blade, self.mesh = src, note, blade, mesh

    def as_dict(self):
        return dict(name=self.name, kind=self.kind, tier=self.tier, value=self.value, src=self.src,
                    note=self.note, blade=self.blade, mesh=self.mesh)


def classify(g, eps, terms, all_pieces_M_split=True, f_candidates=()):
    """RULE.md section 5. Returns (class, detail dict)."""
    d = {}
    if abs(g) <= eps:
        return "BELOW RESOLUTION", d
    c = sum(t.value for t in terms if t.kind == "F" and t.tier == "M")
    c_same = c if c * g > 0 else 0.0
    istar = max([abs(t.value) for t in terms if t.kind == "I" and t.tier == "M" and t.value * g > 0 and abs(t.value) > eps] or [0.0])
    hidden = [t for t in terms if t.kind != "F" and t.tier == "M" and abs(t.value) > eps]
    big_F = [t for t in terms if t.kind == "F" and t.tier == "M" and abs(t.value) > eps]
    cancel_F = any(a.value * b.value < 0 for i, a in enumerate(big_F) for b in big_F[i + 1:])
    d.update(c=c, c_same=c_same, share=(c_same / g if g else float("nan")), istar=istar,
             hidden=[t.name for t in hidden], cancelling_F=cancel_F, remainder=g - c_same)
    # cancelling pair (any kind, tier M, opposite signs, each > eps) is reported
    big = [t for t in terms if t.tier == "M" and abs(t.value) > eps]
    d["cancelling_pairs"] = [(a.name, b.name) for i, a in enumerate(big) for b in big[i + 1:] if a.value * b.value < 0 and a.name != b.name]
    if c * g > 0 and abs(g - c) <= eps and not hidden and not cancel_F:
        return "FORMULATION LIMIT", d
    if istar > 0 and istar >= abs(c_same):
        return "OPEN DEFECT (implementation)", d
    if abs(c_same) > eps:
        return "PARTLY", d
    no_F = not any(t.kind == "F" for t in terms)
    if no_F and all_pieces_M_split and not f_candidates and abs(g - c_same) > eps:
        return "OPEN DEFECT (remainder)", d
    if (not all_pieces_M_split) or f_candidates:
        return "NOT DECIDABLE FROM STORED DATA", d
    # no clause of RULE.md section 5 fits as written (F present with the opposite sign, every piece measured): reported, not forced
    return "UNCLASSED (no clause of RULE section 5 fits as written)", d


# ----------------------------------------------------------------------------------------------- resolution (section 2)
FLOOR_EXCL = {"O6", "O8", "R1"}
t82rows = T82["rows"]  # dict keyed by variant id


def t82_floor(w):
    """largest |variant - V0| of W row over all variants except the deliberate coarsenings; returns (value, id)."""
    best, who = 0.0, None
    for vid, r in t82rows.items():
        if vid in ("V0", "V0dt", "G1dt01") or vid in FLOOR_EXCL:
            continue
        v = abs(r["d" + w + "_deg"])
        if v > best:
            best, who = v, vid
    return best, who


EPS = {}
for w in ("W1", "W2", "W3"):
    f, who = t82_floor(w)
    r = ctrow(w)
    s = abs(r["ours_n20"] - r["ours_n30"])
    u = r["unc"]["style0R"]
    EPS[w] = dict(f=f, who=who, s=s, u=u, eps=math.sqrt(f * f + s * s + u * u))
check("T82 floor W3 (G4)", EPS["W3"]["f"], 0.2010, 5e-4)
EPS_D = 0.2

# ----------------------------------------------------------------------------------------------- station data
ST = {"W1": "0.6", "W2": "0.8", "W3": "0.95"}
TW = {"W1": "twist_0.6", "W2": "twist_0.8", "W3": "twist_0.95"}
sv20 = T83["c1_c2_c3"]["station_values"]["n20"]["stored"]
sv30 = T83["c1_c2_c3"]["station_values"]["n30"]["stored"]
BD_A = TJ["style0R"]  # BDlin / BDnl / shell on the 0R blade (q0 inside is 0R)
BD_B = TJ["T84_blade_style0_vs_old_q0 (stored)"]  # BDlin / BDnl on T84's style-0 blade (its q0 is the OLD one, not used)
# the shell slab read and BD values for twist: from terms.json
check("BD_A twist_0.95 BDlin", BD_A["twist_0.95"]["BDlin"], -3.5756648148230186, 1e-12)

# ----------------------------------------------------------------------------------------------- W rows
W_RESULTS = {}


def w_terms(w, col, comparator="box"):
    r = ctrow(w)
    key = TW[w]
    ring = r["ours_n20"]
    bdblock = BD_A if col == "A" else BD_B
    bdlin, bdnl, slab = bdblock[key]["BDlin"], bdblock[key]["BDnl"], bdblock[key]["shell"]
    ref = q0(r, col)
    box = sv20["box_skin"][ST[w]]
    comp = box if comparator == "box" else slab
    blade = "0R blade (T92 BeamDyn standalone, job 11796002)" if col == "A" else "style-0 blade (T84 BeamDyn standalone)"
    bdsrc = (cite(TERMS_F, '"style0R"', f'"{key}"', '"BDlin"') if col == "A" else
             cite(TERMS_F, '"T84_blade_style0_vs_old_q0 (stored)"', f'"{key}"', '"BDlin"'))
    cmpsrc = (cite(T83_F, '"n20"', '"stored"', '"box_skin"', f'"{ST[w]}"') if comparator == "box"
              else cite(TERMS_F, '"style0R"', f'"{key}"', '"shell"'))
    ringsrc = cite(CT_F, f'"id": "{w}"', '"ours_n20"')
    refsrc = cite(CT_F, f'"id": "{w}"', '"q0"', f'"{COLS[col][0]}"')
    cl = "I-read" if comparator == "box" else "I-read(slab)"
    terms = [
        Term(f"{cl}: production ring - {'box_skin' if comparator == 'box' else 'rigid-slab'} read", "I", "M", ring - comp,
             ringsrc + " ; " + cmpsrc, "T83: R1 / R2 fail C3, box_skin passes C3 (by construction); one field, N20",
             "shell N20 field t64 (run 11790528)"),
        Term(f"U-lin: {'box_skin' if comparator == 'box' else 'slab'} read - BDlin", "U", "M", comp - bdlin,
             cmpsrc + " ; " + bdsrc, "two structural models of one yaml; mechanism not isolated", blade),
        Term("F-nl: BDlin - BDnl", "F", "M", bdlin - bdnl, bdsrc + " (BDnl on the next line)",
             "geometric nonlinearity a linear shell lacks by construction", blade),
        Term("U-clo: BDnl - q0", "U", "M", bdnl - ref, bdsrc + " ; " + refsrc,
             "loads + closure (our loads vs AeroDyn loads; BeamDyn standalone vs OpenFAST-embedded)", blade),
    ]
    return terms, dict(ring=ring, ref=ref, g=ring - ref, comp=comp, bdlin=bdlin, bdnl=bdnl, slab=slab, box=box)


for w in ("W1", "W2", "W3"):
    res = {}
    for col in ("A", "B"):
        for comp in ("box", "slab"):
            terms, info = w_terms(w, col, comp)
            tot = sum(t.value for t in terms)
            check(f"{w} {col} {comp} sum", tot, info["g"], 1e-9)
            eps = EPS[w]["eps"]
            cls, det = classify(info["g"], eps, terms, all_pieces_M_split=True,
                                f_candidates=[])
            res[(col, comp)] = dict(terms=terms, info=info, cls=cls, det=det, eps=eps)
    W_RESULTS[w] = res

# the same three rows with the box_skin read AS the row (beside; not the S5 row definition): RULE 5 unchanged, eps with the box-read N20 - N30 step
W_BOXROW = {}
for w in ("W1", "W2", "W3"):
    for col in ("A", "B"):
        terms, info = w_terms(w, col, "box")
        t_noread = [t for t in terms if t.kind != "I"]
        g_box = info["box"] - info["ref"]
        s_box = abs(sv20["box_skin"][ST[w]] - sv30["box_skin"][ST[w]])
        f, who = t82_floor(w)
        eps_box = math.sqrt(f * f + s_box * s_box + EPS[w]["u"] ** 2)
        check(f"{w} {col} box-row sum", sum(t.value for t in t_noread), g_box, 1e-9)
        cls, det = classify(g_box, eps_box, t_noread, all_pieces_M_split=True, f_candidates=[])
        W_BOXROW[(w, col)] = dict(g=g_box, eps=eps_box, s=s_box, cls=cls, det=det, terms=t_noread)

# ----------------------------------------------------------------------------------------------- D rows
AD = T80B["AeroDyn_same_field"]
OURS = T80B["ours"]
LEVER = 0.4025  # pp, T65 / L176 (e) / T68 section 9.4: lever offset of D2 in dead mode on this field
LEVER_SRC = cite("logs/l5_twoway/t68/README.md", "lever +0.4025")
T80B_REM_SRC = cite(T80B_F, '"reading"', '"remainder_A1_D1"')
T80B_AD_SRC = cite(T80B_F, '"AeroDyn_same_field"', '"D1_forces_moment"')
T80B_OURS_SRC = cite(T80B_F, '"ours"', '"dead"', '"mp"', '"D1"')

D_RESULTS = {}
for rid in ("D1", "D3"):
    r = ctrow(rid, "nodal")
    dead = OURS["dead"]["mp"][rid]
    foll = OURS["follow"]["mp"][rid]
    ad = AD["D1_forces_moment"] if rid == "D1" else AD["D3"]
    for col in ("A", "B", "C"):
        ref = q0(r, col)
        g = gap20(r, col)
        g_rep = dead - ref
        t_hand = g - g_rep
        t_dir = dead - foll
        rem_follow = foll - ad
        if rid == "D1":
            t_fax = LEVER
            t_aeroU = rem_follow - t_fax
        else:
            t_fax = 0.0
            t_aeroU = 0.0
        t_def = ad - ref
        terms = [
            Term("I-hand: coupled run - replay of its own mean field", "I", "M", t_hand,
                 cite(CT_F, f'"id": "{rid}"', '"nodal at X+U', '"ours_n20"') + " ; " + T80B_OURS_SRC,
                 "run 11790528 against the T80b replay (24-azimuth mean field)", "N20"),
            Term("I-dir: ours dead - ours follower (same field)", "I", "M", t_dir, T80B_OURS_SRC,
                 "T80b A1; load direction does not follow the deformed section", "N20 mean field"),
        ]
        if rid == "D1":
            terms.append(Term("F-ax: nodal lever (linear-shell node positions lack the 2nd-order shortening)", "F", "M", t_fax,
                              LEVER_SRC, "measured in dead mode on THIS field (L176 e); follower-mode value on this field NOT measured (coupled follower field: +0.834)", "N20 mean field"))
            terms.append(Term("U: ours follower - AeroDyn, minus F-ax", "U", "M", t_aeroU, T80B_REM_SRC + " ; " + LEVER_SRC,
                              "polars / Cm / UA_Mod 3 moment, tip-hub loss, BEMT vs CCBlade, Tp / Mp axis: NOT separated (T80b 9.3)", "N20 mean field"))
        else:
            terms.append(Term("F-aero: ours follower - AeroDyn (thrust has no lever, no moment)", "F", "M", rem_follow,
                              cite(T80B_F, '"reading"', '"remainder_D3"'),
                              "BEM vs BEMT / UA on identical geometry with the direction following; below eps", "N20 mean field"))
        terms.append(Term("U-def: AeroDyn on OUR field - q0 (deformation seen by AeroDyn)", "U", "M", t_def,
                          T80B_AD_SRC + " ; " + cite(CT_F, f'"id": "{rid}"', '"nodal at X+U', '"q0"', f'"{COLS[col][0]}"'),
                          "number is M (stored T80 twin minus stored q0), its split is tier D only; instruments differ (T80 ModCoupling 1 fixed geometry vs q0 coupled ladder): offset NOT measured; G-T80b failed as pre-set",
                          f"N20 field; q0 {COLS[col][1]}"))
        tot = sum(t.value for t in terms)
        check(f"{rid} {col} sum", tot, g, 1e-9)
        cls, det = classify(g, EPS_D, terms, all_pieces_M_split=False,
                            f_candidates=["F-nl and F-ax channel effects (tier D, derived below)"])
        D_RESULTS[(rid, col)] = dict(terms=terms, g=g, g_rep=g_rep, cls=cls, det=det, ref=ref)

# ----------------------------------------------------------------------------------------------- derived channel sensitivities (tier D): from T73 swaps on the style-2 fields
T73R = {x["id"]: x for x in T73["rows"]}
gap_style2 = {
    "F1": ctrow("F1")["ours_n20"] - ctrow("F1")["q0"]["style2"],
    "E1": ctrow("E1")["ours_n20"] - ctrow("E1")["q0"]["style2"],
    "W1": ctrow("W1")["ours_n20"] - ctrow("W1")["q0"]["style2"],
    "W2": ctrow("W2")["ours_n20"] - ctrow("W2")["q0"]["style2"],
    "W3": ctrow("W3")["ours_n20"] - ctrow("W3")["q0"]["style2"],
}
S = {}  # S[channel][D] pp per unit of the channel's STATION term (m or deg)
for ch in ("F1", "E1", "W1", "W2", "W3"):
    S[ch] = {}
    for dd in ("D1", "D3"):
        eff = T73R[ch]["effect"]["nodal"][dd]  # variant minus ours, replacing ours by the reference
        S[ch][dd] = eff / (-gap_style2[ch])
# axial: T68 3.4 single (ours - variant) for D1 divided by the style-2 tip axial gap (shell +0.8955, OpenFAST carrier_fo -0.6086, T68 7.3)
AX_SINGLE_D1 = INSTR["carrier_fo"]["D1"]["singles"]["axial"]
AX_GAP_STYLE2 = 0.8955 - (-0.6086)
S["AX"] = {"D1": AX_SINGLE_D1 / AX_GAP_STYLE2, "D3": 0.0}
# check additivity reproduces T68 V5 (style 2 gap contributions)
contrib_style2_D1 = sum(S[ch]["D1"] * gap_style2[ch] for ch in ("F1", "E1", "W1", "W2", "W3")) + AX_SINGLE_D1
contrib_style2_D3 = sum(S[ch]["D3"] * gap_style2[ch] for ch in ("F1", "E1", "W1", "W2", "W3"))
v5_D1 = INSTR["carrier_fo"]["D1"]["V0"] if "V0" in INSTR["carrier_fo"]["D1"] else INSTR["carrier_fo"]["D1"]["ours"] - INSTR["carrier_fo"]["D1"]["V5_all"]
v5_D3 = INSTR["carrier_fo"]["D3"]["ours"] - INSTR["carrier_fo"]["D3"]["V5_all"]
# V5 (all four channels: twist whole span incl. inboard, flap, edge, axial) = +0.7035 / +0.9262 ; ours here lacks the inboard band (no row)
INBOARD = {"D1": -T73R["inboard"]["effect"]["nodal"]["D1"], "D3": -T73R["inboard"]["effect"]["nodal"]["D3"]}
check("derived style-2 D1 chain + inboard = V5", contrib_style2_D1 + INBOARD["D1"], v5_D1, 0.02)
check("derived style-2 D3 chain + inboard = V5", contrib_style2_D3 + INBOARD["D3"], v5_D3, 0.02)

AX_TIP_NL_0R = BDR["cases"]["t64_all_lin"]["profile"]["axial"][-1] - BDR["cases"]["t64_all_nl"]["profile"]["axial"][-1]


def chain_terms(col):
    """derived (tier D) contributions to the D1 / D3 gap by row-term, 0R or style 0 blade; kinds per RULE section 3."""
    out = []
    blk = TJ["style0R"] if col == "A" else TJ["T84_blade_style0_vs_old_q0 (stored)"]
    for ch, key in (("F1", "flap"), ("E1", "edge")):
        r = ctrow(ch)
        ref = q0(r, col)
        lin = blk[key]["lin"]
        nl = blk[key]["nl"]
        clo = blk[key]["BDnl"] - ref
        for nm, kind, t in (("lin", "U", lin), ("nl", "F", nl), ("clo", "U", clo)):
            out.append(dict(row=ch, term=nm, kind=kind, t=t, D1=S[ch]["D1"] * t, D3=S[ch]["D3"] * t))
    for w in ("W1", "W2", "W3"):
        terms, info = w_terms(w, col, "box")
        for tt, nm in zip(terms, ("read", "lin", "nl", "clo")):
            out.append(dict(row=w, term=nm, kind=tt.kind, t=tt.value, D1=S[w]["D1"] * tt.value, D3=S[w]["D3"] * tt.value))
    if col == "A":
        out.append(dict(row="axial", term="nl (tip, BD lin - BD nl)", kind="F", t=AX_TIP_NL_0R, D1=S["AX"]["D1"] * AX_TIP_NL_0R, D3=0.0))
    return out


CHAIN = {col: chain_terms(col) for col in ("A", "B")}
# the 'U' kind of the T84 blade has no axial BD value (not measured on the style-0 blade): axial entry only for A.

# ----------------------------------------------------------------------------------------------- second order (O2, style-2 only) from T68
O2 = {}
for rid in ("D1", "D3"):
    a = INSTR["carrier_fo"][rid]
    af = INSTR_F["carrier_fo"][rid]
    O2[rid] = dict(structure=a["ours"] - a["V5_all"], aero_resp=a["residual_after_V5"], gap=a["gap"],
                   follow_aero_resp=af["residual_after_V5"], follow_structure=af["ours"] - af["V5_all"])
    ad_def = (AD["D1_forces_moment"] if rid == "D1" else AD["D3"]) - ctrow(rid, "nodal")["q0"]["style2"]
    O2[rid]["ad_def_O1"] = ad_def
    O2[rid]["interaction_dead"] = (dead_minus := (OURS["dead"]["mp"][rid] - (AD["D1_forces_moment"] if rid == "D1" else AD["D3"]))) - O2[rid]["aero_resp"]
    O2[rid]["interaction_follow"] = (OURS["follow"]["mp"][rid] - (AD["D1_forces_moment"] if rid == "D1" else AD["D3"])) - af["residual_after_V5"]

# class under order O2 (style-2 reference only: V5 / V5f exist for the style-2 carrier_fo field only)
O2_CLASS = {}
for rid in ("D1", "D3"):
    a = INSTR["carrier_fo"][rid]
    af = INSTR_F["carrier_fo"][rid]
    r_ = ctrow(rid, "nodal")
    g_s5 = gap20(r_, "C")
    hand = g_s5 - (a["ours"] - a["ref"])
    struct = a["ours"] - a["V5_all"]
    dir_ = a["V5_all"] - af["V5_all"]
    aero = af["V5_all"] - a["ref"]
    src2 = cite("logs/l5_twoway/t68/README.md", "residual after V5") + " ; " + cite("logs/l5_twoway/t68/README.md", "V5f D1 -2.9524")
    terms = [
        Term("I-hand: coupled run - replay of its own mean field", "I", "M", hand, src2, "", "style-2 field", "N20"),
        Term("U-struct: ours at our field - ours at OpenFAST's field (V0 - V5)", "U", "M", struct, src2, "undivided here too (T73 splits it by channel, section 3)", "style-2 carrier_fo", "N20"),
        Term("I-dir (O2): ours dead - ours follower, both at OpenFAST's field", "I", "M", dir_, src2, "", "style-2 carrier_fo", "N20"),
        Term("F-aero (O2): ours follower at OpenFAST's field - q0" if rid == "D3" else "U (O2): ours follower at OpenFAST's field - q0 (no lever: OpenFAST's axial profile is fed)",
             "F" if rid == "D3" else "U", "M", aero, src2, "", "style-2 carrier_fo", "N20"),
    ]
    check(f"O2 {rid} sum", sum(t.value for t in terms), g_s5, 5e-3)
    cls, det = classify(g_s5, EPS_D, terms, all_pieces_M_split=False, f_candidates=["F-nl and F-ax channel effects (tier D)"])
    O2_CLASS[rid] = dict(cls=cls, det=det, terms=terms, g=g_s5)

# ----------------------------------------------------------------------------------------------- effects (RULE section 6)
EFFECT = {}
for w in ("W1", "W2", "W3", "F1", "E1"):
    x = T73R[w]
    EFFECT[w] = dict(band=x["band"], D1=x["effect"]["nodal"]["D1"], D2=x["effect"]["nodal"]["D2"], D3=x["effect"]["nodal"]["D3"],
                     dP=x["change"]["nodal"]["dP"], dQ=x["change"]["nodal"]["dQ"], dT=x["change"]["nodal"]["dT"])

# follower shifts for decision (ii) (production -> follow run 11791380, N20; reference-independent), gap vs 0R before / after
FOLLOW = []
prod = {(r["id"], r["definition"]): r for r in COUP["production"]}
foll = {(r["id"], r["definition"]): r for r in COUP["follow"]}
box = {(r["id"], r["definition"]): r for r in COUP["box"]}
both = {(r["id"], r["definition"]): r for r in COUP["both"]}
for r in CT:
    if r["diagnostic"]:
        continue
    k = (r["id"], r["definition"])
    if k not in foll:
        continue
    refA = q0(r, "A")
    FOLLOW.append(dict(id=r["id"], prod=prod[k]["ours"], follow=foll[k]["ours"], box=box[k]["ours"], both=both[k]["ours"],
                       q0A=refA, g_prod=prod[k]["ours"] - refA, g_follow=foll[k]["ours"] - refA, g_box=box[k]["ours"] - refA,
                       g_both=both[k]["ours"] - refA, shift=foll[k]["ours"] - prod[k]["ours"]))

# ----------------------------------------------------------------------------------------------- prediction for the NOT DECIDABLE measurement (written, to be run by nobody here)
FA = CHAIN["A"]
F_D1 = sum(x["D1"] for x in FA if x["kind"] == "F")
F_D3 = sum(x["D3"] for x in FA if x["kind"] == "F")
I_D1 = sum(x["D1"] for x in FA if x["kind"] == "I")
I_D3 = sum(x["D3"] for x in FA if x["kind"] == "I")
U_D1 = sum(x["D1"] for x in FA if x["kind"] == "U")
U_D3 = sum(x["D3"] for x in FA if x["kind"] == "U")

# ----------------------------------------------------------------------------------------------- write numbers
numbers = dict(
    W_boxrow={f"{k[0]}-{k[1]}": dict(g=v["g"], eps=v["eps"], s=v["s"], cls=v["cls"]) for k, v in W_BOXROW.items()},
    eps=EPS, eps_D=EPS_D, floors={w: EPS[w]["who"] for w in EPS},
    W={w: {f"{c}-{k}": dict(g=v["info"]["g"], eps=v["eps"], cls=v["cls"], det={kk: vv for kk, vv in v["det"].items()},
                              terms=[t.as_dict() for t in v["terms"]]) for (c, k), v in W_RESULTS[w].items()} for w in W_RESULTS},
    D={f"{rid}-{col}": dict(g=v["g"], g_replay=v["g_rep"], cls=v["cls"], det=v["det"], terms=[t.as_dict() for t in v["terms"]])
       for (rid, col), v in D_RESULTS.items()},
    S=S, chain={c: CHAIN[c] for c in CHAIN}, O2=O2, O2_class={k: dict(cls=v["cls"], g=v["g"], terms=[t.as_dict() for t in v["terms"]]) for k, v in O2_CLASS.items()}, effects=EFFECT, follow=FOLLOW,
    chain_sums=dict(F_D1=F_D1, F_D3=F_D3, I_D1=I_D1, I_D3=I_D3, U_D1=U_D1, U_D3=U_D3),
    ax_tip_nl_0R=AX_TIP_NL_0R, v5=dict(D1=v5_D1, D3=v5_D3), contrib_style2=dict(D1=contrib_style2_D1, D3=contrib_style2_D3),
)
(OUT / "terms_numbers.json").write_text(json.dumps(numbers, indent=1, default=str))

# RULE integrity
rule_bytes = (OUT / "RULE.md").read_bytes()
want = (OUT / "rule.sha256").read_text().split()[0]
if hashlib.sha256(rule_bytes).hexdigest() != want:
    FAILS.append("RULE.md sha256 differs from rule.sha256")

def fmt(x, n=4):
    return f"{x:+.{n}f}"


def main():
    print("== eps")
    for w in EPS:
        e = EPS[w]
        print(w, f"f={e['f']:.4f} ({e['who']}) s={e['s']:.4f} u={e['u']:.2e} eps={e['eps']:.4f}")
    print("== W classes (col, comparator)")
    for w in W_RESULTS:
        for (c, k), v in W_RESULTS[w].items():
            print(w, c, k, f"g={v['info']['g']:+.4f} eps={v['eps']:.4f}", v["cls"],
                  "c_same=%+.4f share=%.2f istar=%.4f hidden=%s" % (v["det"].get("c_same", 0), v["det"].get("share", 0), v["det"].get("istar", 0), v["det"].get("hidden")))
            print("     ", [f"{t.name.split(':')[0]}={t.value:+.4f}" for t in v["terms"]])
    print("== D classes")
    for (rid, col), v in D_RESULTS.items():
        print(rid, col, f"g={v['g']:+.4f} g_replay={v['g_rep']:+.4f}", v["cls"], "c=%+.4f istar=%.4f hidden=%s" % (v["det"].get("c", 0), v["det"].get("istar", 0), v["det"].get("hidden")))
        print("     ", [f"{t.name.split(':')[0]}={t.value:+.4f}" for t in v["terms"]])
    print("== S (pp per station unit)", {k: {d: round(x, 4) for d, x in v.items()} for k, v in S.items()})
    print("== chain sums A: F", fmt(F_D1), fmt(F_D3), " I", fmt(I_D1), fmt(I_D3), " U", fmt(U_D1), fmt(U_D3))
    print("== O2", json.dumps({k: {kk: round(vv, 4) for kk, vv in v.items()} for k, v in O2.items()}))
    print("== style-2 chain check", round(contrib_style2_D1 + INBOARD['D1'], 4), v5_D1, round(contrib_style2_D3 + INBOARD['D3'], 4), v5_D3)
    print("== axial tip nl 0R", AX_TIP_NL_0R)
    if FAILS:
        print("FAILS:")
        for f in FAILS:
            print("  ", f)
        sys.exit(2)
    print("DRIVER OK")



if __name__ == "__main__":
    main()
