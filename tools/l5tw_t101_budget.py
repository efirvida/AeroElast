"""L5 two-way T101 (odd/tasks/l5-two-way.md S5 S6 S12 S16; pre-set ``logs/l5_twoway/t101/README.md``, sha256 in ``preset_sha256.txt``): the budget of the W2 / W3 gaps on the physically chosen twist read.

Pure arithmetic first (tested in ``tools/tests/test_l5tw_t101_budget.py``): the five-term decomposition of a twist row, the class rule of README 2.3, the split of the shear-twist pair of README 2.2, the
read checks C4 / C5 of README 1.5 and the segment-wise implied offset of README section 5 (S-d).  The driver ``arith`` (login node, stored products and the stored T36 shell fields) is below them::

    scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t69/snap/src:$PWD python -u tools/l5tw_t101_budget.py arith --out logs/l5_twoway/t101

Nothing under ``src/``, no existing tool and no stored product is edited; the product is ``arith.json`` / ``arith.md``.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
LOGS = REPO / "logs/l5_twoway"
OUT = LOGS / "t101"
STATIONS = (0.6, 0.8, 0.95)
SKEY = tuple(f"{s:g}" for s in STATIONS)
EPS_RING = {"0.6": 0.0225, "0.8": 0.1288, "0.95": 0.2014}  # T93 TERMS section 1 / 4 (the production ring row)
EPS_BOX = {"0.6": 0.0225, "0.8": 0.0548, "0.95": 0.2080}  # T93 TERMS section 4.4 (the box_skin row)
TERMS = ("read", "dist", "pair", "nl", "clo")


# ---------------------------------------------------------------------------------------------------------------- pure arithmetic
def decompose(ring_A: float, box_A: float, box_B: float, nl: float, clo: float) -> dict:
    """README 2: ``ring_A`` / ``box_A`` / ``box_B`` are (shell read - BDlin) of the free shell with the production ring read, of the free shell with the box_skin read and of the shell with every ring rigid in its
    plane (box_skin read); ``nl = BDlin - BDnl``, ``clo = BDnl - q0``.  The terms add up to ``ring_A + nl + clo`` = the gap of the production row."""
    return {"read": ring_A - box_A, "dist": box_A - box_B, "pair": box_B, "nl": nl, "clo": clo}


def total(terms: dict) -> float:
    return float(sum(terms.values()))


def identity_ok(terms: dict, gap: float, tol: float = 1.0e-3) -> bool:
    return abs(total(terms) - gap) <= tol


def box_row(terms: dict) -> dict:
    """The same budget on the box_skin row: the read term does not exist."""
    return {k: v for k, v in terms.items() if k != "read"}


def classify(terms: dict, eps: float, attributed: dict) -> dict:
    """README 2.3.  A term is material iff ``|t| > eps``.  EXPLAINED: every material term attributed; PARTLY: at least one attributed and one not; NOT EXPLAINED: none attributed.  Two material terms of opposite
    sign are listed as a cancelling pair; their net is not used anywhere."""
    material = [k for k, v in terms.items() if abs(v) > eps]
    unatt = [k for k in material if not attributed.get(k, False)]
    att = [k for k in material if attributed.get(k, False)]
    if not material:
        cls = "BELOW RESOLUTION"
    elif not unatt:
        cls = "EXPLAINED"
    elif att:
        cls = "PARTLY"
    else:
        cls = "NOT EXPLAINED"
    pairs = [(a, b) for i, a in enumerate(material) for b in material[i + 1:] if terms[a] * terms[b] < 0.0]
    return {"class": cls, "eps": eps, "material": material, "attributed": att, "unattributed": unatt, "unattributed_sum": float(sum(terms[k] for k in unatt)), "cancelling_pairs": pairs}


def split_pair(pair: float, shell_pre: float, bd_pre: float, eps: float) -> dict:
    """README 2.2: ``pre`` = the difference of the preload cross-effect of the two models, ``rest`` = the pair without it; the rest is attributed only inside ``eps``."""
    pre = shell_pre - bd_pre
    rest = pair - pre
    return {"pre": pre, "rest": rest, "rest_attributed": bool(abs(rest) <= eps)}


def c4(a: float, b: float, limit: float) -> dict:
    """README 1.5, C4: the spread of two reads that both satisfy R-i."""
    return {"spread": abs(a - b), "limit": limit, "pass": bool(abs(a - b) <= limit + 1e-12)}


def c5(read_effect: float, mechanical_effect: float, limit: float) -> dict:
    """README 1.5, C5: the effect of removing the distortion on a read against the mechanical effect on the torque state."""
    excess = read_effect - mechanical_effect
    return {"read_effect": read_effect, "mechanical_effect": mechanical_effect, "excess": excess, "limit": limit, "pass": bool(abs(excess) <= limit + 1e-12)}


def station_value(r, v, x: float) -> float:
    """Linear interpolation of ``v(r)`` at ``x`` between the finite samples; ValueError outside their range."""
    r, v = np.asarray(r, float), np.asarray(v, float)
    ok = np.isfinite(r) & np.isfinite(v)
    r, v = r[ok], v[ok]
    if len(r) < 2 or x < r.min() - 1e-12 or x > r.max() + 1e-12:
        raise ValueError(f"{x} outside the finite samples [{r.min() if len(r) else math.nan}, {r.max() if len(r) else math.nan}]")
    return float(np.interp(x, r, v))


def segment_offsets(radii, pair_gap, bd_effect, e_bd) -> list[dict]:
    """README section 5, S-d.  ``pair_gap`` = shell - BeamDyn shear-twist pair (cumulative, deg), ``bd_effect`` = BeamDyn's own K16 / K26 effect (cumulative, deg, negative), ``e_bd`` = the beam's shear-centre
    offset K16 / K11 at each segment mid (m).  Per segment: ratio = increment of the gap over minus the increment of the beam's effect (the fraction of the beam's local coupling the shell misses, for equal
    shear force and torsional stiffness); implied offset difference = ratio x e_bd."""
    out = []
    for i in range(len(radii) - 1):
        dgap, de = pair_gap[i + 1] - pair_gap[i], bd_effect[i + 1] - bd_effect[i]
        if abs(de) < 1e-9:
            raise ValueError(f"zero beam increment in the segment {radii[i]}-{radii[i + 1]}")
        ratio = dgap / (-de)
        out.append({"seg": (radii[i], radii[i + 1]), "dgap": dgap, "dE_bd": de, "ratio": ratio, "e_bd_m": e_bd[i], "offset_m": ratio * e_bd[i]})
    return out


def budget4(ring: float, box: float, bdlin: float, bdnl: float, q0: float) -> dict:
    """The four terms that need no rigid-ring run (README section 3, the N30 budget): ``read = ring - box``, ``lin = box - BDlin`` (= dist + pair), ``nl = BDlin - BDnl``, ``clo = BDnl - q0``; the sum is ``ring - q0``."""
    t = {"read": ring - box, "lin": box - bdlin, "nl": bdlin - bdnl, "clo": bdnl - q0}
    return {**t, "sum": float(sum(t.values())), "gap": ring - q0}


def budget_step(second: dict, first: dict) -> dict:
    """``second - first`` of every term of two ``budget4`` records (the mesh step of each term)."""
    return {k: second[k] - first[k] for k in ("read", "lin", "nl", "clo", "sum", "gap")}


def floor_deltas(values: dict, base: str, ids) -> dict:
    """README J2: ``values[variant][quantity]``; per quantity the delta of each listed variant against ``base``, the largest absolute one and where it is.  KeyError for a variant that was not run."""
    out = {}
    for q in values[base]:
        d = {i: values[i][q] - values[base][q] for i in ids}
        am = max(d, key=lambda i: abs(d[i]))
        out[q] = {"delta": d, "max_abs": abs(d[am]), "argmax": am}
    return out


# ---------------------------------------------------------------------------------------------------------------- the stored products
def _j(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def stored_budget(r: str) -> dict:
    """The five terms at the station ``r`` of the N20 production field from the stored T98 reads and the T92 BeamDyn terms; the row-definition closure against the stored row gap is returned beside."""
    t98 = _j(LOGS / "t98/result.json")["totals"][r]
    t92 = _j(LOGS / "t92/terms.json")["style0R"][f"twist_{r}"]
    terms = decompose(t98["ring_A"], t98["L_A"], t98["B"]["ALL"]["L"], t92["nl"], t92["clo"])
    return {"terms": terms, "sum": total(terms), "ring_minus_bdlin_T98": t98["ring_A"], "ring_minus_bdlin_T92": t92["shell"] - t92["BDlin"], "bd_lin": t92["BDlin"], "bd_nl": t92["BDnl"], "q0": t92["q0_old"], "t98": t98}


def row_gap(r: str) -> float:
    """The stored N20 gap of the production row, ours - q0 (``t92/closing_table.json``-derived values of the T93 tables: the stored W2 / W3 gaps)."""
    return {"0.6": 0.57638, "0.8": 0.36629, "0.95": -0.47256}[r]  # CLOSING_TABLE.md Table 1 (T92 closing_table.json), N20


def mechanical_effect(r: str) -> float:
    """``a_A - a_B(all)`` of T98: the torque-state difference of the free shell and the shell with rigid rings (slab read, T5f loads): the real effect of the distortion on the section rotation."""
    s = _j(LOGS / "t98/result.json")["states"][r]["shell"]
    return float(s["A"]["a"] - s["B_all"]["a"])


def c5_rows() -> dict:
    out = {}
    for r in ("0.8", "0.95"):
        t = _j(LOGS / "t98/result.json")["totals"][r]
        out[r] = {"box_skin": c5(t["L_A"] - t["B"]["ALL"]["L"], mechanical_effect(r), 0.05), "ring": c5(t["ring_A"] - t["B"]["ALL"]["ring"], mechanical_effect(r), 0.05)}
    return out


def c4_rows() -> dict:
    """box_skin against the T33 box (webs included), stations 0.6 / 0.8 / 0.95 R, from the stored T83 reads."""
    import l5tw_t83_section_read as T83  # noqa: E402

    out = {}
    for mesh in ("n20", "n30"):
        d = _j(LOGS / f"t83/reads_{mesh}.json")
        prof = d["profiles"]["stored"]
        sv_b = T83.station_values(d["ref_r"], prof["box_skin"])
        sv_w = T83.station_values(d["ref_r"], prof["box_t33"])
        out[mesh] = {k: dict(c4(sv_b[k], sv_w[k], 0.05), box_skin=sv_b[k], box_t33=sv_w[k]) for k in SKEY}
    return out


def shell_preload_effect() -> dict:
    """README S-c: the effect of K_G + K_SP on the load-induced twist of the shell, ``read(a) - read(k)`` (aero load alone, K_eff against K, the stored T36 fields), box_skin and ring read, N20 / N30."""
    import l5tw_t33_twist_diag  # noqa: F401,E402
    import l5tw_t81_ring_sampling as T81  # noqa: E402
    import l5tw_t83_section_read as T83  # noqa: E402

    T33 = T83._t33(None, T83.DEFAULT_SNAP)
    out: dict = {}
    for mesh in ("n20", "n30"):
        reads = {}
        for k in ("a", "k"):
            m = T33.Mesh(f"{mesh}{k}")
            plan = T83.build_box_plan(T33, m)
            rd = T33.Readers(m)
            box = T83.box_skin_profile(rd, m, plan)[0]
            single = np.array([rd.deg(rd.skin, ring) for ring in m.strip_rings])
            reads[k] = {"box_skin": T83.station_values(m.ref_r, box), "ring": T83.station_values(m.ref_r, single)}
        out[mesh] = {r: {"box_skin": reads["a"]["box_skin"][r] - reads["k"]["box_skin"][r], "ring": reads["a"]["ring"][r] - reads["k"]["ring"][r], "a_box": reads["a"]["box_skin"][r], "k_box": reads["k"]["box_skin"][r]} for r in SKEY}
    _ = T81  # the snapshot import side effect of T83
    return out


def segments() -> dict:
    t98 = _j(LOGS / "t98/result.json")
    rr = ["0.4", "0.5", "0.6", "0.7", "0.8", "0.95"]
    bd = _j(LOGS / "t96/bd_r0_t64.json")["sonata"]
    eta, k16 = np.asarray(bd["eta"], float), np.asarray(bd["k16_k11"], float)
    mids = [0.5 * (float(a) + float(b)) for a, b in zip(rr[:-1], rr[1:], strict=True)]
    e_bd = [float(np.interp(x, eta, k16)) for x in mids]
    gap = [t98["states"][r]["shell"]["B_all"]["pair_gap"] for r in rr]
    effect = []
    for r in rr:
        s = t98["states"][r]
        effect.append((s["BD0R"]["bend"] + s["BD0R"]["shear"]) - (s["BD0R_no_K1626"]["bend"] + s["BD0R_no_K1626"]["shear"]))
    return {"radii": [float(x) for x in rr], "pair_gap_B_all": gap, "bd_K1626_effect": effect, "e_bd_m": e_bd, "segments": segment_offsets([float(x) for x in rr], gap, effect, e_bd)}


def cmd_arith(a) -> int:
    doc: dict = {"preset_sha256": (OUT / "preset_sha256.txt").read_text().split()[0], "eps_ring": EPS_RING, "eps_box": EPS_BOX, "budget": {}}
    bad = []
    for r in SKEY:
        b = stored_budget(r)
        gap = row_gap(r)
        closure = gap - b["sum"]
        doc["budget"][r] = {"terms": b["terms"], "sum": b["sum"], "stored_row_gap": gap, "row_definition_closure": closure, "t98_vs_t92_ring_minus_bdlin": b["ring_minus_bdlin_T98"] - b["ring_minus_bdlin_T92"],
                            "box_row_terms": box_row(b["terms"]), "box_row_sum": total(box_row(b["terms"]))}
        if abs(closure) > 3.0e-3:
            bad.append((r, closure))
    doc["c5"], doc["c4"] = c5_rows(), c4_rows()
    doc["segments"] = segments()
    if not a.no_fields:
        doc["shell_preload"] = shell_preload_effect()
    doc["identity_failures"] = bad
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "arith.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    (a.out / "arith.md").write_text(render(doc))
    print(render(doc))
    return 4 if bad else 0


def _f(x, nd=4):
    return "nan" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:+.{nd}f}"


def render(doc: dict) -> str:
    L = ["# L5 T101 stored arithmetic (generated by `tools/l5tw_t101_budget.py arith`)", ""]
    L += ["## Budget of the production ring row (N20, deg; terms of README 2; sum vs the stored row gap)", "", "| r/R | read | dist | pair | nl | clo | sum | stored gap | row-definition closure |", "|---|---|---|---|---|---|---|---|---|"]
    for r, b in doc["budget"].items():
        t = b["terms"]
        L.append(f"| {r} | {_f(t['read'])} | {_f(t['dist'])} | {_f(t['pair'])} | {_f(t['nl'])} | {_f(t['clo'])} | {_f(b['sum'])} | {_f(b['stored_row_gap'])} | {_f(b['row_definition_closure'], 5)} |")
    L += ["", "## C5 (README 1.5): effect of removing the distortion on the read against the mechanical torque-state effect (deg)", "", "| r/R | read | read effect | mechanical | excess | limit | pass |", "|---|---|---|---|---|---|---|"]
    for r, d in doc["c5"].items():
        for k, v in d.items():
            L.append(f"| {r} | {k} | {_f(v['read_effect'])} | {_f(v['mechanical_effect'])} | {_f(v['excess'])} | {v['limit']} | {v['pass']} |")
    L += ["", "## C4 (README 1.5): box_skin against the T33 box (webs included), stored T83 reads", "", "| mesh | r/R | box_skin | box_t33 | spread | pass |", "|---|---|---|---|---|---|"]
    for mesh, d in doc["c4"].items():
        for r, v in d.items():
            L.append(f"| {mesh} | {r} | {_f(v['box_skin'])} | {_f(v['box_t33'])} | {v['spread']:.4f} | {v['pass']} |")
    s = doc["segments"]
    L += ["", "## S-d: segment-wise ratio of the pair-gap increment to BeamDyn's own K16 / K26 effect increment (rigid-ring shell, N20, T5f states)", "", f"radii {s['radii']}, pair gap {[round(x, 4) for x in s['pair_gap_B_all']]}, BeamDyn K16/K26 effect {[round(x, 4) for x in s['bd_K1626_effect']]}", "",
          "| segment | d(gap) | d(E_BD) | ratio | e_BD (K16/K11) m | implied offset difference m |", "|---|---|---|---|---|---|"]
    for g in s["segments"]:
        L.append(f"| {g['seg'][0]}-{g['seg'][1]} | {_f(g['dgap'])} | {_f(g['dE_bd'])} | {g['ratio']:.3f} | {g['e_bd_m']:.4f} | {g['offset_m']:+.4f} |")
    if "shell_preload" in doc:
        L += ["", "## S-c: shell preload effect, read(a: K_eff) - read(k: K), aero load alone (stored T36 fields, deg)", "", "| mesh | r/R | box_skin | ring | a (box) | k (box) |", "|---|---|---|---|---|---|"]
        for mesh, d in doc["shell_preload"].items():
            for r, v in d.items():
                L.append(f"| {mesh} | {r} | {_f(v['box_skin'])} | {_f(v['ring'])} | {_f(v['a_box'])} | {_f(v['k_box'])} |")
    return "\n".join(L) + "\n"


def _t83_reads(mesh: str) -> dict:
    import l5tw_t83_section_read as T83  # noqa: E402

    d = _j(LOGS / f"t83/reads_{mesh}.json")
    prof = d["profiles"]["stored"]
    return {"ring": T83.station_values(d["ref_r"], prof["single"]), "box": T83.station_values(d["ref_r"], prof["box_skin"])}


def cmd_result(a) -> int:
    """Everything after the job: the N20 / N30 four-term budget, the preload split of the pair, the floor, the classes; predicted against measured (README section 4, addendum 1)."""
    import l5tw_t101_bd as BDT  # noqa: E402

    out = a.out
    arith, fields, floor = _j(out / "arith.json"), _j(out / "bd_fields.json"), _j(out / "bd_floor.json")
    rec = fields["records"]
    if not fields["control"]["pass"] or not (floor["gates"]["G-D1"]["pass"] and floor["gates"]["G-D2"]["pass"]):
        print("a gate of the job failed: nothing is read", file=sys.stderr)
        return 4
    q0 = {r: _j(LOGS / "t92/terms.json")["style0R"][f"twist_{r}"]["q0_old"] for r in SKEY}
    doc: dict = {"preset_sha256": arith["preset_sha256"], "q0": q0, "gates": {"control": fields["control"], "floor_G-D1": floor["gates"]["G-D1"]["pass"], "floor_G-D2": floor["gates"]["G-D2"]["pass"]}}
    # ---- N20 / N30 four-term budget -------------------------------------------------------------------------------------
    b4 = {}
    for mesh in ("n20", "n30"):
        rd = _t83_reads(mesh)
        t = BDT.terms(rec[f"{mesh}_w"])
        b4[mesh] = {r: budget4(rd["ring"][r], rd["box"][r], t[r]["BDlin"], t[r]["BDnl"], q0[r]) for r in SKEY}
    doc["budget4"] = b4
    doc["budget4_step_n30_minus_n20"] = {r: budget_step(b4["n30"][r], b4["n20"][r]) for r in SKEY}
    doc["bd_mesh_delta"] = BDT.mesh_delta(rec["n30_w"], rec["n20_w"])
    # ---- preload ----------------------------------------------------------------------------------------------------------
    dpre_bd = {"n20": BDT.preload_effect(rec["n20_w"], rec["n20_0"]), "n30": BDT.preload_effect(rec["n30_w"], rec["n30_0"])}
    shell = arith["shell_preload"]
    doc["preload"] = {"BD": dpre_bd, "shell_box": {m: {r: shell[m][r]["box_skin"] for r in SKEY} for m in shell}, "ratio_BD_over_shell_n20": {r: dpre_bd["n20"][r] / shell["n20"][r]["box_skin"] for r in SKEY}}
    # ---- the load-induced linear difference of the free shell and BeamDyn, preload on and off on BOTH sides (aero load alone; box read) -------------
    t_w, t_0 = BDT.terms(rec["n20_w"]), BDT.terms(rec["n20_0"])
    doc["induced_difference_n20"] = {r: {"preload_on": shell["n20"][r]["a_box"] - t_w[r]["lin_induced"], "preload_off": shell["n20"][r]["k_box"] - t_0[r]["lin_induced"]} for r in SKEY}
    for r in SKEY:
        d = doc["induced_difference_n20"][r]
        d["difference"] = d["preload_on"] - d["preload_off"]
        if abs(d["difference"] - (shell["n20"][r]["box_skin"] - dpre_bd["n20"][r])) > 1e-9:
            raise RuntimeError("preload split does not close")
    # ---- the pair split and the classes -----------------------------------------------------------------------------------
    doc["classes"], doc["pair_split"] = {}, {}
    for r in SKEY:
        terms = arith["budget"][r]["terms"]
        sp = split_pair(terms["pair"], shell["n20"][r]["box_skin"], dpre_bd["n20"][r], EPS_RING[r])
        doc["pair_split"][r] = sp
        att = {"read": True, "dist": True, "nl": True, "pair": sp["rest_attributed"], "clo": False}
        doc["classes"][r] = {"ring_row": classify(terms, EPS_RING[r], att), "box_row": classify(box_row(terms), EPS_BOX[r], att)}
    # ---- derived effect of every term on D1 = D2 and D3 with T73 / T83's per-degree band gains (style-2 fields, nodal, N20; linear in amplitude is T93's assumption) ----
    gains = _j(LOGS / "t83/result.json")["analytic"]["sensitivity"]
    band = {"0.6": "W1", "0.8": "W2", "0.95": "W3"}
    doc["effect_pp"] = {r: {t: {"D1": arith["budget"][r]["terms"][t] * gains[band[r]]["S_D1_pp_per_deg"], "D3": arith["budget"][r]["terms"][t] * gains[band[r]]["S_D3_pp_per_deg"]} for t in TERMS} for r in SKEY}
    doc["effect_pp_total"] = {t: {q: sum(doc["effect_pp"][r][t][q] for r in SKEY) for q in ("D1", "D3")} for t in TERMS}
    # ---- the floor ---------------------------------------------------------------------------------------------------------
    var = {k: {q: v["states"]["nl"][q] for q in ("F1", "E1", "W1", "W2", "W3")} for k, v in floor["variants"].items() if "failed" not in v}
    st2 = {k: {q: v["states"]["nl"][q] for q in ("F1", "E1", "W1", "W2", "W3")} for k, v in _j(LOGS / "t82/bd_variants.json")["variants"].items() if k in var}
    ids = tuple(k for k in BDT.FLOOR_VARIANTS if k != "V0")
    doc["floor_0R"], doc["floor_style2_same_variants"] = floor_deltas(var, "V0", ids), floor_deltas(st2, "V0", ids)
    f3 = doc["floor_0R"]["W3"]["max_abs"]
    doc["eps_W3_with_0R_floor"] = math.sqrt(f3**2 + 0.0127**2 + 0.00025**2)  # T93: f, s = |N20 - N30| of the row, u = Richardson
    # ---- predicted against measured ----------------------------------------------------------------------------------------
    pm = []
    for r, (lo, hi) in {"0.6": (-0.05, 0.10), "0.8": (-0.10, 0.20), "0.95": (-0.15, 0.30)}.items():
        pm.append({"id": f"J1' Dpre_BD {r} R", **BDT.check_interval(dpre_bd["n20"][r], lo, hi)})
    for r in ("0.8", "0.95"):
        d = doc["bd_mesh_delta"][r]
        pm += [{"id": f"J1 BDlin N30-N20 {r} R", **BDT.check_interval(d["BDlin"], -0.02, 0.02)}, {"id": f"J1 BDnl N30-N20 {r} R", **BDT.check_interval(d["BDnl"], -0.02, 0.02)},
               {"id": f"J1 nl_term N30-N20 {r} R", **BDT.check_interval(d["nl_term"], -0.03, 0.03)}]
    for q, ref in (("W3", 0.2014), ("W2", doc["floor_style2_same_variants"]["W2"]["max_abs"])):
        pm.append({"id": f"J2 floor {q} 0R max |variant - V0|", **BDT.check_interval(doc["floor_0R"][q]["max_abs"], ref - 0.03, ref + 0.03)})
    doc["predicted_vs_measured"] = pm
    (out / "result_numbers.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    (out / "result_numbers.md").write_text(render_result(doc))
    print(render_result(doc))
    return 0


def render_result(doc: dict) -> str:
    L = ["# L5 T101 numbers after the job (generated by `tools/l5tw_t101_budget.py result`)", "", "## Four-term budget, production ring row, N20 and N30 (deg; read = ring - box_skin, lin = box_skin - BDlin = dist + pair, nl = BDlin - BDnl, clo = BDnl - q0)", "",
         "| r/R | mesh | read | lin | nl | clo | sum | gap |", "|---|---|---|---|---|---|---|---|"]
    for r in SKEY:
        for m in ("n20", "n30"):
            b = doc["budget4"][m][r]
            L.append(f"| {r} | {m} | {_f(b['read'])} | {_f(b['lin'])} | {_f(b['nl'])} | {_f(b['clo'])} | {_f(b['sum'])} | {_f(b['gap'])} |")
        s = doc["budget4_step_n30_minus_n20"][r]
        L.append(f"| {r} | N30 - N20 | {_f(s['read'])} | {_f(s['lin'])} | {_f(s['nl'])} | {_f(s['clo'])} | {_f(s['sum'])} | {_f(s['gap'])} |")
    L += ["", "## BeamDyn on the N30 loads minus the N20 loads (0R blade, 7.56 rpm)", "", "| r/R | base | BDlin | BDnl | nl term |", "|---|---|---|---|---|"]
    for r in SKEY:
        d = doc["bd_mesh_delta"][r]
        L.append(f"| {r} | {_f(d['base'])} | {_f(d['BDlin'])} | {_f(d['BDnl'])} | {_f(d['nl_term'])} |")
    L += ["", "## Preload effect on the load-induced linear twist (rotor at speed minus stopped; box_skin read of the shell, K_eff - K)", "", "| r/R | BeamDyn N20 | BeamDyn N30 | shell N20 | shell N30 | BD / shell (N20) |", "|---|---|---|---|---|---|"]
    for r in SKEY:
        p = doc["preload"]
        L.append(f"| {r} | {_f(p['BD']['n20'][r])} | {_f(p['BD']['n30'][r])} | {_f(p['shell_box']['n20'][r])} | {_f(p['shell_box']['n30'][r])} | {p['ratio_BD_over_shell_n20'][r]:.3f} |")
    L += ["", "## Load-induced linear twist, free shell (box read, stored T36 fields `a` K_eff / `k` K, strip loads) minus BeamDyn (rotor at speed / stopped, t64 rows), N20, aero load alone", "",
          "| r/R | preload on both | preload off both | difference = P_pre |", "|---|---|---|---|"]
    for r in SKEY:
        d = doc["induced_difference_n20"][r]
        L.append(f"| {r} | {_f(d['preload_on'])} | {_f(d['preload_off'])} | {_f(d['difference'])} |")
    L += ["", "## The pair split (README 2.2; eps of the ring row) and the classes", "", "| r/R | pair | P_pre = Dpre_shell - Dpre_BD | P_rest | eps | rest attributed | class ring row | class box row | unattributed (ring row) |", "|---|---|---|---|---|---|---|---|---|"]
    for r in SKEY:
        sp, c = doc["pair_split"][r], doc["classes"][r]
        pair = None
        L.append(f"| {r} | {_f(sp['pre'] + sp['rest'])} | {_f(sp['pre'])} | {_f(sp['rest'])} | {EPS_RING[r]} | {sp['rest_attributed']} | {c['ring_row']['class']} | {c['box_row']['class']} | {c['ring_row']['unattributed']} sum {_f(c['ring_row']['unattributed_sum'])} |")
        _ = pair
    L += ["", "## Derived effect of each term on D1 = D2 / D3 (pp of rigid; term x the per-degree gain of its band, T73 / T83, style-2 fields, N20; summed over W1 + W2 + W3)", "", "| term | W1 (D1 / D3) | W2 | W3 | total D1 | total D3 |", "|---|---|---|---|---|---|"]
    for t in TERMS:
        e = doc["effect_pp"]
        L.append(f"| {t} | {_f(e['0.6'][t]['D1'], 3)} / {_f(e['0.6'][t]['D3'], 3)} | {_f(e['0.8'][t]['D1'], 3)} / {_f(e['0.8'][t]['D3'], 3)} | {_f(e['0.95'][t]['D1'], 3)} / {_f(e['0.95'][t]['D3'], 3)} | {_f(doc['effect_pp_total'][t]['D1'], 3)} | {_f(doc['effect_pp_total'][t]['D3'], 3)} |")
    f0, f2 = doc["floor_0R"], doc["floor_style2_same_variants"]
    L += ["", "## Discretisation floor of the 0R blade against the style-2 blade (same variants, nonlinear totals; deg or m)", "", "| quantity | 0R max abs (variant) | style 2 max abs (variant) |", "|---|---|---|"]
    for q in ("F1", "E1", "W1", "W2", "W3"):
        L.append(f"| {q} | {f0[q]['max_abs']:.4f} ({f0[q]['argmax']}) | {f2[q]['max_abs']:.4f} ({f2[q]['argmax']}) |")
    L.append(f"\neps(W3) with the 0R floor: {doc['eps_W3_with_0R_floor']:.4f} (T93: 0.2014 with the style-2 floor)")
    L += ["", "## Predicted against measured", "", "| id | interval | measured | hit | excess |", "|---|---|---|---|---|"]
    for p in doc["predicted_vs_measured"]:
        L.append(f"| {p['id']} | [{p['lo']:+.3f}, {p['hi']:+.3f}] | {p['value']:+.4f} | {p['hit']} | {p['excess']:+.4f} |")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("arith", help="stored-product arithmetic (login node)")
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--no-fields", action="store_true", help="skip the S-c reads of the stored shell fields")
    p.set_defaults(fn=cmd_arith)
    q = sub.add_parser("result", help="the numbers after the BeamDyn job (login node)")
    q.add_argument("--out", type=Path, default=OUT)
    q.set_defaults(fn=cmd_result)
    a = ap.parse_args(argv)
    os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
