#!/usr/bin/env python3
"""L5 two-way T48 / T49 (S5, S18; user decision L137): rotor thrust / torque / power sensitivity of two reds, measured with the T43 machinery.

    scripts/aeroenv.sh env PYTHONPATH=$PWD/src:$PWD IEA15_DECK_DIR=<deck> python -u tools/l5tw_t48_t49_swaps.py edge    --out logs/l5_twoway/t48/result.json
    scripts/aeroenv.sh env PYTHONPATH=$PWD/src:$PWD IEA15_DECK_DIR=<deck> python -u tools/l5tw_t48_t49_swaps.py twist95 --out logs/l5_twoway/t49/result.json

Both are static production-BEM evaluations (``l5tw_t4_run.evaluate``: the production rebuild, 36 azimuths, the BEM block of run 11780239's own ``case/fluid.yaml``, the engine
of the tree on ``--snap``) on F1 = the revolution-mean N20 field of run 11780239 as the participant feeds it (``structure_n20.npz``, exactly as ``l5tw_t43_region_swap``);
no mesh is built, no coupled run, no source change.  Sense of every effect: swapped minus F1 = the change of OUR number if that channel were the reference's; pp of the rigid
twin = % of rigid = pp of the flex-minus-rigid delta.  The reading rules are fixed in ``logs/l5_twoway/t48/README.md`` / ``t49/README.md`` before the first run.

``edge``    T48: the edge (presweep) channel, which production does not feed (S7), fed with our shell profile, BeamDyn linear / nonlinear under our loads and the OpenFAST
            flexible run (TDyr); the gap alone = reference minus ours.  Physical sign: the tree's engine hands CCBlade its own frame (T45), presweep = +TDyr (T42).
``twist95`` T49: the T43 recipe restricted to the outboard twist gap: F1's twist replaced, in windows around 0.95 R, by BeamDyn F2 / F3 under our loads or by AeroDyn's effective
            twist (Theta - BlTwist of the OpenFAST flexible run); closure against the T43 outboard-of-0.70 swap.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t43_region_swap as T43  # noqa: E402

QTY = T43.QTY
HALF_WIDTH = T43.HALF_WIDTH
GATE_TOL_PP = T43.GATE_TOL_PP  # 1e-6: same code path and data as T30 / T43
SIGN_GATE_TOL_PP = 1e-4  # T42 states production(-TDyr) = physical(+TDyr) at its print precision (1e-3 pp); no better is claimed
CLOSURE_NOTE_PP = T43.ADDITIVITY_NOTE_PP  # 0.05 pp: a quarter of the 0.2 pp delta band
T31_SWAPS = REPO / "logs/l5_twoway/t31/swaps.json"
T43_RESULT = REPO / "logs/l5_twoway/t43/result.json"
TWIST_CUTS = ((0.90, HALF_WIDTH), (0.875, HALF_WIDTH), (0.925, HALF_WIDTH), (0.90, 0.0))  # main, the two alternatives, the hard step
BAND = (0.90, 0.97)  # hard window with the tip strips left out (the tip strip does not converge in N, l5-one-way:27-28)
WIDE_CUT = (0.70, HALF_WIDTH)  # the T43 outboard swap the closure is taken against


# ---------------------------------------------------------------------------------------------------------------
# pure helpers (tested)
# ---------------------------------------------------------------------------------------------------------------
def outboard_weights(x, cut: float, half_width: float) -> np.ndarray:
    """T43's outboard-only weights: ``1 - blend_weights`` (0 inboard of ``cut - hw``, 1 outboard of ``cut + hw``, linear between; hard step: the strip at the cut is outboard)."""
    return 1.0 - T43.blend_weights(x, cut, half_width)


def band_weights(x, lo: float, hi: float) -> np.ndarray:
    """Hard window ``lo <= x < hi`` (1 inside, 0 outside)."""
    if not hi > lo:
        raise ValueError(f"empty window [{lo}, {hi})")
    x = np.asarray(x, float)
    return ((x >= lo) & (x < hi)).astype(float)


def complement_weights(x, cut_in: float, cut_out: float, half_width: float) -> np.ndarray:
    """Weights of the part of the outboard-of-``cut_in`` region that is NOT outboard of ``cut_out`` (same ramp): they add to the narrower window's weights to give the wider one's."""
    if not cut_out > cut_in:
        raise ValueError("cut_out must be larger than cut_in")
    return outboard_weights(x, cut_in, half_width) - outboard_weights(x, cut_out, half_width)


def minus(a: dict, b: dict) -> dict:
    return {q: a[q] - b[q] for q in QTY}


def closure_residual(parts: list[dict], whole: dict) -> dict:
    """Sum of the parts minus the whole, per quantity (the BEM's non-additivity in the swapped channel)."""
    return {q: sum(p[q] for p in parts) - whole[q] for q in QTY}


def spread(effects: list[dict]) -> dict:
    return {q: float(max(e[q] for e in effects) - min(e[q] for e in effects)) for q in QTY}


def sign_class(values) -> str:
    v = [float(x) for x in values]
    if not v:
        raise ValueError("no values")
    if all(x > 0 for x in v):
        return "positive"
    if all(x < 0 for x in v):
        return "negative"
    if all(x == 0 for x in v):
        return "zero"
    return "straddles zero"


pp_of_rigid = T43.pp_of_rigid
to_units = T43.to_units


# ---------------------------------------------------------------------------------------------------------------
# shared prelude: set-up, gates common to both tasks
# ---------------------------------------------------------------------------------------------------------------
def pct(x, ref):
    return 100.0 * (x / ref - 1.0)


def ev(su, pb, r, tw, presweep=None) -> dict:
    """Azimuth-mean {thrust, torque, power} of the production rebuild on the field, with the edge channel fed (presweep, CCBlade's own frame) when given."""
    T4 = su.T4
    return T4.evaluate(T4.with_prebend(su.ba, pb), su.ba, su.kw, su.v, su.rpm, su.pitch, r_def=r, twist_def=tw, presweep=presweep)


def prelude(a) -> dict:
    import l5tw_t30_delta_split as T30
    import l5tw_t31_aero_term as T31
    import l5tw_t4_shape as S

    rig_rec, coupled = T30.rigid_record(a.rigid_record)
    su = T30.Setup(a.run, a.snap)
    rigid = su.rigid()
    gates: dict[str, dict] = {"rigid_vs_record": {q: 100.0 * (rigid[q] / rig_rec[q] - 1.0) for q in QTY}}
    T43.check_gate("rigid_vs_record", gates["rigid_vs_record"], GATE_TOL_PP)
    st = np.load(a.structure)
    ref_r = np.asarray(st["ref_r"], float)
    if np.abs(ref_r - su.ba.r).max() > 1e-9:
        raise RuntimeError("structure_n20.npz strips differ from the BEM strips of the YAML")
    F1 = tuple(np.asarray(st[k], float) for k in ("prod_prebend", "prod_r", "prod_twist"))
    stored = json.loads(a.terms.read_text())
    cross = json.loads(a.cross.read_text())
    F = {"F1": F1}
    for lab, key in (("F2", "up4_ours_lin"), ("F3", "up4_ours_nl")):
        p = cross["bd"][key]["profile"]
        F[lab] = T30.beam_field(su, p["z"], p["flap"], p["edge"], p["twist_deg"])
    base = ev(su, *F1, presweep=None)
    d1 = {q: pct(base[q], rigid[q]) for q in QTY}
    gates["F1_vs_T30"] = {q: d1[q] - stored["fields_delta_pct"]["F1"][q] for q in QTY}
    T43.check_gate("F1_vs_T30", gates["F1_vs_T30"], GATE_TOL_PP)
    gates["F1_closure_vs_coupled_pp"] = {q: 100.0 * (base[q] - coupled[q]) / rig_rec[q] for q in QTY}
    T43.check_gate("F1_closure_vs_coupled (L88 0.2 pp)", gates["F1_closure_vs_coupled_pp"], T43.CLOSURE_LIMIT_PP)
    of, _, f4 = T31.fields(T30, su)
    zs = su.z
    ad = of["ad"]
    dtw_ad = np.interp(zs, np.asarray(ad["BlSpn"], float), np.asarray(ad["Theta"], float) - np.asarray(ad["BlTwist"], float))
    tw_ad = su.tw_ref + np.radians(dtw_ad)  # T31 `swaps`: AeroDyn's effective twist at the strips, BEM sense
    return {"su": su, "rigid": rigid, "rig_rec": rig_rec, "base": base, "F": F, "f4": f4, "of": of, "tw_ad": tw_ad, "gates": gates, "cross": cross, "S": S, "zs": zs, "ref_r": ref_r,
            "stored_t31": json.loads(T31_SWAPS.read_text())}


def common_header(P: dict, a) -> dict:
    su = P["su"]
    return {"aeroelast": su.aeroelast_file, "fluid_yaml": str(su.fluid_yaml), "kw": su.kw, "v_inf": su.v, "rpm": su.rpm, "pitch": su.pitch, "n_az": 36, "R_ROTOR": T43.R_ROTOR,
            "mesh": "none built; N20 fields of run 11780239 (chord_divisions 20, span_aspect 1, tip_cap True, web_min_thickness 0.001, 33091 coupling nodes) read from structure_n20.npz / cross.json",
            "rigid": P["rigid"], "rigid_twin_record": P["rig_rec"], "F1_delta_pct": {q: pct(P["base"][q], P["rigid"][q]) for q in QTY}, "gates_pp": P["gates"]}


# ---------------------------------------------------------------------------------------------------------------
# T48: the edge channel
# ---------------------------------------------------------------------------------------------------------------
def run_edge(a) -> dict:
    P = prelude(a)
    su, rigid, base, F, S, zs = P["su"], P["rigid"], P["base"], P["F"], P["S"], P["zs"]
    gates = P["gates"]
    F1 = F["F1"]
    # gate: the presweep path with a zero profile is the no-presweep evaluation (production never feeds a reference sweep)
    z0 = ev(su, *F1, presweep=np.zeros_like(zs))
    gates["presweep_zero_vs_none"] = {q: 100.0 * (z0[q] - base[q]) / rigid[q] for q in QTY}
    T43.check_gate("presweep_zero_vs_none", gates["presweep_zero_vs_none"], GATE_TOL_PP)
    # gate: sign of the frame: this tree's physical +TDyr on the OpenFAST F4 field = the stored T31 production(-TDyr) (T42: the same number)
    f4, of = P["f4"], P["of"]
    e_of = S.shape_at(np.asarray(of["z_qp"], float), of["bd"]["edge"], zs)
    r4 = ev(su, *f4, presweep=+e_of)
    d4 = {q: pct(r4[q], rigid[q]) for q in QTY}
    stored = P["stored_t31"]["delta_pct"]["F4 + presweep=-TDyr"]
    gates["F4_plus_TDyr_vs_T31_stored_minus_TDyr"] = {q: d4[q] - stored[q] for q in QTY}
    T43.check_gate("F4_plus_TDyr_vs_T31_stored_minus_TDyr", gates["F4_plus_TDyr_vs_T31_stored_minus_TDyr"], SIGN_GATE_TOL_PP)
    f4_nosweep = ev(su, *f4, presweep=None)
    cross = P["cross"]
    prof = cross["shell"]["cone-4_ours"]["profile"]
    E = {"ours": S.shape_at(np.asarray(prof["z"], float), prof["edge"], zs), "OF": e_of}
    for lab, key in (("F2", "up4_ours_lin"), ("F3", "up4_ours_nl"), ("AD_nl", "up4_ad_nl")):
        p = cross["bd"][key]["profile"]
        E[lab] = S.shape_at(np.asarray(p["z"], float), p["edge"], zs)
    tips = {k: float(v[-1]) for k, v in E.items()}
    ev_cache: dict[str, dict] = {}
    eff: dict[str, dict] = {}
    for lab, s in (("ours", E["ours"]), ("ours_negated", -E["ours"]), ("F2", E["F2"]), ("F3", E["F3"]), ("AD_nl", E["AD_nl"]), ("OF", E["OF"])):
        ev_cache[lab] = ev(su, *F1, presweep=s)
        eff[lab] = pp_of_rigid(ev_cache[lab], base, rigid)
        print(lab, "tip edge", round(float(s[-1]), 4), {q: round(v, 4) for q, v in eff[lab].items()}, flush=True)
    gap_alone = {"reference_minus_ours (OpenFAST edge)": minus(eff["OF"], eff["ours"]),
                 "structure only (BeamDyn nonlinear under our loads minus ours)": minus(eff["F3"], eff["ours"]),
                 "structure only, linear": minus(eff["F2"], eff["ours"]),
                 "loads (OpenFAST edge minus BeamDyn nonlinear under our loads)": minus(eff["OF"], eff["F3"])}
    antisym = {q: eff["ours"][q] + eff["ours_negated"][q] for q in QTY}
    whole_channel_F4 = {q: d4[q] - pct(f4_nosweep[q], rigid[q]) for q in QTY}
    return {**common_header(P, a), "edge_tip_m": tips, "feeding_effect_pp": eff, "feeding_effect_units": {k: to_units(v, rigid) for k, v in eff.items()},
            "gap_alone_pp": gap_alone, "gap_alone_units": {k: to_units(v, rigid) for k, v in gap_alone.items()},
            "gap_alone_tip_m": {"OpenFAST minus ours": tips["OF"] - tips["ours"], "F3 minus ours": tips["F3"] - tips["ours"]},
            "antisymmetry_ours_plus_negated_pp": antisym, "F4_whole_channel_plus_TDyr_pp": whole_channel_F4,
            "F4_plus_TDyr_delta_pct": d4, "F4_no_presweep_delta_pct": {q: pct(f4_nosweep[q], rigid[q]) for q in QTY}, "evaluations": {**ev_cache, "F4_plus_TDyr": r4}}


# ---------------------------------------------------------------------------------------------------------------
# T49: the outboard twist gap
# ---------------------------------------------------------------------------------------------------------------
def run_twist(a) -> dict:
    P = prelude(a)
    su, rigid, base, F = P["su"], P["rigid"], P["base"], P["F"]
    gates = P["gates"]
    pb1, r1, tw1 = F["F1"]
    x = T43.rr(P["ref_r"])
    T = {"F2": F["F2"][2], "F3": F["F3"][2], "AD": P["tw_ad"]}
    # gate: T43 recipe reproduced: outboard of 0.70 (ramp 0.025), F2 / F3, equals the stored T43 result
    t43 = json.loads(T43_RESULT.read_text())["cases"]
    wide_w = outboard_weights(x, *WIDE_CUT)
    wide: dict[str, dict] = {}
    for lab in ("F2", "F3", "AD"):
        e = ev(su, pb1, r1, T43.blend_twist(tw1, T[lab], wide_w))
        wide[lab] = pp_of_rigid(e, base, rigid)
        if lab != "AD":
            gates[f"{lab}_outboard_0.70_vs_T43_stored"] = minus(wide[lab], t43[f"{lab} cut 0.70 hw 0.025"]["outboard_pp"])
            T43.check_gate(f"{lab}_outboard_0.70_vs_T43_stored", gates[f"{lab}_outboard_0.70_vs_T43_stored"], GATE_TOL_PP)
    # gate: AeroDyn twist over the whole span on the F4 field equals the stored T31 case
    f4 = P["f4"]
    e4 = ev(su, f4[0], f4[1], P["tw_ad"])
    stored = P["stored_t31"]["delta_pct"]["F4 + AeroDyn twist"]
    gates["F4_AeroDyn_twist_vs_T31_stored"] = {q: pct(e4[q], rigid[q]) - stored[q] for q in QTY}
    T43.check_gate("F4_AeroDyn_twist_vs_T31_stored", gates["F4_AeroDyn_twist_vs_T31_stored"], GATE_TOL_PP)
    i95 = T43.nearest_strip(x, 0.95)
    tw_at = {"strip_index": i95, "r_over_R": float(x[i95]), "z_m": float(P["ref_r"][i95] - su.ba.hub_radius),
             "F1_minus_ref_deg": float(np.degrees(tw1[i95] - su.tw_ref[i95])),
             **{f"{lab}_minus_F1_deg": float(np.degrees(T[lab][i95] - tw1[i95])) for lab in T}}
    cases: dict[str, dict] = {}
    cache: dict[str, dict] = {}

    def eff_of(tag: str, w) -> dict:
        cache[tag] = ev(su, pb1, r1, T43.blend_twist(tw1, T[tag.split()[0]], w))
        out = pp_of_rigid(cache[tag], base, rigid)
        print(tag, {q: round(v, 4) for q, v in out.items()}, flush=True)
        return out

    for lab in T:
        for cut, hw in TWIST_CUTS:
            tag = f"{lab} cut {cut:.3f} hw {hw:.3f}"
            w = outboard_weights(x, cut, hw)
            cases[tag] = {"reference": lab, "cut_r_over_R": cut, "half_width": hw, "n_strips_full": int((w == 1.0).sum()), "n_strips_ramp": int(((w > 0) & (w < 1)).sum()), "effect_pp": eff_of(tag, w)}
        tag = f"{lab} band {BAND[0]:.2f}-{BAND[1]:.2f} hard"
        w = band_weights(x, *BAND)
        cases[tag] = {"reference": lab, "band_r_over_R": list(BAND), "n_strips_full": int((w == 1.0).sum()), "n_strips_ramp": 0, "effect_pp": eff_of(tag, w)}
        # closure at the main cut: window + the rest of the wide swap = the wide swap
        cut_main, hw_main = TWIST_CUTS[0]
        comp = complement_weights(x, WIDE_CUT[0], cut_main, hw_main)
        tag = f"{lab} complement 0.70-0.90"
        c_eff = eff_of(tag, comp)
        main = cases[f"{lab} cut {cut_main:.3f} hw {hw_main:.3f}"]["effect_pp"]
        cases[f"{lab} cut {cut_main:.3f} hw {hw_main:.3f}"]["closure_vs_outboard_0.70"] = {"complement_pp": c_eff, "residual_pp": closure_residual([main, c_eff], wide[lab])}
    main_tags = [t for t in cases if "hw 0.025" in t and "cut 0.900" in t]
    all_eff = [c["effect_pp"] for c in cases.values()]
    by_ref = {lab: [c["effect_pp"] for c in cases.values() if c["reference"] == lab] for lab in T}
    return {**common_header(P, a), "tw_at_0.95R": tw_at, "outboard_0.70_pp": wide, "cases": cases, "main_tags": main_tags,
            "spread_over_windows_pp": {lab: spread(v) for lab, v in by_ref.items()}, "sign_over_windows_and_references": {q: sign_class([e[q] for e in all_eff]) for q in QTY},
            "max_abs_closure_pp": {q: float(max(abs(c["closure_vs_outboard_0.70"]["residual_pp"][q]) for c in cases.values() if "closure_vs_outboard_0.70" in c)) for q in QTY},
            "evaluations": cache}


# ---------------------------------------------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------------------------------------------
def md_table(rows, head):
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head), *["| " + " | ".join(str(c) for c in r) + " |" for r in rows], ""]


def render_edge(d: dict) -> str:
    f = lambda v: f"{v:+.4f}"  # noqa: E731
    rg = d["rigid"]
    out = ["# T48 result (generated by tools/l5tw_t48_t49_swaps.py edge; pre-run text in README.md)", "",
           (f"Sense: edge profile fed minus no edge channel (production), pp of the rigid twin = % of rigid (rigid {rg['thrust'] * 1e-6:.4f} MN / {rg['torque'] * 1e-6:.4f} MN m / {rg['power'] * 1e-6:.4f} MW). "
            f"Tip edge fed (m): {', '.join(f'{k} {v:+.4f}' for k, v in d['edge_tip_m'].items())}."), "",
           "## Gates (pp; 1e-6 except the L88 closure, limit 0.2, and the frame-sign gate, 1e-4)", "", *md_table([[k, " / ".join(f"{v[q]:+.2e}" for q in QTY)] for k, v in d["gates_pp"].items()], ["gate", "thrust / torque / power"]),
           "## Feeding effect of each edge profile (pp of rigid; MN, MN m, MW)", "",
           *md_table([[k, *[f"{f(v[q])} ({d['feeding_effect_units'][k][q]:+.5f})" for q in QTY]] for k, v in d["feeding_effect_pp"].items()], ["edge profile fed", "thrust", "torque", "power"]),
           "## The red's gap alone (pp of rigid; MN, MN m, MW)", "",
           *md_table([[k, *[f"{f(v[q])} ({d['gap_alone_units'][k][q]:+.5f})" for q in QTY]] for k, v in d["gap_alone_pp"].items()], ["swap", "thrust", "torque", "power"]),
           (f"Tip edge gap fed: {', '.join(f'{k} {v:+.4f} m' for k, v in d['gap_alone_tip_m'].items())}. Antisymmetry (ours + negated, pp): {' / '.join(f'{d['antisymmetry_ours_plus_negated_pp'][q]:+.4f}' for q in QTY)}. "
            f"Whole OpenFAST channel on the F4 field (the L124 quantity, this tree): {' / '.join(f'{d['F4_whole_channel_plus_TDyr_pp'][q]:+.4f}' for q in QTY)} pp."), ""]
    return "\n".join(out)


def render_twist(d: dict) -> str:
    f = lambda v: f"{v:+.4f}"  # noqa: E731
    rg, t = d["rigid"], d["tw_at_0.95R"]
    out = ["# T49 result (generated by tools/l5tw_t48_t49_swaps.py twist95; pre-run text in README.md)", "",
           (f"Sense: swapped minus F1, pp of the rigid twin = % of rigid (rigid {rg['thrust'] * 1e-6:.4f} MN / {rg['torque'] * 1e-6:.4f} MN m / {rg['power'] * 1e-6:.4f} MW; torque and power change alike). "
            f"Strip nearest 0.95 R (r/R {t['r_over_R']:.4f}, z {t['z_m']:.2f} m): F1 - reference twist {t['F1_minus_ref_deg']:+.3f} deg; F2 / F3 / AeroDyn minus F1 "
            f"{t['F2_minus_F1_deg']:+.3f} / {t['F3_minus_F1_deg']:+.3f} / {t['AD_minus_F1_deg']:+.3f} deg (BEM sense)."), "",
           "## Gates (pp; 1e-6 except the L88 closure, limit 0.2)", "", *md_table([[k, " / ".join(f"{v[q]:+.2e}" for q in QTY)] for k, v in d["gates_pp"].items()], ["gate", "thrust / torque / power"]),
           "## Window swaps (pp of rigid; MN, MN m, MW)", ""]
    rows = []
    for tag, c in d["cases"].items():
        u = to_units(c["effect_pp"], d["rigid"])
        rows.append([tag, c["n_strips_full"], c["n_strips_ramp"], *[f"{f(c['effect_pp'][q])} ({u[q]:+.5f})" for q in QTY]])
    out += md_table(rows, ["reference, window", "strips full", "ramp", "thrust", "torque", "power"])
    rows = [[lab, *[f"{f(v[q])}" for q in QTY]] for lab, v in d["outboard_0.70_pp"].items()]
    out += ["## Outboard of 0.70 (the T43 swap) and closure at the main cut", "", *md_table(rows, ["reference", "thrust", "torque", "power"])]
    rows = [[tag, *[f"{f(c['closure_vs_outboard_0.70']['residual_pp'][q])}" for q in QTY]] for tag, c in d["cases"].items() if "closure_vs_outboard_0.70" in c]
    out += md_table(rows, ["window + complement - outboard 0.70 (pp)", "thrust", "torque", "power"])
    out += ["Spread over the windows, per reference (pp): " + "; ".join(f"{lab} " + " / ".join(f"{v[q]:.3f}" for q in QTY) for lab, v in d["spread_over_windows_pp"].items()) + ".",
            "Sign over every window and reference: " + ", ".join(f"{q} {s}" for q, s in d["sign_over_windows_and_references"].items()) + ".",
            f"Largest |closure| (pp): {' / '.join(f'{d['max_abs_closure_pp'][q]:.4f}' for q in QTY)}.", ""]
    return "\n".join(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=("edge", "twist95"))
    ap.add_argument("--out", type=Path, required=True, help="result.json; result.md is written beside it")
    ap.add_argument("--run", type=Path, default=Path(os.environ.get("SCRATCH", "")) / "l5_twoway/t24/n20_sv_tight60_kgu_false-11780239")
    ap.add_argument("--snap", type=Path, default=REPO, help="tree whose src/ holds the engine (default: this checkout)")
    ap.add_argument("--structure", type=Path, default=T43.STRUCTURE)
    ap.add_argument("--cross", type=Path, default=T43.CROSS)
    ap.add_argument("--rigid-record", type=Path, default=T43.RECORD)
    ap.add_argument("--terms", type=Path, default=T43.TERMS)
    a = ap.parse_args(argv)
    doc, render = (run_edge(a), render_edge) if a.cmd == "edge" else (run_twist(a), render_twist)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    a.out.with_suffix(".md").write_text(render(doc))
    print(render(doc))
    return 0


if __name__ == "__main__":
    sys.exit(main())
