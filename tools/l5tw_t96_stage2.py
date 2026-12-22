"""L5 T96 stage 2 (one-off driver, login node, seconds): the BeamDyn-only job outputs (``bd_<tag>.json``) against the stored T14 shell states and the pre-set of T96.

Pre-set: ``logs/l5_twoway/t96/README.md`` + ``README_addendum1.md`` (hashes checked here).  Sign: shell - BeamDyn(0R), nose-down negative, deg.  Output ``stage2.json``.
Classes by README section 3, computed mechanically (never hand-assigned).

usage: scripts/aeroenv.sh python tools/l5tw_t96_stage2.py [--out logs/l5_twoway/t96]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t14_core as K14  # noqa: E402
import l5tw_t96_arith as S1  # noqa: E402

L5 = S1.L5
R3, R6, EPS = S1.R3, S1.R6, S1.EPS
LIM = {"C1": 0.01, "C2": 0.02, "C3": 0.02}
WIN = {"torque": 0.03, "bend": 0.03, "shear": 0.05, "c": 0.05, "full": 0.06}


def jl(p):
    return json.loads(Path(p).read_text())


def classify(target: float, eps: float, terms: dict[str, float], measurable: dict[str, bool]) -> dict:
    """README section 3: counted = measured on both models, measurable at R and |t| > eps; opposite-sign counted terms cancel and never carry."""
    counted = {k: v for k, v in terms.items() if measurable[k] and abs(v) > eps}
    pos = {k: v for k, v in counted.items() if v > 0}
    neg = {k: v for k, v in counted.items() if v < 0}
    cancelling = bool(pos and neg)
    carrying = {k: v for k, v in counted.items() if (v > 0) == (target > 0)} if not cancelling else {}
    share = sum(carrying.values()) / target if target else 0.0
    unmeasurable = [k for k, ok in measurable.items() if not ok]
    total = sum(terms.values())
    miss = target - total
    if not counted or cancelling and not carrying or unmeasurable:
        cls = "NOT EXPLAINED"
    elif abs(miss) <= eps and share >= 0.8 and not unmeasurable:
        cls = "EXPLAINED"
    elif share >= 0.2:
        cls = "PARTLY"
    else:
        cls = "NOT EXPLAINED"
    return {"class": cls, "share_carried": share, "counted": counted, "cancelling_pair": cancelling, "sum_of_all_terms": total, "miss": miss, "not_measurable": unmeasurable}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=L5 / "t96")
    a = ap.parse_args(argv)
    o = a.out
    chk: dict[str, bool] = {}
    for f, h in (("README.md", "preset_sha256.txt"), ("README_addendum1.md", "addendum1_sha256.txt")):
        chk[f"hash_{f}"] = hashlib.sha256((o / f).read_bytes()).hexdigest() == (o / h).read_text().split()[0]
    s1 = jl(o / "stage1.json")
    bd = {t: jl(o / f"bd_{t}.json") for t in ("s2_t5f", "r0_t5f", "r0_t64", "s2_t64")}
    t14 = {20: jl(L5 / "t14/run_n20.json"), 30: jl(L5 / "t14/run_n30.json")}
    doc: dict = {"hashes_ok": dict(chk)}

    # ---- controls ------------------------------------------------------------------------------------------------------------------------------------------
    st = t14[20]["bd"]
    c1 = {}
    for g in K14.GROUPS:
        for r in R6:
            c1[f"state/{g}/{r}"] = bd["s2_t5f"]["bd"]["groups"][g]["inc"][r] - st["groups"][g]["inc"][r]
    for v in bd["s2_t5f"]["bd"]["variants"]:
        for r in R6:
            c1[f"variant/{v}/{r}"] = bd["s2_t5f"]["bd"]["variants"][v]["inc"][r] - st["variants"][v]["inc"][r]
    for k, rec in st["group_variants"].items():
        for r in R6:
            c1[f"gv/{k}/{r}"] = bd["s2_t5f"]["bd"]["group_variants"][k]["inc"][r] - rec["inc"][r]
    for r in R6:
        c1[f"base/{r}"] = bd["s2_t5f"]["bd"]["variants"]["full"]["base"][r] - st["variants"]["full"]["base"][r]
    stored64 = {"0R": {r: s1["D_stored_check_sum_t64"][r]["0R"] for r in R3}, "s2": {r: s1["D_stored_check_sum_t64"][r]["s2"] for r in R3}}
    c2 = {r: bd["r0_t64"]["bd"]["variants"]["full"]["total"][r] - stored64["0R"][r] for r in R3}
    c3 = {r: bd["s2_t64"]["bd"]["variants"]["full"]["total"][r] - stored64["s2"][r] for r in R3}
    doc["controls"] = {"C1_max_abs": max(abs(v) for v in c1.values()), "C1_worst": max(c1, key=lambda k: abs(c1[k])), "C1_limit": LIM["C1"],
                       "C1_n_over_limit": sum(abs(v) > LIM["C1"] for v in c1.values()), "C1_n": len(c1), "C2": c2, "C2_limit": LIM["C2"], "C3": c3, "C3_limit": LIM["C3"]}
    doc["controls"]["C1_met"] = doc["controls"]["C1_max_abs"] <= LIM["C1"]
    doc["controls"]["C2_met"] = max(abs(v) for v in c2.values()) <= LIM["C2"]
    doc["controls"]["C3_met"] = max(abs(v) for v in c3.values()) <= LIM["C3"]

    # ---- predicted against measured, BeamDyn 0R, T5f -------------------------------------------------------------------------------------------------------
    pred = s1["D_predicted_BD0R_T5f"]["c_by_C61"]
    g0 = bd["r0_t5f"]["bd"]
    meas, pm = {}, {}
    for r in R6:
        full = g0["variants"]["full"]["inc"][r]
        m = {"torque": g0["groups"]["torque"]["inc"][r], "bend": g0["groups"]["bend"]["inc"][r], "shear": g0["groups"]["shear"]["inc"][r],
             "rest_shear": g0["group_variants"]["no_shear_twist/shear"]["inc"][r], "full": full}
        m["c"] = m["shear"] - m["rest_shear"]
        m["closure"] = full - (m["torque"] + m["bend"] + m["shear"])
        meas[r] = m
        w = {"torque": WIN["torque"], "bend": WIN["bend"], "shear": WIN["shear"] if r in R6[:4] else 0.08, "c": WIN["c"] if r in R6[:4] else 0.08, "full": WIN["full"]}
        pm[r] = {k: {"pred": (pred[r][k] if k != "full" else pred[r]["sum_states"] + s1["B_style2_states_T14"]["N20"]["slab"][r]["bd_closure"]), "meas": m[k], "window": w[k]} for k in w}
        for k in pm[r]:
            pm[r][k]["diff"] = pm[r][k]["meas"] - pm[r][k]["pred"]
            pm[r][k]["hit"] = abs(pm[r][k]["diff"]) <= pm[r][k]["window"]
    doc["BD0R_T5f_measured"] = meas
    doc["predicted_vs_measured"] = pm
    doc["hits"] = {"n": sum(v["hit"] for r in pm.values() for v in r.values()), "of": sum(1 for r in pm.values() for _ in r.values())}

    # ---- shell - BeamDyn(0R) by state, T5f loads, both meshes, both reads -----------------------------------------------------------------------------------
    base0 = {r: g0["variants"]["full"]["base"][r] for r in R6}
    S: dict = {}
    for N in (20, 30):
        sh = t14[N]["shell"]
        S[f"N{N}"] = {}
        for read in ("slab", "prod"):
            rows = {}
            for r in R6:
                gs = {g: sh["groups"][g][read][r] for g in ("torque", "bend", "shear", "intro")}
                a_, b_, c_, i_ = (gs["torque"] - meas[r]["torque"], gs["bend"] - meas[r]["bend"], gs["shear"] - meas[r]["shear"], gs["intro"])
                p_ = sh["base"][read][r] - base0[r]
                k_ = -meas[r]["closure"]
                tot = a_ + b_ + c_ + i_ + p_ + k_
                pair_sh = gs["bend"] + gs["shear"]
                pair_bd = meas[r]["bend"] + meas[r]["shear"]
                pair_bd0 = g0["group_variants"]["no_shear_twist/bend"]["inc"][r] + meas[r]["rest_shear"]
                rows[r] = {"a_torque": a_, "b_bend": b_, "c_shear": c_, "i_intro": i_, "p_preload": p_, "k_closure": k_, "S_T5f": tot, "pair_bc": a_ * 0 + b_ + c_,
                           "f_cum": (pair_sh - pair_bd0) / (pair_bd - pair_bd0), "shell_c_eff": pair_sh - pair_bd0, "bd_c": meas[r]["c"],
                           "valid_split": bool(max(abs(gs["bend"]), abs(gs["shear"])) < 3.0),
                           "shell_total_check": (sh["base"][read][r] + sum(gs.values())) }
            S[f"N{N}"][read] = rows
    doc["S_T5f_by_state"] = S

    # ---- local fraction, H2 profile, H3 ratio, GJ-only check of the torque term ------------------------------------------------------------------------------
    n20 = S["N20"]["slab"]
    pairs = {r: n20[r]["pair_bc"] for r in R6[:4]}
    doc["H2_pair_gap"] = {"values": pairs, "monotone_nonneg": bool(all(v >= 0 for v in pairs.values()) and all(np.diff(list(pairs.values())) > 0)), "ratio_0.4_over_0.6": pairs["0.4"] / pairs["0.6"]}
    c_s2 = {r: t14[20]["bd"]["groups"]["shear"]["inc"][r] - t14[20]["bd"]["group_variants"]["no_shear_twist/shear"]["inc"][r] for r in R6}
    shell_minus_bd0R = {r: n20[r]["shell_c_eff"] - n20[r]["bd_c"] for r in R6}
    doc["H3"] = {r: {"c_0R": meas[r]["c"], "c_s2": c_s2[r], "step_0R_minus_s2": meas[r]["c"] - c_s2[r], "shell_minus_BD0R_c": shell_minus_bd0R[r],
                     "ratio_step_over_gap": abs(meas[r]["c"] - c_s2[r]) / abs(shell_minus_bd0R[r])} for r in R6}
    z26 = np.array(s1["C_torsion"]["z"])
    gj_sh, gj_0R = np.array(s1["C_torsion"]["gj_shell"]), np.array(s1["C_torsion"]["gj_eff_0R"])
    zt, tq_shgj = S1.rescale(g0["groups"]["torque"], z26, S1.ratio(gj_0R, gj_sh))
    doc["a_GJ_only_check"] = {r: {"BD0R_torque": meas[r]["torque"], "BD0R_torque_with_shell_GJ": S1.at(zt, tq_shgj, r), "shell_torque_N20": t14[20]["shell"]["groups"]["torque"]["slab"][r],
                                  "residual_shell_minus_BDshellGJ": t14[20]["shell"]["groups"]["torque"]["slab"][r] - S1.at(zt, tq_shgj, r)} for r in R6}

    # ---- variants of the 0R table (one property removed at a time), load-induced at 0.6 / 0.8 / 0.95 R, T5f and t64 --------------------------------------------------------------------
    doc["variants_0R"] = {t: {v: {r: bd[t]["bd"]["variants"][v]["inc"][r] for r in R3} for v in bd[t]["bd"]["variants"]} for t in ("r0_t5f", "r0_t64")}
    doc["variants_s2"] = {t: {v: {r: bd[t]["bd"]["variants"][v]["inc"][r] for r in R3} for v in bd[t]["bd"]["variants"]} for t in ("s2_t5f", "s2_t64")}

    # ---- load-set term and the target S, L on the production loads -----------------------------------------------------------------------------------------------------
    A = s1["A_identity_0R_t64"]
    rho = {}
    for r in R3:
        s_t5f = n20[r]["S_T5f"]
        rho[r] = {"S_t64_stored": A[r]["S"], "S_T5f_measured": s_t5f, "rho": A[r]["S"] - s_t5f, "bd0R_t64_minus_T5f_total": bd["r0_t64"]["bd"]["variants"]["full"]["total"][r] - bd["r0_t5f"]["bd"]["variants"]["full"]["total"][r],
                  "shell_t64_minus_T5f_total": s1["E_shell_slab_total_t5f_vs_t64"][r]["t64_minus_T5f"]}
    doc["load_set"] = rho

    # ---- classes (README section 3) on the structural target S (t64), on L = d + S, and at the T5f level on N30 ----------------------------------------------------------
    # README: counted = tier M on both models AND measurable at R; "measurable" = the shell state split is valid (|bend|, |shear| < 3 deg, the stored T14 flag).  The first run of this
    # driver (stage2_run1_unpreset_stability.json) ALSO required |N20 - N30| <= eps of each of b and c: that criterion is NOT in the pre-set and was removed; N20-N30 stability is reported instead.
    cls = {}
    for r in R3:
        row = n20[r]
        r30 = S["N30"]["slab"][r]
        terms = {"a_torque": row["a_torque"], "b_bend": row["b_bend"], "c_shear": row["c_shear"], "p_preload": row["p_preload"], "i_intro": row["i_intro"], "k_closure": row["k_closure"], "rho_load_set": rho[r]["rho"]}
        meas_ok = dict.fromkeys(terms, True)
        meas_ok["b_bend"] = meas_ok["c_shear"] = bool(row["valid_split"])
        cl = classify(A[r]["S"], EPS[r], terms, meas_ok)
        cl.update({"target_S": A[r]["S"], "d_read": A[r]["d"], "L": A[r]["L"], "eps": EPS[r], "split_valid_N20": row["valid_split"], "split_valid_N30": r30["valid_split"], "terms": terms,
                   "N20_minus_N30": {"b": row["b_bend"] - r30["b_bend"], "c": row["c_shear"] - r30["c_shear"], "pair_bc": row["pair_bc"] - r30["pair_bc"]}, "L_pair_d_vs_S": A[r]["opposite_signs_both_gt_eps"]})
        cl["unmeasurable_note"] = "NOT EXPLAINED by the README clause 'terms not measurable on both models at R'" if cl["not_measurable"] else ""
        if cl["not_measurable"]:
            cl["class"] = "NOT EXPLAINED"
        # the same on L = d + S (d is a shell-only read term, tier M on the shell, no BeamDyn counterpart: counted as a term of the shell side)
        tl = dict(terms)
        tl["d_read_box_minus_slab"] = A[r]["d"]
        ml = dict(meas_ok)
        ml["d_read_box_minus_slab"] = True
        cl["class_on_L"] = classify(A[r]["L"], EPS[r], tl, ml)
        # N30, T5f level
        t30 = {k: r30[k] for k in ("a_torque", "b_bend", "c_shear", "p_preload", "i_intro", "k_closure")}
        m30 = dict.fromkeys(t30, True)
        m30["b_bend"] = m30["c_shear"] = bool(r30["valid_split"])
        cl["N30_T5f_level"] = classify(r30["S_T5f"], EPS[r], t30, m30)
        cls[r] = cl
    doc["classes_on_S"] = cls
    doc["checks"] = chk
    (o / "stage2.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    print("controls:", {k: v for k, v in doc["controls"].items() if k.startswith("C") and ("_met" in k or "max" in k or "over" in k)})
    print("hits", doc["hits"], {r: v["class"] for r, v in cls.items()})
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
