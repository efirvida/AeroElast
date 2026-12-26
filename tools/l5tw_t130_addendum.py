"""L5 T130 ADDENDUM 1 (odd/tasks/l5-two-way.md T130, L290, L291): the three findings of the independent verification, from STORED products only.

``logs/l5_twoway/t130/RESULT.md``, ``README.md``, ``result.json`` and ``tables.md`` are READ, never written.  The rule is ``logs/l5_twoway/t93/RULE.md`` UNCHANGED (sha256 checked at every start).
No band, class, rule or tolerance is defined here: every threshold is RULE 2's eps of the row, read from ``result.json``.

    readings   RULE 5 clause by clause for W2, D1 = D2, D3 (without and with the V-a / V-b twins), Reading D and Reading S, N20 / N30      -> addendum1/readings.json, readings.md
    predict    the arithmetic of the two named missing measurements (RULE 5 clause 4b) from stored numbers                                  -> addendum1/predictions.json
    residual   the style-2 twist residual of the ``twist`` / ``all`` twins: size per station, what it can move (tier D estimate)             -> addendum1/residual.json, residual.md
    compare    the re-run of the committed ``cmd_shell`` (N30) against the stored ``field.json`` / ``replay.json``                          -> addendum1/rerun_compare.json

Every number is: mesh N20 or N30 of the corrected mesher (f7f18809), estimator ``flat_cut`` (run), D rows in the NODAL definition unless "AeroDyn's channels" is written, reference OpenFAST style 0R.
Reading D = RULE 5 with every tier-M term (the driver as written); Reading S = RULE 3 literally: a tier-M member of a cancelling pair is counted neither in c nor in i* (as L213 / L216 carry them).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t130_terms as T  # noqa: E402

ADD = T.OUT / "addendum1"
RESULT = T.OUT / "result.json"
STATIONS = (0.6, 0.8, 0.95)
R_ROTOR = 120.97  # m, as l5tw_t130_terms.station_read
T107_AXIS_STEP_D1 = -0.561  # pp, L243: the moment-axis step of the static replay on run 11796547's own field (N20, pre-fix mesher, ring read); -0.567 on the predecessor field


# ---- RULE 5, clause by clause (pure) ------------------------------------------------------------------------------------
def pairs(terms, eps: float) -> list[tuple[str, str]]:
    """RULE 3: two tier-M terms of opposite sign, each larger than eps, in the same row."""
    big = [t for t in terms if t["tier"] == "M" and abs(t["value"]) > eps]
    return [(a["name"], b["name"]) for i, a in enumerate(big) for b in big[i + 1:] if a["value"] * b["value"] < 0]


def short(name: str) -> str:
    return name.split(":")[0]


def clauses(g: float, eps: float, terms, split: bool, f_candidates=(), strict: bool = False) -> dict:
    """RULE 5 as written, every condition of every clause with the number that decides it.  ``terms``: dicts name / kind / tier / value.  ``split``: every piece of the gap is divided by a stored
    measurement (the caller's statement, as the T93 / T130 drivers pass it).  ``strict`` = Reading S.  Clause 4a's "none is F" is read on ALL pieces of the gap (the rule's words), which is where this
    function departs from ``l5tw_t93_swap.classify(strict=True)``: that one looks only at the terms left after the pair members are removed (RESULT.md section 3, statement 2)."""
    pr = pairs(terms, eps)
    members = {n for p in pr for n in p}
    use = [t for t in terms if not (strict and t["name"] in members)]
    f_m = [t for t in use if t["kind"] == "F" and t["tier"] == "M"]
    c = sum(t["value"] for t in f_m)
    c_same = c if c * g > 0 else 0.0
    i_terms = [t for t in use if t["kind"] == "I" and t["tier"] == "M" and t["value"] * g > 0 and abs(t["value"]) > eps]
    istar = max([abs(t["value"]) for t in i_terms] or [0.0])
    hidden = [t for t in use if t["kind"] != "F" and t["tier"] == "M" and abs(t["value"]) > eps]
    any_f = any(t["kind"] == "F" for t in terms)
    c1 = {"sign(c) = sign(g)": c * g > 0, "|g - c| <= eps": abs(g - c) <= eps, "no hidden non-F term": not hidden, "no cancelling pair": not pr, "every F term used is tier M": all(t["tier"] == "M" for t in use if t["kind"] == "F")}
    c2 = {"i* > 0": istar > 0, "i* >= |c_same|": istar >= abs(c_same)}
    c3 = {"|c_same| > eps": abs(c_same) > eps}
    c4a = {"every piece measured at tier M": bool(split), "none is F": not any_f, "remainder > eps": abs(g - c_same) > eps, "no F candidate named": not f_candidates}
    c4b = {"a piece is measurable only by a measurement not stored": (not split) or bool(f_candidates)}
    holds = {"1 FORMULATION LIMIT": all(c1.values()), "2 OPEN DEFECT (implementation)": all(c2.values()), "3 PARTLY": all(c3.values()), "4a OPEN DEFECT (remainder)": all(c4a.values()),
             "4b NOT DECIDABLE FROM STORED DATA": all(c4b.values())}
    first = next((k for k, v in holds.items() if v), None)
    return {"reading": "S" if strict else "D", "g": g, "eps": eps, "pairs": [[short(a), short(b)] for a, b in pr], "not_counted": [short(t["name"]) for t in terms if strict and t["name"] in members],
            "c": c, "c_same": c_same, "g_minus_c": g - c, "abs_g_minus_c": abs(g - c), "share": c_same / g, "remainder": g - c_same, "istar": istar, "istar_term": short(i_terms[0]["name"]) if i_terms else None,
            "hidden": [short(t["name"]) for t in hidden], "conditions": {"1": c1, "2": c2, "3": c3, "4a": c4a, "4b": c4b}, "holds": holds,
            "class": first.split(" ", 1)[1] if first else "no clause fits", "clause": first.split(" ", 1)[0] if first else None}


def failed(cl: dict, clause: str) -> list[str]:
    return [k for k, v in cl["conditions"][clause].items() if not v]


# ---- readings from result.json ------------------------------------------------------------------------------------------
def cases_of(doc_tag: dict) -> dict:
    """The term sets of one mesh exactly as ``result.json`` stores them, with the split / candidate arguments ``l5tw_t130_terms.build_tag`` passed to the classifier."""
    d1, d3, w2 = doc_tag["D"]["D1"], doc_tag["D"]["D3"], doc_tag["W"]["W2"]
    cand = ["F-nl and F-ax channel effects (not separated by reading)"]
    tl = d3["measured_split"]["reading"]["terms_list"]
    by = {short(t["name"]): t["value"] for t in tl}
    split = bool(abs(by["U-rest"]) <= d3["eps"] and abs(by["U-inst"]) <= d3["eps"])  # l5tw_t93_swap.reading
    return {"W2": {"g": w2["g"], "eps": w2["eps"]["eps"], "terms": w2["terms"], "split": True, "cand": []},
            "D1 = D2 (F-ax as recorded)": {"g": d1["g"], "eps": d1["eps"], "terms": d1["by_reading"]["as_recorded"]["terms"], "split": False, "cand": cand},
            "D1 = D2 (F-ax missing)": {"g": d1["g"], "eps": d1["eps"], "terms": d1["by_reading"]["F_ax_missing"]["terms"], "split": False, "cand": cand},
            "D3 without the twins": {"g": d3["g"], "eps": d3["eps"], "terms": d3["by_reading"]["as_recorded"]["terms"], "split": False, "cand": cand},
            "D3 with the twins": {"g": d3["g"], "eps": d3["eps"], "terms": tl, "split": split, "cand": []}}


def stored_class(doc_tag: dict, case: str, key: str) -> str:
    d1, d3, w2 = doc_tag["D"]["D1"], doc_tag["D"]["D3"], doc_tag["W"]["W2"]
    src = {"W2": w2["class"], "D1 = D2 (F-ax as recorded)": d1["by_reading"]["as_recorded"]["class"], "D1 = D2 (F-ax missing)": d1["by_reading"]["F_ax_missing"]["class"],
           "D3 without the twins": d3["by_reading"]["as_recorded"]["class"], "D3 with the twins": d3["measured_split"]["reading"]}[case]
    return src[key]["class"]


def build_readings(doc: dict) -> dict:
    out = {"rule_sha256": T.require_rule(), "source": str(RESULT.relative_to(T.REPO)), "meshes": {}}
    for tag in T.TAGS:
        rec = {}
        for case, a in cases_of(doc[tag]).items():
            rec[case] = {"terms": {short(t["name"]): t["value"] for t in a["terms"]}, "kinds": {short(t["name"]): t["kind"] for t in a["terms"]}, "split": a["split"], "f_candidates": a["cand"]}
            for key, strict in (("D", False), ("S", True)):
                cl = clauses(a["g"], a["eps"], a["terms"], a["split"], a["cand"], strict)
                cl["stored_driver_output"] = stored_class(doc[tag], case, key)
                rec[case][key] = cl
        out["meshes"][tag] = rec
    return out


def _f(x, nd=3):
    return f"{x:+.{nd}f}"


def render_readings(rd: dict) -> str:
    L = ["# T130 addendum 1: RULE 5 clause by clause (generated by `tools/l5tw_t130_addendum.py readings`)", "",
         "Mesh N20 / N30 of the corrected mesher, run estimator `flat_cut`, D rows nodal (twin terms of D3 in AeroDyn's channels), reference OpenFAST 0R; each mesh against its own gap.",
         "Reading D = RULE 5 with every tier-M term; Reading S = RULE 3 literally (members of a cancelling pair counted neither in c nor in i*). `fails:` lists the conditions of the clause that do not hold.", ""]
    for tag in T.TAGS:
        for case, rec in rd["meshes"][tag].items():
            L += [f"## {case}, {tag.upper()}", "", "terms: " + ", ".join(f"{k} ({rec['kinds'][k]}) {_f(v, 4)}" for k, v in rec["terms"].items()), ""]
            L += ["| reading | g | eps | pairs | not counted | c | abs(g - c) | i* | hidden non-F | 1 | 2 | 3 | 4a | 4b | class by the clauses | `classify` in result.json |", "|" + "---|" * 16]
            for key in ("D", "S"):
                c = rec[key]
                cell = lambda k: "HOLDS" if c["holds"][next(h for h in c["holds"] if h.startswith(k + " "))] else "fails: " + "; ".join(failed(c, k))  # noqa: E731
                L.append(f"| {key} | {_f(c['g'], 4)} | {c['eps']:.4f} | {', '.join('/'.join(p) for p in c['pairs']) or 'none'} | {', '.join(c['not_counted']) or '-'} | {_f(c['c'], 4)} | {c['abs_g_minus_c']:.4f} | "
                         f"{c['istar']:.4f} | {', '.join(c['hidden']) or 'none'} | {cell('1')} | {cell('2')} | {cell('3')} | {cell('4a')} | {cell('4b')} | **{c['class']}** | {c['stored_driver_output']} |")
            L.append("")
    return "\n".join(L) + "\n"


def cmd_readings(a) -> int:
    rd = build_readings(T._j(RESULT))
    T._w(ADD / "readings.json", rd)
    (ADD / "readings.md").write_text(render_readings(rd))
    for tag in T.TAGS:
        for case, rec in rd["meshes"][tag].items():
            print(tag, case, "| D:", rec["D"]["class"], "| S:", rec["S"]["class"])
    return 0


# ---- the two named measurements: arithmetic of the predictions (pure) ---------------------------------------------------
def predict_d3_vc(eff: dict, g_terms: dict) -> dict:
    """V-c = our field with the twist channel replaced by the BeamDyn LINEAR twist of the 0R blade under that field's loads.  Additivity of twist-channel increments in AeroDyn's frame:
    effect(twist) = effect(V-a) + [box_skin -> BDlin] + [BDlin -> BDnl] + [BDnl -> reference twist].  Assumptions (named): the third step = effect(V-b) (its flap and edge increments carry nothing),
    the fourth step = 0.  Then dD3(V-c) = effect(twist) - effect(V-b), and the term U-lin of D3 = D3(V-a) - D3(V-c) = effect(V-a) - dD3(V-c)."""
    d_vc = eff["twist"] - eff["Vb"]
    u_lin = eff["Va"] - d_vc
    return {"dD3_Vc_pp": d_vc, "U_lin_D3_pp": u_lin, "U_rest_stored_pp": g_terms["U-rest"], "U_rest_minus_U_lin_pp": g_terms["U-rest"] - u_lin}


def predict_d1_replay(terms: dict, axis_step: float = T107_AXIS_STEP_D1) -> dict:
    """The static replay of the SAME mean field with the complete follower (direction + moment axis): I-mp = follower(direction) - follower(direction + axis) = -axis step; the unattributed
    follower remainder becomes U - I-mp.  ``axis_step`` is carried from T107's replay (another field, another mesher revision, another read): tier D."""
    i_mp = -axis_step
    return {"axis_step_carried_pp": axis_step, "I_mp_pp": i_mp, "U_stored_pp": terms["U"], "U_after_pp": terms["U"] - i_mp, "follower_minus_AeroDyn_stored_pp": terms["U"] + terms["F-ax"]}


def cmd_predict(a) -> int:
    doc = T._j(RESULT)
    out = {}
    for tag in T.TAGS:
        d3, d1 = doc[tag]["D"]["D3"], doc[tag]["D"]["D1"]
        by3 = {short(t["name"]): t["value"] for t in d3["measured_split"]["reading"]["terms_list"]}
        by1 = {short(t["name"]): t["value"] for t in d1["by_reading"]["as_recorded"]["terms"]}
        out[tag] = {"D3_Vc": predict_d3_vc(d3["twin_effects_pp"], by3), "D1_complete_follower_replay": predict_d1_replay(by1)}
    T._w(ADD / "predictions.json", out)
    print(json.dumps(out, indent=1))
    return 0


# ---- the style-2 twist residual -----------------------------------------------------------------------------------------
def trapz_weights(z) -> np.ndarray:
    z = np.asarray(z, float)
    w = np.zeros_like(z)
    w[1:] += 0.5 * np.diff(z)
    w[:-1] += 0.5 * np.diff(z)
    return w


def fit_kernel(z, profiles, effects, degree: int = 1) -> np.ndarray:
    """Coefficients of k(x) = sum a_j x^j, x = z / z_tip, such that effect_i = integral k(z) profile_i(z) dz (trapezoid) for the given twist-only twins; least squares when over-determined."""
    z = np.asarray(z, float)
    x, w = z / z[-1], trapz_weights(z)
    A = np.array([[float(np.sum(w * x**j * np.asarray(p, float))) for j in range(degree + 1)] for p in profiles])
    return np.linalg.lstsq(A, np.asarray(effects, float), rcond=None)[0]


def apply_kernel(z, coef, profile) -> float:
    z = np.asarray(z, float)
    x, w = z / z[-1], trapz_weights(z)
    return float(np.sum(w * sum(c * x**j for j, c in enumerate(coef)) * np.asarray(profile, float)))


def kernel_abs_integral(z, coef) -> float:
    z = np.asarray(z, float)
    x, w = z / z[-1], trapz_weights(z)
    return float(np.sum(w * np.abs(sum(c * x**j for j, c in enumerate(coef)))))


def moved_terms(delta: float) -> dict:
    """What a shift ``delta`` (pp) of D(twist) and D(all) does: the residual is in the ``twist`` and ``all`` fields only.  U-inst = D(all) - q0; U-rest = [D(none) - D(all)] - t_read - t_Fnl."""
    return {"effect(twist)": delta, "effect(all)": delta, "C1 delta_twin": delta, "U-inst": delta, "U-rest": -delta, "U-inst + U-rest": 0.0, "gap": 0.0, "F-nl (V-b)": 0.0, "I-read (V-a)": 0.0, "V-ab": 0.0,
            "flap / edge / axial effects": 0.0}


def cmd_residual(a) -> int:
    import l5tw_t93_swap as SW

    e = np.asarray(SW.style2_twist_residual(), float)
    ref_with = SW.reference_field(SW.REF_FLEX["A"], e)
    ref_without = SW.reference_field(SW.REF_FLEX["A"], None)
    z = np.asarray(ref_with["z"], float)
    e_in_field = np.asarray(ref_with["tw_ad"], float) - np.asarray(ref_without["tw_ad"], float)  # what the residual adds to the reference twist after the root pin
    R_TIP = float(z[-1])
    out = {"definition": "e_s2(z) = (Theta - BlTwist) - (-RDzr / cos(atan(d flap / dz))) of the stored style-2 OpenFAST run (l5tw_t93_swap.style2_twist_residual), BEM sense, deg, AeroDyn nodes",
           "z_m": z.tolist(), "e_s2_deg": e.tolist(), "e_added_to_reference_twist_deg": e_in_field.tolist(), "max_abs_deg": float(np.abs(e_in_field).max()), "z_of_max_m": float(z[int(np.abs(e_in_field).argmax())]),
           "rms_deg": float(np.sqrt(np.mean(e_in_field**2))), "at_station_deg": {str(s): float(np.interp(s * R_ROTOR - (R_ROTOR - R_TIP), z, e_in_field)) for s in STATIONS},
           "station_note": f"r/R with R = {R_ROTOR} m (the row definition, l5tw_t130_terms.station_read) and r = z + (R - BlSpn_tip) = z + {R_ROTOR - R_TIP:.3f} m", "largest_five": sorted(((float(abs(v)), float(zz_)) for v, zz_ in zip(e_in_field, z, strict=True)), reverse=True)[:5],
           "single_signed": bool(np.all(e_in_field >= 0) or np.all(e_in_field <= 0)), "min_deg": float(e_in_field.min()), "max_deg": float(e_in_field.max()),
           "meshes": {}}
    prof, eff = {}, {}
    for tag in T.TAGS:
        p = T._p(tag)
        fj, tw = T._j(p["fields"]), T._j(p["twins"])
        zz = np.asarray(fj["none"]["z"], float)
        if not np.allclose(zz, z, atol=1e-9):
            raise SystemExit("the stored fields are not on the AeroDyn nodes of the reference field")
        stored_twist = np.asarray(fj["twist"]["tw_ad"], float)
        chk = {k: float(np.abs(np.asarray(fj[k]["tw_ad"], float) - np.asarray(ref_with["tw_ad"], float)).max()) for k in ("twist", "all")}
        same = {k: float(np.abs(np.asarray(fj[k]["tw_ad"], float) - np.asarray(fj["none"]["tw_ad"], float)).max()) for k in ("flap", "edge", "axial")}
        prof[tag] = {"twist": stored_twist - np.asarray(fj["none"]["tw_ad"], float), "Va": np.asarray(fj["Va"]["tw_ad"], float) - np.asarray(fj["none"]["tw_ad"], float)}
        eff[tag] = {d: {"twist": tw[f"effects_{d}"]["twist"], "Va": tw[f"effects_{d}"]["Va"]} for d in ("D1", "D3")}
        # the residual as the stored DECK carries it: BlTwist(twist deck) - BlTwist(none deck) against the field difference
        deck = {}
        try:
            import l5tw_t80_reverse_swap as K80
            tw_deck = {k: np.asarray(K80.ad_blade_nodes((p["rundir"] / k / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text())["twist"], float) for k in ("none", "twist", "all", "Va", "Vb")}
            deck = {"max_abs_[(twist deck - none deck) - (twist field - none field)]_deg": float(np.abs((tw_deck["twist"] - tw_deck["none"]) - prof[tag]["twist"]).max()),
                    "max_abs_(all deck - twist deck)_deg": float(np.abs(tw_deck["all"] - tw_deck["twist"]).max())}
        except Exception as ex:  # the deck check is beside the field check; say why it is absent
            deck = {"not_checked": repr(ex)[:200]}
        out["meshes"][tag] = {"stored_twist_and_all_fields_minus_reference_with_residual_max_abs_deg": chk, "twist_of_flap_edge_axial_twins_minus_none_max_abs_deg": same, "deck_check": deck,
                              "ratio_max_residual_to_max_twist_swap": float(np.abs(e_in_field).max() / np.abs(prof[tag]["twist"]).max())}
    # tier-D estimate of what the residual is worth: a kernel fitted on the twist-only twins (twist, V-a) of each mesh, applied to e; cross-checked on the other mesh's twins
    for d in ("D1", "D3"):
        fits = {}
        for tag in T.TAGS:
            other = "n30" if tag == "n20" else "n20"
            coef = fit_kernel(z, [prof[tag]["twist"], prof[tag]["Va"]], [eff[tag][d]["twist"], eff[tag][d]["Va"]], 1)
            cross = {k: {"predicted": apply_kernel(z, coef, prof[other][k]), "measured": eff[other][d][k]} for k in ("twist", "Va")}
            fits[f"linear kernel fitted on {tag}"] = {"coef_pp_per_deg_m": coef.tolist(), "delta_pp": apply_kernel(z, coef, e_in_field), "sup_bound_pp": float(np.abs(e_in_field).max()) * kernel_abs_integral(z, coef),
                                                      "kernel_changes_sign": bool(np.min(coef[0] + coef[1] * z / z[-1]) * np.max(coef[0] + coef[1] * z / z[-1]) < 0), "cross_check_on_" + other: cross}
        for deg in (1, 2):
            coef = fit_kernel(z, [prof[t][k] for t in T.TAGS for k in ("twist", "Va")], [eff[t][d][k] for t in T.TAGS for k in ("twist", "Va")], deg)
            res = [apply_kernel(z, coef, prof[t][k]) - eff[t][d][k] for t in T.TAGS for k in ("twist", "Va")]
            fits[f"degree-{deg} kernel, least squares on the four twist-only twins"] = {"coef": coef.tolist(), "delta_pp": apply_kernel(z, coef, e_in_field), "sup_bound_pp": float(np.abs(e_in_field).max()) * kernel_abs_integral(z, coef),
                                                                                         "fit_residuals_pp": res}
        deltas = [v["delta_pp"] for v in fits.values()]
        out[f"estimate_{d}"] = {"fits": fits, "delta_range_pp": [min(deltas), max(deltas)], "moved_terms_per_unit_delta": moved_terms(1.0),
                                "moved_terms_at_largest_abs_delta_pp": moved_terms(max(deltas, key=abs))}
    T._w(ADD / "residual.json", out)
    L = ["# T130 addendum 1: the style-2 twist residual of the `twist` / `all` twins (generated by `tools/l5tw_t130_addendum.py residual`)", "",
         "BEM sense, deg, on the 50 AeroDyn nodes; the same profile on N20 and N30 (it is reference-side: no shell mesh in it).", "",
         "| z [m] | z / z_tip | e_s2 added to the reference twist [deg] | twist swap of the twin, N20 (ref - ours) [deg] | N30 [deg] |", "|---|---|---|---|---|"]
    for i in range(len(z)):
        L.append(f"| {z[i]:.2f} | {z[i] / z[-1]:.3f} | {e_in_field[i]:+.4f} | {prof['n20']['twist'][i]:+.4f} | {prof['n30']['twist'][i]:+.4f} |")
    (ADD / "residual.md").write_text("\n".join(L) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("z_m", "e_s2_deg", "e_added_to_reference_twist_deg")}, indent=1))
    return 0


# ---- the N30 re-run against the stored products -------------------------------------------------------------------------
def walk(a, b, path: str, out: list) -> None:
    """Every leaf of two json documents: (path, abs difference, relative difference) for numbers that differ, (path, 'keys' | 'len' | 'value', detail) otherwise."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            out.append((path, "keys", sorted(set(a) ^ set(b))))
        for k in a:
            if k in b:
                walk(a[k], b[k], f"{path}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append((path, "len", [len(a), len(b)]))
            return
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            walk(x, y, f"{path}[{i}]", out)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        if a != b:
            out.append((path, abs(a - b), abs(a - b) / max(abs(a), abs(b))))
    elif a != b:
        out.append((path, "value", [str(a)[:80], str(b)[:80]]))


def count_numbers(a) -> int:
    if isinstance(a, dict):
        return sum(count_numbers(v) for v in a.values())
    if isinstance(a, list):
        return sum(count_numbers(v) for v in a)
    return int(isinstance(a, (int, float)) and not isinstance(a, bool))


def compare(stored: dict, rerun: dict) -> dict:
    diffs: list = []
    walk(stored, rerun, "", diffs)
    num = [d for d in diffs if isinstance(d[1], float)]
    worst_rel = max(num, key=lambda d: d[2], default=None)
    worst_abs = max(num, key=lambda d: d[1], default=None)
    return {"numbers_compared": count_numbers(stored), "numbers_differing": len(num), "largest_relative_difference": worst_rel[2] if worst_rel else 0.0, "at": worst_rel[0] if worst_rel else None,
            "largest_absolute_difference": worst_abs[1] if worst_abs else 0.0, "at_abs": worst_abs[0] if worst_abs else None, "non_numeric_differences": [d for d in diffs if not isinstance(d[1], float)][:20]}


def cmd_compare(a) -> int:
    new = ADD / "rerun_n30" / "n30"
    out = {}
    for f in ("field.json", "replay.json"):
        if not (new / f).exists():
            out[f] = "NOT RUN / not written"
            continue
        out[f] = compare(T._j(T.OUT / "n30" / f), T._j(new / f))
    T._w(ADD / "rerun_compare.json", out)
    print(json.dumps(out, indent=1))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("readings", "predict", "residual", "compare"):
        sub.add_parser(name)
    a = ap.parse_args(argv)
    T.require_rule()
    return {"readings": cmd_readings, "predict": cmd_predict, "residual": cmd_residual, "compare": cmd_compare}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
