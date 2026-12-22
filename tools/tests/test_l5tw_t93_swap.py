"""L5 T93b (odd/tasks/l5-two-way.md T93; README logs/l5_twoway/t93/b/README.md): the T80-type AeroDyn run on OUR field with one channel of the deformation replaced.

Pure helpers of ``tools/l5tw_t93_swap.py``: the reference field from an OpenFAST run, the channel replacement, the read swap (ring -> box_skin), the beam nonlinear increment, the variant set, the controls,
the additivity statistic, the D3 term table and RULE 5 of ``logs/l5_twoway/t93/RULE.md`` as ``classify`` (checked against the classes stored in ``logs/l5_twoway/t93/terms_numbers.json``).
"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t93_swap as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
NUMBERS = REPO / "logs/l5_twoway/t93/terms_numbers.json"
N = 6
Z = np.linspace(0.0, 100.0, N)


def field(scale=1.0):
    return {"z": Z.copy(), "flap": scale * np.arange(N, dtype=float), "edge": -scale * np.arange(N, dtype=float) * 0.1,
            "axial": -scale * np.arange(N, dtype=float) ** 2 * 0.01, "tw_ad": scale * np.arange(N, dtype=float) * 0.5}


# ---- channel replacement ---------------------------------------------------------------------------------------------
def test_replace_channels_replaces_exactly_the_named_channels_and_keeps_the_rest_bit_identical():
    base, ref = field(1.0), field(3.0)
    out = K.replace_channels(base, ref, ("flap",))
    assert np.array_equal(out["flap"], ref["flap"]) and np.array_equal(out["z"], base["z"])
    for k in ("edge", "axial", "tw_ad"):
        assert np.array_equal(out[k], base[k])
    assert not np.shares_memory(out["edge"], base["edge"])  # a copy: editing the variant must not edit the base


def test_replace_channels_all_four_gives_the_reference_and_none_gives_the_base():
    base, ref = field(1.0), field(3.0)
    allr = K.replace_channels(base, ref, K.CHANNELS)
    assert all(np.array_equal(allr[k], ref[k]) for k in K.CHANNELS)
    none = K.replace_channels(base, ref, ())
    assert all(np.array_equal(none[k], base[k]) for k in K.CHANNELS)


def test_replace_channels_pins_the_root_node_to_zero_and_rejects_unknown_names_and_misaligned_nodes():
    base, ref = field(1.0), field(3.0)
    ref["flap"] = ref["flap"] + 5.0  # a non-zero root in the reference
    out = K.replace_channels(base, ref, ("flap",))
    assert out["flap"][0] == 0.0 and out["flap"][1] == pytest.approx(ref["flap"][1])
    with pytest.raises(ValueError):
        K.replace_channels(base, ref, ("sweep",))
    bad = field(3.0)
    bad["z"] = bad["z"] + 1.0
    with pytest.raises(ValueError):
        K.replace_channels(base, bad, ("flap",))


# ---- the variant set -------------------------------------------------------------------------------------------------
def test_variant_fields_has_the_ten_runs_and_each_differs_from_none_only_where_the_readme_says():
    base, ref, ref0, tw_a, inc = field(1.0), field(3.0), field(2.0), 0.7 * np.ones(N), {"flap": 0.1 * np.ones(N), "edge": 0.2 * np.ones(N), "axial": -0.3 * np.ones(N), "tw_ad": 0.4 * np.ones(N)}
    v = K.variant_fields(base, ref, ref0, tw_a, inc)
    assert tuple(v) == K.VARIANTS == ("none", "flap", "edge", "twist", "axial", "all", "Va", "Vb", "Vab", "all_s0")

    def changed(name):
        return tuple(k for k in K.CHANNELS if not np.array_equal(v[name][k], v["none"][k]))

    assert changed("none") == ()
    assert changed("flap") == ("flap",) and changed("edge") == ("edge",) and changed("axial") == ("axial",) and changed("twist") == ("tw_ad",)
    assert changed("all") == K.CHANNELS and changed("all_s0") == K.CHANNELS
    assert changed("Va") == ("tw_ad",) and np.array_equal(v["Va"]["tw_ad"][1:], tw_a[1:]) and v["Va"]["tw_ad"][0] == 0.0  # root pinned
    # addendum 1 section 1: V-b = the RING-read twist + the increment (no read difference); V-ab = the box-read twist + the increment
    assert changed("Vb") == K.CHANNELS
    assert v["Vb"]["flap"][2] == pytest.approx(base["flap"][2] + 0.1) and v["Vb"]["flap"][0] == 0.0  # root pinned
    assert v["Vb"]["tw_ad"][2] == pytest.approx(base["tw_ad"][2] + 0.4)
    assert v["Vab"]["tw_ad"][2] == pytest.approx(tw_a[2] + 0.4) and v["Vab"]["tw_ad"][0] == 0.0
    assert np.array_equal(v["Vab"]["flap"], v["Vb"]["flap"])
    assert v["all_s0"]["flap"][3] == pytest.approx(ref0["flap"][3])
    assert not np.shares_memory(v["Vb"]["flap"], base["flap"])


# ---- reference field from an OpenFAST means dict (T31 ``field()`` construction) -----------------------------------------
def synthetic_means():
    zq = np.linspace(0.0, 100.0, 51)
    z = np.linspace(0.0, 100.0, 50)
    return {"z_qp": zq.tolist(), "bd": {"flap": (zq**2 * 1e-3).tolist(), "edge": (-zq * 1e-2).tolist(), "rdzr_deg": (-zq * 0.02).tolist()},
            "ad": {"BlSpn": z.tolist(), "BlCrvAC": (z**2 * 2e-4).tolist(), "BlTwist": (z * 0.0).tolist(), "Theta": (-z * 0.03).tolist()}}


def test_reference_field_from_means_follows_the_t31_construction_and_pins_the_root():
    of = synthetic_means()
    f = K.reference_field_from_means(of)
    z = np.asarray(of["ad"]["BlSpn"])
    assert np.array_equal(f["z"], z)
    assert f["flap"][-1] == pytest.approx(of["bd"]["flap"][-1], rel=1e-9) and f["edge"][-1] == pytest.approx(of["bd"]["edge"][-1], rel=1e-9)
    assert f["tw_ad"][-1] == pytest.approx(of["ad"]["Theta"][-1] - of["ad"]["BlTwist"][-1])  # tw_ad = Theta - BlTwist
    assert f["axial"][-1] < 0.0  # the inextensible shortening is inward
    assert all(f[k][0] == 0.0 for k in K.CHANNELS)


def test_reference_field_without_theta_uses_minus_rdzr_over_cos_of_the_flap_slope_plus_the_residual():
    of = synthetic_means()
    del of["ad"]["Theta"]
    z = np.asarray(of["ad"]["BlSpn"])
    f0 = K.reference_field_from_means(of)
    flap = f0["flap"]
    expect = 0.02 * np.interp(z, of["z_qp"], of["z_qp"]) / np.cos(np.arctan(np.gradient(flap, z)))  # -RDzr = +0.02 z
    assert f0["tw_ad"][1:] == pytest.approx(expect[1:], rel=1e-6) and f0["tw_ad"][0] == 0.0
    res = 0.05 * np.ones_like(z)
    f1 = K.reference_field_from_means(of, tw_resid=res)
    assert f1["tw_ad"][1:] == pytest.approx(expect[1:] + 0.05, rel=1e-6)
    assert K.twist_from_rdzr(z, of["z_qp"], of["bd"]["rdzr_deg"], flap, None)[-1] == pytest.approx(expect[-1], rel=1e-6)


# ---- read swap -------------------------------------------------------------------------------------------------------
def test_twist_with_read_adds_sense_times_box_minus_single_and_keeps_the_rest():
    tw = np.array([0.0, 1.0, 2.0])
    out = K.twist_with_read(tw, single=np.array([0.0, -1.0, -2.0]), box=np.array([0.0, -0.5, -1.0]), sense=-1.0)
    assert out == pytest.approx([0.0, 1.0 - 0.5, 2.0 - 1.0])  # BEM sense = -mesh sense: box less nose-down -> BEM twist smaller
    with pytest.raises(ValueError):
        K.twist_with_read(tw, np.zeros(2), np.zeros(3), -1.0)


# ---- beam nonlinear increment ----------------------------------------------------------------------------------------
def test_nl_increment_is_bdnl_minus_bdlin_on_the_ad_nodes_with_the_twist_in_the_bem_sense():
    zb = np.linspace(0.0, 100.0, 11)
    nl = {"flap": 0.01 * zb, "edge": -0.001 * zb, "axial": -0.02 * zb, "rdzr": -0.03 * zb}
    lin = {"flap": 0.012 * zb, "edge": -0.0012 * zb, "axial": 0.01 * zb, "rdzr": -0.02 * zb}
    doc = {"z": zb.tolist(), "cases": {"t64_all_nl": {"profile": {k: v.tolist() for k, v in nl.items()}}, "t64_all_lin": {"profile": {k: v.tolist() for k, v in lin.items()}}}}
    z_ad = np.linspace(0.0, 100.0, 7)
    inc = K.nl_increment(doc, z_ad, sense=-1.0)
    assert inc["flap"][-1] == pytest.approx(0.01 * 100 - 0.012 * 100)
    assert inc["edge"][-1] == pytest.approx(-0.1 + 0.12)
    assert inc["axial"][-1] == pytest.approx(-2.0 - 1.0)
    assert inc["tw_ad"][-1] == pytest.approx(-1.0 * (-3.0 + 2.0))  # sense x (RDzr_nl - RDzr_lin)
    assert all(inc[k][0] == 0.0 for k in K.CHANNELS)


def test_nl_increment_axial_false_sets_the_axial_increment_to_zero_and_keeps_the_rest():
    zb = np.linspace(0.0, 100.0, 11)
    prof = {"flap": 0.01 * zb, "edge": -0.001 * zb, "axial": -0.02 * zb, "rdzr": -0.03 * zb}
    doc = {"z": zb.tolist(), "cases": {"t64_all_nl": {"profile": {k: v.tolist() for k, v in prof.items()}}, "t64_all_lin": {"profile": {k: (0.5 * v).tolist() for k, v in prof.items()}}}}
    z_ad = np.linspace(0.0, 100.0, 7)
    full, noax = K.nl_increment(doc, z_ad, -1.0), K.nl_increment(doc, z_ad, -1.0, axial=False)
    assert np.all(noax["axial"] == 0.0) and full["axial"][-1] == pytest.approx(-1.0)
    for k in ("flap", "edge", "tw_ad"):
        assert np.array_equal(full[k], noax[k])


# ---- D, controls, additivity -----------------------------------------------------------------------------------------
def test_effects_are_variant_minus_none_and_additivity_is_sum_of_channels_minus_all():
    d3 = {"none": -10.0, "flap": -9.8, "edge": -10.0, "twist": -12.0, "axial": -10.0, "all": -11.7, "Va": -7.0, "Vb": -12.5, "Vab": -9.6, "all_s0": -11.6}
    e = K.effects(d3)
    assert e["flap"] == pytest.approx(0.2) and e["twist"] == pytest.approx(-2.0) and e["all"] == pytest.approx(-1.7)
    assert e["additivity"] == pytest.approx((0.2 + 0.0 - 2.0 + 0.0) - (-1.7))  # -0.1
    assert e["additivity_ab"] == pytest.approx(e["Vab"] - (e["Va"] + e["Vb"]))  # 0.4 - (3.0 - 2.5) = -0.1


def test_controls_c0_c1_report_the_twin_offset_and_the_offset_to_q0_separately():
    car = {"A": -12.35, "B": -12.40}
    c = K.controls({"none": -10.613475, "all": -12.30, "all_s0": -12.65}, none_t80=-10.613475, q0={"A": -12.428735, "B": -12.3596}, carrier=car)
    assert c["C0"]["pass"] and abs(c["C0"]["diff"]) < 1e-9
    assert c["C1"]["delta_twin"] == pytest.approx(-12.30 + 12.35) and c["C1"]["delta_q0"] == pytest.approx(-12.30 + 12.428735) and c["C1"]["pass"]
    assert c["C1p"]["delta_twin"] == pytest.approx(-12.65 + 12.40) and not c["C1p"]["pass"]  # 0.25 pp > 0.2
    bad = K.controls({"none": -10.62, "all": -13.0, "all_s0": -12.3}, none_t80=-10.613475, q0={"A": -12.428735, "B": -12.3596}, carrier=car)
    assert not bad["C0"]["pass"] and not bad["C1"]["pass"]


def test_lag_gate_uses_the_net_statistic_not_the_raw_ratio():
    ok = {"lag_posthoc_kinematic": {"lambda_raw": -2.7, "lambda_net": -0.002, "vanishes": True}, "lag": {"vanishes": False}}
    assert K.lag_gate(ok)["pass"] is True
    bad = {"lag_posthoc_kinematic": {"lambda_raw": -0.01, "lambda_net": 0.2, "vanishes": False}, "lag": {"vanishes": True}}
    assert K.lag_gate(bad)["pass"] is False


# ---- RULE 5 (PRESERVE: the stored T93 classes) -----------------------------------------------------------------------
def T(name, kind, value, tier="M"):
    return K.Term(name, kind, tier, value)


def test_classify_reproduces_the_stored_t93_classes():
    if not NUMBERS.exists():
        pytest.skip("terms_numbers.json absent")
    doc = json.loads(NUMBERS.read_text())
    for key, rows in doc["D"].items():
        if not key.endswith("-A"):
            continue
        terms = [K.Term(t["name"], t["kind"], t["tier"], t["value"]) for t in rows["terms"]]
        cls, _ = K.classify(rows["g"], 0.2, terms, all_pieces_M_split=False, f_candidates=["tier D candidates"])
        assert cls == rows["cls"], key
    for w, cols in doc["W"].items():
        rows = cols["A-box"]
        terms = [K.Term(t["name"], t["kind"], t["tier"], t["value"]) for t in rows["terms"]]
        cls, _ = K.classify(rows["g"], rows["eps"], terms, all_pieces_M_split=True, f_candidates=[])
        assert cls == rows["cls"], w


def test_classify_clauses_hand_cases():
    # clause 1: all of the gap in a tier-M F term, nothing else above eps
    assert K.classify(1.0, 0.2, [T("nl", "F", 0.95), T("x", "U", 0.05)])[0] == "FORMULATION LIMIT"
    # a cancelling F pair blocks clause 1; the F share then makes it PARTLY
    assert K.classify(1.0, 0.2, [T("a", "F", 1.5), T("b", "F", -0.5)])[0] == "PARTLY"
    # clause 2: an I term of the sign of g, larger than the F share
    assert K.classify(1.0, 0.2, [T("nl", "F", 0.3), T("read", "I", 0.7)])[0] == "OPEN DEFECT (implementation)"
    # an I term of the opposite sign never triggers clause 2
    assert K.classify(1.0, 0.2, [T("nl", "F", 0.9), T("read", "I", -0.6), T("u", "U", 0.7)])[0] == "PARTLY"
    # below resolution
    assert K.classify(0.1, 0.2, [T("nl", "F", 0.1)])[0] == "BELOW RESOLUTION"
    # F present with the wrong sign, every piece measured: no clause fits
    assert K.classify(1.0, 0.2, [T("nl", "F", -0.5), T("u", "U", 1.5)], all_pieces_M_split=True)[0].startswith("UNCLASSED")
    # an unmeasured piece: NOT DECIDABLE
    assert K.classify(1.0, 0.2, [T("nl", "F", -0.5), T("u", "U", 1.5)], all_pieces_M_split=False)[0] == "NOT DECIDABLE FROM STORED DATA"


# ---- the D3 term table and the pre-set reading (README sections 6 / 7, addendum 1 sections 4 / 5) -------------------------
STORED = {"g": 1.2693, "i_hand": -0.0081, "i_dir": -0.4799, "f_aero": -0.0579, "q0": -12.4287}  # g = i_hand + i_dir + f_aero + (D3 none - q0) with D3 none = -10.6135 (1.8152)


def d3v(none=-10.6135, va=-7.7811, vb=-13.2810, vab=None, all_=-12.4287):
    return {"none": none, "Va": va, "Vb": vb, "Vab": vab if vab is not None else va + vb - none, "all": all_}


def test_d3_terms_sum_to_the_gap_and_t_read_t_fnl_have_the_readme_definitions():
    t = K.d3_terms(d3v(), STORED)
    names = {x.name.split(":")[0]: x.value for x in t}
    assert names["I-read"] == pytest.approx(-10.6135 + 7.7811)  # t_read = D3(none) - D3(Va): negative = opposes g
    assert names["F-nl"] == pytest.approx(-10.6135 + 13.2810)  # t_Fnl = D3(none) - D3(Vb): positive
    assert names["U-inst"] == pytest.approx(-12.4287 + 12.4287)  # D3(all) - q0
    assert names["U-rest"] == pytest.approx((-10.6135 + 12.4287) - names["I-read"] - names["F-nl"])
    assert sum(x.value for x in t) == pytest.approx(STORED["g"], abs=1e-3)
    assert {x.name.split(":")[0]: x.kind for x in t}["U-inst"] == "U"


def test_reading_predicted_outcome_is_partly_under_reading_d_and_not_decidable_under_reading_s():
    both = K.reading(d3v(), STORED)
    assert both["D"]["class"] == "PARTLY" and both["D"]["terms"]["F-nl"] > 2.0
    assert both["S"]["class"] == "NOT DECIDABLE FROM STORED DATA"
    assert both["pair_net"] == pytest.approx(both["D"]["terms"]["I-read"] + both["D"]["terms"]["F-nl"]) and abs(both["pair_net"]) < 0.2


def test_reading_other_outcomes_follow_the_preset_intervals():
    od = K.reading(d3v(va=-11.2, vb=-10.9), STORED)  # the box read makes D3 more negative by 0.6: the read term has the sign of g
    assert od["D"]["class"] == "OPEN DEFECT (implementation)"
    nd = K.reading(d3v(va=-10.6, vb=-10.6), STORED)  # nothing carried, the whole gap stays in U
    assert nd["D"]["class"] == "NOT DECIDABLE FROM STORED DATA" and nd["S"]["class"] == "NOT DECIDABLE FROM STORED DATA"
    unb = K.reading(d3v(va=-10.6, vb=-12.2), STORED)  # no read term above eps; under Reading S F-nl still pairs with I-dir
    assert unb["D"]["class"] == "PARTLY"
    assert unb["S"]["class"] == "NOT DECIDABLE FROM STORED DATA"  # Reading S is degenerate: I-dir (-0.48) is an opposite-sign member above eps, so F-nl is in a pair with it
    small_u = K.reading(d3v(va=-10.6, vb=-10.6, all_=-10.6135 - 1.78), STORED)  # |U-rest| <= eps and no F carried: no clause fits
    assert small_u["D"]["class"].startswith("UNCLASSED") or small_u["D"]["class"] == "NOT DECIDABLE FROM STORED DATA"


def test_formulation_limit_is_not_reachable_for_d3_because_of_the_direction_term():
    for vb in (-11.2, -11.8, -12.0, -12.3, -12.6):
        for va in (-10.6, -7.8):
            r = K.reading(d3v(va=va, vb=vb), STORED)
            assert r["D"]["class"] != "FORMULATION LIMIT" and r["S"]["class"] != "FORMULATION LIMIT"


def test_strict_classify_excludes_members_of_cancelling_pairs_and_driver_reading_does_not():
    terms = [T("nl", "F", 2.7), T("read", "I", -2.8), T("u", "U", 1.5)]
    assert K.classify(1.0, 0.2, terms, all_pieces_M_split=False)[0] == "PARTLY"
    assert K.classify(1.0, 0.2, terms, all_pieces_M_split=False, strict=True)[0] == "NOT DECIDABLE FROM STORED DATA"
    alone = [T("nl", "F", 0.9), T("u", "U", 0.1)]  # no pair: both readings agree
    assert K.classify(1.0, 0.2, alone, strict=True)[0] == K.classify(1.0, 0.2, alone)[0] == "FORMULATION LIMIT"


# ---- predictions (README section 5) ----------------------------------------------------------------------------------
def test_predictions_reproduce_the_readme_table_from_terms_numbers():
    if not NUMBERS.exists():
        pytest.skip("terms_numbers.json absent")
    p = K.predictions(json.loads(NUMBERS.read_text()))
    assert p["flap"]["D3"] == pytest.approx(0.2332, abs=2e-4)
    assert p["twist"]["D3"] == pytest.approx(-2.0287, abs=2e-4)
    assert p["all"]["D3"] == pytest.approx(-1.7979, abs=2e-4)
    assert p["Va"]["D3"] == pytest.approx(2.8324, abs=2e-4) and p["Vb"]["D3"] == pytest.approx(-2.6675, abs=2e-4)
    assert p["Vab"]["D3"] == pytest.approx(0.1649, abs=2e-4)
    assert p["twist"]["band_D3"] == pytest.approx([-3.0431, -1.0144], abs=2e-3)
    assert p["Vb"]["band_D3"] == pytest.approx([-4.0013, -1.3338], abs=2e-3)


# ---- decks: the none case is T80's flexible deck, byte for byte (PRESERVE) ------------------------------------------------
T80_FLEX = Path(__import__("os").environ.get("SCRATCH", "/nonexistent")) / "l5_twoway/t80/flex"


@pytest.mark.skipif(not (T80_FLEX / "IEA-15-240-RWT_AeroDyn15_blade.dat").exists() or not (REPO / "logs/l5_twoway/t80/field.json").exists(), reason="T80 decks or field absent")
def test_none_deck_is_byte_identical_to_the_t80_flexible_deck(tmp_path):
    base = K.base_field(REPO / "logs/l5_twoway/t80/field.json")
    K.build_deck(tmp_path, base)
    for fn in ("IEA-15-240-RWT_AeroDyn15_blade.dat", "BeamDyn.dat", "ElastoDyn.dat", "AeroDyn15.dat", "run.fst", "IEA-15-240-RWT_BeamDyn_blade.dat"):
        assert (tmp_path / fn).read_bytes() == (T80_FLEX / fn).read_bytes(), fn
