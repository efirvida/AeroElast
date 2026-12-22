"""L5 two-way T101: the budget arithmetic of ``tools/l5tw_t101_budget.py`` (pre-set ``logs/l5_twoway/t101/README.md`` sections 1.5, 2, 5)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t101_budget as B  # noqa: E402


# the T98 / T93 stored values at 0.8 R (N20): ring - BDlin 0.0332, box - BDlin 0.3313, rigid-ring box - BDlin 0.5928, nl +0.3582, clo -0.0242
W2 = {"ring_A": 0.033156, "box_A": 0.331310, "box_B": 0.592849, "nl": 0.358200, "clo": -0.024200}


def test_decompose_terms_are_the_differences_of_the_three_reads():
    t = B.decompose(**W2)
    assert t["read"] == pytest.approx(W2["ring_A"] - W2["box_A"])
    assert t["dist"] == pytest.approx(W2["box_A"] - W2["box_B"])
    assert t["pair"] == pytest.approx(W2["box_B"])
    assert t["nl"] == pytest.approx(W2["nl"])
    assert t["clo"] == pytest.approx(W2["clo"])


def test_decompose_sum_is_the_gap_of_the_production_row():
    # g = ring - BDlin + nl + clo  (the production row minus q0 telescoped through BDlin and BDnl)
    t = B.decompose(**W2)
    g = W2["ring_A"] + W2["nl"] + W2["clo"]
    assert B.total(t) == pytest.approx(g, abs=1e-12)
    assert B.identity_ok(t, g, tol=1e-3)
    assert not B.identity_ok(t, g + 0.01, tol=1e-3)


def test_box_row_has_no_read_term():
    t = B.decompose(**W2)
    assert B.total(B.box_row(t)) == pytest.approx(W2["box_A"] + W2["nl"] + W2["clo"], abs=1e-12)
    assert "read" not in B.box_row(t)


def test_classify_explained_only_if_every_material_term_is_attributed():
    t = {"a": 0.3, "b": -0.2, "c": 0.01}
    r = B.classify(t, eps=0.1, attributed={"a": True, "b": True, "c": False})
    assert r["class"] == "EXPLAINED"  # c is not material (0.01 <= 0.1): attributing it is not required
    assert r["unattributed"] == []


def test_classify_partly_names_the_unattributed_terms_and_their_signed_sum():
    t = {"read": -0.299, "dist": -0.262, "pair": 0.593, "nl": 0.358, "clo": -0.024}
    r = B.classify(t, eps=0.1288, attributed={"read": True, "dist": True, "pair": False, "nl": True, "clo": False})
    assert r["class"] == "PARTLY"
    assert r["unattributed"] == ["pair"]
    assert r["unattributed_sum"] == pytest.approx(0.593)
    assert r["material"] == ["read", "dist", "pair", "nl"]  # clo is below resolution


def test_classify_not_explained_when_no_material_term_is_attributed():
    t = {"a": 0.5, "b": -0.4}
    assert B.classify(t, eps=0.1, attributed={"a": False, "b": False})["class"] == "NOT EXPLAINED"


def test_cancelling_pairs_are_reported_and_their_net_is_not_an_attribution():
    t = {"pair": 0.593, "dist": -0.262, "read": -0.299, "nl": 0.358}
    r = B.classify(t, eps=0.1288, attributed=dict.fromkeys(t, False))
    assert ("pair", "dist") in r["cancelling_pairs"] and ("pair", "read") in r["cancelling_pairs"]
    assert r["class"] == "NOT EXPLAINED"  # the net of the pair (+0.032) never turns an unattributed term into an attribution
    assert all(abs(x) > 0.1288 for pr in r["cancelling_pairs"] for x in (t[pr[0]], t[pr[1]]))


def test_a_term_exactly_at_eps_is_not_material():
    r = B.classify({"a": 0.1, "b": 0.5}, eps=0.1, attributed={"a": False, "b": True})
    assert r["material"] == ["b"] and r["class"] == "EXPLAINED"


def test_split_pair_attributes_the_rest_only_inside_eps():
    s = B.split_pair(pair=0.593, shell_pre=0.30, bd_pre=0.05, eps=0.1288)
    assert s["pre"] == pytest.approx(0.25) and s["rest"] == pytest.approx(0.343) and not s["rest_attributed"]
    s = B.split_pair(pair=0.593, shell_pre=0.60, bd_pre=0.05, eps=0.1288)
    assert s["rest"] == pytest.approx(0.043) and s["rest_attributed"]


def test_c5_compares_a_read_effect_with_the_mechanical_effect():
    ok = B.c5(read_effect=-0.262, mechanical_effect=-0.246, limit=0.05)
    assert ok["pass"] and ok["excess"] == pytest.approx(-0.016)
    bad = B.c5(read_effect=-0.561, mechanical_effect=-0.246, limit=0.05)
    assert not bad["pass"] and bad["excess"] == pytest.approx(-0.315)


def test_c4_is_a_spread_with_a_limit():
    assert B.c4(-3.2045, -3.1549, 0.05)["pass"] is True  # 0.0496
    assert B.c4(-3.30, -3.1549, 0.05)["pass"] is False


def test_segment_offsets_are_ratio_times_beamdyn_offset():
    radii = (0.4, 0.5, 0.6)
    pair_gap = (0.0864, 0.1805, 0.3278)  # cumulative, deg
    bd_effect = (-0.137, -0.271, -0.476)  # BeamDyn shear state (the K16 / K26 carrier), cumulative, deg
    e_bd = (0.09, 0.07)  # K16 / K11 at the segment mid, m
    s = B.segment_offsets(radii, pair_gap, bd_effect, e_bd)
    assert len(s) == 2
    assert s[0]["ratio"] == pytest.approx((0.1805 - 0.0864) / (-0.271 + 0.137) * -1.0)  # signs: the gap increment against the beam's effect increment, positive when they oppose
    assert s[0]["offset_m"] == pytest.approx(s[0]["ratio"] * 0.09)
    assert s[1]["seg"] == (0.5, 0.6)


def test_segment_offsets_refuse_a_zero_beam_increment():
    with pytest.raises(ValueError):
        B.segment_offsets((0.4, 0.5), (0.1, 0.2), (-0.1, -0.1), (0.09,))


def test_station_value_interpolates_in_radius_and_refuses_extrapolation():
    r = [0.5, 0.7, 0.9]
    v = [1.0, 2.0, 4.0]
    assert B.station_value(r, v, 0.6) == pytest.approx(1.5)
    assert B.station_value(r, v, 0.8) == pytest.approx(3.0)
    with pytest.raises(ValueError):
        B.station_value(r, v, 0.95)


def test_station_value_skips_nan_neighbours():
    r = [0.5, 0.6, 0.7, 0.8]
    v = [1.0, math.nan, 3.0, 4.0]
    assert B.station_value(r, v, 0.65) == pytest.approx(2.5)  # linear between the two finite samples 0.5 (1.0) and 0.7 (3.0)


def test_budget4_telescopes_to_ring_minus_q0():
    # ring - q0 = (ring - box) + (box - BDlin) + (BDlin - BDnl) + (BDnl - q0)
    b = B.budget4(ring=-2.1854, box=-1.8873, bdlin=-2.2186, bdnl=-2.5768, q0=-2.5525)
    assert b["read"] == pytest.approx(-2.1854 + 1.8873)
    assert b["lin"] == pytest.approx(-1.8873 + 2.2186)
    assert b["nl"] == pytest.approx(-2.2186 + 2.5768)
    assert b["clo"] == pytest.approx(-2.5768 + 2.5525)
    assert b["sum"] == pytest.approx(b["gap"], abs=1e-12) and b["gap"] == pytest.approx(-2.1854 + 2.5525)


def test_budget_steps_between_two_meshes_add_up_to_the_gap_step():
    a = B.budget4(ring=-2.1854, box=-1.8873, bdlin=-2.2186, bdnl=-2.5768, q0=-2.5525)
    b = B.budget4(ring=-2.0684, box=-1.8986, bdlin=-2.2544, bdnl=-2.6022, q0=-2.5525)
    s = B.budget_step(b, a)
    assert sum(s[k] for k in ("read", "lin", "nl", "clo")) == pytest.approx(s["gap"], abs=1e-12)
    assert s["read"] == pytest.approx((-2.0684 + 1.8986) - (-2.1854 + 1.8873))


def test_floor_deltas_are_variant_minus_base_and_the_max_is_over_the_listed_ids():
    vals = {"V0": {"W2": -2.5, "W3": -4.0}, "O14": {"W2": -2.4, "W3": -3.9}, "G4": {"W2": -2.45, "W3": -3.8}, "R1": {"W2": -9.0, "W3": -9.0}}
    f = B.floor_deltas(vals, base="V0", ids=("O14", "G4"))
    assert f["W3"]["delta"] == {"O14": pytest.approx(0.1), "G4": pytest.approx(0.2)}
    assert f["W3"]["max_abs"] == pytest.approx(0.2) and f["W3"]["argmax"] == "G4"
    assert f["W2"]["max_abs"] == pytest.approx(0.1) and "R1" not in f["W2"]["delta"]


def test_floor_deltas_refuse_a_missing_variant():
    with pytest.raises(KeyError):
        B.floor_deltas({"V0": {"W2": 0.0}}, base="V0", ids=("G4",))
