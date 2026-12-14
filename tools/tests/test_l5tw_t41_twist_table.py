"""L5 two-way T41 (S18 S5 S16): pure helpers of ``tools/l5tw_t41_twist_table.py``.

The criterion they implement is written in ``logs/l5_twoway/t41/README.md`` Part A before any number was computed:
quantisation half-step of the OpenFAST format ``ES10.3E2``, the 1 / cos(flap slope) projection test at every station, the mesh band
with its floor, the INSIDE verdict of a shell read against a BeamDyn column, the exact residual chain, and the outcome rules per hypothesis.
"""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t41_twist_table as T  # noqa: E402

# ---------------------------------------------------------------------------------------------------------------
# output precision
# ---------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("x", "hs"),
    [
        (3.927, 5e-4),
        (-3.927, 5e-4),
        (14.58, 5e-3),
        (0.0655, 5e-6),
        (0.0, 0.0),
        (9.999, 5e-4),
        (10.0, 5e-3),
    ],
)
def test_half_step_is_half_the_last_printed_digit_of_es10_3e2(x, hs):
    assert T.half_step(x) == pytest.approx(hs, rel=1e-12, abs=0.0)


def test_half_step_rejects_non_finite():
    with pytest.raises(ValueError):
        T.half_step(float("nan"))
    with pytest.raises(ValueError):
        T.half_step(float("inf"))


def test_wm_angle_is_the_four_atan_of_the_parameter_over_four():
    c = 4.0 * math.tan(math.radians(3.75) / 4.0)
    assert T.wm_angle_deg(c) == pytest.approx(3.75, abs=1e-12)
    assert T.wm_angle_deg(-c) == pytest.approx(-3.75, abs=1e-12)
    assert T.wm_angle_deg(0.0) == 0.0


def test_wm_angle_slope_matches_a_finite_difference():
    c, h = 0.0655, 1e-6
    fd = (T.wm_angle_deg(c + h) - T.wm_angle_deg(c - h)) / (2 * h)
    assert T.wm_angle_deg_slope(c) == pytest.approx(fd, rel=1e-8)


def test_wm_angle_agrees_with_the_production_helper():
    import l5tw_t5_core as C5

    c = np.array([-0.1, 0.0, 0.0655, 0.3])
    np.testing.assert_allclose(T.wm_angle_deg(c), C5.wm_angle_deg(c), rtol=0, atol=1e-13)


# ---------------------------------------------------------------------------------------------------------------
# sign / frame
# ---------------------------------------------------------------------------------------------------------------


def test_bem_to_mesh_flips_the_sign_once_and_only_that():
    out = T.bem_to_mesh_deg(np.array([3.927, -0.5, 0.0]))
    np.testing.assert_array_equal(out, [-3.927, 0.5, -0.0])
    assert T.MESH_SENSE == -1.0


def test_flap_slope_of_a_straight_ramp_is_its_angle():
    z = np.linspace(0.0, 100.0, 51)
    s = T.flap_slope_deg(z, math.tan(math.radians(10.0)) * z)
    np.testing.assert_allclose(s, 10.0, atol=1e-10)


def test_flap_slope_rejects_mismatched_or_short_input():
    with pytest.raises(ValueError):
        T.flap_slope_deg(np.arange(5.0), np.arange(4.0))
    with pytest.raises(ValueError):
        T.flap_slope_deg(np.array([0.0]), np.array([0.0]))


def test_slope_from_curve_is_curve_minus_the_deck_angle():
    np.testing.assert_allclose(
        T.flap_slope_from_curve(np.array([11.4, 1.0]), np.array([-5.5, 0.9])), [16.9, 0.1]
    )


# ---------------------------------------------------------------------------------------------------------------
# the projection prediction and its budget
# ---------------------------------------------------------------------------------------------------------------


def test_projection_prediction_is_the_angle_over_cos_minus_the_angle():
    assert T.projection_prediction(3.75, 0.0) == 0.0
    got = T.projection_prediction(3.75, 17.0)
    assert got == pytest.approx(3.75 / math.cos(math.radians(17.0)) - 3.75, rel=1e-13)
    assert got == pytest.approx(0.1713, abs=2e-4)
    assert T.projection_prediction(-3.75, 17.0) == pytest.approx(-got, rel=1e-13)


def test_projection_prediction_refuses_a_slope_of_ninety_degrees():
    with pytest.raises(ValueError):
        T.projection_prediction(3.75, 90.0)


def test_budget_is_the_worst_case_sum_of_its_terms():
    theta, rd_deg, curve, flapterm, spread, slope = 3.927, 3.750, 11.4, 0.05, 0.002, 17.0
    c = 4.0 * math.tan(math.radians(rd_deg) / 4.0)
    expect = (
        T.half_step(theta)
        + T.wm_angle_deg_slope(c) * T.half_step(c)
        + abs(rd_deg)
        * math.sin(math.radians(slope))
        / math.cos(math.radians(slope)) ** 2
        * math.radians(T.half_step(curve) + flapterm)
        + spread
    )
    got = T.offset_budget(theta, c, curve, slope, flapterm, spread)
    assert got == pytest.approx(expect, rel=1e-12)
    # additive in the interpolation spread, monotone in the slope terms
    assert T.offset_budget(theta, c, curve, slope, flapterm, spread + 0.01) - got == pytest.approx(
        0.01, rel=1e-9
    )
    assert T.offset_budget(theta, c, curve, slope, flapterm + 0.1, spread) > got


def test_h1a_every_station_inside_budget_passes():
    off = np.array([0.1, 0.2, 0.3])
    assert T.h1a_status(off, off + 0.001, np.array([0.002, 0.002, 0.002])) == "pass"


def test_h1a_some_stations_is_partly_and_none_is_fail():
    off = np.array([0.1, 0.2, 0.3])
    pred = np.array([0.1, 0.2, 0.0])
    assert T.h1a_status(off, pred, np.array([0.01, 0.01, 0.01])) == "partly"
    assert T.h1a_status(off, pred + 1.0, np.array([0.01, 0.01, 0.01])) == "fail"


def test_h1a_budget_edge_is_inclusive_and_bad_input_is_an_error():
    assert T.h1a_status(np.array([0.5]), np.array([0.25]), np.array([0.25])) == "pass"
    with pytest.raises(ValueError):
        T.h1a_status(np.array([]), np.array([]), np.array([]))
    with pytest.raises(ValueError):
        T.h1a_status(np.array([0.1]), np.array([0.1, 0.2]), np.array([0.1]))


def test_h1a_combined_needs_every_given_measure_to_pass_and_ignores_none():
    assert T.h1a_combined("pass", "pass") == "pass"
    assert T.h1a_combined("pass", "partly") == "partly"
    assert T.h1a_combined("pass", "fail") == "partly"
    assert T.h1a_combined("fail", "fail") == "fail"
    assert T.h1a_combined("pass", None) == "pass"
    assert T.h1a_combined("fail", None) == "fail"


# ---------------------------------------------------------------------------------------------------------------
# mesh band and the INSIDE verdict
# ---------------------------------------------------------------------------------------------------------------


def test_band_is_the_mesh_difference_with_a_floor():
    assert T.FLOOR_DEG == 0.0023
    assert T.mesh_band(-4.2712, -4.2599) == pytest.approx(0.0113, abs=1e-12)
    assert T.mesh_band(-3.0, -3.0) == 0.0023
    assert T.mesh_band(-3.0, -3.001) == 0.0023
    assert T.mesh_band(-3.0, -3.0, floor=0.0) == 0.0


def test_verdict_inside_iff_difference_is_within_band_plus_extra():
    v = T.verdict(read=-3.2874, ref=-3.3232, band=0.0480)
    assert v["inside"] is True
    assert v["D"] == pytest.approx(0.0358, abs=1e-12)
    assert v["pct_of_ref"] == pytest.approx(100.0 * 0.0358 / 3.3232, rel=1e-9)
    assert v["multiple_of_band"] == pytest.approx(0.0358 / 0.0480, rel=1e-9)
    w = T.verdict(read=-4.2712, ref=-3.3232, band=0.0113)
    assert w["inside"] is False
    assert w["D"] == pytest.approx(-0.948, abs=1e-12)
    assert w["multiple_of_band"] == pytest.approx(0.948 / 0.0113, rel=1e-9)
    # the load tolerance of the common-load rows widens only by the stated amount
    assert T.verdict(read=-3.30, ref=-3.0, band=0.1, extra=0.2)["inside"] is True
    assert T.verdict(read=-3.30, ref=-3.0, band=0.1, extra=0.1)["inside"] is False


def test_verdict_edge_is_inclusive_and_zero_band_requires_equality():
    assert T.verdict(read=1.0, ref=0.5, band=0.5)["inside"] is True
    assert T.verdict(read=1.0, ref=1.0, band=0.0)["inside"] is True
    assert T.verdict(read=1.0, ref=0.9999, band=0.0)["inside"] is False


def test_verdict_rejects_a_negative_band_or_extra():
    with pytest.raises(ValueError):
        T.verdict(read=1.0, ref=1.0, band=-0.1)
    with pytest.raises(ValueError):
        T.verdict(read=1.0, ref=1.0, band=0.1, extra=-0.1)


def test_mesh_robust_needs_the_difference_inside_the_next_band_too():
    assert T.mesh_robust(d=0.03, next_band=0.05) is True
    assert T.mesh_robust(d=-0.03, next_band=0.01) is False
    assert T.mesh_robust(d=0.03, next_band=None) is None


def test_pick_read_takes_the_smallest_inside_ratio_and_none_when_all_outside():
    cand = {
        "production": (-0.95, 0.011),
        "skin_web": (-0.9, 0.01),
        "box": (0.036, 0.048),
        "x": (0.01, 0.05),
    }
    assert T.pick_read(cand) == "x"
    assert T.pick_read({"production": (-0.95, 0.011), "box": (0.5, 0.048)}) is None
    assert T.pick_read({}) is None


# ---------------------------------------------------------------------------------------------------------------
# the residual chain
# ---------------------------------------------------------------------------------------------------------------


def test_chain_terms_sum_to_the_gap_exactly():
    got = T.chain(production=-4.271, read_r=-3.287, f2=-3.323, f3=-3.789, f3_ad=-3.757, of=-3.672)
    assert got["gap"] == pytest.approx(-4.271 + 3.672, abs=1e-12)
    t = got["terms"]
    assert t["read"] == pytest.approx(-4.271 + 3.287, abs=1e-12)
    assert t["structure_linear"] == pytest.approx(-3.287 + 3.323, abs=1e-12)
    assert t["nonlinearity"] == pytest.approx(-3.323 + 3.789, abs=1e-12)
    assert t["load"] == pytest.approx(-3.789 + 3.757, abs=1e-12)
    assert t["closure"] == pytest.approx(-3.757 + 3.672, abs=1e-12)
    assert sum(t.values()) == pytest.approx(got["gap"], abs=1e-12)
    assert got["pct_of_ref"]["read"] == pytest.approx(100.0 * t["read"] / 3.672, rel=1e-12)


def test_chain_without_a_matched_read_carries_one_whole_term():
    got = T.chain(production=-4.271, read_r=None, f2=-3.323, f3=-3.789, f3_ad=-3.757, of=-3.672)
    assert "read" not in got["terms"] and "structure_linear" not in got["terms"]
    assert got["terms"]["read_plus_structure_linear"] == pytest.approx(-4.271 + 3.323, abs=1e-12)
    assert sum(got["terms"].values()) == pytest.approx(got["gap"], abs=1e-12)


# ---------------------------------------------------------------------------------------------------------------
# outcome rules per hypothesis
# ---------------------------------------------------------------------------------------------------------------


def test_h1b_isolated_needs_all_four_conditions():
    base = {
        "prod_outside_f2": True,
        "prod_outside_f3": True,
        "admissible_inside_f2": True,
        "read_term": -0.98,
        "band_production": 0.011,
        "f2": -3.32,
        "f3": -3.79,
        "c": -3.07,
        "s": -4.31,
    }
    ok = T.h1b_outcome(**base)
    assert ok["isolated"] is True
    assert ok["conditions"] == {"a": True, "b": True, "c": True, "d": True}
    for key, val in (
        ("prod_outside_f2", False),
        ("prod_outside_f3", False),
        ("admissible_inside_f2", False),
        ("read_term", -0.005),
    ):
        bad = T.h1b_outcome(**{**base, key: val})
        assert bad["isolated"] is False, key
    out = T.h1b_outcome(**{**base, "f3": -4.5})  # F3 outside [c, s]
    assert out["conditions"]["d"] is False and out["isolated"] is False


def test_h1c_shown_only_when_no_admissible_read_is_inside_f2():
    assert T.h1c_outcome(admissible_inside_f2=False, smallest_abs_d=0.5)["shown"] is True
    assert T.h1c_outcome(admissible_inside_f2=False, smallest_abs_d=0.5)["residual_deg"] == 0.5
    got = T.h1c_outcome(admissible_inside_f2=True, smallest_abs_d=0.036)
    assert got["shown"] is False and got["residual_deg"] is None


def test_definition_spread_declaration_needs_spread_ge_gap_and_h1a_not_passing():
    reads = {"production": -4.271, "skin_web": -4.320, "box": -3.287}
    d = T.definition_spread(reads, gap=-0.599, h1a="fail")
    assert d["spread_deg"] == pytest.approx(4.320 - 3.287, abs=1e-12)
    assert d["declared"] is True
    assert T.definition_spread(reads, gap=-0.599, h1a="pass")["declared"] is False
    assert T.definition_spread(reads, gap=-2.0, h1a="fail")["declared"] is False


# ---------------------------------------------------------------------------------------------------------------
# station reads
# ---------------------------------------------------------------------------------------------------------------


def test_station_height_and_nearest_index():
    assert T.station_z(0.95) == pytest.approx(0.95 * 120.97 - 3.97, rel=1e-14)
    assert T.nearest_index(np.array([0.0, 1.0, 2.0, 3.0]), 2.4) == 2


def test_strip_station_is_a_linear_read_of_the_strip_profile_at_r():
    ref_r = np.array([100.0, 110.0, 120.0])
    deg = np.array([-1.0, -3.0, -5.0])
    assert T.strip_station(ref_r, deg, 110.0 / 120.97, r_rotor=120.97) == pytest.approx(
        -3.0, abs=1e-12
    )
    assert T.strip_station(ref_r, deg, 105.0 / 120.97, r_rotor=120.97) == pytest.approx(
        -2.0, abs=1e-12
    )


def test_interp_spread_is_the_gap_between_linear_and_pchip():
    z = np.linspace(0.0, 10.0, 11)
    assert T.interp_spread(z, 2.0 * z, 3.3) == pytest.approx(0.0, abs=1e-12)
    assert T.interp_spread(z, z**3, 3.3) > 0.0


# ---------------------------------------------------------------------------------------------------------------
# added after the first table run: the station summary of (i) and the projection of a read
# ---------------------------------------------------------------------------------------------------------------


def test_project_read_divides_by_the_cosine_of_the_slope_and_keeps_the_sign():
    assert T.project_read(-3.75, 0.0) == -3.75
    assert T.project_read(-3.75, 17.0) == pytest.approx(
        -3.75 / math.cos(math.radians(17.0)), rel=1e-13
    )
    assert T.project_read(3.75, 17.0) == pytest.approx(-T.project_read(-3.75, 17.0), rel=1e-13)
    with pytest.raises(ValueError):
        T.project_read(1.0, 90.0)


def test_station_summary_interpolates_the_values_and_takes_the_larger_neighbour_budget():
    rr = np.array([0.90, 0.96])
    off, pred, bud = np.array([-0.17, -0.18]), np.array([-0.13, -0.17]), np.array([0.001, 0.003])
    s = T.station_summary(rr, off, pred, bud, 0.93)
    assert s["offset_deg"] == pytest.approx(-0.175, abs=1e-12)
    assert s["predicted_deg"] == pytest.approx(-0.15, abs=1e-12)
    assert s["residual_deg"] == pytest.approx(-0.025, abs=1e-12)
    assert s["budget_deg"] == 0.003
    assert s["within_budget"] is False
    assert T.station_summary(rr, off, off, bud, 0.93)["within_budget"] is True


def test_station_summary_refuses_a_station_outside_the_nodes():
    rr = np.array([0.90, 0.96])
    with pytest.raises(ValueError):
        T.station_summary(rr, rr, rr, rr, 0.5)
