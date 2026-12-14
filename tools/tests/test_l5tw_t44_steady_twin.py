"""Pure functions of the L5 T44 steady-twin tool (tools/l5tw_t44_steady_twin.py): the one-line deck edit, the steadiness read, the gap and the pre-set classification of logs/l5_twoway/t44/README.md section 2.

Nothing here reads SCRATCH, a run directory or a product of logs/l5_twoway: the numbers are the T31 gaps of L93 (thrust / power -0.414 / -0.851 pp) or synthetic.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t44_steady_twin as T  # noqa: E402

AD = (
    "------- AERODYN INPUT FILE -------\n"
    "3                      UA_Mod      - Unsteady Aero Model Switch (switch) {0=Quasi-steady (no UA), 2=B-L Gonzalez, 3=B-L Minnema/Pierce}\n"
    "True                   FLookup     - Flag [used only when UA_Mod>0]\n"
    "1                      Skew_Mod    - Skew model {0=No skew model, 1=skew model active}\n"
    "True                   AoA34       - Sample the angle of attack (AoA) at the 3/4 chord or the AC point\n"
)
G3 = {"thrust": -0.4140525, "power": -0.8514741}  # T31 r2 (L93)


# ---------------------------------------------------------------------------------------------------------------
# deck edit: one line, nothing else
# ---------------------------------------------------------------------------------------------------------------
def test_set_switch_changes_only_the_value_of_the_named_line():
    out = T.set_switch(AD, "UA_Mod", "0")
    assert T.differing_lines(AD, out) == [2]
    assert out.splitlines()[1].startswith("0                      UA_Mod      - Unsteady Aero Model Switch")
    assert out.splitlines()[1].split("-", 1)[1] == AD.splitlines()[1].split("-", 1)[1]  # the comment is untouched
    assert out.endswith("\n") and out.count("\n") == AD.count("\n")


def test_set_switch_does_not_touch_other_lines_that_mention_the_key_in_a_comment():
    assert T.differing_lines(AD, T.set_switch(AD, "Skew_Mod", "0")) == [4]  # only line 4, not the UA_Mod line
    assert T.differing_lines(AD, T.set_switch(AD, "AoA34", "False")) == [5]


def test_set_switch_rejects_a_missing_or_repeated_key_and_a_no_op():
    with pytest.raises(ValueError, match="UA_Mod.*0 lines|not found"):
        T.set_switch("1  Other  - x\n", "UA_Mod", "0")
    with pytest.raises(ValueError, match="2 lines"):
        T.set_switch(AD + AD.splitlines()[1] + "\n", "UA_Mod", "0")
    with pytest.raises(ValueError, match="already"):
        T.set_switch(T.set_switch(AD, "UA_Mod", "0"), "UA_Mod", "0")


def test_differing_lines_is_one_based_and_flags_a_length_change():
    assert T.differing_lines("a\nb\nc\n", "a\nX\nc\n") == [2]
    assert T.differing_lines("a\nb\n", "a\nb\nc\n") == [3]
    assert T.differing_lines("a\n", "a\n") == []


# ---------------------------------------------------------------------------------------------------------------
# steadiness over the read window
# ---------------------------------------------------------------------------------------------------------------
def test_steadiness_of_a_constant_signal_is_zero():
    t = np.arange(0.0, 60.0 + 1e-9, 0.01)
    s = T.steadiness(t, np.full_like(t, 5.0), 60.0, 60.0 / 7.56)
    assert s["mean_last"] == pytest.approx(5.0) and s["mean_prev"] == pytest.approx(5.0)
    assert s["std_pct"] == pytest.approx(0.0, abs=1e-12) and s["drift_pct"] == pytest.approx(0.0, abs=1e-12)
    assert 790 <= s["n"] <= 800


def test_steadiness_reports_drift_and_scatter_in_percent_of_the_mean():
    t = np.arange(0.0, 60.0 + 1e-9, 0.01)
    trend = 100.0 + 0.001 * t  # +0.001 per second
    s = T.steadiness(t, trend, 60.0, 8.0)
    assert s["drift_pct"] == pytest.approx(100.0 * (0.001 * 8.0) / s["mean_last"], rel=1e-3)
    sq = 100.0 + np.where(np.floor(t / 0.5) % 2 == 0, 1.0, -1.0)  # +-1 square wave on 100
    assert T.steadiness(t, sq, 60.0, 8.0)["std_pct"] == pytest.approx(1.0, rel=1e-2)


def test_steadiness_needs_two_revolutions_of_data():
    t = np.arange(0.0, 10.0, 0.01)
    with pytest.raises(ValueError, match="previous revolution"):
        T.steadiness(t, np.ones_like(t), 10.0, 8.0)


def test_steady_ok_applies_the_0p02_percent_limit_to_both_statistics():
    assert T.STEADY_LIMIT_PCT == 0.02
    assert T.steady_ok({"std_pct": 0.009, "drift_pct": -0.019})
    assert not T.steady_ok({"std_pct": 0.021, "drift_pct": 0.0})
    assert not T.steady_ok({"std_pct": 0.0, "drift_pct": 0.0201})
    assert not T.steady_ok({"std_pct": 0.0, "drift_pct": -0.0201})


# ---------------------------------------------------------------------------------------------------------------
# gap and classification (README section 2)
# ---------------------------------------------------------------------------------------------------------------
def test_pct_and_gap_follow_the_t31_convention_ours_minus_aerodyn_in_pp():
    assert T.pct(0.9, 1.0) == pytest.approx(-10.0)
    assert T.gap_pp(-11.173399, -10.759347) == pytest.approx(-0.414052, abs=1e-6)  # r2 thrust of L93


def test_band_is_the_s6_delta_scale_and_the_other_constants_are_the_preset_ones():
    assert T.BAND_PP == 0.2
    assert T.BINARY_TOL_PP == 0.03 and T.REPEAT_PCT == 0.01 and T.REPEAT_PP == 0.03
    assert T.OUTBOARD_SHARE == 0.9


def test_classify_removed_when_both_gaps_fall_inside_the_band():
    r = T.classify(G3, {"thrust": -0.15, "power": 0.19})
    assert r["verdict"] == "REMOVED"
    assert r["D"]["thrust"] == pytest.approx(0.2640525) and r["D"]["power"] == pytest.approx(1.0414741)
    assert r["fraction"]["thrust"] == pytest.approx(0.2640525 / 0.4140525)


def test_classify_band_edge_is_inclusive_for_removed_and_strict_for_invariant():
    assert T.classify(G3, {"thrust": -0.2, "power": 0.2})["verdict"] == "REMOVED"
    assert T.classify(G3, {"thrust": -0.2000001, "power": 0.0})["verdict"] != "REMOVED"
    g0 = {"thrust": G3["thrust"] + 0.19999, "power": G3["power"] - 0.19999}
    assert T.classify(G3, g0)["verdict"] == "INVARIANT"
    g0 = {"thrust": G3["thrust"] + 0.2, "power": G3["power"]}
    assert T.classify(G3, g0)["verdict"] == "PARTIAL"


def test_classify_invariant_when_the_gap_moves_less_than_the_band_in_both_quantities():
    r = T.classify(G3, {"thrust": -0.40, "power": -0.80})
    assert r["verdict"] == "INVARIANT"
    assert r["D"]["power"] == pytest.approx(0.0514741)


def test_classify_partial_when_one_quantity_is_removed_and_the_other_is_not_or_when_it_moves_but_stays_outside():
    assert T.classify(G3, {"thrust": -0.05, "power": -0.80})["verdict"] == "PARTIAL"  # thrust removed, power invariant
    assert T.classify(G3, {"thrust": -0.20 - 1e-6 - 0.1, "power": -0.40})["verdict"] == "PARTIAL"  # both move, both stay outside
    assert T.classify(G3, {"thrust": -0.414, "power": 0.0})["verdict"] == "PARTIAL"  # power removed, thrust unchanged


def test_classify_overshoot_inside_the_band_is_removed_but_outside_is_partial():
    assert T.classify(G3, {"thrust": 0.5, "power": 0.0})["verdict"] == "PARTIAL"  # the sign flipped past the band


def test_combine_requires_r1_and_r2_to_agree():
    assert T.combine({"r2": "REMOVED", "r1": "REMOVED"}) == "REMOVED"
    assert T.combine({"r2": "PARTIAL", "r1": "INVARIANT"}) == "NOT DECIDED"
    assert T.combine({"r2": "UNREADABLE", "r1": "UNREADABLE"}) == "UNREADABLE"


# ---------------------------------------------------------------------------------------------------------------
# validity conditions V2 / V4 and the outboard share
# ---------------------------------------------------------------------------------------------------------------
def test_repeat_ok_checks_the_absolute_means_and_the_r2_deltas_against_the_stored_t31_values():
    stored = {"thrust": 2475950.146, "power": 15737213.70}
    ok = T.repeat_ok(stored, {"thrust": 2475950.2, "power": 15737300.0}, {"thrust": -10.7593, "power": -1.92595}, {"thrust": -10.7599, "power": -1.92580})
    assert ok["ok"] and ok["abs_pct"]["thrust"] == pytest.approx(2.2e-6, abs=1e-6)
    bad = T.repeat_ok(stored, {"thrust": 2475950.0 * 1.0002, "power": 15737213.7}, {"thrust": -10.0, "power": -1.0}, {"thrust": -10.0, "power": -1.0})
    assert not bad["ok"]
    bad = T.repeat_ok(stored, stored, {"thrust": -10.0, "power": -1.0}, {"thrust": -10.04, "power": -1.0})
    assert not bad["ok"]


def test_binary_ok_compares_both_quantities_with_the_0p03_pp_tolerance():
    assert T.binary_ok({"thrust": -0.1, "power": 0.2}, {"thrust": -0.12, "power": 0.2299})
    assert not T.binary_ok({"thrust": -0.1, "power": 0.2}, {"thrust": -0.1, "power": 0.2301})


def test_outboard_share_is_the_fraction_of_the_change_in_regions_from_r_over_R_0p5():
    before = [-0.001, -0.002, -0.106, -0.117, -0.194]  # T31 r1 per-region ours - AeroDyn, regions 0-0.25 ... 0.9-1
    after = [0.0, 0.0, -0.05, -0.05, -0.10]
    reg = [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 0.9), (0.9, 1.0)]
    s = T.outboard_share(reg, before, after)
    assert s["total_change"] == pytest.approx(sum(a - b for a, b in zip(after, before, strict=True)))
    assert s["outboard_change"] == pytest.approx(s["total_change"] - (0.001 + 0.002))
    assert s["share"] == pytest.approx(s["outboard_change"] / s["total_change"])
    assert s["share"] >= T.OUTBOARD_SHARE
    inboard = T.outboard_share(reg, [0, -0.1, 0, 0, 0], [0, 0, 0, 0, 0])
    assert inboard["share"] == pytest.approx(0.0) and inboard["total_change"] == pytest.approx(0.1)


def test_outboard_share_of_no_change_is_none_not_a_division_by_zero():
    assert T.outboard_share([(0.0, 0.5), (0.5, 1.0)], [0.1, 0.2], [0.1, 0.2])["share"] is None


# ---------------------------------------------------------------------------------------------------------------
# run table
# ---------------------------------------------------------------------------------------------------------------
def test_variants_are_one_switch_each_from_the_t31_deck_and_name_the_binary():
    v = T.variants()
    assert v["ua0"]["edits"] == [("UA_Mod", "0")] and v["ua0"]["cases"] == ["r0", "r1", "r2", "s_flap"] and v["ua0"]["binary"] == "t31"
    assert v["ua3_rep"]["edits"] == [] and v["ua3_rep"]["cases"] == ["r0", "r2"] and v["ua3_rep"]["binary"] == "t31"
    assert v["ua0_dp"]["edits"] == [("UA_Mod", "0")] and v["ua0_dp"]["cases"] == ["r0", "r2"] and v["ua0_dp"]["binary"] == "dp"
    assert v["skew0"]["edits"] == [("Skew_Mod", "0")] and v["aoa34f"]["edits"] == [("AoA34", "False")]
    assert all(len(x["edits"]) <= 1 for x in v.values())  # one switch per run


def test_binaries_are_the_t31_conda_build_and_the_dp_control():
    b = T.binaries()
    assert b["t31"].parts[-4:] == ("conda-envs", "openfast", "bin", "openfast")
    assert b["dp"].parts[-3:] == ("openfast-5.0.0-dp", "bin", "openfast")


# ---------------------------------------------------------------------------------------------------------------
# part 2: stations, cone override, frozen induction (README section 5)
# ---------------------------------------------------------------------------------------------------------------
def test_station_tolerance_is_the_preset_5_cm():
    assert T.STATION_TOL_M == 0.05 and T.MIRROR_TOL_PP == 1e-6 and T.SHARE_CARRIES == (0.8, 1.2) and T.SHARE_NOT == 0.2 and T.ALPHA_RECON_TOL_DEG == 0.01


def test_ad_plane_position_follows_the_physical_frame_of_ccblade():
    x, z = T.ad_node_position(3.97, np.array([0.0, 100.0]), np.array([0.0, 0.0]), 4.0)
    r = np.array([3.97, 103.97])
    assert z == pytest.approx(r * np.cos(np.radians(4.0))) and x == pytest.approx(-r * np.sin(np.radians(4.0)))  # tip upwind: x < 0
    x, z = T.ad_node_position(3.97, np.array([100.0]), np.array([10.0]), 4.0)  # downwind prebend/flap raises x and, through the cone, z
    r = 103.97
    assert x[0] == pytest.approx(-r * np.sin(np.radians(4.0)) + 10.0 * np.cos(np.radians(4.0)))
    assert z[0] == pytest.approx(r * np.cos(np.radians(4.0)) + 10.0 * np.sin(np.radians(4.0)))


def test_station_report_flags_the_strips_beyond_the_tolerance_and_only_those_at_or_above_half_span():
    rr = np.array([0.1, 0.5, 0.9])
    rep = T.station_report(np.array([1.0, 1.0, 1.0]), np.array([1.0, 1.04, 1.06]), rr)
    assert rep["max_abs_m"] == pytest.approx(0.06) and rep["bad_outboard"] == [2] and rep["ok_outboard"] is False
    rep = T.station_report(np.array([5.0, 1.0, 1.0]), np.array([1.0, 1.04, 1.0]), rr)  # a big inboard offset does not fail the outboard check, but is reported
    assert rep["ok_outboard"] is True and rep["bad_all"] == [0] and rep["max_abs_m"] == pytest.approx(4.0)


def test_flow_angle_and_alpha_follow_ccblade_relativewind():
    assert T.flow_angle_deg(10.0, 10.0, 0.0, 0.0) == pytest.approx(45.0)
    assert T.flow_angle_deg(10.0, 10.0, 0.5, 0.0) == pytest.approx(np.degrees(np.arctan2(5.0, 10.0)))
    assert T.flow_angle_deg(10.0, 10.0, 0.0, 1.0) == pytest.approx(np.degrees(np.arctan2(10.0, 20.0)))
    assert T.alpha_deg(10.0, 10.0, 0.0, 0.0, 5.0) == pytest.approx(40.0)


def test_inflow_from_outputs_inverts_the_induced_velocity_relations():
    vx0, vy0, a, ap, theta = 9.0, 60.0, 0.25, 0.01, 4.0
    phi = np.radians(T.flow_angle_deg(vx0, vy0, a, ap))
    w = float(np.hypot(vx0 * (1 - a), vy0 * (1 + ap)))
    alpha = T.alpha_deg(vx0, vy0, a, ap, theta)
    r = T.inflow_from_outputs(w, alpha, theta, a, ap)
    assert r == pytest.approx((vx0, vy0)) and phi > 0


def test_swap_decomposition_is_an_identity_and_assigns_the_induction_change():
    # two strips, r0 and r2, codes O and A with the same theta; O and A differ only by induction
    th = np.array([3.0, 3.0])
    inflow_o = {"r0": (np.array([9.0, 8.0]), np.array([60.0, 70.0])), "r2": (np.array([8.5, 7.6]), np.array([60.0, 70.0]))}
    ind_o = {"r0": (np.array([0.20, 0.25]), np.array([0.01, 0.01])), "r2": (np.array([0.18, 0.22]), np.array([0.01, 0.01]))}
    ind_a = {"r0": (np.array([0.20, 0.25]), np.array([0.01, 0.01])), "r2": (np.array([0.17, 0.20]), np.array([0.01, 0.01]))}
    thd = {"r0": th, "r2": th}
    s = T.alpha_swaps(inflow_o, inflow_o, ind_o, ind_a, thd, thd)  # same inflow and twist, different induction in r2
    assert np.allclose(s["eps"], s["eps_ind"] + s["eps_inflow"] + s["eps_twist"]) and np.allclose(s["eps_inflow"], 0.0) and np.allclose(s["eps_twist"], 0.0)
    assert np.allclose(s["share"], 1.0)
    s2 = T.alpha_swaps(inflow_o, inflow_o, ind_o, ind_o, thd, thd)  # identical codes
    assert np.allclose(s2["eps"], 0.0) and np.all(np.isnan(s2["share"]))


def test_share_verdict_uses_the_preset_bands_on_the_median_over_strips_with_enough_eps():
    eps = np.array([0.04, 0.05, 0.002, 0.03])
    ok = T.share_verdict(np.array([1.0, 0.9, 5.0, 1.1]), eps)
    assert ok["verdict"] == "CARRIES" and ok["n"] == 3 and ok["median"] == pytest.approx(1.0)
    assert T.share_verdict(np.array([0.1, -0.1, 9.0, 0.0]), eps)["verdict"] == "DOES NOT"
    assert T.share_verdict(np.array([0.5, 0.6, 9.0, 0.4]), eps)["verdict"] == "PARTIAL"
    assert T.share_verdict(np.array([1.0]), np.array([0.001]))["verdict"] == "NO DATA"


def test_regional_pp_sums_contributions_by_region_in_percent_of_the_reference():
    rr = np.array([0.1, 0.3, 0.6, 0.8, 0.95, 1.0])
    c = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    reg = [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 0.9), (0.9, 1.0)]
    out = T.regional_pp(c, rr, reg, 100.0)
    assert out == pytest.approx([1.0, 2.0, 3.0, 4.0, 11.0])  # the last region is closed on the right: 5 + 6


def test_mirror_ok_requires_both_quantities_inside_1e_6_pp():
    assert T.mirror_ok({"thrust": -11.0, "power": -2.0}, {"thrust": -11.0 + 5e-7, "power": -2.0})
    assert not T.mirror_ok({"thrust": -11.0, "power": -2.0}, {"thrust": -11.0, "power": -2.0 + 2e-6})


def test_windcomponents_py_matches_the_closed_form_without_tilt_yaw_shear():
    r = np.array([10.0, 50.0, 100.0])
    vx, vy = T.windcomponents_py(r, np.zeros(3), np.zeros(3), 0.0, 0.0, 0.0, 0.7, 10.0, 7.56, 150.0, 0.0)
    omega = 7.56 * np.pi / 30.0
    assert vx == pytest.approx(10.0) and vy == pytest.approx(omega * r)


def test_windcomponents_py_cone_override_replaces_only_the_cone():
    r = np.array([10.0, 50.0, 100.0])
    pc = np.radians(-4.0)
    base = T.windcomponents_py(r, np.array([0.0, -1.0, -5.0]), np.zeros(3), pc, 0.0, np.radians(-6.0), 0.3, 10.0, 7.56, 150.0, 0.2)
    c = T.definecurvature_py(r, np.array([0.0, -1.0, -5.0]), np.zeros(3), pc)["cone"]
    same = T.windcomponents_py(r, np.array([0.0, -1.0, -5.0]), np.zeros(3), pc, 0.0, np.radians(-6.0), 0.3, 10.0, 7.56, 150.0, 0.2, cone=c)
    assert same[0] == pytest.approx(base[0], rel=1e-14) and same[1] == pytest.approx(base[1], rel=1e-14)
    other = T.windcomponents_py(r, np.array([0.0, -1.0, -5.0]), np.zeros(3), pc, 0.0, np.radians(-6.0), 0.3, 10.0, 7.56, 150.0, 0.2, cone=c + np.radians(1.0))
    assert not np.allclose(other[0], base[0]) and np.allclose(other[1], base[1], rtol=1e-3)  # Vx moves through cos(cone), Vy (rotation) is the same


def test_windcomponents_py_reproduces_the_ccblade_fortran():
    bem = pytest.importorskip("ccblade._bem")
    rng = np.random.default_rng(3)
    r = np.linspace(4.0, 120.0, 20)
    pcv = -rng.uniform(0.0, 12.0, 20) * (r - r[0]) ** 2 / (r[-1] - r[0]) ** 2
    sw = 0.3 * rng.standard_normal(20)
    for az in (0.0, 1.1, 4.0):
        a = T.windcomponents_py(r, pcv, sw, np.radians(-4.0), 0.02, np.radians(-6.0), az, 10.59, 7.56, 150.0, 0.2)
        b = bem.windcomponents(r, pcv, sw, np.radians(-4.0), 0.02, np.radians(-6.0), az, 10.59, 7.56, 150.0, 0.2)
        assert a[0] == pytest.approx(b[0], rel=1e-12) and a[1] == pytest.approx(b[1], rel=1e-12)
    d = T.definecurvature_py(r, pcv, sw, np.radians(-4.0))
    x, y, z, cone, s = bem.definecurvature(r, pcv, sw, np.radians(-4.0))
    assert d["cone"] == pytest.approx(cone, abs=1e-14) and d["z_az"] == pytest.approx(z) and d["x_az"] == pytest.approx(x) and d["s"] == pytest.approx(s)


def test_swap_decomposition_separates_a_twist_difference_from_the_induction_and_inflow_parts():
    inflow = {"r0": (np.array([9.0]), np.array([60.0])), "r2": (np.array([8.6]), np.array([60.0]))}
    ind = {"r0": (np.array([0.2]), np.array([0.01])), "r2": (np.array([0.18]), np.array([0.01]))}
    th_o = {"r0": np.array([3.0]), "r2": np.array([1.0])}
    th_a = {"r0": np.array([3.0]), "r2": np.array([0.9])}  # alpha = phi - theta: AeroDyn's theta falls by 2.1 deg, ours by 2.0
    s = T.alpha_swaps(inflow, inflow, ind, ind, th_o, th_a)
    assert s["eps_ind"] == pytest.approx(0.0) and s["eps_inflow"] == pytest.approx(0.0)
    assert s["eps_twist"][0] == pytest.approx(-0.1)  # d_alpha_O - d_alpha_A = +2.0 - (+2.1)
    assert s["eps"][0] == pytest.approx(-0.1) and s["share"][0] == pytest.approx(0.0)


# ---------------------------------------------------------------------------------------------------------------
# S5: the reference sweep of the AeroDyn blade file fed to our BEM
# ---------------------------------------------------------------------------------------------------------------
def test_reference_sweep_is_interpolated_in_the_reference_span_and_clamped_at_the_ends():
    z_nodes = np.array([0.0, 50.0, 100.0])
    sw = np.array([0.0, -0.2, -0.1])
    z_strips = np.array([0.0, 25.0, 50.0, 75.0, 100.0, 100.0])
    out = T.reference_sweep(z_nodes, sw, z_strips)
    assert out == pytest.approx([0.0, -0.1, -0.2, -0.15, -0.1, -0.1])
    assert T.reference_sweep(z_nodes, sw, np.array([-1.0, 101.0])) == pytest.approx([0.0, -0.1])


def test_sweep_sign_follows_the_frame_te_is_plus_y_only_in_the_physical_frame():
    sw = np.array([0.1, -0.2])
    assert T.sweep_for(sw, "physical", "te") == pytest.approx(sw)
    assert T.sweep_for(sw, "production", "te") == pytest.approx(-sw)  # T42: the production frame mirrors the cone, so the TE sense needs the opposite sign
    assert T.sweep_for(sw, "production", "as_fed") == pytest.approx(sw)
    with pytest.raises(ValueError, match="sense"):
        T.sweep_for(sw, "physical", "bogus")
    with pytest.raises(ValueError, match="frame"):
        T.sweep_for(sw, "bogus", "te")


# ---------------------------------------------------------------------------------------------------------------
# S6: AeroDyn blade file with the reference sweep removed
# ---------------------------------------------------------------------------------------------------------------
BLADE = (
    "AeroDyn blade\n"
    "NumBlNds\n"
    "3   NumBlNds - Number of blade nodes\n"
    "        BlSpn        BlCrvAC        BlSwpAC      BlCrvAng       BlTwist        BlChord          BlAFID\n"
    "         (m)            (m)            (m)         (deg)         (deg)            (m)             (-)\n"
    " 0.0  -0.006  -0.0228  0.9  15.0  5.2  1\n"
    " 50.0  0.186  -0.4163  0.2  10.0  5.0  2\n"
    " 117.0 -3.999  -0.0591 -5.8  0.0  1.0  3\n"
)


def test_zero_sweep_column_edits_only_the_third_column_of_the_node_rows():
    out = T.zero_sweep_column(BLADE)
    assert T.differing_lines(BLADE, out) == [6, 7, 8]
    for a, b in zip(BLADE.splitlines()[5:], out.splitlines()[5:], strict=True):
        ra, rb = a.split(), b.split()
        assert [rb[k] for k in (0, 1, 3, 4, 5, 6)] == [ra[k] for k in (0, 1, 3, 4, 5, 6)]
        assert float(rb[2]) == 0.0
    assert out.splitlines()[:5] == BLADE.splitlines()[:5]


def test_zero_sweep_column_rejects_a_file_without_the_header_or_with_a_wrong_node_count():
    with pytest.raises(ValueError, match="BlSpn"):
        T.zero_sweep_column("nothing\n")
    with pytest.raises(ValueError, match="NumBlNds"):
        T.zero_sweep_column(BLADE.replace("3   NumBlNds", "4   NumBlNds"))
    with pytest.raises(ValueError, match="already"):
        T.zero_sweep_column(T.zero_sweep_column(BLADE))


def test_nosweep_variant_changes_the_blade_file_only_and_names_the_t31_binary():
    v = T.variants()["nosweep"]
    assert v["edits"] == [] and v["blade_edit"] == "zero_sweep" and v["cases"] == ["r0", "r1", "r2"] and v["binary"] == "t31"


# ---------------------------------------------------------------------------------------------------------------
# S8: no-induction comparison (Wake_Mod 0 in AeroDyn, a = a' = 0 in ours)
# ---------------------------------------------------------------------------------------------------------------
def test_wake0_variant_is_one_aerodyn_switch_on_top_of_the_sweep_free_blade():
    v = T.variants()["nosweep_wake0"]
    assert v["edits"] == [("Wake_Mod", "0")] and v["blade_edit"] == "zero_sweep" and v["cases"] == ["r0", "r1", "r2"] and v["binary"] == "t31"
    assert T.set_switch(AD + "1   Wake_Mod - x\n", "Wake_Mod", "0").endswith("0   Wake_Mod - x\n")


def test_uninduced_components_are_the_means_of_vrel_sin_cos_phi_over_the_samples():
    t = np.linspace(0.0, 1.0, 400, endpoint=False)
    vrel = 50.0 + 2.0 * np.cos(2 * np.pi * t)
    phi = np.degrees(0.2 + 0.05 * np.cos(2 * np.pi * t))
    vx, vy = T.mean_components(vrel, phi)
    assert vx == pytest.approx(np.mean(vrel * np.sin(np.radians(phi)))) and vy == pytest.approx(np.mean(vrel * np.cos(np.radians(phi))))
    assert vx != pytest.approx(np.mean(vrel) * np.sin(np.mean(np.radians(phi))), rel=1e-6)  # the product of the means is not the mean of the product


def test_effective_cone_inverts_the_azimuth_mean_axial_velocity_at_zero_sweep():
    u, tilt, cone = 10.59, np.radians(6.0), np.radians(9.0)
    vx0 = u * np.cos(tilt) * np.cos(cone)
    assert T.effective_cone_deg(vx0, u, 6.0) == pytest.approx(9.0)
    assert T.effective_cone_deg(u * np.cos(tilt), u, 6.0) == pytest.approx(0.0, abs=1e-6)
    with pytest.raises(ValueError, match="exceeds"):
        T.effective_cone_deg(11.0, u, 6.0)


def test_effective_cone_clips_a_zero_cone_within_a_tenth_of_a_percent():
    u = 10.59
    top = u * np.cos(np.radians(6.0))
    assert T.effective_cone_deg(top * 1.0005, u, 6.0) == pytest.approx(0.0, abs=1e-9)
    with pytest.raises(ValueError, match="exceeds"):
        T.effective_cone_deg(top * 1.002, u, 6.0)


# ---------------------------------------------------------------------------------------------------------------
# S9: transplant of the AeroDyn un-induced inflow offsets
# ---------------------------------------------------------------------------------------------------------------
def test_inflow_offsets_are_aerodyn_minus_ours_on_the_mapped_strips_and_zero_elsewhere():
    m50 = np.array([0, 2, 3])
    dvx, dvy = T.inflow_offsets(np.array([1.0, 2.0, 3.0, 4.0]), np.array([10.0, 20.0, 30.0, 40.0]), m50, np.array([1.5, 3.0, 4.5]), np.array([10.0, 31.0, 40.5]))
    assert dvx == pytest.approx([0.5, 0.0, 0.0, 0.5]) and dvy == pytest.approx([0.0, 0.0, 1.0, 0.5])


def test_shift_inflow_adds_the_offsets_and_keeps_the_input():
    vx, vy = np.array([10.0, 10.0]), np.array([50.0, 60.0])
    sx, sy = T.shift_inflow(vx, vy, np.array([0.1, -0.2]), np.array([0.0, 0.5]))
    assert sx == pytest.approx([10.1, 9.8]) and sy == pytest.approx([50.0, 60.5]) and vx[0] == 10.0
    with pytest.raises(ValueError, match="shape"):
        T.shift_inflow(vx, vy, np.zeros(3), np.zeros(2))


# ---------------------------------------------------------------------------------------------------------------
# Part 3: origin of the AeroDyn un-induced axial inflow term (README section 9)
# ---------------------------------------------------------------------------------------------------------------
def test_part3_constants_are_the_preset_ones():
    assert T.TOL_R == 3e-4 and T.R_MIN_RR == 0.3


def test_r_meas_is_vx0_minus_the_geometric_projection_and_k_divides_by_sin_cone():
    u = 10.59
    c = -7.78  # AeroDyn sign: negative = upwind
    proj = u * np.cos(np.radians(6.0)) * np.cos(np.radians(c))
    assert T.r_meas(proj - 0.038, u, 6.0, c) == pytest.approx(-0.038)
    assert T.k_from_r(-0.038, c) == pytest.approx(-0.038 / np.sin(np.radians(c)))
    assert T.k_from_r(0.0, 0.0) is None  # a zero cone carries no k


def test_candidate_sweep_lever_is_minus_omega_y_sin_cone_up():
    omega = 0.79168
    assert T.cand_sweep_lever(omega, -0.2, -9.0) == pytest.approx(-omega * (-0.2) * np.sin(np.radians(9.0)))  # AeroDyn cone -9 deg = 9 deg upwind
    assert T.cand_sweep_lever(omega, 0.0, 5.0) == 0.0
    assert T.cand_sweep_lever(omega, 0.3, 0.0) == 0.0


def test_candidate_tilt_second_order_terms_are_r_independent_and_signed_by_the_cone():
    u = 10.59
    assert T.cand_tilt_terms(u, 6.0, -8.0)["F2"] == pytest.approx(-u * (1 - np.cos(np.radians(6.0))) * np.sin(np.radians(-8.0)))
    assert T.cand_tilt_terms(u, 6.0, -8.0)["F3"] == pytest.approx(-u * np.sin(np.radians(6.0)) ** 2 * np.sin(np.radians(-8.0)))
    assert T.cand_tilt_terms(u, 0.0, -8.0) == {"F2": 0.0, "F3": 0.0}


def test_node_velocity_projection_vanishes_for_an_in_plane_node_and_equals_the_sweep_lever_otherwise():
    kw = {"hub": 3.97, "precone_up_deg": 4.0, "tilt_deg": 6.0, "omega": 0.79168}
    zero = T.node_velocity_projection(span=np.array([30.0, 100.0]), crv=np.array([0.0, -2.0]), swp=np.zeros(2), cone_up_deg=np.array([4.0, 9.0]), **kw)
    assert zero == pytest.approx([0.0, 0.0], abs=1e-12)
    sw = np.array([-0.2, 0.3])
    r = T.node_velocity_projection(span=np.array([30.0, 100.0]), crv=np.array([0.0, -2.0]), swp=sw, cone_up_deg=np.array([4.0, 9.0]), **kw)
    # the mean of x_hat . v over the azimuth; the predicted R is minus it and equals the lever -Omega y sin(c_u)
    assert -r == pytest.approx([T.cand_sweep_lever(0.79168, sw[0], -4.0), T.cand_sweep_lever(0.79168, sw[1], -9.0)], abs=1e-9)


def test_rule_residual_reports_the_maximum_over_the_nodes_at_or_above_the_cut():
    rr = np.array([0.1, 0.35, 0.6, 1.0])
    meas = np.array([0.5, 0.01, -0.02, 0.03])
    pred = np.array([0.0, 0.0102, -0.0205, 0.0302])
    out = T.rule_residual(meas, pred, rr)
    assert out["max_abs"] == pytest.approx(0.0005) and out["n"] == 3 and out["pass"] is False  # 5e-4 > TOL_R 3e-4
    assert T.rule_residual(meas, meas, rr)["pass"] is True
    assert T.rule_residual(meas, pred * 0 + meas + 1e-4, rr)["pass"] is True


def test_add_nodal_outputs_inserts_before_the_nodal_end_line_only_and_is_reversible_by_line_count():
    ad = "head\nOutList\nB1N1\nEND of input file (the word \"END\" must appear in the first 3 columns of this last OutList line)\n   1   BldNd_BladesOut\nOutList\nVrel\nAlpha\nEND (the word \"END\" must appear in the first 3 columns of this last OutList line in the optional nodal output section)\n"
    out = T.add_nodal_outputs(ad, ["STVx", "VDisx"])
    lines = out.splitlines()
    assert lines[-3:] == ["STVx", "VDisx", ad.splitlines()[-1]] and lines[:-3] == ad.splitlines()[:-1]
    with pytest.raises(ValueError, match="already"):
        T.add_nodal_outputs(out, ["STVx"])
    with pytest.raises(ValueError, match="nodal"):
        T.add_nodal_outputs("OutList\nEND of input file\n", ["STVx"])


def test_channel_variants_are_outputs_only_and_the_tilt_twin_has_one_physics_switch():
    v = T.variants()
    assert v["nosweep_ch"]["outputs_add"] == T.NODAL_EXTRA and v["nosweep_ch"]["cases"] == ["r0", "r2"] and v["nosweep_ch"]["edits"] == []
    assert v["nosweep_ch_tilt0"]["ed_edits"] == [("ShftTilt", "0.0")] and v["nosweep_ch_tilt0"]["cases"] == ["r2"]
    assert "VDisx" in T.NODAL_EXTRA and "STVx" in T.NODAL_EXTRA and "STVy" in T.NODAL_EXTRA


# ---------------------------------------------------------------------------------------------------------------
# Part 3: post-hoc candidate F7 (a half-time-step lag between the annulus frame and the node velocity)
# ---------------------------------------------------------------------------------------------------------------
def test_lag_angle_ratio_compares_the_radial_to_tangential_node_velocity_with_omega_dt_over_two():
    om, dt = 0.79168, 0.01
    eps = om * dt / 2.0
    stvy = np.array([-48.4, -70.9])
    stvz = -stvy * eps * 0.99
    r = T.lag_ratio(stvz, stvy, om, dt)
    assert r == pytest.approx([0.99, 0.99])
    with pytest.raises(ValueError, match="positive"):
        T.lag_ratio(stvz, stvy, om, 0.0)


def test_half_step_lag_candidate_is_eps_times_tangential_speed_times_tan_cone():
    om, dt = 0.79168, 0.01
    z = np.array([62.0, 118.0])
    c = np.array([-5.52, -9.63])  # AeroDyn sign
    pred = T.cand_half_step_lag(om, dt, z, c)
    assert pred == pytest.approx((om * dt / 2.0) * om * z * np.tan(np.radians(c)))
    assert pred[0] < 0 and pred[1] < pred[0]  # upwind cone: negative R, growing with r
    assert T.cand_half_step_lag(om, 0.0, z, c) == pytest.approx([0.0, 0.0])  # no lag in the limit DT -> 0


def test_stv_identity_residuals_are_the_max_abs_differences_over_the_nodes():
    u, tilt = 10.59, 6.0
    cone = np.array([-5.0, -8.0, -9.0])
    proj = u * np.cos(np.radians(tilt)) * np.cos(np.radians(cone))
    stvx = np.array([0.02, 0.04, 0.06])
    out = T.channel_identities(vdisx=proj + np.array([0.0, 1e-5, -2e-5]), stvx=stvx, vx0=proj - stvx, uinf=u, tilt_deg=tilt, cone_deg=cone)
    assert out["VDisx_minus_projection"] == pytest.approx(2e-5)
    assert out["VDisx_minus_STVx_minus_Vx0"] == pytest.approx(2e-5, abs=1e-12) and out["R_plus_STVx"] == pytest.approx(0.0, abs=1e-12)


def test_azimuth_lag_candidate_is_the_sweep_lever_of_a_te_ward_offset_eps_times_plane_radius():
    om, dt = 0.79168, 0.01
    z = np.array([62.0, 118.0])
    c = np.array([-5.52, -9.63])
    eps = om * dt / 2.0
    f8 = T.cand_azimuth_lag(om, dt, z, c)
    assert f8 == pytest.approx(eps * om * z * np.sin(np.radians(c)))
    # a rotation of the annulus frame by eps about the SHAFT is the lever -Omega y sin(c_u) with y = +eps z (toward the TE)
    assert f8 == pytest.approx(T.cand_sweep_lever(om, eps * z, c))
    assert T.cand_azimuth_lag(om, 0.0, z, c) == pytest.approx([0.0, 0.0])


# ---------------------------------------------------------------------------------------------------------------
# Part 4: DT scaling of the term (A) and of the references (C), README section 13
# ---------------------------------------------------------------------------------------------------------------
def test_part4_rules_are_the_preset_ones():
    assert T.DT_SCALE_PROP_TOL == 0.02 and T.DELTA_SCALE_PP == 0.2 and T.OTHER_SCALE_REL == 0.01
    assert T.DT_LEVELS == (0.01, 0.005, 0.0025)


def test_dt_variants_change_only_dt_and_use_the_t31_twins_or_the_t3_references():
    v = T.variants()
    for name, dt in (("nosweep_ch_dt005", "0.005"), ("nosweep_ch_dt0025", "0.0025")):
        assert v[name]["fst_edits"] == [("DT", dt)] and v[name]["cases"] == ["r0", "r1", "r2"] and v[name]["outputs_add"] == T.NODAL_EXTRA and v[name]["binary"] == "t31"
    for name, dt in (("ref_dt010", None), ("ref_dt005", "0.005"), ("ref_dt0025", "0.0025")):
        r = v[name]
        assert r["src"] == "t3" and r["cases"] == ["flex", "rigid"] and r["link_common"] is True and r["binary"] == "t31"
        assert ("OutFmt", '"ES14.6E3"') in r["fst_edits"] and [e for e in r["fst_edits"] if e[0] == "DT"] == ([] if dt is None else [("DT", dt)])


def test_fst_edits_replace_dt_but_not_dt_out_and_the_quoted_outfmt():
    fst = '60.0   TMax - x\n0.01    DT          - Recommended module time step (s)\n"default"   DT_Out  - out\n"ES10.3E2"   OutFmt   - Format used\n'
    out = T.set_switch(fst, "DT", "0.005")
    assert T.differing_lines(fst, out) == [2] and out.splitlines()[2].startswith('"default"')
    out2 = T.set_switch(fst, "OutFmt", '"ES14.6E3"')
    assert T.differing_lines(fst, out2) == [4] and out2.splitlines()[3].startswith('"ES14.6E3"')


def test_scaling_residual_checks_r_against_the_dt_ratio_at_the_nodes_from_r_over_R_0p3():
    rr = np.array([0.1, 0.35, 0.6, 1.0])
    ref = np.array([5.0, 0.02, 0.04, 0.06])
    half = 0.5 * ref + np.array([1.0, 1e-4, -2e-4, 1e-4])  # the inboard node is out of the rule
    out = T.scaling_residual(half, ref, 0.5, rr)
    assert out["max_abs"] == pytest.approx(2e-4) and out["pass"] is True and out["n"] == 3
    bad = T.scaling_residual(ref, ref, 0.5, rr)  # R independent of DT
    assert bad["pass"] is False


def test_proportionality_deviation_separates_dt_from_constant_and_dt_squared():
    rr = np.array([0.4, 0.7, 1.0])
    ref = np.array([0.19, 0.28, 0.37])
    ok = T.proportionality_dev(0.5 * ref * 1.004, ref, 0.5, rr)
    assert ok["max_rel"] == pytest.approx(0.004) and ok["pass"] is True
    assert T.proportionality_dev(ref, ref, 0.5, rr)["pass"] is False  # independent of DT
    assert T.proportionality_dev(0.25 * ref, ref, 0.5, rr)["pass"] is False  # DT^2


def test_richardson_recovers_the_limit_and_the_order_of_exact_power_laws():
    for p in (1.0, 2.0):
        q = lambda h, p=p: 3.0 + 40.0 * h**p  # noqa: E731
        out = T.richardson(q(0.01), q(0.005), q(0.0025))
        assert out["order"] == pytest.approx(p) and out["q0"] == pytest.approx(3.0, abs=1e-9)
    flat = T.richardson(1.0, 1.0, 1.0)
    assert flat["order"] is None and flat["q0"] == 1.0
    wiggle = T.richardson(1.0, 1.2, 1.1)  # non-monotone: no order, first-order fallback 2 q3 - q2
    assert wiggle["order"] is None and wiggle["q0"] == pytest.approx(1.0)


def test_dt_convergence_verdict_uses_the_total_move_and_the_last_halving():
    sc = 0.2
    assert T.dt_convergence(-11.78, -11.70, -11.65, sc)["verdict"] == "CONVERGED at 0.01"
    assert T.dt_convergence(-11.78, -11.40, -11.30, sc)["verdict"] == "NOT CONVERGED at 0.01 (settled by 0.0025)"
    assert T.dt_convergence(-11.78, -11.20, -10.60, sc)["verdict"] == "NOT CONVERGED at 0.0025 either"
    out = T.dt_convergence(2.0, 2.1, 2.15, 0.01)
    assert out["move_total"] == pytest.approx(0.15) and out["move_last"] == pytest.approx(0.05)


def test_scale_for_is_0p2_pp_for_deltas_and_one_percent_of_the_dt_001_value_otherwise():
    assert T.scale_for("delta", -11.78) == 0.2
    assert T.scale_for("other", -15.0) == pytest.approx(0.15)
    with pytest.raises(ValueError, match="kind"):
        T.scale_for("x", 1.0)


def test_ref_reads_returns_means_tip_reads_twist_and_health_from_the_columns():
    t = np.arange(0.0, 60.0 + 1e-9, 0.05)
    names = ["Time", "RtAeroPwr", "RtAeroFxh", "RtAeroMxh", "B1TipTDxr", "B1TipTDyr", "B1TipRDzr", "B1N001_RDzr", "B1N002_RDzr", "B1N003_RDzr"]
    data = np.column_stack([t, np.full_like(t, 15.0e6), np.full_like(t, 2.2e6), np.full_like(t, 19.0e6), np.full_like(t, 15.0), np.full_like(t, -1.5), np.full_like(t, -0.07),
                            np.full_like(t, 0.0), np.full_like(t, -0.01), np.full_like(t, -0.02)])
    z_qp = np.array([0.0, 50.0, 100.0])
    out = T.ref_reads(names, data, z_qp, hub=3.97, R=120.97, xs=(0.6,), t_rev=60.0 / 7.56)
    assert out["power_MW"] == pytest.approx(15.0) and out["thrust_MN"] == pytest.approx(2.2) and out["torque_MNm"] == pytest.approx(19.0)
    assert out["tip_flap_m"] == pytest.approx(15.0) and out["tip_edge_m"] == pytest.approx(-1.5)
    z = 0.6 * 120.97 - 3.97  # 68.6 m, between nodes 2 (50 m) and 3 (100 m)
    c = -0.01 + (-0.02 + 0.01) * (z - 50.0) / 50.0
    assert out["twist_deg"]["0.6"] == pytest.approx(np.degrees(4 * np.arctan(c / 4.0)), rel=1e-5)
    assert out["tip_rot_deg"] == pytest.approx(np.degrees(4 * np.arctan(-0.07 / 4.0)))
    assert out["drift_pct"]["power_MW"] == pytest.approx(0.0, abs=1e-12) and out["n_samples"] > 100


# ---------------------------------------------------------------------------------------------------------------
# Part 5: converge the references, settle B, frame fix (README section 18)
# ---------------------------------------------------------------------------------------------------------------
def test_frame_flip_needed_follows_the_precone_sign_ccblade_received():
    pc_own, pc_mirror = np.radians(4.0), np.radians(-4.0)
    assert T.frame_flip_needed(pc_own, "physical") is False and T.frame_flip_needed(pc_mirror, "physical") is True
    for name in ("mirror", "production"):  # `production` is the alias of the old hand-off (the mirror): the meaning of every stored stage
        assert T.frame_flip_needed(pc_mirror, name) is False and T.frame_flip_needed(pc_own, name) is True
    with pytest.raises(ValueError, match="frame"):
        T.frame_flip_needed(pc_own, "bogus")
    with pytest.raises(ValueError, match="precone"):
        T.frame_flip_needed(0.0, "physical")


def test_flip_ccblade_frame_negates_the_x_related_quantities_and_is_an_involution():
    pc, tl, cv, tip = 0.07, 0.10, np.array([0.0, -1.0, -3.0]), -3.0
    a = T.flip_ccblade_frame(pc, tl, cv, tip)
    assert a[0] == -0.07 and a[1] == -0.10 and a[2] == pytest.approx([0.0, 1.0, 3.0]) and a[3] == 3.0
    b = T.flip_ccblade_frame(*a)
    assert b[0] == pc and b[1] == tl and b[2] == pytest.approx(cv) and b[3] == tip
    assert cv[2] == -3.0  # the input array is not modified


def test_converged_dt_is_the_first_dt_whose_halving_moves_the_value_by_less_than_the_scale():
    dts = [0.01, 0.005, 0.0025, 0.00125]
    assert T.converged_dt([-2.7, -3.34, -3.65, -3.81], dts, 0.2) == 0.00125  # moves 0.64, 0.31, 0.16
    assert T.converged_dt([-11.78, -11.90, -12.00, -12.05], dts, 0.2) == 0.005  # the first halving already moves less than 0.2
    assert T.converged_dt([1.0, 2.0, 3.0, 4.0], dts, 0.2) is None
    with pytest.raises(ValueError, match="same length"):
        T.converged_dt([1.0, 2.0], dts, 0.2)


def test_richardson_pairs_give_two_extrapolations_and_their_difference_as_the_uncertainty():
    q = lambda h: 5.0 + 40.0 * h  # noqa: E731  exact first order
    out = T.richardson_pairs([q(0.01), q(0.005), q(0.0025), q(0.00125)])
    assert out["q0_last"] == pytest.approx(5.0) and out["q0_prev"] == pytest.approx(5.0) and out["uncertainty"] == pytest.approx(0.0, abs=1e-9)
    assert out["order_last"] == pytest.approx(1.0) and out["first_order"] == pytest.approx(5.0)
    q2 = lambda h: 5.0 + 40.0 * h + 3000.0 * h * h  # noqa: E731  first order with a second-order term
    o2 = T.richardson_pairs([q2(0.01), q2(0.005), q2(0.0025), q2(0.00125)])
    assert o2["uncertainty"] > 0 and abs(o2["q0_last"] - 5.0) < abs(o2["q0_prev"] - 5.0)
    with pytest.raises(ValueError, match="four"):
        T.richardson_pairs([1.0, 2.0, 3.0])


def test_lag_lambda_is_the_median_ratio_over_the_nodes_from_r_over_R_0p3():
    om, dt = 0.79168, 0.01
    rr = np.array([0.1, 0.4, 0.7, 1.0])
    stvy = np.array([-20.0, -48.4, -70.9, -93.4])
    stvz = -stvy * (om * dt / 2.0) * np.array([5.0, 0.99, 1.0, 0.98])
    assert T.lag_lambda(stvz, stvy, om, dt, rr) == pytest.approx(0.99)
    assert T.lag_lambda(0 * stvz, stvy, om, dt, rr) == pytest.approx(0.0)


def test_b_variants_are_one_run_fst_switch_each_on_the_sweep_free_channel_twin():
    v = T.variants()
    assert v["nosweep_ch_rho05"]["fst_edits"] == [("RhoInf", "0.5")] and v["nosweep_ch_rho05"]["cases"] == ["r0", "r2"]
    assert v["nosweep_ch_edonly"]["fst_edits"] == [("CompElast", "1")] and v["nosweep_ch_edonly"]["cases"] == ["r0"]
    assert v["nosweep_ch_loose"]["fst_edits"] == [("ModCoupling", "1")] and v["nosweep_ch_loose"]["cases"] == ["r0"]
    for n in ("nosweep_ch_rho05", "nosweep_ch_edonly", "nosweep_ch_loose"):
        assert v[n]["blade_edit"] == "zero_sweep" and v[n]["outputs_add"] == T.NODAL_EXTRA and v[n]["binary"] == "t31" and not v[n]["edits"]
    for name, dt in (("ref_dt00125", "0.00125"), ("ref_dt000625", "0.000625")):
        r = v[name]
        assert r["src"] == "t3" and r["cases"] == ["flex", "rigid"] and r["link_common"] is True
        assert ("DT", dt) in r["fst_edits"] and ("DT_Out", "0.005") in r["fst_edits"] and ("OutFmt", '"ES14.6E3"') in r["fst_edits"]
    assert T.DT_LEVELS_5 == (0.01, 0.005, 0.0025, 0.00125)


def test_gamma_prime_over_h_is_the_generalized_alpha_velocity_coefficient_of_fast_solver():
    assert T.gamma_prime_over_h(1.0) == pytest.approx(0.5)  # alpha_m = alpha_f = 1/2, gamma = 1/2: gamma' = h/2
    assert T.gamma_prime_over_h(0.5) == pytest.approx((0.5 - 0.0 + 1.0 / 3.0) * (1.0 - 1.0 / 3.0) / (1.0 - 0.0))  # alpha_m = 0, alpha_f = 1/3
    assert T.gamma_prime_over_h(0.5) / T.gamma_prime_over_h(1.0) == pytest.approx(10.0 / 9.0)
    with pytest.raises(ValueError, match="RhoInf"):
        T.gamma_prime_over_h(1.5)


def test_lag_lambda_cos_removes_the_cosine_of_the_node_cone_before_the_median():
    om, dt = 0.79168, 0.01
    rr = np.array([0.1, 0.4, 0.7, 1.0])
    cone = np.array([-3.0, -5.0, -7.0, -9.6])
    stvy = np.array([-20.0, -48.4, -70.9, -93.4])
    stvz = -stvy * (om * dt / 2.0) * np.cos(np.radians(cone)) * 1.0
    assert T.lag_lambda_cos(stvz, stvy, cone, om, dt, rr) == pytest.approx(1.0)
    assert T.lag_lambda(stvz, stvy, om, dt, rr) < 1.0  # the plain ratio carries the cosine


def test_loose_reference_variants_change_only_the_coupling_dt_and_output_format():
    v = T.variants()
    a, b = v["ref_loose010"], v["ref_loose005"]
    for r, dt in ((a, None), (b, "0.005")):
        assert r["src"] == "t3" and r["cases"] == ["flex", "rigid"] and r["link_common"] is True and r["binary"] == "t31"
        assert ("ModCoupling", "1") in r["fst_edits"] and ("OutFmt", '"ES14.6E3"') in r["fst_edits"]
        assert [e for e in r["fst_edits"] if e[0] == "DT"] == ([] if dt is None else [("DT", dt)])


def test_s5_verdict_applies_the_t5_5_percent_band_to_the_relative_difference():
    assert T.S5_BAND_PCT == 5.0
    assert T.rel_pct(-10.157, -12.171) == pytest.approx(100.0 * (-10.157 / -12.171 - 1.0))
    assert T.s5_verdict(-4.99) == "PASS" and T.s5_verdict(5.0) == "PASS" and T.s5_verdict(-5.01) == "RED"
    assert T.s5_verdict(float("nan")) == "n/a"


def test_corroborates_uses_the_larger_of_the_uncertainty_and_a_quarter_of_the_scale():
    assert T.corroborates(10.05, 10.0, 0.03, 0.2) is True  # |diff| 0.05 <= max(0.03, 0.05)
    assert T.corroborates(10.06, 10.0, 0.03, 0.2) is False
    assert T.corroborates(10.2, 10.0, 0.5, 0.2) is True  # a large uncertainty widens the window


def test_sweep_for_accepts_mirror_as_the_name_of_the_old_hand_off():
    sw = np.array([0.1, -0.2])
    assert T.sweep_for(sw, "mirror", "te") == pytest.approx(-sw) and T.sweep_for(sw, "mirror", "as_fed") == pytest.approx(sw)
    assert T.sweep_for(sw, "production", "te") == pytest.approx(T.sweep_for(sw, "mirror", "te"))
