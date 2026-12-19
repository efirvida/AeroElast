"""L5 T76 (logs/l5_twoway/t76/README.md): pure helpers of ``tools/l5tw_t76_core.py`` pinned on hand cases.

The helpers are the arithmetic of the reconciliation (ratios, the chain shell / deck / SONATA, the uniform-EI prediction), the Euler-Bernoulli response of a cantilever from sectional stiffness,
the segment decomposition of a tip-flap difference, the exact four-term split of README 3 R-2, the scaling of the L178 (f) sensitivity, the statement rule R-5, the synthetic strip loads and the gates
written BEFORE any number was computed.  Nothing here needs PETSc, BeamDyn or a snapshot.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t76_core as K  # noqa: E402


# ---------------------------------------------------------------- ratios and the chain
def test_ratio_pct_is_the_signed_percentage_of_a_over_b():
    assert K.ratio_pct(0.9, 1.0) == pytest.approx(-10.0)
    assert K.ratio_pct(1.0757, 1.0) == pytest.approx(7.57)


def test_chain_composes_shell_vs_deck_with_deck_vs_sonata_multiplicatively():
    assert K.chain(-0.05, -0.03) == pytest.approx(0.95 * 0.97 - 1.0)
    assert K.chain(0.0, -0.03) == pytest.approx(-0.03)


def test_chain_identity_error_is_zero_when_the_three_tip_values_are_consistent():
    shell, deck, sonata = 12.0, 12.6, 13.4  # same loads: r_sd = shell / deck - 1, r_dS = deck / sonata - 1
    row = K.table_row(shell=shell, bd_sonata=sonata, bd_deck=deck)
    assert row["r_vs_sonata"] == pytest.approx(shell / sonata - 1.0)
    assert row["r_vs_deck"] == pytest.approx(shell / deck - 1.0)
    assert row["r_deck_vs_sonata"] == pytest.approx(deck / sonata - 1.0)
    assert row["chain_error"] == pytest.approx(0.0, abs=1e-12)


def test_uniform_ei_prediction_of_a_stiffer_section_is_the_inverse_ratio():
    assert K.uniform_ei_prediction(1.0497) == pytest.approx(1.0 / 1.0497 - 1.0)
    assert K.uniform_ei_prediction(1.0) == 0.0


# ---------------------------------------------------------------- sections and Euler-Bernoulli
def test_ei_flap_min_is_the_condensed_bending_stiffness_of_the_smaller_axis():
    k = np.diag([1e9, 1e9, 1e10, 3e8, 2e8, 5e7])
    assert K.ei_flap_min(k) == pytest.approx(2e8)
    c = np.diag([1.0, 1.0, 100.0, 50.0, 80.0, 1.0])  # K33 = 100 couples to the bending about x (K44 = 50) through 10
    c[2, 3] = c[3, 2] = 10.0
    assert K.ei_flap_min(c) == pytest.approx(49.0)  # 1 / (K^-1)[3, 3] = c - b^2 / a = 50 - 100 / 100


def test_parse_beamdyn_blade_reads_eta_and_the_two_6x6_blocks_per_station():
    def block(scale):
        return "\n".join("\t " + " ".join(f"{(scale * (1 + 10 * i + j)) if i == j else 0.0:.16e}" for j in range(6)) + " " for i in range(6))

    text = "\n".join([
        " ------- BEAMDYN V1.00.* INDIVIDUAL BLADE INPUT FILE --------------------------",
        "2   station_total    - Number of blade input stations (-)",
        " ---------------------- DISTRIBUTED PROPERTIES---------------------------------",
        "\t 0.000000 ", block(1.0), "", block(0.1), "",
        "\t 1.000000 ", block(2.0), "", block(0.2), "",
    ])
    eta, k6, m6 = K.parse_beamdyn_blade(text)
    assert eta.tolist() == [0.0, 1.0]
    assert k6.shape == (2, 6, 6) and m6.shape == (2, 6, 6)
    assert k6[1, 3, 3] == pytest.approx(2.0 * (1 + 30 + 3)) and m6[0, 5, 5] == pytest.approx(0.1 * (1 + 50 + 5))


def test_moment_from_loads_of_a_tip_force_and_of_a_uniform_load():
    z = np.linspace(0.0, 100.0, 401)
    m_tip = K.moment_from_loads(z, np.array([100.0]), np.array([2.0]))
    assert m_tip[0] == pytest.approx(200.0) and m_tip[-1] == 0.0 and m_tip[200] == pytest.approx(2.0 * 50.0)
    zl = np.linspace(0.125, 99.875, 400)  # 400 slab loads of q * dz
    m_u = K.moment_from_loads(z, zl, np.full(400, 3.0 * 0.25))
    assert m_u[0] == pytest.approx(3.0 * 100.0**2 / 2.0, rel=1e-3)


def test_eb_tip_response_reproduces_the_textbook_cantilever():
    z = np.linspace(0.0, 100.0, 4001)
    ei = np.full_like(z, 1e6)
    assert K.eb_tip_response(z, ei, 2.0 * (100.0 - z)) == pytest.approx(2.0 * 100.0**3 / (3.0 * 1e6), rel=1e-6)
    q = 3.0
    assert K.eb_tip_response(z, ei, q * (100.0 - z) ** 2 / 2.0) == pytest.approx(q * 100.0**4 / (8.0 * 1e6), rel=1e-6)


def test_eb_ratio_of_a_uniformly_stiffer_beam_is_the_inverse_stiffness_ratio_for_any_load():
    z = np.linspace(0.0, 100.0, 1001)
    m = (100.0 - z) ** 2 / 2.0
    ei = 1e6 * (1.0 + z / 200.0)
    assert K.eb_ratio(z, 1.05 * ei, ei, m) == pytest.approx(1.0 / 1.05 - 1.0, rel=1e-12)


def test_eb_ratio_weights_the_span_by_the_load_case():
    z = np.linspace(0.0, 100.0, 4001)
    ei_b = np.full_like(z, 1e6)
    ei_a = np.where(z < 30.0, 1.5e6, 1e6)  # stiffer only inboard
    tip = K.eb_ratio(z, ei_a, ei_b, 1.0 * (100.0 - z))
    uni = K.eb_ratio(z, ei_a, ei_b, 0.5 * (100.0 - z) ** 2)
    assert uni < tip < 0.0  # a distributed load loads the root region more: the inboard stiffening matters more


# ---------------------------------------------------------------- where along the span
def _profile(z, kappa):
    return 0.5 * kappa * z**2


def test_segment_contributions_of_a_constant_curvature_ratio_follow_the_analytic_integral():
    z = np.linspace(0.0, 100.0, 801)
    k0 = 1e-4
    w_a, w_b = _profile(z, 1.0 * k0), _profile(z, 1.1 * k0)  # a (shell) has less curvature than b (reference)
    edges = [0.0, 30.0, 60.0, 90.0, 100.0]
    c = K.segment_contributions(z, w_a, w_b, edges, tip=100.0)
    exact = [-0.1 * k0 * ((100.0 - a) ** 2 - (100.0 - b) ** 2) / 2.0 for a, b in zip(edges[:-1], edges[1:], strict=True)]
    assert c["contributions"] == pytest.approx(exact, rel=2e-3)
    assert sum(c["contributions"]) == pytest.approx(w_a[-1] - w_b[-1], rel=2e-3)
    assert c["closure_rel"] <= 0.02 and c["closure_pass"] is True


def test_segment_contributions_closure_fails_when_the_segments_do_not_cover_the_profile():
    z = np.linspace(0.0, 100.0, 801)
    w_a, w_b = _profile(z, 1e-4), _profile(z, 1.1e-4)
    c = K.segment_contributions(z, w_a, w_b, [0.0, 30.0, 60.0], tip=100.0)  # stops at 60 m
    assert c["closure_pass"] is False


def test_zone_shares_and_class_use_the_pre_set_thresholds():
    zones = {"inboard": (0.0, 0.5), "mid": (0.5, 0.8), "outboard": (0.8, 1.0)}
    edges_rr = [0.0, 0.3, 0.5, 0.7, 0.85, 0.95, 1.0]
    s = K.zone_shares([-0.1, -0.1, -0.6, -0.1, -0.05, -0.05], edges_rr, zones)  # a segment belongs to the zone of its midpoint
    assert s["shares"] == pytest.approx({"inboard": 0.2, "mid": 0.7, "outboard": 0.1})
    assert K.zone_class({"inboard": 0.1, "mid": 0.85, "outboard": 0.05}) == ("mid", "CARRIES")
    assert K.zone_class({"inboard": 0.2, "mid": 0.6, "outboard": 0.2}) == ("mid", "MOSTLY")
    assert K.zone_class({"inboard": 0.3, "mid": 0.4, "outboard": 0.3}) == (None, "DISTRIBUTED")


# ---------------------------------------------------------------- the exact split of R-2
def test_split_terms_close_exactly_in_percentage_points():
    t = K.split_terms(r_bare=-0.0473, r_eb=-0.0610, r_parked=-0.0420, r_rot=-0.0756)
    assert t["bare"] == pytest.approx(-4.73) and t["weighting"] == pytest.approx(-1.37)
    assert t["response"] == pytest.approx(1.90) and t["centrifugal"] == pytest.approx(-3.36)
    assert sum(t[k] for k in ("bare", "weighting", "response", "centrifugal")) == pytest.approx(-7.56)
    assert t["total"] == pytest.approx(-7.56)


# ---------------------------------------------------------------- sensitivity scaling (R-4)
def test_scaled_sensitivity_multiplies_the_reference_delta_by_the_amplitude_ratio():
    assert K.scaled_sensitivity(delta_pp=-0.447, gap_ref=-0.880, gap_new=-1.134) == pytest.approx(-0.447 * 1.134 / 0.880)
    with pytest.raises(ValueError):
        K.scaled_sensitivity(delta_pp=-0.4, gap_ref=0.0, gap_new=-1.0)


def test_scaling_holds_only_inside_25_percent_of_the_replay():
    assert K.scaling_verdict(scaled=-0.58, replay=-0.55)["holds"] is True
    assert K.scaling_verdict(scaled=-0.58, replay=-0.40)["holds"] is False
    assert K.scaling_verdict(scaled=-0.1, replay=0.0)["holds"] is False  # no relative scale against a zero replay: not claimed


# ---------------------------------------------------------------- the statement of Q4 (R-5)
def test_statement_is_inherited_only_when_the_deck_uniform_ratio_is_within_one_point_of_lc4():
    s = K.statement(r_uniform_vs_deck_pct=-5.9, lc4_pct=-5.229, deck_vs_sonata_pct=-3.7)
    assert s["verdict"] == "INHERITED" and s["difference_pp"] == pytest.approx(-0.671)
    assert "deck" in s["text"] and "SONATA" in s["text"]
    n = K.statement(r_uniform_vs_deck_pct=-2.0, lc4_pct=-5.229, deck_vs_sonata_pct=-3.7)
    assert n["verdict"] == "NEW" and n["difference_pp"] == pytest.approx(3.229)


# ---------------------------------------------------------------- synthetic strip loads
def test_synthetic_np_tip_force_integrates_to_the_force_over_its_strip_length():
    lengths = np.array([2.0, 2.0, 2.5, 3.0])
    np_tip = K.synthetic_np("tip", lengths, force_n=1.0e6, strip=2)
    assert np_tip.tolist() == [0.0, 0.0, 1.0e6 / 2.5, 0.0]
    assert float(np.sum(np_tip * lengths)) == pytest.approx(1.0e6)


def test_synthetic_np_uniform_is_a_constant_line_load():
    lengths = np.array([2.0, 2.0, 2.5, 3.0])
    u = K.synthetic_np("uniform", lengths, line_n_per_m=5000.0)
    assert u.tolist() == [5000.0] * 4
    with pytest.raises(ValueError):
        K.synthetic_np("sinusoid", lengths)


def test_outermost_web_strip_picks_the_last_strip_that_has_two_webs():
    assert K.outermost_web_strip([{"a": 1}, {"a": 2}, {"a": 3}, None, None]) == 2
    with pytest.raises(ValueError):
        K.outermost_web_strip([None, None])


def test_flap_fraction_of_a_resultant_is_the_flap_share_of_its_norm():
    assert K.flap_fraction([100.0, 3.0, 4.0]) == pytest.approx(100.0 / np.sqrt(100.0**2 + 25.0))


# ---------------------------------------------------------------- gates fixed in advance
def test_gate_limits_are_the_pre_set_ones():
    assert K.GATE_REPRO_REL == 1e-6 and K.GATE_CLOSURE_REL_L2 == 1e-4
    assert K.GATE_LOAD_FORCE_REL == 1e-6 and K.GATE_FLAP_FRACTION == 0.99
    assert K.GATE_SEGMENT_CLOSURE_REL == 0.02 and K.GATE_EB_PP == 1.0
    assert K.SCALING_TOLERANCE_REL == 0.25 and K.STATEMENT_TOLERANCE_PP == 1.0


def test_repro_gate_is_relative_to_the_stored_value():
    assert K.repro_gate(14.119 * (1 + 5e-7), 14.119)["pass"] is True
    g = K.repro_gate(14.119 * (1 + 5e-6), 14.119)
    assert g["pass"] is False and g["rel"] == pytest.approx(5e-6, rel=1e-3)


def test_eb_gate_reports_not_reproduced_beyond_one_point():
    assert K.eb_gate(2.9, 2.335)["pass"] is True
    g = K.eb_gate(4.0, 2.335)
    assert g["pass"] is False and g["difference_pp"] == pytest.approx(1.665)


def test_rotating_prediction_of_a_uniformly_stiffer_K_keeps_the_centrifugal_stiffness_fixed():
    # parked compliance 1, rotating 0.8: K carries 1 of the rotating stiffness 1.25, the centrifugal part 0.25
    assert K.rotating_uniform_prediction(w_parked=1.0, w_rot=0.8, ei_ratio=1.05) == pytest.approx(1.25 / 1.3 - 1.0)
    assert K.rotating_uniform_prediction(w_parked=1.0, w_rot=0.8, ei_ratio=1.0) == pytest.approx(0.0)
    assert K.rotating_uniform_prediction(w_parked=1.0, w_rot=1.0, ei_ratio=1.05) == pytest.approx(K.uniform_ei_prediction(1.05))


def test_segment_stiffness_ratio_is_the_inverse_of_the_curvature_ratio_under_one_moment():
    z = np.linspace(0.0, 100.0, 801)
    k0 = 1e-4
    w_a, w_b = _profile(z, 1.0 * k0), _profile(z, 1.1 * k0)  # same moment, b bends 10 % more: EI_a / EI_b = 1.1
    r = K.segment_stiffness_ratio(z, w_a, w_b, [0.0, 30.0, 60.0, 90.0, 100.0])
    assert r == pytest.approx([1.1, 1.1, 1.1, 1.1], rel=2e-3)


def test_segment_stiffness_ratio_sees_a_stiffness_step():
    z = np.linspace(0.0, 100.0, 1601)
    kappa_b = np.full_like(z, 1e-4)
    kappa_a = np.where(z < 50.0, 0.8e-4, 1e-4)  # a is 1.25 x stiffer inboard of 50 m
    th_a = np.concatenate([[0.0], np.cumsum(0.5 * (kappa_a[1:] + kappa_a[:-1]) * np.diff(z))])
    th_b = np.concatenate([[0.0], np.cumsum(0.5 * (kappa_b[1:] + kappa_b[:-1]) * np.diff(z))])
    w_a = np.concatenate([[0.0], np.cumsum(0.5 * (th_a[1:] + th_a[:-1]) * np.diff(z))])
    w_b = np.concatenate([[0.0], np.cumsum(0.5 * (th_b[1:] + th_b[:-1]) * np.diff(z))])
    r = K.segment_stiffness_ratio(z, w_a, w_b, [0.0, 25.0, 50.0, 75.0, 100.0])
    assert r[0] == pytest.approx(1.25, rel=5e-3) and r[1] == pytest.approx(1.25, rel=5e-3)
    assert r[2] == pytest.approx(1.0, rel=5e-3) and r[3] == pytest.approx(1.0, rel=5e-3)


def test_segment_contributions_report_the_root_term_that_the_segments_alone_miss():
    z = np.linspace(0.0, 100.0, 801)
    w_b = _profile(z, 1e-4)
    w_a = w_b + 1e-3 * z  # a root rotation of 1 mrad that b does not have: no curvature difference, a tip difference of 0.1 m
    c = K.segment_contributions(z, w_a, w_b, [0.0, 50.0, 100.0], tip=100.0)
    assert c["contributions"] == pytest.approx([0.0, 0.0], abs=1e-9)
    assert c["root_term"] == pytest.approx(0.1, rel=1e-6)
    assert c["closure_rel_segments_only"] == pytest.approx(1.0, rel=1e-6) and c["closure_pass_segments_only"] is False
    assert c["closure_rel"] <= 1e-6 and c["closure_pass"] is True  # segments + root term close the tip difference


def test_the_root_term_vanishes_for_two_clamped_profiles():
    z = np.linspace(0.0, 100.0, 801)
    c = K.segment_contributions(z, _profile(z, 1e-4), _profile(z, 1.1e-4), [0.0, 40.0, 100.0], tip=100.0)
    assert c["root_term"] == pytest.approx(0.0, abs=1e-9)
