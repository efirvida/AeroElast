"""Tests of ``tools/l5tw_t56_core.py`` (L5 T56): the readings written in ``logs/l5_twoway/t56/README.md`` Part A / B, as pure functions."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t56_core as C  # noqa: E402

# ------------------------------------------------------------------ A.2 gate of the twin


def test_te_rot_is_production_minus_box_and_secondary_minus_noTE():
    assert C.te_rot(-4.2878, -3.3086) == pytest.approx(-0.9792)
    assert C.te_rot2(-4.2878, -3.2167) == pytest.approx(-1.0711)


def test_twin_gate_passes_inside_tolerance_and_names_each_read():
    run = {"skin_arc": -4.287805, "box": -3.308562, "skin_noTE_arc": -3.216654}
    twin = {"skin_arc": -4.2879, "box": -3.3084, "skin_noTE_arc": -3.2166}
    g = C.twin_gate(twin, run, rel_l2_u=1e-5)
    assert g["passed"] is True
    assert set(g["dev_deg"]) == set(run)
    assert g["dev_deg"]["box"] == pytest.approx(-3.3084 + 3.308562)


def test_twin_gate_fails_on_one_read_beyond_0p003_or_on_the_l2():
    run = {"skin_arc": -4.2878, "box": -3.3086, "skin_noTE_arc": -3.2167}
    bad = {"skin_arc": -4.2878, "box": -3.3086 + 0.0031, "skin_noTE_arc": -3.2167}
    assert C.twin_gate(bad, run, rel_l2_u=1e-5)["passed"] is False
    assert C.twin_gate(run, run, rel_l2_u=2e-4)["passed"] is False
    assert C.twin_gate({**run, "box": float("nan")}, run, rel_l2_u=0.0)["passed"] is False


# ------------------------------------------------------------------ A.4 the A1 reading


def test_rel_change_is_relative_to_the_production_value_and_sign_blind():
    assert C.rel_change(-0.2, -1.0) == pytest.approx(0.8)
    assert C.rel_change(-1.4, -1.0) == pytest.approx(0.4)
    assert math.isnan(C.rel_change(-1.0, 0.0))


@pytest.mark.parametrize(
    "r_ii, r_iii, cls",
    [
        (0.8, 0.7, "load_application"),
        (0.8, 0.5, "requires_panel_load"),  # 0.5 is NOT more than half
        (0.8, 0.1, "requires_panel_load"),
        (0.5, 0.1, "structural"),
        (0.2, 0.3, "structural"),
        (0.2, 0.9, "mixed"),  # (ii) within half, (iii) not: reported as such
    ],
)
def test_a1_class_follows_the_fixed_reading(r_ii, r_iii, cls):
    assert C.a1_class(r_ii, r_iii)["class"] == cls


def test_a1_production_path_judged_against_the_pressure_law_only_when_given():
    assert C.a1_class(0.8, 0.1)["production_path"] == "not_judged"
    assert C.a1_class(0.8, 0.1, rel_iv=0.3)["production_path"] == "within_half_of_pressure_law"
    assert C.a1_class(0.8, 0.1, rel_iv=0.7)["production_path"] == "not_the_physical_one"


def test_conservation_gate_is_1e_minus_9():
    assert C.conservation_ok(5e-10, 9e-10) is True
    assert C.conservation_ok(5e-10, 2e-9) is False
    assert C.conservation_ok(float("nan"), 0.0) is False


def test_resultant_deviation_zero_for_a_redistribution_and_relative_to_the_base_otherwise():
    # base: 1 N (y) at x = 1 m -> F = (0, 1, 0), M = (0, 0, 1).  Same F and M carried by two nodes at x = 2 and x = 0, 0.5 N each
    offs_a = np.array([[1.0, 0.0, 0.0]])
    f_a = np.array([[0.0, 1.0, 0.0]])
    offs_b = np.array([[2.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    g = np.array([[0.0, 0.5, 0.0], [0.0, 0.5, 0.0]])
    dF, dM = C.resultant_deviation(offs_a, f_a, offs_b, g)
    assert dF == pytest.approx(0.0, abs=1e-15) and dM == pytest.approx(0.0, abs=1e-15)
    h = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 0.0]])  # same force, moment 2 instead of 1
    dF, dM = C.resultant_deviation(offs_a, f_a, offs_b, h)
    assert dF == pytest.approx(0.0, abs=1e-15) and dM == pytest.approx(1.0)


# ------------------------------------------------------------------ A.5 mesh trend


def test_a2_converged_below_five_percent_and_mesh_effect_otherwise():
    assert C.a2_class(-0.98, -1.00)["class"] == "converged"  # 2.0 %
    out = C.a2_class(-1.0, -0.82)  # 18 %
    assert out["class"] == "mesh_effect" and out["change"] == pytest.approx(0.18)
    assert C.a2_class(-1.0, -0.95)["class"] == "mesh_effect"  # exactly 5 % is not below 5 %


# ------------------------------------------------------------------ A.6 ccx


def test_a3_gate_and_reading():
    assert C.a3_gate(-4.30, -4.25, tol=0.1) is True
    assert C.a3_gate(-4.30, -4.15, tol=0.1) is False
    assert C.a3_class(-0.95, -1.00)["class"] == "code_independent"  # 5 %
    assert C.a3_class(-0.70, -1.00)["class"] == "disagree"  # 30 %
    assert C.a3_class(-0.80, -1.00)["class"] == "code_independent"  # exactly 20 % is inside


# ------------------------------------------------------------------ B nonlinear reading


def test_linearised_field_is_the_rescaled_small_scale_increment():
    u0 = np.array([1.0, 2.0])
    ueps = np.array([1.1, 2.3])
    assert np.allclose(C.lin_field(u0, ueps, 0.01), [11.0, 32.0])
    with pytest.raises(ValueError):
        C.lin_field(u0, ueps, 0.0)


def test_d_shell_is_nl_minus_lin_per_read():
    d = C.d_shell({"skin_arc": -4.7, "box": -3.8}, {"skin_arc": -4.3, "box": -3.4})
    assert d == {"skin_arc": pytest.approx(-0.4), "box": pytest.approx(-0.4)}


def test_b_reading_band_is_twenty_percent_of_bd_and_needs_the_sign():
    d_bd = -0.4467
    inside = C.b_reading({"skin_arc": -0.50, "box": -0.40}, d_bd)
    assert inside["status"] == "confirmed" and inside["inside"] == {"skin_arc": True, "box": True}
    assert inside["band"] == pytest.approx([-0.53604, -0.35736])
    one = C.b_reading({"skin_arc": -0.20, "box": -0.40}, d_bd)
    assert one["status"] == "partly"
    none = C.b_reading({"skin_arc": -0.20, "box": -0.10}, d_bd)
    assert none["status"] == "not_confirmed"
    wrong_sign = C.b_reading({"skin_arc": +0.45, "box": +0.40}, d_bd)
    assert wrong_sign["status"] == "not_confirmed" and wrong_sign["inside"] == {"skin_arc": False, "box": False}


def test_b_reading_not_evaluated_when_the_march_stops_short_of_one():
    out = C.b_reading({"skin_arc": float("nan"), "box": float("nan")}, -0.4467, lam_reached=0.047)
    assert out["status"] == "not_evaluated" and out["lam_reached"] == 0.047
    assert C.b_reading({"skin_arc": -0.45, "box": -0.44}, -0.4467, lam_reached=1.0)["status"] == "confirmed"
    # a march that stopped early is never "confirmed", even if the numbers at that lam sit in the band
    assert C.b_reading({"skin_arc": -0.45, "box": -0.44}, -0.4467, lam_reached=0.5)["status"] == "not_evaluated"


def test_march_stop_summary_names_the_last_converged_step_and_the_failed_one():
    steps = [
        {"lam": 0.01, "converged": True, "iterations": 3, "history": [1.0, 0.1, 1e-5, 1e-9]},
        {"lam": 0.02, "converged": True, "iterations": 3, "history": [1.0, 0.1, 1e-5, 1e-9]},
        {"lam": 0.03, "converged": False, "iterations": 25, "history": [1.0, 0.9, 0.9]},
    ]
    s = C.march_stop(steps)
    assert s["reached_lam"] == 0.02 and s["failed_lam"] == 0.03 and s["stopped"] is True
    assert C.march_stop(steps[:2])["stopped"] is False
    assert C.march_stop([]) == {"reached_lam": 0.0, "failed_lam": None, "stopped": False}


def test_march_stop_ignores_a_failed_attempt_that_a_halved_step_recovered_from():
    steps = [
        {"lam": 0.01, "converged": True},
        {"lam": 0.05, "converged": False},
        {"lam": 0.03, "converged": True},
        {"lam": 0.05, "converged": True},
    ]
    assert C.march_stop(steps) == {"reached_lam": 0.05, "failed_lam": None, "stopped": False}
    steps += [{"lam": 0.1, "converged": False}, {"lam": 0.075, "converged": False}]
    s = C.march_stop(steps)
    assert s == {"reached_lam": 0.05, "failed_lam": 0.075, "stopped": True}


# ------------------------------------------------------------------ A.7 closed table and S5 rows


def test_gap_chain_with_a_different_nonlinearity_term_changes_only_that_row():
    t53 = {
        "phase": -0.0011,
        "read": -0.9792,
        "structure": 0.0327,
        "nonlinearity": 0.4467,
        "loads": -0.0313,
        "closure": -0.0861,
    }
    gap = sum(t53.values())
    again = C.gap_chain(t53, nonlinearity=0.40)
    assert again["nonlinearity"] == 0.40
    assert again["sum"] == pytest.approx(gap - 0.0467)
    assert again["gap_pct_of_q0"] == pytest.approx(100.0 * again["sum"] / 3.67061)
    for k in ("phase", "read", "structure", "loads", "closure"):
        assert again[k] == t53[k]


def test_s5_rows_with_and_without_the_term_use_the_sign_convention_of_the_tables():
    rows = C.s5_rows({"production": -4.2889, "box": -3.3086}, q0=-3.67061, d_term=-0.4467)
    p = rows["production"]
    assert p["without"]["error_pct"] == pytest.approx(100 * (-4.2889 + 3.67061) / -3.67061)
    assert p["without"]["verdict"] == "RED"
    b = rows["box"]
    # additivity assumption of T53: the term moves the read by D (nose-down more negative)
    assert b["with"]["value"] == pytest.approx(-3.3086 - 0.4467)
    assert b["with"]["verdict"] == "PASS" and b["without"]["verdict"] == "RED"
    assert rows["production"]["with"]["value"] == pytest.approx(-4.2889 - 0.4467)


def test_s5_rows_without_a_term_leave_the_with_columns_empty():
    rows = C.s5_rows({"box": -3.3086}, q0=-3.67061, d_term=None)
    assert rows["box"]["with"] is None


# ------------------------------------------------------------------ wiring helpers of the twin tool


def test_strip_deviation_is_the_worst_strip_and_ignores_nothing():
    offs = [np.array([[1.0, 0.0, 0.0]]), np.array([[2.0, 0.0, 0.0]])]
    nodes = [np.array([0]), np.array([1])]
    fa = np.array([[0.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
    fb = fa.copy()
    assert C.max_strip_deviation(offs, nodes, fa, fb) == (0.0, 0.0)
    fb[1] = [0.0, 1.5, 0.0]  # strip 1: force +50 %, moment +50 %
    dF, dM = C.max_strip_deviation(offs, nodes, fa, fb)
    assert dF == pytest.approx(0.5) and dM == pytest.approx(0.5)


def test_restore_unclassified_strips_copies_the_base_loads_only_there():
    base = np.arange(12.0).reshape(4, 3)
    var = np.zeros((4, 3))
    out = C.restore_unclassified(var, base, [np.array([0, 1]), np.array([2, 3])], [True, False])
    assert np.array_equal(out[:2], np.zeros((2, 3))) and np.array_equal(out[2:], base[2:])
    assert np.array_equal(var, np.zeros((4, 3)))  # the input is not modified


def test_bracketing_strips_of_a_station():
    lo, hi, w = C.bracket([10.0, 20.0, 30.0], 24.0)
    assert (lo, hi) == (1, 2) and w == pytest.approx(0.4)  # weight of the upper strip


def test_rel_l2_is_the_relative_frobenius_norm_of_the_difference():
    a = np.array([[3.0, 0.0, 0.0], [0.0, 4.0, 0.0]])
    assert C.rel_l2(a, a) == 0.0
    assert C.rel_l2(a * 1.1, a) == pytest.approx(0.1)
    assert math.isnan(C.rel_l2(a, np.zeros_like(a)))


# ------------------------------------------------------------------ follow-up F: pre-stress, buckling, amplification, TL tangent


def test_principal_min_of_a_membrane_state():
    assert C.principal_min(10.0, 10.0, 0.0) == pytest.approx(10.0)
    assert C.principal_min(10.0, 0.0, 0.0) == pytest.approx(0.0)
    assert C.principal_min(2.0, 2.0, 3.0) == pytest.approx(-1.0)  # pure shear 3 on top of 2: 2 - 3


def _tab(n_ss, n_cc, n_sc):
    return {"N_ss": np.array(n_ss, float), "N_cc": np.array(n_cc, float), "N_sc": np.array(n_sc, float)}


def test_prestress_comparison_is_relative_to_the_window_peak_and_signed():
    ours = _tab([100.0, 50.0], [10.0, 5.0], [20.0, 10.0])
    ccx = _tab([103.0, 50.0], [10.0, 5.0], [20.0, 10.0])  # one element differs by 3 N/m of a 103 peak
    s = C.compare_prestress(ours, ccx, np.array([True, True]))
    assert s["N_ss"]["peak"] == pytest.approx(103.0)
    assert s["N_ss"]["max_d"] == pytest.approx(3.0 / 103.0)
    assert s["N_ss"]["median_signed_diff"] == pytest.approx(-1.5)
    assert s["N_cc"]["max_d"] == 0.0
    # a mask selects the elements; an empty mask is reported, not raised
    assert C.compare_prestress(ours, ccx, np.array([False, True]))["N_ss"]["max_d"] == 0.0
    assert C.compare_prestress(ours, ccx, np.array([False, False]))["N_ss"]["n"] == 0


def test_f1_verdict_needs_every_component_within_5_percent_on_both_subsets():
    ok = {"N_ss": {"max_d": 0.04}, "N_cc": {"max_d": 0.01}, "N_sc": {"max_d": 0.05}}
    bad = {"N_ss": {"max_d": 0.04}, "N_cc": {"max_d": 0.0501}, "N_sc": {"max_d": 0.0}}
    assert C.f1_verdict(ok, ok) == "AGREE"
    assert C.f1_verdict(ok, bad) == "PRE-STRESS DIFFERS"
    assert C.f1_verdict(bad, ok) == "PRE-STRESS DIFFERS"
    assert C.f1_verdict(ok, {"N_ss": {"max_d": float("nan")}, "N_cc": {"max_d": 0.0}, "N_sc": {"max_d": 0.0}}) == "PRE-STRESS DIFFERS"


def test_amplification_and_its_ratio():
    assert C.amplification(2.0) == pytest.approx(2.0)
    assert math.isinf(C.amplification(1.0)) or C.amplification(1.0) > 1e12
    assert C.amplification(0.9) < 0  # beyond the critical load
    assert C.amp_ratio(1.310, 1.059) == pytest.approx((1 - 1 / 1.310) / (1 - 1 / 1.059))
    assert C.amp_ratio(1.310, 1.059) == pytest.approx(0.2366 / 0.0556, rel=1e-2)


def test_f4_follows_inside_the_factor_1p5_window_of_the_measured_ratio():
    assert C.f4_follows(4.26) is True
    assert C.f4_follows(3.2) is True and C.f4_follows(7.2) is True
    assert C.f4_follows(3.19) is False and C.f4_follows(7.3) is False
    assert C.f4_follows(float("nan")) is False


def test_s_star_is_the_kg_scale_that_moves_our_lambda_onto_theirs():
    assert C.s_star(1.31, 1.059) == pytest.approx(1.31 / 1.059)
    with pytest.raises(ValueError):
        C.s_star(1.31, 0.0)


@pytest.mark.parametrize(
    "modes, cls",
    [
        ([{"lambda": 0.9, "z": 112.0}], "a_unstable"),
        ([{"lambda": 0.7, "z": 112.0}, {"lambda": 1.2, "z": 113.0}], "a_unstable"),  # <1 is (a) first
        ([{"lambda": 1.059, "z": 112.2}], "c_amplifying_in_strip_zone"),
        ([{"lambda": 1.31, "z": 95.0}, {"lambda": 1.34, "z": 96.0}], "d_not_near_critical"),
        ([{"lambda": 1.8, "z": 112.0}], "d_not_near_critical"),
    ],
)
def test_f2_class_follows_the_fixed_reading(modes, cls):
    assert C.f2_class(modes)["class"] == cls


def test_f2_class_names_the_o2_match_only_for_lambda_in_0p6_to_0p8():
    out = C.f2_class([{"lambda": 0.7, "z": 112.0}])
    assert out["o2_match"] is True
    assert C.f2_class([{"lambda": 1.059, "z": 112.2}])["o2_match"] is False


def test_nu_trend_flags_instability_on_a_nonpositive_or_collapsing_lowest_eigenvalue():
    mus = [0.1, 0.25, 0.5, 0.625, 0.65625]
    healthy = C.nu_trend(mus, [1.0, 0.99, 0.97, 0.96, 0.955])
    assert healthy["verdict"] == "not_an_instability" and healthy["zero_crossing"] is None or healthy["verdict"] == "not_an_instability"
    neg = C.nu_trend(mus, [1.0, 0.8, 0.5, 0.2, -0.01])
    assert neg["verdict"] == "tl_instability"
    # collapsing towards zero near 0.70: last two points 0.30 at 0.625 and 0.20 at 0.65625 -> zero at 0.625 + 0.30 / (0.10 / 0.03125)
    col = C.nu_trend(mus, [1.0, 0.9, 0.6, 0.30, 0.20])
    assert col["verdict"] == "tl_instability" and col["zero_crossing"] == pytest.approx(0.65625 + 0.20 / 3.2)
    far = C.nu_trend(mus, [1.0, 0.9, 0.6, 0.30, 0.25])  # zero crossing at 0.65625 + 0.25 / 1.6 = 0.81 : outside [0.60, 0.80]
    assert far["verdict"] == "not_an_instability"


def test_residual_localisation_share_within_one_metre_of_the_peak():
    z = np.array([10.0, 10.5, 20.0, 30.0])
    r = np.array([3.0, 4.0, 1.0, 1.0])  # |R|^2 = 9, 16, 1, 1
    out = C.residual_localisation(r, z, half_window=1.0)
    assert out["node"] == 1 and out["z"] == 10.5
    assert out["share_within"] == pytest.approx(25.0 / 27.0)


def test_scan_reading_is_within_30_percent_of_the_ccx_value():
    assert C.scan_reading(-3.4, -4.5353)["class"] == "reproduces"  # 25 %
    assert C.scan_reading(-1.65, -4.5353)["class"] == "does_not_reproduce"  # 64 %
    assert C.scan_reading(-1.65, -4.5353)["difference"] == pytest.approx(1 - 1.65 / 4.5353)


def test_equivalent_scale_interpolates_the_k_g_scale_that_hits_a_target_te_rot():
    s = [1.0, 1.2, 1.28, 1.30]
    te = [-0.94, -1.37, -3.0, -6.0]
    assert C.equivalent_scale(s, te, -3.0) == pytest.approx(1.28)
    assert 1.28 < C.equivalent_scale(s, te, -4.5) < 1.30
    assert C.equivalent_scale(s, te, -9.0) is None  # beyond the scanned range
