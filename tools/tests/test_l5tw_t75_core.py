"""L5 T75 (logs/l5_twoway/t75/README.md): pure helpers of ``tools/l5tw_t75_core.py`` pinned on hand cases.

The loads (minimum-norm wrench on nodes, the component split, the frame maps), the readings (Richardson linear limit, load-scaling fit and gate G-N1, additivity gates, group terms, compliance ratios), the EI perturbation of a BeamDyn
blade text, the secant calibration, the hand calculation of the tip compliance, the closure split of E1, the statement forms of README 0.4, the thrust projection of the D-M2 test and the five-switch additivity of D-M1."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5d_core as C5D  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402
import l5tw_t75_core as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
SONATA = REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"


# ------------------------------------------------------------------------------------------------------------
# loads
# ------------------------------------------------------------------------------------------------------------
def _ring(n=12, radius=1.0, z=10.0, centre=(0.3, -0.2)):
    a = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    return np.column_stack([centre[0] + radius * np.cos(a), centre[1] + radius * np.sin(a), np.full(n, z) + 0.01 * np.sin(3 * a)])


def test_wrench_forces_carries_the_force_and_the_moment_about_the_point_exactly():
    x = _ring()
    r0 = np.array([0.1, 0.05, 10.0])
    force, moment = np.array([1.0e3, -2.0e3, 3.0e3]), np.array([4.0e2, 5.0e2, -6.0e2])
    f = K.wrench_forces(x, r0, force, moment)
    assert f.shape == x.shape
    assert np.allclose(f.sum(0), force, rtol=1e-12, atol=1e-9)
    assert np.allclose(np.cross(x - r0, f).sum(0), moment, rtol=1e-12, atol=1e-9)


def test_wrench_forces_pure_force_at_the_centroid_of_a_planar_ring_is_uniform():
    a = np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False)
    x = np.column_stack([np.cos(a), np.sin(a), np.zeros(8)])
    f = K.wrench_forces(x, np.zeros(3), np.array([8.0, 0.0, 0.0]), np.zeros(3))
    assert np.allclose(f, np.tile([1.0, 0.0, 0.0], (8, 1)), atol=1e-12)


def test_wrench_forces_pure_torque_is_tangential_and_the_other_components_vanish():
    a = np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False)
    x = np.column_stack([np.cos(a), np.sin(a), np.zeros(8)])
    f = K.wrench_forces(x, np.zeros(3), np.zeros(3), np.array([0.0, 0.0, 8.0]))
    assert np.allclose(f.sum(0), 0.0, atol=1e-12)
    assert np.allclose(np.cross(x, f).sum(0), [0.0, 0.0, 8.0], atol=1e-12)
    assert np.allclose(f[:, 2], 0.0, atol=1e-12)
    assert np.allclose(np.einsum("ij,ij->i", f, x), 0.0, atol=1e-12)  # no radial part


def test_wrench_forces_refuses_nodes_that_cannot_carry_a_wrench():
    x = np.column_stack([np.zeros(5), np.zeros(5), np.arange(5.0)])  # collinear: a moment about the line cannot be produced
    with pytest.raises(ValueError, match="rank"):
        K.wrench_forces(x, np.zeros(3), np.zeros(3), np.array([0.0, 0.0, 1.0]))


def test_bd_and_mesh_maps_are_inverse_of_the_production_map():
    v = np.array([[1.0, 2.0, 3.0], [-4.0, 5.0, 6.5]])
    assert np.allclose(C5D.mesh_to_bd(K.bd_to_mesh_vectors(v)), v)
    assert np.allclose(K.bd_to_mesh_vectors(C5D.mesh_to_bd(v)), v)


def test_blade_to_rotor_is_the_inverse_of_the_blade_frame_map():
    v = np.random.default_rng(1).normal(size=(7, 3))
    assert np.allclose(C5D.to_blade_frame_vectors(K.blade_to_rotor_vectors(v, -4.0), -4.0), v, atol=1e-13)


def test_component_fields_split_the_field_by_blade_axis_and_add_up():
    f = np.random.default_rng(2).normal(size=(9, 3))
    g = K.component_fields(f)
    assert set(g) == {"gx", "gy", "gz"}
    assert np.array_equal(g["gx"] + g["gy"] + g["gz"], f)
    bd = {k: C5D.mesh_to_bd(v) for k, v in g.items()}
    assert np.all(bd["gx"][:, 1:] == 0.0) and np.all(bd["gy"][:, [0, 2]] == 0.0) and np.all(bd["gz"][:, :2] == 0.0)  # gx = BD x (flap), gy = BD y (edge), gz = span
    assert np.array_equal(bd["gx"][:, 0], C5D.mesh_to_bd(f)[:, 0])


# ------------------------------------------------------------------------------------------------------------
# readings
# ------------------------------------------------------------------------------------------------------------
def test_lin0_removes_the_first_order_contamination_of_the_small_load_run():
    total = lambda s: 3.0 + 0.4 * s  # noqa: E731  (a linear response plus s times the nonlinear part)
    assert K.lin0(total(0.005), 0.005, total(0.01), 0.01) == pytest.approx(3.0, abs=1e-12)


def test_scaling_fit_recovers_the_polynomial_through_the_origin():
    s = np.array([-1.0, -0.5, 0.5, 1.0, 1.5])
    d = 2.0 * s + 3.0 * s**2 - 0.5 * s**3
    fit = K.scaling_fit(s, d)
    assert (fit["b"], fit["c"], fit["e"]) == pytest.approx((2.0, 3.0, -0.5))
    assert fit["max_residual"] < 1e-12


def test_scaling_gate_passes_a_smooth_low_order_law_and_fails_an_erratic_one():
    s = np.array([-1.0, -0.5, 0.5, 1.0, 1.5])
    smooth = 0.04 * s + 0.01 * s**2
    ok = K.scaling_gate(s, smooth, expected_term_sign=-1.0)  # the stored term is lin - nl = -d(1) < 0 here
    assert ok["pass"] is True and ok["sign_ok"] is True
    erratic = np.array([0.02, -0.03, 0.05, 0.04, -0.04])
    bad = K.scaling_gate(s, erratic, expected_term_sign=-1.0)
    assert bad["pass"] is False and bad["residual_ok"] is False
    wrong = K.scaling_gate(s, smooth, expected_term_sign=+1.0)
    assert wrong["pass"] is False and wrong["sign_ok"] is False


def test_scaling_gate_needs_the_unit_load_in_the_set():
    with pytest.raises(ValueError, match="s = 1"):
        K.scaling_gate(np.array([-1.0, 0.5, 1.5, 2.0, 3.0]), np.zeros(5), expected_term_sign=1.0)


def test_additivity_reports_the_largest_deviation_relative_to_the_whole():
    whole = np.array([1.0, -2.0, 4.0])
    parts = [np.array([0.5, -1.0, 2.0]), np.array([0.5, -1.0, 2.0 + 4e-3])]
    r = K.additivity(parts, whole, 2e-3)
    assert r["max_rel"] == pytest.approx(1e-3) and r["pass"] is True
    assert K.additivity(parts, whole, 5e-4)["pass"] is False
    with pytest.raises(ValueError, match="shape"):
        K.additivity([np.zeros(2)], np.zeros(3), 1e-3)


def test_group_terms_split_the_linear_term_by_load_group_and_name_the_mechanism_at_80_percent():
    shell = {"cf": 0.10, "gx": 0.50, "gy": 0.05, "gz": 0.01}
    bd = {"cf": 0.09, "gx": 0.46, "gy": 0.05, "gz": 0.01}
    g = K.group_terms(shell, bd)
    assert g["terms"] == pytest.approx({"cf": 0.01, "gx": 0.04, "gy": 0.0, "gz": 0.0})
    assert g["total"] == pytest.approx(0.05)
    assert g["shares"]["gx"] == pytest.approx(0.8)
    assert g["mechanism"] == "gx"
    assert K.group_terms({"cf": 0.2, "gx": 0.3}, {"cf": 0.1, "gx": 0.2})["mechanism"] is None  # 50 / 50: not isolated
    assert K.group_terms({"a": 1.0}, {"a": 1.0})["mechanism"] is None  # no term at all
    with pytest.raises(ValueError, match="groups"):
        K.group_terms({"a": 1.0}, {"b": 1.0})


def test_compliance_ratio_is_the_shell_response_over_the_beam_response():
    assert K.compliance_ratio(1.1, 1.0) == pytest.approx(1.1)
    with pytest.raises(ValueError, match="zero"):
        K.compliance_ratio(1.0, 0.0)


def test_driven_fraction_and_class():
    assert K.driven_fraction(0.05, 0.10) == pytest.approx(0.5)
    assert K.driven_class(0.8) == "DRIVEN" and K.driven_class(0.79) == "PART" and K.driven_class(0.2) == "PART"
    assert K.driven_class(0.19) == "NOT" and K.driven_class(-0.4) == "NOT"
    with pytest.raises(ValueError, match="no gap"):
        K.driven_fraction(1.0, 0.0)


# ------------------------------------------------------------------------------------------------------------
# the EI perturbation, the calibration, the hand calculation
# ------------------------------------------------------------------------------------------------------------
def _blade_text(k_scale=(1.0, 2.0)):
    out = [" ---------------------- DISTRIBUTED PROPERTIES---------------------------------"]
    for eta, s in zip((0.0, 1.0), k_scale, strict=True):
        out.append(f"\t {eta:.6f} ")
        K6 = np.diag([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]) * s
        K6[3, 4] = K6[4, 3] = 0.5 * s
        K6[2, 4] = K6[4, 2] = 0.25 * s
        out += ["\t " + " \t ".join(f"{v:.16e}" for v in row) for row in K6] + [""]
        M6 = np.eye(6) * 7.0
        out += ["\t " + " \t ".join(f"{v:.16e}" for v in row) for row in M6] + [""]
    return "\n".join(out) + "\n"


def _parse(text, tmp_path):
    import twist_p1 as tp

    p = tmp_path / "blade.dat"
    p.write_text(text)
    return tp.parse_blade(p)


def test_scale_flap_stiffness_diag_changes_only_the_flap_diagonal(tmp_path):
    eta0, K0, M0 = _parse(_blade_text(), tmp_path)
    eta1, K1, M1 = _parse(K.scale_flap_stiffness(_blade_text(), 1.08, "diag"), tmp_path)
    assert np.array_equal(eta0, eta1) and np.array_equal(M0, M1)
    diff = K1 - K0
    assert diff[:, 4, 4] == pytest.approx(0.08 * K0[:, 4, 4])
    diff[:, 4, 4] = 0.0
    assert np.abs(diff).max() < 1e-12 * np.abs(K0).max()


def test_scale_flap_stiffness_sym_scales_the_flap_row_and_column_by_the_root(tmp_path):
    _e, K0, _m = _parse(_blade_text(), tmp_path)
    _e, K1, _m = _parse(K.scale_flap_stiffness(_blade_text(), 1.21, "sym"), tmp_path)
    assert K1[:, 4, 4] == pytest.approx(1.21 * K0[:, 4, 4])
    assert K1[:, 3, 4] == pytest.approx(1.1 * K0[:, 3, 4]) and K1[:, 4, 3] == pytest.approx(1.1 * K0[:, 4, 3])
    assert K1[:, 2, 4] == pytest.approx(1.1 * K0[:, 2, 4])
    keep = np.ones((6, 6), bool)
    keep[4, :] = keep[:, 4] = False
    assert np.array_equal(K1[:, keep], K0[:, keep])


def test_scale_flap_stiffness_refuses_a_bad_mode_a_bad_factor_and_a_text_without_blocks():
    with pytest.raises(ValueError, match="mode"):
        K.scale_flap_stiffness(_blade_text(), 1.1, "other")
    with pytest.raises(ValueError, match="factor"):
        K.scale_flap_stiffness(_blade_text(), 0.0, "diag")
    with pytest.raises(ValueError, match="DISTRIBUTED PROPERTIES"):
        K.scale_flap_stiffness("nothing here\n", 1.1, "diag")


def test_scale_flap_stiffness_on_the_sonata_blade_touches_only_k55_of_the_26_stations(tmp_path):
    text = SONATA.read_text()
    eta, K0, M0 = _parse(text, tmp_path)
    _e, K1, M1 = _parse(K.scale_flap_stiffness(text, 1.0794, "diag"), tmp_path)
    assert K0.shape == (26, 6, 6)
    assert K1[:, 4, 4] == pytest.approx(1.0794 * K0[:, 4, 4], rel=1e-12)
    keep = np.ones((6, 6), bool)
    keep[4, 4] = False
    assert np.array_equal(K1[:, keep], K0[:, keep]) and np.array_equal(M0, M1)
    outboard = eta >= 0.04  # the root cylinder (eta 0 and 0.01) is circular: K55 exceeds K44 there by 0.07 %
    assert np.all(K0[outboard, 3, 3] > K0[outboard, 4, 4])  # K44 (edge) > K55 (flap) outboard of the root: the entry scaled is the flap stiffness
    assert K0[0, 4, 4] > K0[0, 3, 3] and np.isclose(K0[0, 4, 4], K0[0, 3, 3], rtol=2e-3)


def test_calibrate_finds_the_factor_that_hits_the_target_by_secant():
    fn = lambda f: 15.0 / f**0.9  # noqa: E731  (tip flap falls as the stiffness factor grows)
    r = K.calibrate(fn, target=13.9, f0=1.0, f1=1.1, rel_tol=2e-3, max_iter=8)
    assert r["converged"] is True and abs(r["value"] / 13.9 - 1.0) <= 2e-3
    assert r["f"] == pytest.approx((15.0 / 13.9) ** (1 / 0.9), rel=5e-3)
    assert len(r["history"]) >= 2


def test_calibrate_reports_failure_instead_of_returning_a_wrong_factor():
    r = K.calibrate(lambda f: 15.0, target=13.9, f0=1.0, f1=1.1, rel_tol=2e-3, max_iter=4)
    assert r["converged"] is False


def test_tip_compliance_integral_of_a_uniform_beam_is_l_cubed_over_three_ei():
    z = np.linspace(0.0, 10.0, 2001)
    assert K.tip_compliance_integral(z, np.full_like(z, 2.0)) == pytest.approx(10.0**3 / 3.0 / 2.0, rel=1e-6)


def test_schur_edge_and_flap_stiffness_remove_the_axial_coupling():
    K6 = np.diag([1.0, 1.0, 2.0, 3.0, 5.0, 1.0])
    K6[2, 3] = K6[3, 2] = 1.0
    K6[2, 4] = K6[4, 2] = 2.0
    assert K.ei_edge_schur(K6) == pytest.approx(3.0 - 1.0 / 2.0)
    assert K.ei_flap_schur(K6) == pytest.approx(5.0 - 4.0 / 2.0)


# ------------------------------------------------------------------------------------------------------------
# E1 closure split and the statement forms
# ------------------------------------------------------------------------------------------------------------
def test_closure_split_separates_our_loads_from_beamdyns_static_closure():
    r = K.closure_split(bd_nl_ours=-1.5289, of_cfo=-1.5599, a_t52=-1.49776757, p_t52=-1.5609516)
    assert r["loads"] == pytest.approx(-1.5289 + 1.49776757)
    assert r["closure"] == pytest.approx(-1.49776757 + 1.5609516)
    assert r["reference_mismatch"] == pytest.approx(-1.5609516 + 1.5599)
    assert r["loads"] + r["closure"] + r["reference_mismatch"] == pytest.approx(-1.5289 + 1.5599, abs=1e-12)
    assert r["gate_pass"] is True
    assert K.closure_split(-1.5, -1.50, -1.49, -1.504)["gate_pass"] is False  # |P - OF| = 0.004 m > 0.003


def test_statement_cause_measured_has_precedence_when_one_term_carries_80_percent():
    s = K.statement({"a": 0.9, "b": 0.1}, gap=1.0, gates_ok=True)
    assert s["form"] == "CAUSE MEASURED" and s["term"] == "a" and s["shares"]["a"] == pytest.approx(0.9)


def test_statement_mixed_cause_when_every_term_is_measured_and_none_reaches_80_percent():
    terms = {"linear": 0.066, "nonlinearity": 0.038, "loads": -0.0311, "closure": 0.0632, "reference mismatch": -0.0001}
    s = K.statement(terms, gap=sum(terms.values()), gates_ok=True)
    assert s["form"] == "MIXED CAUSE, EVERY TERM MEASURED"
    assert set(s["carriers"]) == {"linear", "nonlinearity", "closure"} and s["compensations"] == ["loads", "reference mismatch"]


def test_statement_is_unknown_when_a_gate_failed_or_the_terms_do_not_add_up():
    terms = {"linear": 0.066, "nonlinearity": 0.038, "loads": 0.031}
    assert K.statement(terms, gap=0.135, gates_ok=False)["form"] == "UNKNOWN"
    assert K.statement(terms, gap=0.135, gates_ok=True, tol=1e-3)["form"] == "MIXED CAUSE, EVERY TERM MEASURED"
    assert K.statement(terms, gap=0.145, gates_ok=True, tol=1e-3)["form"] == "UNKNOWN"  # 0.010 not accounted for


def test_statement_agrees_with_the_t68_class_rule_it_extends():
    terms = {"linear": 0.066, "nonlinearity": 0.038, "loads": 0.031}
    t68 = SP.row_verdict(terms, 0.135, True)
    assert t68["class"] == "UNKNOWN"  # the rule of T68 on the three terms of E1
    assert K.statement(terms, 0.135, True)["form"] == "MIXED CAUSE, EVERY TERM MEASURED"


def test_statement_refuses_a_non_finite_term():
    with pytest.raises(ValueError):
        K.statement({"a": float("nan"), "b": 1.0}, gap=1.0, gates_ok=True)


# ------------------------------------------------------------------------------------------------------------
# D-M2 and D-M1
# ------------------------------------------------------------------------------------------------------------
def test_thrust_follow_with_no_slope_is_the_fixed_projection_of_t68():
    s = np.linspace(0.0, 100.0, 11)
    fx = np.linspace(100.0, 5000.0, 11)
    base = SP.reconstruct_rotor(fx, np.zeros(11), s, np.ones(11), 4.0)["thrust"]
    assert K.thrust_follow(fx, s, 4.0, np.zeros(11), 1.0) == pytest.approx(base)
    assert K.thrust_follow(fx, s, 4.0, np.full(11, 0.3), 0.0) == pytest.approx(base)  # lambda 0 ignores the slope


def test_thrust_follow_projects_with_the_net_angle_of_the_deformed_blade():
    s = np.linspace(0.0, 10.0, 3)
    fx = np.array([1.0, 1.0, 1.0])
    gamma = 4.0
    slope = np.full(3, np.radians(gamma))  # the deflection cancels the precone: the blade is back in the rotor plane
    assert K.thrust_follow(fx, s, gamma, slope, 1.0) == pytest.approx(3.0 * 10.0 * 1.0)
    half = K.thrust_follow(fx, s, gamma, slope, 0.5)
    assert half == pytest.approx(3.0 * 10.0 * np.cos(np.radians(2.0)))


def test_telescoping_splits_the_residual_into_the_convention_and_the_matched_residual():
    t = K.telescoping(d_v5_fixed=-5.0607, d_v5_follow=-2.9524, q0=-3.9618)
    assert t["total"] == pytest.approx(-1.0989)
    assert t["convention"] == pytest.approx(-2.1083)
    assert t["matched_residual"] == pytest.approx(1.0094)
    assert t["convention"] + t["matched_residual"] == pytest.approx(t["total"])


def _dec(extra=0.0):
    # an additive world: singles twist +0.3, flap -0.45, edge -0.1, axial lever -0.4, direction +2.0 (all against V0 at lambda 0 = -4.0)
    return {("V0", 0): {"fed": -4.0, "axial": -4.4}, ("V1", 0): {"fed": -3.7}, ("V2", 0): {"fed": -4.45}, ("V3", 0): {"fed": -4.1},
            ("V0", 1): {"fed": -2.0, "axial": -2.4}, ("V5", 0): {"fed": -4.25, "axial": -4.65},
            ("V5", 1): {"fed": -4.0 + 0.3 - 0.45 - 0.1 + 2.0 + extra, "axial": -4.0 + 0.3 - 0.45 - 0.1 - 0.4 + 2.0 + extra}}


def test_five_switch_additivity_is_zero_in_an_additive_world_and_reports_an_interaction():
    r = K.five_switch_additivity(_dec())
    assert r["residual"] == pytest.approx(0.0, abs=1e-12) and r["pass"] is True
    r2 = K.five_switch_additivity(_dec(extra=0.25))
    assert r2["residual"] == pytest.approx(0.25) and r2["pass"] is False  # limit 0.2 pp
    assert r2["singles"]["direction"] == pytest.approx(2.0) and r2["singles"]["axial"] == pytest.approx(-0.4)


def test_leave_one_out_is_the_effect_of_each_channel_at_the_reference_deformation():
    d = {("V5", 0): {"fed": -5.0, "axial": -5.4}, ("V5-T", 0): {"fed": -5.3}, ("V5-F", 0): {"fed": -4.55}, ("V5-E", 0): {"fed": -4.9}}
    loo = K.leave_one_out(d, 0)
    assert loo == pytest.approx({"twist": 0.3, "flap": -0.45, "edge": -0.1, "axial": -0.4})
