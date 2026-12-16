"""L5 T63: pure helpers of ``tools/l5tw_t63_torque.py`` (torque and thrust decomposition of nodal forces about the rotor axis, strip-band closed form, the pre-set readings)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t63_torque as K  # noqa: E402

C = np.array([0.0, 0.0, -3.97])
SPAN = np.array([0.0, np.sin(np.radians(4.0)), np.cos(np.radians(4.0))])  # a coned span (any unit vector orthogonal to x will do)
NORMAL = np.array([0.0, np.cos(np.radians(4.0)), -np.sin(np.radians(4.0))])


def _random(n=40, seed=1):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, 3)) * np.array([1.0, 3.0, 20.0]) + np.array([0.0, 0.0, 50.0])
    U = rng.normal(size=(n, 3)) * np.array([1.0, 3.0, 0.3])
    F = rng.normal(size=(n, 3)) * 100.0
    return X, U, F


def test_torque_terms_sum_to_the_cross_product_about_the_axis_and_split_into_the_four_terms():
    X, U, F = _random()
    t = K.torque_terms(X, U, F, C)
    direct_ref = np.cross(X - C, F).sum(0)[1]
    direct_def = np.cross(X + U - C, F).sum(0)[1]
    assert t["Q_ref"] == pytest.approx(direct_ref, rel=1e-12)
    assert t["Q_def"] == pytest.approx(direct_def, rel=1e-12)
    assert t["Qt_ref"] + t["Qs_ref"] == pytest.approx(t["Q_ref"], rel=1e-12)
    assert t["Q_ref"] + t["dQ_z"] + t["dQ_x"] == pytest.approx(t["Q_def"], rel=1e-12)
    # the single terms: tangential force times radius, radial force times the tangential offset (minus), and their displacement parts
    assert t["Qt_ref"] == pytest.approx(((X[:, 2] - C[2]) * F[:, 0]).sum(), rel=1e-12)
    assert t["Qs_ref"] == pytest.approx(-(X[:, 0] * F[:, 2]).sum(), rel=1e-12)
    assert t["dQ_z"] == pytest.approx((U[:, 2] * F[:, 0]).sum(), rel=1e-12)
    assert t["dQ_x"] == pytest.approx(-(U[:, 0] * F[:, 2]).sum(), rel=1e-12)


def test_a_radial_force_at_a_tangential_offset_gives_the_moment_and_the_axial_force_none():
    X = np.array([[2.0, 0.0, 10.0]])
    F = np.array([[0.0, 500.0, -30.0]])  # axial (y) and radial (z, toward the root)
    t = K.torque_terms(X, np.zeros((1, 3)), F, C)
    assert t["Q_ref"] == pytest.approx(-(2.0 * -30.0)) and t["Qt_ref"] == 0.0  # +60 N m from the radial force at x = 2 m
    t2 = K.torque_terms(X, np.array([[1.0, 0.0, 0.0]]), F, C)
    assert t2["dQ_x"] == pytest.approx(30.0) and t2["dQ_z"] == 0.0  # the edge displacement 1 m moves the lever by 1 m


def test_torque_terms_split_the_radial_part_into_the_normal_and_the_spanwise_force():
    X, U, F = _random(seed=2)
    t = K.torque_terms(X, U, F, C, span=SPAN, normal=NORMAL)
    Fn, Fs = F @ NORMAL, F @ SPAN
    assert t["Qs_n"] == pytest.approx(-(X[:, 0] * Fn * NORMAL[2]).sum(), rel=1e-12)
    assert t["Qs_s"] == pytest.approx(-(X[:, 0] * Fs * SPAN[2]).sum(), rel=1e-12)
    # F has no component outside (x, n, s) only if F_x is the tangential one: the rotor-frame z force is Fn n_z + Fs s_z for forces in the (n, s) plane
    Fp = np.column_stack([F[:, 0], np.outer(F @ NORMAL, NORMAL)[:, 1] + np.outer(F @ SPAN, SPAN)[:, 1], np.outer(F @ NORMAL, NORMAL)[:, 2] + np.outer(F @ SPAN, SPAN)[:, 2]])
    tp = K.torque_terms(X, U, Fp, C, span=SPAN, normal=NORMAL)
    assert tp["Qs_n"] + tp["Qs_s"] == pytest.approx(tp["Qs_ref"], rel=1e-12)


def test_thrust_terms_are_the_axial_force_split_into_normal_and_spanwise():
    _, _, F = _random(seed=3)
    Fp = np.outer(F @ NORMAL, NORMAL) + np.outer(F @ SPAN, SPAN) + np.column_stack([F[:, 0], 0 * F[:, 0], 0 * F[:, 0]])
    th = K.thrust_terms(Fp, SPAN, NORMAL)
    assert th["T"] == pytest.approx(Fp[:, 1].sum(), rel=1e-12)
    assert th["T_n"] + th["T_s"] == pytest.approx(th["T"], rel=1e-12)
    assert th["T_n"] == pytest.approx(((Fp @ NORMAL) * NORMAL[1]).sum(), rel=1e-12)


def test_band_index_assigns_half_open_bands_and_the_tip_edge_to_the_last():
    lo, hi = np.array([0.0, 1.0, 2.0]), np.array([1.0, 2.0, 3.0])
    idx = K.band_index(np.array([-0.5, 0.0, 0.99, 1.0, 2.5, 3.0, 3.1]), lo, hi)
    np.testing.assert_array_equal(idx, [-1, 0, 0, 1, 2, 2, -1])


def test_closed_form_strip_sums_are_exact_when_the_displacement_is_constant_in_each_band():
    X, U, F = _random(n=60, seed=4)
    band = np.repeat(np.arange(3), 20)
    for k in range(3):
        U[band == k] = U[band == k][0]  # constant per band (no within-band covariance)
    e = K.closed_form(U, F, band, 3)
    t = K.torque_terms(X, U, F, C)
    assert e["E_x"] == pytest.approx(t["dQ_x"], rel=1e-12) and e["E_z"] == pytest.approx(t["dQ_z"], rel=1e-12)
    assert e["Fz_band"].shape == (3,) and e["Fz_band"].sum() == pytest.approx(F[:, 2].sum(), rel=1e-12)


def test_closed_form_ignores_unassigned_nodes():
    X, U, F = _random(n=10, seed=5)
    band = np.array([0, 0, 1, 1, -1, -1, 0, 1, -1, 0])
    e = K.closed_form(U, F, band, 2)
    assert e["Fz_band"].sum() == pytest.approx(F[band >= 0, 2].sum(), rel=1e-12)


def test_reading_b_confirms_inside_20_percent_of_the_swing_and_otherwise_does_not_isolate():
    assert K.reading_b(ehat_pp=-1.30, swing_pp=-1.57)["verdict"] == "CONFIRMED"  # 17 % off
    assert K.reading_b(ehat_pp=-1.20, swing_pp=-1.57)["verdict"] == "NOT ISOLATED"  # 24 % off
    assert K.reading_b(ehat_pp=+1.57, swing_pp=-1.57)["verdict"] == "NOT ISOLATED"  # the wrong sign
    r = K.reading_b(ehat_pp=-1.57, swing_pp=-1.57)
    assert r["verdict"] == "CONFIRMED" and r["rel_miss"] == pytest.approx(0.0)


def test_gate_a_is_the_deformed_torque_against_the_csv_and_the_thrust_to_1e_6():
    ok = K.gate_a([1.0e6, 2.0e6], [1.0e6 * (1 + 4e-4), 2.0e6], [5.0e5], [5.0e5 * (1 + 1e-7)])
    assert ok["pass"] is True
    assert K.gate_a([1.0e6], [1.0e6 * (1 + 6e-4)], [5.0e5], [5.0e5])["pass"] is False
    assert K.gate_a([1.0e6], [1.0e6], [5.0e5], [5.0e5 * (1 + 2e-6)])["pass"] is False


def test_pct_is_the_relative_difference_in_percent_of_the_reference():
    assert K.pct(101.0, 100.0) == pytest.approx(1.0) and K.pct(99.0, 100.0) == pytest.approx(-1.0)
