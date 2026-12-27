"""Unit tests of the P7c (S37) pure helpers: frame sums, cumulative force, window mean, cone geometry and analytics."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l7c_cone_beamdyn as cone  # noqa: E402
import l7c_loads as L  # noqa: E402


def test_ad_frame_sign_is_minus_blade_twist():
    # chord frame at psi = -BlTwist: pure fn (normal) with BlTwist = +10 deg has an edge component -fn sin(psi) = +fn sin(10 deg)
    fx, fy = L.ad_frame_components([100.0], [0.0], [10.0], sign=-1.0)
    assert fx[0] == pytest.approx(100.0 * np.sin(np.radians(10.0)))
    assert fy[0] == pytest.approx(100.0 * np.cos(np.radians(10.0)))
    fx_old, _ = L.ad_frame_components([100.0], [0.0], [10.0], sign=+1.0)
    assert fx_old[0] == pytest.approx(-fx[0])  # the pre-T11 frame flips the twist-coupled edge component


def test_ad_frame_sums_conserve_resultant_magnitude():
    r = np.linspace(0.0, 100.0, 11)
    fn, ft, tw = np.full(11, 50.0), np.full(11, 20.0), np.linspace(15.0, -1.0, 11)
    sx, sy, sft, sfn = L.ad_frame_sums(r, fn, ft, tw)
    assert sfn == pytest.approx(5000.0) and sft == pytest.approx(2000.0)
    fx, fy = L.ad_frame_components(fn, ft, tw)
    assert np.allclose(np.hypot(fx, fy), np.hypot(fn, ft))  # a rotation of the (n, t) pair
    assert np.hypot(sx, sy) <= np.hypot(sfn, sft) + 1e-9


def test_cumulative_force_linear_and_interpolated_edge():
    r = np.array([0.0, 10.0, 20.0])
    f = np.array([0.0, 10.0, 20.0])  # f = r, integral = e^2 / 2
    out = L.cumulative_force(r, f, [10.0, 15.0, 20.0])
    assert out == pytest.approx([50.0, 112.5, 200.0])


def test_window_mean_bounds_and_empty_window():
    t = np.arange(0.0, 10.0)
    v = t**2
    assert L.window_mean(t, v, 2.0, 4.0) == pytest.approx((4 + 9 + 16) / 3)
    with pytest.raises(ValueError):
        L.window_mean(t, v, 20.0, 30.0)


def test_blade_dcm_is_a_rotation_and_axis_convention():
    for up in (4.0, 0.0, -4.0):
        D = cone.blade_dcm(up)
        assert np.allclose(D @ D.T, np.eye(3)) and np.linalg.det(D) == pytest.approx(1.0)
    D = cone.blade_dcm(4.0)
    # blade z axis (row 3) tilts upwind (-x_g) by 4 deg; the root sits at D^T (0, 0, hub)
    assert D[2] == pytest.approx([-np.sin(np.radians(4.0)), 0.0, np.cos(np.radians(4.0))])
    assert (D.T @ np.array([0.0, 0.0, 3.97]))[0] < 0.0


def test_the_driver_takes_blade_frame_rows_unrotated_and_the_legacy_mapping_is_the_inverse_of_the_blade_dcm():
    """Since T70 (2d3e963e, 2026-11-29) the BeamDyn driver gets the rows in the BLADE frame at any precone; rotating them by ``D^T`` was the T55 - T67 defect, kept under its own name only."""
    rows = np.array([[1.0, 0.0, 0.0, 1e4, 0.0, 0.0, 0.0]])  # axial tip load in the blade frame
    for up in (4.0, 0.0, -4.0):
        assert np.array_equal(cone.rows_to_driver(rows, up), rows) and np.array_equal(cone.rows_to_global(rows, up), rows)
    assert cone.rows_to_driver(rows, 4.0) is not rows  # a copy: the caller's load is not aliased
    g = cone.rows_rotated_by_cone_legacy(rows, 4.0)
    s, c = np.sin(np.radians(4.0)), np.cos(np.radians(4.0))
    assert g[0, 1:4] == pytest.approx([-1e4 * s, 0.0, 1e4 * c])  # blade z axis expressed in the global frame
    assert g[0, 1:4] @ cone.blade_dcm(4.0).T == pytest.approx(rows[0, 1:4])  # D F_g = F_b
    assert rows[0, 3] == 1e4  # input untouched


def test_centrifugal_flap_moment_uniform_straight_blade_closed_form():
    L_, hub, mu, om = 100.0, 4.0, 500.0, 0.8
    z = np.linspace(0.0, L_, 2001)
    kp = np.column_stack([np.zeros_like(z), np.zeros_like(z), z])
    u = np.radians(4.0)
    exact, lit_apex, lit_root = cone.centrifugal_flap_moment(kp, np.full_like(z, mu), 4.0, omega=om, hub=hub)
    closed = om**2 * mu * np.sin(u) * np.cos(u) * (hub * L_**2 / 2.0 + L_**3 / 3.0)
    assert exact == pytest.approx(closed, rel=1e-6)
    assert lit_apex == pytest.approx(om**2 * np.sin(u) * mu * ((hub + L_) ** 3 - hub**3) / 3.0, rel=1e-6)
    assert lit_root == pytest.approx(om**2 * np.sin(u) * mu * L_**3 / 3.0, rel=1e-6)
    assert cone.centrifugal_flap_moment(kp, np.full_like(z, mu), 0.0, omega=om, hub=hub)[0] == pytest.approx(0.0, abs=1e-6)
    # a downwind cone flips the sign
    assert cone.centrifugal_flap_moment(kp, np.full_like(z, mu), -4.0, omega=om, hub=hub)[0] == pytest.approx(-closed, rel=1e-6)


def test_applied_root_moment_point_load_and_couple():
    kp = np.column_stack([np.zeros(11), np.zeros(11), np.linspace(0.0, 100.0, 11)])
    rows = np.array([[0.5, 1000.0, 0.0, 0.0, 0.0, 200.0, 0.0]])  # 1 kN flap at z = 50 plus a 200 N m flap couple
    assert cone.applied_root_moment(rows, kp) == pytest.approx(1000.0 * 50.0 + 200.0)


def test_cone_effects_total_and_delta():
    def case(flap, noload_flap, my):
        return {"noload": {"tip_flap_m": noload_flap, "tip_edge_m": 0.0, "tip_twist_deg": 0.0, "root": {"RootMyr": 0.0}},
                "s_x1": {"tip_flap_m": flap, "tip_edge_m": 1.0, "tip_twist_deg": -1.0, "root": {"RootMyr": my}}}

    cases = {"up+4": case(18.0, 1.0, 64e6), "up+0": case(17.0, 0.5, 60e6)}
    eff = cone.cone_effects(cases)["s_x1"]
    assert eff["tip_flap_m"]["total_diff"] == pytest.approx(1.0)
    assert eff["tip_flap_m"]["delta_diff"] == pytest.approx(0.5)  # (18 - 1) - (17 - 0.5)
    assert eff["RootMyr_MNm"]["total_diff"] == pytest.approx(4.0)
