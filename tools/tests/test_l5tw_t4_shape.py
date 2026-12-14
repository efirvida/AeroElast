"""L5 two-way T4 / S4: composition and interpolation helpers of ``tools/l5tw_t4_shape.py``.

The sign contract under test: a downwind-positive flap deflection ADDS to the windIO prebend (negative = upwind), the CCBlade
``precurve`` is ``+prebend`` (CCBlade's frame has x downwind; ``-prebend`` before T45), so a downwind deflection makes ``precurve`` more positive; ``BlCrvAng`` follows the slope.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t4_shape as S  # noqa: E402


def test_compose_adds_downwind_flap_to_negative_upwind_prebend():
    prebend = np.array([0.0, -1.0, -4.0])
    flap = np.array([0.0, 2.0, 14.0])
    np.testing.assert_allclose(S.compose_shape(prebend, flap), [0.0, 1.0, 10.0])


def test_compose_rejects_shape_mismatch():
    with pytest.raises(ValueError):
        S.compose_shape(np.zeros(3), np.zeros(4))


def test_ccblade_precurve_is_plus_prebend_and_zero_deflection_is_identity():
    prebend = np.array([0.0, -1.0, -4.0])
    np.testing.assert_allclose(S.to_ccblade_precurve(S.compose_shape(prebend, 0 * prebend)), [0.0, -1.0, -4.0])
    # +2 m downwind at the tip: the deformed precurve is -4 + 2 = -2 (less upwind), i.e. precurve + flap
    np.testing.assert_allclose(S.to_ccblade_precurve(S.compose_shape(prebend, np.array([0, 0, 2.0]))), [0.0, -1.0, -2.0])


def test_arc_to_z_straight_and_curved_polyline():
    z = np.array([0.0, 10.0, 20.0])
    np.testing.assert_allclose(S.arc_to_z(np.zeros(3), z, [0.0, 5.0, 20.0]), [0.0, 5.0, 20.0])
    # 3-4-5 first leg: arc 5 -> z 4
    z2 = S.arc_to_z(np.array([0.0, 3.0]), np.array([0.0, 4.0]), [5.0])
    np.testing.assert_allclose(z2, [4.0])


def test_shape_at_reproduces_nodes_and_clamps():
    zn = np.array([0.0, 1.0, 2.0, 3.0])
    v = zn**2
    np.testing.assert_allclose(S.shape_at(zn, v, zn), v)
    np.testing.assert_allclose(S.shape_at(zn, v, [-1.0, 4.0]), [0.0, 9.0])


def test_crv_ang_after_matches_slope_of_a_linear_deflection():
    z = np.linspace(0.0, 100.0, 11)
    ang0 = np.zeros_like(z)
    # deflection 0.1 m per m -> +atan(0.1) on a straight axis
    np.testing.assert_allclose(S.crv_ang_deg_after(ang0, z, 0.1 * z), np.degrees(np.arctan(0.1)) * np.ones_like(z))
    # zero deflection leaves the angle untouched
    ang = np.array([0.9, 0.5, -1.0, -3.0, 2.0, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
    np.testing.assert_allclose(S.crv_ang_deg_after(ang, z, 0 * z), ang)


def test_window_mean_uses_last_window_only():
    t = np.arange(0.0, 10.0, 0.5)
    y = np.where(t > 5.0, 2.0, 1.0)
    mean, std, n = S.window_mean(t, y, 9.5, 4.0)
    assert (mean, std, n) == (2.0, 0.0, 8)
    with pytest.raises(ValueError):
        S.window_mean(t, y, -5.0, 1.0)


def test_shell_profile_goes_through_origin_and_stations():
    z = np.array([35.0, 58.0, 117.0])
    f = np.array([0.5, 3.0, 16.8])
    np.testing.assert_allclose(S.shell_profile(z, f, [0.0, 35.0, 58.0, 117.0]), [0.0, 0.5, 3.0, 16.8])


def test_inextensible_axial_zero_for_no_deflection_and_second_order_for_straight_blade():
    z = np.linspace(0.0, 100.0, 201)
    np.testing.assert_allclose(S.inextensible_axial(z, 0 * z, 0 * z), 0.0, atol=1e-12)
    # straight axis, linear tilt v = m z: z_def = z sqrt(1 - m^2)
    m = 0.1
    u = S.inextensible_axial(z, 0 * z, m * z)
    np.testing.assert_allclose(u[-1], 100.0 * (np.sqrt(1 - m**2) - 1.0), rtol=1e-6)
    # edge deflection shortens the axis too (same law)
    ue = S.inextensible_axial(z, 0 * z, 0 * z, edge=m * z)
    np.testing.assert_allclose(ue, u, atol=1e-12)


def test_inextensible_axial_straightening_of_a_prebent_axis_is_first_order():
    z = np.linspace(0.0, 100.0, 401)
    y0 = -0.05 * z  # constant upwind slope 0.05
    # bending the blade fully downwind by +0.05 z straightens it: z_def = z sqrt(1 + .0025) > z (a lengthening of z)
    u = S.inextensible_axial(z, y0, 0.05 * z)
    np.testing.assert_allclose(u[-1], 100.0 * (np.sqrt(1.0025) - 1.0), rtol=1e-6)
    assert u[-1] > 0.0
