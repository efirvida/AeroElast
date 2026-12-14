"""L5 two-way T42: pure helpers of ``tools/l5tw_t42_sweep_sign.py`` (sweep-sign criterion, frame mirror, lever, verdict)."""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t42_sweep_sign as K  # noqa: E402

OMEGA = 7.56 * 2.0 * math.pi / 60.0  # rad/s


def test_axial_velocity_from_sweep_matches_the_closed_form():
    # y = -1.4 m (toward the LE), blade leaning downwind by 11 deg (c_u = -11 deg)
    dvx = K.axial_velocity_from_sweep(OMEGA, -1.4, math.radians(-11.0))
    assert dvx == pytest.approx(-OMEGA * (-1.4) * math.sin(math.radians(-11.0)))
    assert dvx < 0.0


def test_axial_velocity_zero_without_sweep_or_cone():
    assert K.axial_velocity_from_sweep(OMEGA, 0.0, 0.3) == 0.0
    assert K.axial_velocity_from_sweep(OMEGA, 2.0, 0.0) == 0.0


def test_axial_velocity_is_odd_in_y_and_in_cone():
    a = K.axial_velocity_from_sweep(OMEGA, 1.0, 0.2)
    assert K.axial_velocity_from_sweep(OMEGA, -1.0, 0.2) == pytest.approx(-a)
    assert K.axial_velocity_from_sweep(OMEGA, 1.0, -0.2) == pytest.approx(-a)
    assert K.axial_velocity_from_sweep(OMEGA, -1.0, -0.2) == pytest.approx(a)


def test_aoa_change_deg_small_signal_formula():
    vx, vy = 10.0, 90.0
    d = K.aoa_change_deg(0.2, vx, vy)
    assert d == pytest.approx(math.degrees(vy * 0.2 / (vx**2 + vy**2)))
    assert K.aoa_change_deg(-0.2, vx, vy) == pytest.approx(-d)


def test_aoa_change_deg_rejects_zero_relative_speed():
    with pytest.raises(ValueError):
        K.aoa_change_deg(0.1, 0.0, 0.0)


def test_expected_aoa_sign_per_side_and_cone():
    deformed = math.radians(-11.0)  # leans downwind
    rigid = math.radians(+5.0)  # leans upwind
    assert K.expected_aoa_sign(-1.4, deformed) == -1  # LE displacement, deformed blade: AoA down (the physical sign of AeroDyn's flexible run)
    assert K.expected_aoa_sign(+1.4, deformed) == +1
    assert K.expected_aoa_sign(-1.4, rigid) == +1  # same displacement on the upwind-leaning rigid blade: AoA up
    assert K.expected_aoa_sign(0.0, deformed) == 0
    assert K.expected_aoa_sign(1.0, 0.0) == 0


def test_physical_frame_flips_every_x_quantity_and_is_an_involution():
    pc, tl, pcv = K.physical_frame(-4.0, -6.0, np.array([0.0, 1.0, 4.0]))
    assert pc == 4.0 and tl == 6.0
    assert np.array_equal(pcv, np.array([-0.0, -1.0, -4.0]))
    pc2, tl2, pcv2 = K.physical_frame(pc, tl, pcv)
    assert (pc2, tl2) == (-4.0, -6.0)
    assert np.array_equal(pcv2, np.array([0.0, 1.0, 4.0]))


def test_physical_frame_does_not_mutate_its_input():
    a = np.array([1.0, 2.0])
    K.physical_frame(1.0, 1.0, a)
    assert np.array_equal(a, np.array([1.0, 2.0]))


def test_presweep_multiplier_follows_the_cone_orientation():
    # CCBlade: precone > 0 = tip upwind.  The deck / production value -4 deg is an upwind rotor given with the OpenFAST sign.
    assert K.presweep_multiplier(passed_precone_deg=-4.0, upwind_precone_deg=+4.0) == -1
    assert K.presweep_multiplier(passed_precone_deg=+4.0, upwind_precone_deg=+4.0) == +1
    with pytest.raises(ValueError):
        K.presweep_multiplier(0.0, 4.0)
    with pytest.raises(ValueError):
        K.presweep_multiplier(4.0, 0.0)


def test_sweep_lever_torque_sign_and_linearity():
    Np = np.array([1000.0, 2000.0])
    ds = np.array([10.0, 10.0])
    y = np.array([-1.0, -1.4])
    deformed = np.radians([-8.0, -11.0])
    q = K.sweep_lever_torque(Np, y, deformed, ds, n_blades=3)
    expect = 3 * float(np.sum(ds * Np * y * np.sin(deformed)))
    assert q == pytest.approx(expect) and q > 0.0
    assert K.sweep_lever_torque(Np, -y, deformed, ds, 3) == pytest.approx(-q)  # flips with the displacement side
    assert K.sweep_lever_torque(Np, y, -deformed, ds, 3) == pytest.approx(-q)  # and with the cone side (the frame)
    assert K.sweep_lever_torque(2 * Np, y, deformed, ds, 3) == pytest.approx(2 * q)


def test_sweep_lever_torque_rejects_mismatched_shapes():
    with pytest.raises(ValueError):
        K.sweep_lever_torque(np.ones(3), np.ones(2), np.ones(3), np.ones(3), 3)


def test_classify_sign_same_inverted_and_other():
    assert K.classify_sign(-0.0891, -0.0891) == "same"
    assert K.classify_sign(0.0897, -0.0891) == "inverted"
    assert K.classify_sign(0.0, -0.0891) == "other"
    assert K.classify_sign(-0.02, -0.0891) == "other"  # right sign, wrong size: not a match
    assert K.classify_sign(0.3, -0.0891) == "other"  # wrong sign, wrong size


def test_classify_sign_rejects_zero_reference():
    with pytest.raises(ValueError):
        K.classify_sign(0.1, 0.0)


def test_pp_of_is_percent_points_of_the_reference():
    assert K.pp_of(0.66, 100.0) == pytest.approx(0.66)
    assert K.pp_of(131.8e3, 20.0e6) == pytest.approx(0.659)
    with pytest.raises(ValueError):
        K.pp_of(1.0, 0.0)
