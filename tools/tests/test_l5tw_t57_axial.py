"""L5 two-way T57-axial: pure helpers of ``tools/l5tw_t57_axial.py`` (rotor thrust / torque gate, the pre-set reading of the axial root resultant, the load-normal angles and the flap-plane rotation)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t57_axial as K  # noqa: E402

CENTER = (0.0, 0.0, -3.97)


def test_rotor_thrust_is_the_force_along_the_rotation_axis_and_torque_the_moment_about_it_through_the_hub():
    X = np.array([[0.0, 0.0, 10.0], [0.0, 0.0, 16.03]])
    F = np.array([[0.0, 100.0, 0.0], [50.0, 0.0, 0.0]])
    thrust, torque = K.rotor_thrust_torque(X, F, CENTER)
    assert thrust == pytest.approx(100.0, abs=1e-12)
    # second node: lever arm (0, 0, 20) about the hub centre, force 50 along +x: (r x F)_y = z F_x = 1000
    assert torque == pytest.approx(1000.0, abs=1e-9)


def test_rotor_thrust_torque_flip_sign_with_the_forces_and_do_not_depend_on_the_rotation_about_the_axis():
    rng = np.random.default_rng(3)
    X = rng.normal(size=(20, 3)) * 5.0 + np.array([0.0, 0.0, 30.0])
    F = rng.normal(size=(20, 3)) * 100.0
    t0, q0 = K.rotor_thrust_torque(X, F, CENTER)
    t1, q1 = K.rotor_thrust_torque(X, -F, CENTER)
    assert (t1, q1) == pytest.approx((-t0, -q0), abs=1e-9)
    a = 0.7  # rotation about the y axis of both positions about the centre and forces
    R = np.array([[np.cos(a), 0.0, np.sin(a)], [0.0, 1.0, 0.0], [-np.sin(a), 0.0, np.cos(a)]])
    c = np.array(CENTER)
    t2, q2 = K.rotor_thrust_torque((X - c) @ R.T + c, F @ R.T, CENTER)
    assert (t2, q2) == pytest.approx((t0, q0), rel=1e-12)


@pytest.mark.parametrize(
    "fz_kn, expected",
    [
        (35.6, "confirmed"), (20.7, "confirmed"), (50.5, "confirmed"), (20.5, "finding"), (50.7, "finding"),
        (-83.6, "refuted"), (-68.7, "refuted"), (-98.5, "refuted"), (-68.5, "finding"), (-98.7, "finding"),
        (-20.0, "finding"), (0.0, "finding"), (120.0, "finding"),
    ],
)
def test_axial_reading_bands_are_15_kN_around_the_static_cross_application_and_around_openfast(fz_kn, expected):
    assert K.axial_reading(fz_kn * 1e3) == expected


def test_axial_reading_takes_the_two_reference_values_from_the_caller():
    assert K.axial_reading(10e3, of_N=-83.6e3, static_N=0.0, band_N=15e3) == "confirmed"
    assert K.axial_reading(-60e3, of_N=-83.6e3, static_N=35.6e3, band_N=30e3) == "refuted"


def test_relative_difference_is_signed_and_against_the_second_argument():
    assert K.rel_diff(101.0, 100.0) == pytest.approx(0.01)
    assert K.rel_diff(99.0, 100.0) == pytest.approx(-0.01)


def test_gate_passes_only_inside_the_tolerance_and_for_a_positive_value():
    assert K.within_rel(100.4, 100.0, 0.005)
    assert not K.within_rel(100.6, 100.0, 0.005)
    assert not K.within_rel(-100.0, 100.0, 0.005)  # a sign flip never passes, whatever the magnitude


def test_load_angle_is_zero_for_a_flap_normal_force_and_positive_when_the_axial_component_points_to_the_root():
    assert K.load_angle(10.0, 0.0) == pytest.approx(0.0, abs=1e-15)
    a = np.radians(3.0)
    assert K.load_angle(np.cos(a), -np.sin(a)) == pytest.approx(a, abs=1e-14)  # axial toward the root (negative z)
    assert K.load_angle(np.cos(a), np.sin(a)) == pytest.approx(-a, abs=1e-14)  # axial toward the tip


def _prebent(slope):
    z_kp = np.linspace(0.0, 117.0, 50)
    return z_kp, slope * z_kp


def test_slab_angles_of_a_straight_blade_are_the_slope_of_the_flap_displacement_only():
    z_kp, kp_x = _prebent(0.0)
    z = np.linspace(0.5, 116.5, 40)
    flap = 0.1 * z
    out = K.slab_angles(z, np.full_like(z, 1.0), np.zeros_like(z), z, flap, z_kp, kp_x)
    assert out["a"] == pytest.approx(0.0, abs=1e-14)
    assert out["alpha"] == pytest.approx(0.0, abs=1e-14)
    assert out["beta"] == pytest.approx(np.arctan(0.1), abs=1e-12)
    assert out["theta"] == pytest.approx(np.arctan(0.1), abs=1e-12)


def test_slab_angles_of_a_prebent_undeformed_blade_have_load_normal_equal_to_the_undeformed_normal_and_zero_theta():
    z_kp, kp_x = _prebent(0.05)
    z = np.linspace(0.5, 116.5, 40)
    a = np.arctan(0.05)
    fx, fz = 1000.0 * np.cos(a) * np.ones_like(z), -1000.0 * np.sin(a) * np.ones_like(z)
    out = K.slab_angles(z, fx, fz, z, np.zeros_like(z), z_kp, kp_x)
    assert out["a"] == pytest.approx(a, abs=1e-12)
    assert out["alpha"] == pytest.approx(a, abs=1e-12)
    assert out["beta"] == pytest.approx(a, abs=1e-12)
    assert out["theta"] == pytest.approx(0.0, abs=1e-12)


def test_load_normal_angle_gate_reports_max_and_mean_over_the_strong_slabs_only():
    alpha = np.radians(np.array([1.0, 1.1, 1.0, 5.0]))
    a = np.radians(np.array([1.0, 1.0, 1.0, 1.0]))
    fx = np.array([100.0, 100.0, 100.0, 1.0])  # the last slab is below 5 % of the largest: not judged
    g = K.angle_gate(alpha, a, fx, frac=0.05, max_deg=0.5, mean_deg=0.1)
    assert g["n_judged"] == 3
    assert g["max_deg"] == pytest.approx(0.1, abs=1e-12)
    assert g["mean_deg"] == pytest.approx(0.1 / 3.0, abs=1e-12)
    assert g["pass"] is True
    bad = K.angle_gate(alpha + np.radians(0.6), a, fx, frac=0.05, max_deg=0.5, mean_deg=0.1)
    assert bad["pass"] is False


def test_rotate_flap_rows_turns_flap_and_axial_about_the_edge_axis_and_matches_the_t52_node_rotation():
    import l5tw_t52_static as S52

    rng = np.random.default_rng(5)
    f_bd = rng.normal(size=(12, 3)) * 1e3
    th = np.radians(rng.uniform(-8.0, 8.0, size=12))
    got = K.rotate_flap_rows(f_bd, th)
    # T52's helper works on blade-frame MESH components (bd = (y, -x, z), so mesh = bd @ MESH_TO_BD) and returns mesh components
    ref = S52.rotate_flap_plane(f_bd @ S52.MESH_TO_BD, th)
    ref_bd = np.column_stack([ref[:, 1], -ref[:, 0], ref[:, 2]])
    assert got == pytest.approx(ref_bd, abs=1e-9)
    assert got[:, 1] == pytest.approx(f_bd[:, 1], abs=0.0)  # edge untouched
    assert np.linalg.norm(got, axis=1) == pytest.approx(np.linalg.norm(f_bd, axis=1), rel=1e-13)
    # a pure normal force turned by theta gains an axial component -F sin(theta), toward the root for theta > 0
    one = K.rotate_flap_rows(np.array([[1000.0, 0.0, 0.0]]), np.array([np.radians(5.0)]))
    assert one[0, 2] == pytest.approx(-1000.0 * np.sin(np.radians(5.0)), abs=1e-9)


def test_pick_nearest_returns_the_index_of_the_closest_slab_for_each_target():
    z = np.arange(0.25, 117.0, 0.5)
    idx = K.pick_nearest(z, (5.0, 58.0, 116.0))
    assert len(idx) == 3
    assert all(abs(z[i] - t) <= 0.25 + 1e-12 for i, t in zip(idx, (5.0, 58.0, 116.0)))


def test_nearest_station_values_assigns_each_slab_the_value_of_the_closest_station():
    z_st = np.array([0.0, 2.0, 4.0, 6.0])
    v_st = np.array([10.0, 20.0, 30.0, 40.0])
    out = K.nearest_station_values(np.array([-0.1, 0.9, 1.1, 2.9, 3.1, 5.4, 9.0]), z_st, v_st)
    assert out.tolist() == [10.0, 10.0, 20.0, 20.0, 30.0, 40.0, 40.0]


def test_amended_gate_uses_the_piecewise_constant_strip_angle_as_reference():
    z_st = np.array([1.0, 3.0, 5.0])
    a_st = np.radians([1.0, 2.0, 3.0])
    z = np.array([0.5, 1.4, 2.6, 3.4, 4.6, 5.5])
    a = K.nearest_station_values(z, z_st, a_st)
    alpha = a + np.radians(0.02)  # the load follows the strip normal
    fx = np.full(6, 1000.0)
    assert K.angle_gate(alpha, a, fx)["pass"] is True
    smooth = np.interp(z, z_st, a_st)  # the smooth reference of the pre-set G3 differs from the strip normal by up to a degree here
    assert K.angle_gate(alpha, smooth, fx, max_deg=0.4)["pass"] is False


def test_axial_from_normal_angle_is_minus_the_flap_force_times_the_tangent_of_the_angle_summed_over_slabs():
    fx = np.array([1000.0, 2000.0, 500.0])
    ang = np.radians([0.0, 3.0, -2.0])
    want = -(2000.0 * np.tan(np.radians(3.0)) + 500.0 * np.tan(np.radians(-2.0)))
    assert K.axial_from_normal_angle(fx, ang) == pytest.approx(want, abs=1e-9)
    # a force perpendicular to the normal (n = (cos a, -sin a)) with flap component fx has axial -fx tan(a): the sum reproduces F sin(a) for a single slab
    a = np.radians(4.0)
    assert K.axial_from_normal_angle(np.array([1000.0 * np.cos(a)]), np.array([a])) == pytest.approx(-1000.0 * np.sin(a), abs=1e-9)
