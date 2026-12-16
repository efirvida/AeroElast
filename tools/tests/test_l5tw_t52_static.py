"""L5 two-way T52 follow-up: pure helpers of ``tools/l5tw_t52_static.py`` (consistent lumping, root-reaction closure, the pre-set readings of H1 / H2 / H3)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t52_static as K  # noqa: E402

ORDER = 10
KP = np.column_stack([np.zeros(50), np.zeros(50), np.linspace(0.0, 117.0, 50)])  # straight blade along z


def _gll():
    import l7c_cone_beamdyn as L

    return L.gll_eta(ORDER)


def test_lagrange_weights_are_a_partition_of_unity_that_reproduces_linear_functions_and_the_nodes():
    eta = _gll()
    for e in (0.0, 0.0123, 0.37, 0.5, 0.91, 1.0):
        w = K.lagrange_weights(eta, e)
        assert w.sum() == pytest.approx(1.0, abs=1e-12)
        assert w @ eta == pytest.approx(e, abs=1e-12)
    assert K.lagrange_weights(eta, eta[4]) == pytest.approx(np.eye(len(eta))[4], abs=1e-12)


def test_consistent_rows_conserve_force_and_moment_about_the_root_and_land_on_the_nodes():
    eta = _gll()
    rows = np.array([[0.30, 100.0, -20.0, 5.0, 1.0, 2.0, 3.0], [0.74, -40.0, 60.0, 0.0, 0.0, -5.0, 0.5]])
    out = K.consistent_rows(rows, KP, ORDER)
    assert np.all(np.isin(np.round(out[:, 0], 12), np.round(eta, 12)))
    assert out[:, 1:4].sum(0) == pytest.approx(rows[:, 1:4].sum(0), abs=1e-9)
    z = lambda e: 117.0 * e  # noqa: E731  straight blade: position = eta * 117 along z
    def moment(r):
        pos = np.column_stack([np.zeros(len(r)), np.zeros(len(r)), z(r[:, 0])])
        return (np.cross(pos, r[:, 1:4]) + r[:, 4:7]).sum(0)
    assert moment(out) == pytest.approx(moment(rows), abs=1e-6)


def test_consistent_rows_differ_from_nearest_node_lumping_for_a_row_between_nodes():
    import l7c_cone_beamdyn as L

    rows = np.array([[0.30, 100.0, 0.0, 0.0, 0.0, 0.0, 0.0]])
    near = L.snap_rows_to_nodes(rows, KP, ORDER)
    cons = K.consistent_rows(rows, KP, ORDER)
    assert len(near) == 1 and len(cons) > 1  # nearest puts all on one node, consistent spreads over the element


def test_root_closure_uses_a_floor_of_one_percent_of_the_vector_norm_for_small_components():
    of = {"Fxr": 100.0, "Fyr": 1000.0, "Fzr": 1.0, "Mxr": 6.0, "Myr": 54.0, "Mzr": 0.01}
    bd = {"Fxr": 100.0, "Fyr": 1010.0, "Fzr": 2.0, "Mxr": 5.9, "Myr": 54.0, "Mzr": 0.02}
    d = K.root_closure(of, bd)
    assert d["Fyr"] == pytest.approx(0.01)  # (1010 - 1000) / 1000
    assert d["Fzr"] == pytest.approx(1.0 / (0.01 * np.linalg.norm([100.0, 1000.0, 1.0])))  # floor, not 100 %
    assert d["Mxr"] == pytest.approx(-0.1 / 6.0)
    assert d["Mzr"] == pytest.approx(0.01 / (0.01 * np.linalg.norm([6.0, 54.0, 0.01])))


def test_root_reading_names_force_or_moment_failures():
    ok = {k: 0.001 for k in ("Fxr", "Fyr", "Fzr", "Mxr", "Myr", "Mzr")}
    assert K.root_reading(ok).startswith("closed")
    assert K.root_reading({**ok, "Fyr": 0.012}).startswith("force magnitude differs")
    assert K.root_reading({**ok, "Mxr": -0.018}).startswith("moment only differs")
    assert K.root_reading({**ok, "Mxr": -0.007}).startswith("inconclusive")


def test_h1_bound_excludes_h1_when_even_the_complete_absence_of_rotation_is_smaller_than_the_term():
    assert K.h1_bound(E_rot=-0.02, t3=0.0632).startswith("excluded")
    assert K.h1_bound(E_rot=0.10, t3=0.0632).startswith("not excluded")


def test_term_reading_closes_inside_one_percent_of_q0_and_is_null_when_unchanged():
    q0 = 1.5602
    assert K.term_reading(before=0.0632, after=0.0100, q0=q0).startswith("closes")
    assert K.term_reading(before=0.0632, after=0.0630, q0=q0).startswith("null")
    assert K.term_reading(before=0.0632, after=0.0400, q0=q0).startswith("partial")


def test_row_resultants_force_and_root_moment_of_point_loads_on_a_straight_blade():
    rows = np.array([[0.5, 10.0, 0.0, 0.0, 0.0, 0.0, 0.0], [1.0, 0.0, 20.0, 0.0, 1.0, 2.0, 3.0]])
    F, M = K.row_resultants(rows, KP)
    assert F == pytest.approx([10.0, 20.0, 0.0])
    # positions (0, 0, 58.5) and (0, 0, 117): r x F = (0, 58.5*10, 0) + (-117*20, 0, 0); plus the couples (1, 2, 3)
    assert M == pytest.approx([-117.0 * 20.0 + 1.0, 58.5 * 10.0 + 2.0, 3.0], abs=1e-6)


def test_steadiness_and_identity_gates():
    assert K.within(1.0, 1.00005, 1e-4) and not K.within(1.0, 1.0002, 1e-4)
    assert K.peak_to_peak([1.0, 1.00005, 0.99998]) == pytest.approx(7e-5)


PRIMARY = '''"RootFxr, RootFyr, RootFzr"
"RootMxr, RootMyr, RootMzr"
"TipTDxr, TipTDyr, TipTDzr"
"TipRDxr, TipRDyr, TipRDzr"
END of input file
'''


def test_root_applied_channels_are_added_once_after_the_tip_rotation_channels():
    out = K.add_root_applied_channels(PRIMARY)
    assert '"RootAppliedFxr, RootAppliedFyr, RootAppliedFzr"' in out and '"RootAppliedMxr, RootAppliedMyr, RootAppliedMzr"' in out
    assert out.index("TipRDxr") < out.index("RootAppliedFxr") < out.index("END of input file")
    assert K.add_root_applied_channels(out) == out  # idempotent
    with pytest.raises(ValueError, match="TipRDxr"):
        K.add_root_applied_channels("nothing here")


def test_inertial_part_is_the_root_reaction_minus_the_applied_force_per_component():
    root = {"Fxr": 100.0, "Fyr": -50.0, "Fzr": 1000.0}
    applied = {"Fxr": 90.0, "Fyr": -60.0, "Fzr": 20.0}
    assert K.inertial_part(root, applied) == {"Fxr": 10.0, "Fyr": 10.0, "Fzr": 980.0}


def test_inertial_closure_reading_thresholds_one_and_three_percent():
    of = {"Fxr": 10.0, "Fyr": 10.0, "Fzr": 980.0}
    assert K.inertial_reading(K.inertial_closure(of, {**of, "Fzr": 985.0})).startswith("same")  # 0.5 %
    assert K.inertial_reading(K.inertial_closure(of, {**of, "Fzr": 1030.0})).startswith("differs")  # 5 %
    assert K.inertial_reading(K.inertial_closure(of, {**of, "Fzr": 1000.0})).startswith("inconclusive")  # 2 %


def test_axial_scaling_touches_only_the_force_z_column():
    rows = np.array([[0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]])
    out = K.scale_axial(rows, -2.0)
    assert out[0].tolist() == [0.5, 1.0, 2.0, -6.0, 4.0, 5.0, 6.0]
    assert rows[0, 3] == 3.0  # input untouched
    assert K.scale_axial(rows, 0.0)[0, 3] == 0.0


def test_rotation_vectors_of_a_bent_straight_blade_are_the_bend_angle_about_the_edge_axis():
    z = np.linspace(0.0, 100.0, 21)
    p0 = np.column_stack([np.zeros(21), np.zeros(21), z])
    th = np.radians(10.0)
    p = np.column_stack([np.sin(th) * z, np.zeros(21), np.cos(th) * z])  # the whole blade rotated by +theta about y
    w = K.rotation_vectors(p0, p)
    assert w[5] == pytest.approx([0.0, th, 0.0], abs=1e-9)


def test_follow_rows_turns_a_flap_force_into_an_axial_component_minus_f_sin_theta():
    th = np.radians(10.0)
    eta = np.array([0.0, 0.5, 1.0])
    w = np.tile([0.0, th, 0.0], (3, 1))
    rows = np.array([[0.5, 100.0, 0.0, 0.0, 0.0, 7.0, 0.0]])
    out = K.follow_rows(rows, eta, w)
    assert out[0, 1:4] == pytest.approx([100.0 * np.cos(th), 0.0, -100.0 * np.sin(th)])
    assert out[0, 4:7] == pytest.approx([0.0, 7.0, 0.0])  # a couple about the rotation axis is unchanged
    assert np.linalg.norm(out[0, 1:4]) == pytest.approx(100.0)


def test_follow_rows_with_zero_rotation_is_the_identity_and_leaves_eta():
    rows = np.array([[0.3, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0], [0.9, -1.0, 0.0, 2.0, 0.0, 1.0, 0.0]])
    out = K.follow_rows(rows, np.array([0.0, 1.0]), np.zeros((2, 3)))
    assert out == pytest.approx(rows)


def test_flap_slope_is_the_change_of_the_tangent_angle_from_the_prebend_slope():
    z = np.linspace(0.0, 100.0, 21)
    kp_x = 0.02 * z  # prebend slope 0.02
    d = 0.10 * z  # elastic displacement slope 0.10
    th = K.flap_slope(z, d, z, kp_x)
    assert th == pytest.approx(np.full(21, np.arctan(0.12) - np.arctan(0.02)), abs=1e-12)
    assert K.flap_slope(z, np.zeros(21), z, kp_x) == pytest.approx(np.zeros(21), abs=1e-15)


def test_flap_rotvecs_are_about_the_edge_axis_only():
    w = K.flap_rotvecs(np.array([0.1, -0.2]))
    assert w.tolist() == [[0.0, 0.1, 0.0], [0.0, -0.2, 0.0]]


def test_rotate_flap_plane_turns_flap_into_axial_and_leaves_edge_force_and_resultant_norm():
    th = np.radians(10.0)
    f = np.array([[0.0, 100.0, 0.0], [-30.0, 0.0, 0.0]])  # mesh: y = BD flap, -x = BD edge
    out = K.rotate_flap_plane(f, np.full(2, th))
    assert out[0] == pytest.approx([0.0, 100.0 * np.cos(th), -100.0 * np.sin(th)])  # flap force: z' = -F sin(theta)
    assert out[1] == pytest.approx(f[1])  # a pure edge force is unchanged
    assert np.linalg.norm(out[0]) == pytest.approx(100.0)
