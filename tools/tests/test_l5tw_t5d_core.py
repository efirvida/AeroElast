"""Pure helpers of the L5 two-way T5d diagnosis (tools/l5tw_t5d_core.py): no mesh, no solver."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5d_core as C  # noqa: E402


def test_last_rev_times_is_one_whole_revolution_ending_at_t_end():
    t = C.last_rev_times(60.0, 60.0 / 7.56)
    assert len(t) == 794 and t[-1] == 60.0 and t[0] == pytest.approx(52.07)
    assert np.all(np.diff(t) == pytest.approx(0.01))
    with pytest.raises(ValueError):
        C.last_rev_times(5.0, 7.9)


def test_running_mean_matches_numpy_and_rejects_empty():
    rng = np.random.default_rng(1)
    a = rng.normal(size=(7, 5, 3))
    rm = C.RunningMean()
    for x in a:
        rm.add(x)
    assert np.allclose(rm.mean(), a.mean(0), atol=1e-14)
    with pytest.raises(ValueError):
        C.RunningMean().mean()


def test_ring_groups_split_by_z_and_drop_small_groups():
    z = np.repeat([0.0, 0.5, 1.0], [10, 12, 3])
    z = z + 1e-9 * np.arange(len(z))
    g = C.ring_groups(z, tol=1e-6, min_nodes=8)
    assert [len(i) for _, i in g] == [10, 12]
    assert g[0][0] == pytest.approx(0.0, abs=1e-6) and g[1][0] == pytest.approx(0.5, abs=1e-6)


def _ring(n=40, a=1.0, b=0.3):
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.column_stack([a * np.cos(th) + 0.2, b * np.sin(th) - 0.1, np.full(n, 10.0)])


def test_rigid_section_motion_is_read_exactly_by_axis_displacement_and_rotation():
    X = _ring()
    theta, t = 0.07, np.array([0.4, -1.3])
    c = np.array([0.2, -0.1])
    d = X[:, :2] - c
    u_rot = theta * np.column_stack([-d[:, 1], d[:, 0]])  # rotation about +z through the centroid
    U = np.column_stack([u_rot + t, np.full(len(X), 0.05)])
    U = np.column_stack([U[:, 0], U[:, 1], U[:, 2]])
    assert C.section_rotation_z(X, U) == pytest.approx(theta, abs=1e-12)
    r0 = np.array([0.5, 0.1])  # an axis point off the centroid: displacement = t + theta x (r0 - c)
    expect = t + theta * np.array([-(r0 - c)[1], (r0 - c)[0]])
    assert C.axis_displacement(X, U, r0) == pytest.approx(expect, abs=1e-12)


def test_a_surface_node_displacement_differs_from_the_axis_displacement_by_the_lever_arm():
    X = _ring()
    theta = 0.1
    d = X[:, :2] - np.array([0.2, -0.1])
    U = np.column_stack([theta * np.column_stack([-d[:, 1], d[:, 0]]), np.zeros(len(X))])
    node = int(np.argmax(X[:, 0]))
    ax = C.axis_displacement(X, U, np.array([0.2, -0.1]))
    assert np.allclose(ax, 0.0, atol=1e-12)
    assert abs(U[node, 1]) > 0.05  # a surface node moves by theta x lever although the axis does not


def test_interp_profile_refuses_to_extrapolate_but_extrapolate_to_continues_linearly():
    z = np.array([0.0, 1.0, 2.0])
    v = np.array([0.0, 1.0, 3.0])
    assert C.interp_profile(z, v, 1.5)[0] == pytest.approx(2.0)
    with pytest.raises(ValueError):
        C.interp_profile(z, v, 2.5)
    assert C.extrapolate_to(z, v, 2.5) == pytest.approx(4.0)
    assert C.extrapolate_to(z, v, 0.5) == pytest.approx(0.5)


def test_cone_rotation_matches_the_production_helper_and_roundtrips():
    from aeroelast.core.mesh.cone import cone_rotation as prod  # noqa: PLC0415

    for c in (-4.0, 0.0, 3.0):
        assert np.array_equal(C.cone_rotation(c), prod(c))
    v = np.array([[0.3, 1.0, -0.2]])
    # blade-frame components of a rotor-frame vector, then back with R
    assert C.to_blade_frame_vectors(v, -4.0) @ C.cone_rotation(-4.0).T == pytest.approx(v, abs=1e-14)


def test_blade_normal_load_in_the_rotor_frame_is_pure_normal_in_the_blade_frame():
    a = np.radians(4.0)  # tip upwind: blade normal in the rotor frame = (0, cos a, sin a)? derived from R z = (0, sin c, cos c)
    n_b = C.cone_rotation(-4.0) @ np.array([0.0, 1.0, 0.0])
    f_rotor = 7.0 * n_b
    back = C.to_blade_frame_vectors(f_rotor[None, :], -4.0)[0]
    assert back == pytest.approx([0.0, 7.0, 0.0], abs=1e-12)
    assert np.hypot(n_b[1], n_b[2]) == pytest.approx(1.0) and abs(n_b[2]) == pytest.approx(np.sin(a))


def test_to_blade_frame_points_undoes_cone_mesh_about_the_hub():
    center = np.array([0.0, 0.0, -3.97])
    X = np.array([[0.1, -2.0, 50.0], [0.3, -3.7, 116.0]])
    coned = center + (X - center) @ C.cone_rotation(-4.0).T
    assert C.to_blade_frame_points(coned, -4.0, center) == pytest.approx(X, abs=1e-12)


def test_mesh_to_bd_is_the_twist_p1_map():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import twist_p1 as tp  # noqa: PLC0415

    v = np.array([[1.0, 2.0, 3.0], [-0.5, 0.25, 9.0]])
    assert C.mesh_to_bd(v) == pytest.approx(v @ tp.MESH_TO_BD.T)


def test_cum_from_tip_and_thrust_convention():
    q = np.array([1.0, 2.0, 3.0])
    dr = np.array([1.0, 1.0, 2.0])
    assert C.cum_from_tip(None, q, dr).tolist() == [9.0, 8.0, 6.0]
    # 3 blades, 1000 N/m over 100 m at a 4 deg cone
    assert C.thrust_from_blade_normal(np.full(10, 1000.0), np.full(10, 10.0), -4.0) == pytest.approx(3 * 1e5 * np.cos(np.radians(4.0)))


def test_ad_to_strips_interpolates_and_refuses_extrapolation():
    r_ad = np.array([4.0, 6.0, 8.0])
    (q,) = C.ad_to_strips([5.0, 7.0], r_ad, [0.0, 10.0, 30.0])
    assert q.tolist() == [5.0, 20.0]
    with pytest.raises(ValueError):
        C.ad_to_strips([3.0], r_ad, [0.0, 1.0, 2.0])


def test_telescope_steps_add_up_to_the_gap_and_shares_sum_to_one():
    s = C.telescope(of=15.0, bd_ad=14.6, bd_ours=14.1, sh_ours=13.9, ours=13.8)
    assert s["total"] == pytest.approx(1.2)
    assert s["ref_closure"] + s["load"] + s["structure"] + s["ours_closure"] == pytest.approx(s["total"])
    assert s["load"] == pytest.approx(0.5) and s["structure"] == pytest.approx(0.2)
    assert sum(C.shares(s).values()) == pytest.approx(1.0)
    v = C.telescope_via_shell(of=15.0, bd_ad=14.6, sh_ad=14.0, sh_ours=13.9, ours=13.8)
    assert v["structure"] == pytest.approx(0.6) and v["load"] == pytest.approx(0.1)
    assert v["ref_closure"] + v["structure"] + v["load"] + v["ours_closure"] == pytest.approx(v["total"])


def test_shares_with_zero_total_is_nan_and_definition_shift_sign():
    s = C.telescope(1.0, 1.0, 1.0, 1.0, 1.0)
    assert all(np.isnan(v) for v in C.shares(s).values())
    assert C.definition_shift(13.854, 14.0) == pytest.approx(0.146)
    assert C.pct(105.0, 100.0) == pytest.approx(5.0)
    with pytest.raises(ZeroDivisionError):
        C.pct(1.0, 0.0)


def test_rigid_slab_fit_recovers_translation_rotation_and_axis_point_exactly():
    rng = np.random.default_rng(3)
    X = np.column_stack([rng.uniform(-1, 1, 60), rng.uniform(-0.3, 0.3, 60), 20.0 + rng.uniform(-0.25, 0.25, 60)])
    r0 = np.array([0.1, -0.05, 20.0])
    t_true, w_true = np.array([0.3, -0.7, 0.02]), np.array([0.01, -0.03, 0.04])
    U = t_true + np.cross(w_true, X - r0)
    t, w = C.rigid_slab_fit(X, U, r0)
    assert t == pytest.approx(t_true, abs=1e-12) and w == pytest.approx(w_true, abs=1e-12)
    # a different axis point gives the displacement of THAT point
    r1 = np.array([0.5, 0.2, 20.1])
    t1, _ = C.rigid_slab_fit(X, U, r1)
    assert t1 == pytest.approx(t_true + np.cross(w_true, r1 - r0), abs=1e-12)


def test_rigid_slab_fit_reads_zero_twist_on_a_pure_bending_rotation_of_a_tilted_slab():
    rng = np.random.default_rng(4)
    X = np.column_stack([rng.uniform(-1, 1, 80), rng.uniform(-0.3, 0.3, 80), 30.0 + 0.2 * rng.uniform(-1, 1, 80)])
    r0 = X.mean(0)
    U = np.cross(np.array([0.25, 0.1, 0.0]), X - r0)  # bending rotation about x and y, no twist
    assert C.rigid_slab_fit(X, U, r0)[1][2] == pytest.approx(0.0, abs=1e-12)
    # while the in-plane affine read on the same slab leaks (the reason the common twist read is the 6-parameter fit)
    assert abs(C.section_rotation_z(X, U)) > 1e-3


def test_rigid_slab_fit_refuses_a_degenerate_slab():
    X = np.column_stack([np.linspace(0, 1, 10), np.zeros(10), np.zeros(10)])
    with pytest.raises(ValueError):
        C.rigid_slab_fit(X, np.zeros((10, 3)), X.mean(0))


def test_slab_groups_split_by_floor_and_drop_small_groups():
    z = np.concatenate([np.full(30, 0.2), np.full(30, 0.7), np.full(5, 1.2)])
    g = C.slab_groups(z, 0.5, 24)
    assert [len(i) for _, i in g] == [30, 30] and g[1][0] == pytest.approx(0.7)


def test_rel_dict_and_channel_swap_effects_are_percent_and_percentage_points():
    rigid = {"thrust": 100.0, "torque": 50.0, "power": 10.0}
    flex = {"thrust": 90.0, "torque": 49.0, "power": 9.8, "extra": 1.0}
    d = C.rel_dict(flex, rigid)
    assert d == pytest.approx({"thrust": -10.0, "torque": -2.0, "power": -2.0})
    sw = C.channel_swap_effects(d, {"twist": {"thrust": -9.0, "torque": -1.0, "power": -1.0}})
    assert sw["twist"] == pytest.approx({"thrust": 1.0, "torque": 1.0, "power": 1.0})


def test_chain_split_steps_add_to_the_total_and_names_must_match():
    s = C.chain_split(["ref", "load", "nonlin", "structure", "cone", "closure"], [15.0, 14.7, 15.5, 15.7, 14.2, 13.9, 13.8])
    assert s["total"] == pytest.approx(1.2)
    assert sum(v for k, v in s.items() if k != "total") == pytest.approx(s["total"])
    assert s["load"] == pytest.approx(-0.8) and s["cone"] == pytest.approx(0.3)
    with pytest.raises(ValueError):
        C.chain_split(["a"], [1.0, 2.0, 3.0])
