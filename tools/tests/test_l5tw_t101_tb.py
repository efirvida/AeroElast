"""L5 two-way T101b: the pure parts and the operator composition of ``tools/l5tw_t101_tb.py`` (pre-set ``logs/l5_twoway/t101/README_b.md``)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t98_core as C98  # noqa: E402
import l5tw_t100_core as C100  # noqa: E402
import l5tw_t101_tb as TB  # noqa: E402


# ---------------------------------------------------------------------------------------------------------------- pure helpers
def test_z_of_reading_radii_is_the_station_height():
    assert TB.z_of(0.8) == pytest.approx(0.8 * 120.97 - 3.97)
    assert TB.z_of(0.95) == pytest.approx(110.9515)


def test_usable_needs_the_load_six_metres_above_the_upper_reading_radius():
    assert TB.usable(z_ring=108.0, z_hi=TB.z_of(0.8)) is True  # 15.2 m
    assert TB.usable(z_ring=113.0, z_hi=TB.z_of(0.9)) is True  # 8.1 m
    assert TB.usable(z_ring=108.0, z_hi=TB.z_of(0.9)) is False  # 3.1 m
    assert TB.usable(z_ring=113.0, z_hi=TB.z_of(0.95)) is False  # 2.1 m
    assert TB.usable(z_ring=110.0, z_hi=104.0) is True  # exactly 6 m counts


def test_offsets_are_zero_position_differences_with_the_geometry_cancelling_in_de():
    p = np.array([-0.3, -0.2, -0.1, 0.0, 0.1, 0.2])
    # twist accumulated between the two readings is slope (p - p0) for each model
    def seg_lines(p0, slope):
        return np.zeros_like(p), slope * (p - p0)

    sh = seg_lines(-0.05, 12.0)
    bd = seg_lines(-0.14, 10.0)
    nk = seg_lines(-0.02, 8.0)
    r = TB.segment_offsets_tb(p, sh, bd, nk)
    assert r["p0_shell"] == pytest.approx(-0.05) and r["p0_bd"] == pytest.approx(-0.14) and r["p0_noK"] == pytest.approx(-0.02)
    assert r["e_bd"] == pytest.approx(-0.12) and r["e_shell"] == pytest.approx(-0.03)
    assert r["De"] == pytest.approx(0.09)  # p0_shell - p0_bd, independent of the geometry baseline p0_noK
    assert r["De"] == pytest.approx(r["e_shell"] - r["e_bd"])


def test_lever_line_through_levels_and_single_level_flag():
    L = TB.lever_line([13.3, 21.3, 26.3], [0.035, 0.0422, 0.0467])
    assert L["n"] == 3 and L["slope"] > 0 and L["value_at"](21.3) == pytest.approx(0.0422, abs=2e-3)
    one = TB.lever_line([14.2], [0.016])
    assert one["n"] == 1 and one["slope"] is None and one["value_at"](10.0) == pytest.approx(0.016)  # a single level is reported as it is, flagged by n == 1


def test_effective_lever_of_transverse_forces_outboard_of_a_height():
    z = np.array([10.0, 20.0, 3.0])
    F = np.array([[1.0, 0.0], [1.0, 0.0], [5.0, 0.0]])  # the load at z = 3 is inboard of z = 5 and does not count
    assert TB.effective_lever(z, F, 5.0) == pytest.approx((5.0 + 15.0) / 2.0)
    Fv = np.array([[1.0, 0.0], [0.0, 1.0]])  # moment vector magnitude over force vector magnitude
    assert TB.effective_lever(np.array([10.0, 20.0]), Fv, 0.0) == pytest.approx(np.hypot(10.0, 20.0) / np.hypot(1.0, 1.0))


def test_twist_increment_conversion_matches_the_sign_convention_checked_on_t100():
    # T100 at 0.5-0.6 R: De +0.0795, e_BD -0.0849 -> ratio 0.936; a beam effect increment of -0.1602 deg -> +0.150 deg
    assert TB.twist_increment(0.0795, -0.0849, -0.1602) == pytest.approx(0.0795 / 0.0849 * 0.1602)
    with pytest.raises(ValueError):
        TB.twist_increment(0.01, 0.0, -0.1)


def test_outcome_o1_when_both_conversions_reproduce_their_increments():
    r = TB.outcome(pred_keff=0.100, pred_k=0.080, stored_inc=0.0947, pre_inc=0.024, tol=0.03)
    assert r["class"] == "O1"  # |0.100 - 0.0947| ok; |0.080 - (0.0947 - 0.024)| = 0.0093 ok


def test_outcome_o2_when_only_the_preload_on_conversion_reproduces_the_increment():
    r = TB.outcome(pred_keff=0.095, pred_k=0.020, stored_inc=0.0947, pre_inc=0.024, tol=0.03)
    assert r["class"] == "O2"  # the K conversion misses 0.0507 against 0.0707


def test_outcome_o3_when_the_preload_on_conversion_misses():
    r = TB.outcome(pred_keff=0.020, pred_k=0.010, stored_inc=0.0947, pre_inc=0.024, tol=0.03)
    assert r["class"] == "O3" and r["miss_keff"] == pytest.approx(0.020 - 0.0947)


def test_remainder_and_pair_attribution_follow_the_readme_rule():
    u = TB.remainder(p_rest=0.496, attributed_increments=[0.071])
    assert u == pytest.approx(0.425)
    assert TB.pair_attributed(u, eps=0.1288) is False
    assert TB.pair_attributed(0.1288, eps=0.1288) is True  # <= eps
    assert TB.pair_attributed(-0.13, eps=0.1288) is False


def test_within_is_a_closed_tolerance():
    assert TB.within(1.0, 1.03, 0.03) and not TB.within(1.0, 1.0301, 0.03)


# ---------------------------------------------------------------------------------------------------------------- the composed operator
@pytest.fixture(scope="module")
def prism():
    corners = np.array([[-0.5, -0.3], [0.5, -0.3], [0.5, 0.3], [-0.5, 0.3]])
    pr = C100.thin_wall_prism(corners, thickness=[0.01] * 4, n_per_wall=3, length=6.0, n_z=12, E=70.0e9, nu=0.3)
    n = pr["K"].shape[0]
    free = np.ones(n, bool)
    for i in pr["rings"][0]:
        free[6 * i:6 * i + 6] = False
    return pr, free


def _solve(pr, free, groups, loaded, force):
    X, K = pr["X"], pr["K"]
    op = TB.compose_operator(X, K, free, pr["rings"][loaded], groups, span_dir=(0.0, 0.0, 1.0))
    solver = C100.scipy_solver(op["KB"], op["free_B"])
    f = np.zeros(K.shape[0])
    m = pr["rings"][loaded][0]
    F, M = C100.wrench_at_master(force, X[m] + np.array([0.0, 0.0, 0.0]), X[m])
    f[6 * m:6 * m + 3], f[6 * m + 3:6 * m + 6] = F, M
    u = op["T"] @ solver(op["T"].T @ f)
    return op, u


def test_without_ring_groups_the_composition_is_the_t100_rigid_load_ring_only(prism):
    pr, free = prism
    op, u = _solve(pr, free, [], 9, np.array([0.0, 1.0e4, 0.0]))
    T0, active0 = C100.rigid_body_transform(pr["X"], pr["rings"][9], 0, pr["K"].shape[0])
    KB0, _f0, free0 = C98.reduce_system(pr["K"], np.zeros(pr["K"].shape[0]), T0, active0, free)
    s0 = C100.scipy_solver(KB0, free0)
    f = np.zeros(pr["K"].shape[0])
    m = pr["rings"][9][0]
    f[6 * m + 1] = 1.0e4
    u0 = T0 @ s0(T0.T @ f)
    assert np.abs(u - u0).max() <= 1e-12 * max(1.0, np.abs(u0).max())
    assert op["n_groups"] == 0 and op["n_dropped"] == 0


def test_loaded_ring_is_one_rigid_body_and_kept_groups_are_rigid_in_plane(prism):
    pr, free = prism
    groups = [np.asarray(g) for g in pr["rings"][1:]]
    op, u = _solve(pr, free, groups, 9, np.array([0.0, 1.0e4, 0.0]))
    X = pr["X"]
    U = np.column_stack([u[0::6], u[1::6], u[2::6]])
    th = np.column_stack([u[3::6], u[4::6], u[5::6]])
    ring = pr["rings"][9]
    d = X[ring] - X[ring[0]]
    rigid = U[ring[0]] + np.cross(th[ring[0]], d)
    assert np.abs(U[ring] - rigid).max() <= 1e-12 * max(1.0, np.abs(U).max())
    assert np.abs(th[ring] - th[ring[0]]).max() <= 1e-12
    for j in (2, 5, 7, 11):
        dist = C98.ring_distortion_deg(X[pr["rings"][j]], U[pr["rings"][j]], (0.0, 0.0, 1.0))
        assert dist["deg"] <= 1e-6
    assert np.abs(U).max() > 0.0


def test_groups_touching_the_loaded_ring_are_dropped_and_counted(prism):
    pr, free = prism
    shared = np.concatenate([pr["rings"][8], pr["rings"][9][:2]])  # a neighbouring station that names two nodes of the loaded ring
    groups = [np.asarray(g) for g in pr["rings"][1:8]] + [shared] + [np.asarray(pr["rings"][9])] + [np.asarray(g) for g in pr["rings"][10:]]
    op = TB.compose_operator(pr["X"], pr["K"], free, pr["rings"][9], groups, span_dir=(0.0, 0.0, 1.0))
    assert op["n_dropped"] == 2 and op["n_groups"] == len(groups) - 2


def test_a_clamped_node_in_a_group_is_refused(prism):
    pr, free = prism
    with pytest.raises(ValueError):
        TB.compose_operator(pr["X"], pr["K"], free, pr["rings"][9], [np.asarray(pr["rings"][0])], span_dir=(0.0, 0.0, 1.0))
