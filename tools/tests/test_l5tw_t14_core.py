"""Pure helpers of the L5 two-way T14 twist split (tools/l5tw_t14_core.py)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t14_core as K  # noqa: E402

SONATA = Path(__file__).resolve().parents[2] / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"


def curved_axis(z):
    """A prebent axis: x = -0.001 z^2 / 2 (slope -0.001 z), mesh frame (n, 3)."""
    z = np.atleast_1d(np.asarray(z, float))
    return np.column_stack([-5e-4 * z**2, np.zeros_like(z), z])


def strips(n=12, seed=0):
    rng = np.random.default_rng(seed)
    z = 0.5 * np.arange(1, n + 1) + 20.0
    return z, rng.normal(size=(n, 3)) * 1e3, rng.normal(size=(n, 3)) * 1e2


# ---------------------------------------------------------------------------------------------------------------
# blade file
# ---------------------------------------------------------------------------------------------------------------
@pytest.mark.skipif(not SONATA.exists(), reason="SONATA blade file not in this tree")
def test_blade_roundtrip_is_exact_and_keeps_the_header():
    text = SONATA.read_text()
    head, eta, Kk, M = K.parse_blade(text)
    assert Kk.shape == (26, 6, 6) and M.shape == (26, 6, 6) and "DISTRIBUTED PROPERTIES" in head[-1]
    head2, eta2, K2, M2 = K.parse_blade(K.format_blade(head, eta, Kk, M))
    assert head2 == head and np.array_equal(eta2, eta) and np.array_equal(K2, Kk) and np.array_equal(M2, M)


def test_parse_blade_rejects_a_truncated_block_and_a_missing_marker():
    with pytest.raises(ValueError, match="no 'DISTRIBUTED PROPERTIES'"):
        K.parse_blade("a\nb\n")
    with pytest.raises(ValueError, match="multiple of 13"):
        K.parse_blade("x\n DISTRIBUTED PROPERTIES\n0.0\n1 0 0 0 0 0\n")


def _fake_blade(n=3):
    rng = np.random.default_rng(1)
    A = rng.normal(size=(n, 6, 6))
    Kk = np.einsum("nij,nkj->nik", A, A) + 6 * np.eye(6)
    M = np.einsum("nij,nkj->nik", A, A) + 6 * np.eye(6)
    eta = np.linspace(0, 1, n)
    head = ["h1", "h2", " DISTRIBUTED PROPERTIES"]
    return K.format_blade(head, eta, Kk, M), Kk, M


def test_coupling_modifiers_zero_exactly_what_they_name_and_keep_the_rest():
    text, Kk, M = _fake_blade()
    _, _, K1, M1 = K.parse_blade(K.modify_blade(text, K.zero_twist_coupling))
    assert np.all(K1[:, :5, 5] == 0) and np.all(K1[:, 5, :5] == 0) and np.array_equal(K1[:, :5, :5], Kk[:, :5, :5]) and np.array_equal(K1[:, 5, 5], Kk[:, 5, 5]) and np.array_equal(M1, M)
    _, _, K2, _ = K.parse_blade(K.modify_blade(text, K.zero_shear_twist))
    assert np.all(K2[:, :2, 5] == 0) and np.all(K2[:, 5, :2] == 0) and np.array_equal(K2[:, 2:5, 5], Kk[:, 2:5, 5])
    _, _, K3, _ = K.parse_blade(K.modify_blade(text, K.zero_ext_bend))
    assert np.all(K3[:, 2, 3:5] == 0) and np.array_equal(K3[:, 0, 5], Kk[:, 0, 5])
    _, _, K4, M4 = K.parse_blade(K.modify_blade(text, K.diag_only))
    assert np.array_equal(K4, np.stack([np.diag(np.diag(k)) for k in Kk])) and np.array_equal(M4, M)
    _, K5, M5 = K.parse_blade(K.modify_blade(text, K.zero_mass_offsets))[1:]
    assert np.array_equal(M5, np.stack([np.diag(np.diag(m)) for m in M])) and np.array_equal(K5, Kk)


def test_scale_shear_twist_scales_only_k16_k26_and_keeps_symmetry():
    text, Kk, _ = _fake_blade(3)
    _, _, K1, _ = K.parse_blade(K.modify_blade(text, K.scale_shear_twist(0.31)))
    assert K1[:, :2, 5] == pytest.approx(0.31 * Kk[:, :2, 5], rel=1e-14) and K1[:, 5, :2] == pytest.approx(0.31 * Kk[:, 5, :2], rel=1e-14)
    assert np.array_equal(K1[:, 5, 5], Kk[:, 5, 5]) and np.array_equal(K1[:, :2, :2], Kk[:, :2, :2]) and np.array_equal(K1[:, 2:5, 5], Kk[:, 2:5, 5])
    assert np.array_equal(K.parse_blade(K.modify_blade(text, K.scale_shear_twist(1.0)))[2], Kk)


def test_scale_torsion_scales_only_k66_by_the_interpolated_factor():
    text, Kk, _ = _fake_blade(3)
    z = np.array([0.0, 50.0, 100.0])
    _, _, K1, _ = K.parse_blade(K.modify_blade(text, K.scale_torsion(z, [0.0, 100.0], [2.0, 4.0])))
    assert K1[:, 5, 5] == pytest.approx(Kk[:, 5, 5] * np.array([2.0, 3.0, 4.0]), rel=1e-14)
    mask = np.ones((6, 6), bool)
    mask[5, 5] = False
    assert np.array_equal(K1[:, mask], Kk[:, mask])


def test_sonata_offsets_are_ratios_of_the_named_entries():
    Kk = np.zeros((1, 6, 6))
    Kk[0, 0, 0], Kk[0, 1, 1], Kk[0, 2, 2] = 4.0, 5.0, 8.0
    Kk[0, 0, 5], Kk[0, 1, 5], Kk[0, 2, 3], Kk[0, 2, 4] = 0.4, 0.25, 2.0, -1.0
    o = K.sonata_offsets(Kk)
    assert (o["k16_k11"][0], o["k26_k22"][0], o["k34_k33"][0], o["k35_k33"][0]) == pytest.approx((0.1, 0.05, 0.25, -0.125))


# ---------------------------------------------------------------------------------------------------------------
# wrench groups
# ---------------------------------------------------------------------------------------------------------------
def test_moment_resultants_of_one_tip_force_on_a_straight_axis_are_the_z_arm_times_the_force():
    straight = lambda z: np.column_stack([np.zeros_like(np.atleast_1d(z)), np.zeros_like(np.atleast_1d(z)), np.atleast_1d(z)])  # noqa: E731
    z = np.array([10.0])
    Mp, Mm = K.moment_resultants(straight(z), np.array([[0.0, 100.0, 0.0]]), np.zeros((1, 3)), straight(0.0)[0])
    # root station: z-hat x (0, F, 0) * 10 = (-10 F, 0, 0); outboard of the load nothing; inboard of the load the strip moment (0)
    assert Mp[0] == pytest.approx([-1000.0, 0.0, 0.0]) and Mp[1] == pytest.approx(0.0) and Mm[1] == pytest.approx(0.0)


def test_a_transverse_force_on_a_curved_axis_carries_a_torque_the_strip_moment_does_not():
    z = np.array([60.0, 60.5])
    F = np.array([[1000.0, 0.0, 0.0], [0.0, 0.0, 0.0]])  # an edge-like force along x, the in-plane direction of the prebend
    # prebend plane is x-z; a force along y is out of the plane, so use y: the lever arm along x gives a moment about z
    F = np.array([[0.0, 1000.0, 0.0], [0.0, 0.0, 0.0]])
    Mp, _ = K.moment_resultants(curved_axis(z), F, np.zeros((2, 3)), curved_axis(0.0)[0])
    arm_x = curved_axis(60.0)[0, 0] - curved_axis(0.0)[0, 0]
    assert Mp[0, 2] == pytest.approx(arm_x * 1000.0)  # r_j - r_root has x = -1.8 m: M_z = dx F_y
    assert abs(Mp[0, 2]) > 1e3


def test_groups_add_up_to_the_strip_wrench_exactly_on_a_curved_axis():
    z, F, M = strips()
    r = curved_axis(z)
    zmid = 0.5 * (np.concatenate([[0.0], z[:-1]]) + z)
    t = K.axis_tangent(curved_axis, zmid)
    g = K.wrench_groups(r, F, M, t, curved_axis(0.0)[0])
    assert set(g) == set(K.GROUPS)
    assert sum(g.values()) == pytest.approx(np.hstack([F, M]), abs=1e-9)


def test_torque_and_bend_groups_carry_no_force_and_the_shear_group_no_moment_resultant():
    z, F, M = strips()
    r = curved_axis(z)
    zmid = 0.5 * (np.concatenate([[0.0], z[:-1]]) + z)
    t = K.axis_tangent(curved_axis, zmid)
    g = K.wrench_groups(r, F, M, t, curved_axis(0.0)[0])
    assert np.all(g["torque"][:, :3] == 0) and np.all(g["bend"][:, :3] == 0)
    assert np.array_equal(g["shear"][:, :3], F)
    # the interval-mean moment resultant of the shear group is zero (exactly, by construction), that of the couples the whole moment
    for name in ("shear",):
        Mp, Mm = K.moment_resultants(r, g[name][:, :3], g[name][:, 3:], curved_axis(0.0)[0])
        assert 0.5 * (Mp[:-1] + Mm[1:]) == pytest.approx(0.0, abs=1e-6)
    Mp, Mm = K.moment_resultants(r, F, M, curved_axis(0.0)[0])
    Mc = 0.5 * (Mp[:-1] + Mm[1:])
    Mpt, Mmt = K.moment_resultants(r, np.zeros_like(F), g["torque"][:, 3:] + g["bend"][:, 3:], curved_axis(0.0)[0])
    assert 0.5 * (Mpt[:-1] + Mmt[1:]) == pytest.approx(Mc, abs=1e-6)


def test_torque_group_resultant_is_the_tangent_component_and_bend_group_is_perpendicular():
    z, F, M = strips()
    r = curved_axis(z)
    zmid = 0.5 * (np.concatenate([[0.0], z[:-1]]) + z)
    t = K.axis_tangent(curved_axis, zmid)
    g = K.wrench_groups(r, F, M, t, curved_axis(0.0)[0])
    for name, along in (("torque", True), ("bend", False)):
        Mp, Mm = K.moment_resultants(r, np.zeros_like(F), g[name][:, 3:], curved_axis(0.0)[0])
        Mc = 0.5 * (Mp[:-1] + Mm[1:])
        comp = np.einsum("ij,ij->i", Mc, t)
        if along:
            assert Mc == pytest.approx(comp[:, None] * t, abs=1e-6)
        else:
            assert comp == pytest.approx(0.0, abs=1e-6)


def test_virtual_couple_states_reproduce_a_piecewise_linear_moment_for_a_tip_force_exactly():
    # one force at the last strip of a straight axis: M(z) = (z_n - z) z-hat x F linear -> the trapezoid-mean couples reproduce it with zero error
    straight = lambda z: np.column_stack([np.zeros_like(np.atleast_1d(z)), np.zeros_like(np.atleast_1d(z)), np.atleast_1d(z)])  # noqa: E731
    z = np.array([5.0, 10.0, 15.0])
    F = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 100.0, 0.0]])
    Mp, Mm = K.moment_resultants(straight(z), F, np.zeros((3, 3)), straight(0.0)[0])
    Mc = 0.5 * (Mp[:-1] + Mm[1:])
    # interval means of M_x = -(15 - z) * 100: (0,5) -> -1250, (5,10) -> -750, (10,15) -> -250
    assert Mc[:, 0] == pytest.approx([-1250.0, -750.0, -250.0])
    C = K.couples_from_mean_moment(Mc)
    assert np.cumsum(C[::-1], axis=0)[::-1] == pytest.approx(Mc)  # sum_{j >= b} C_j = Mc_b


# ---------------------------------------------------------------------------------------------------------------
# nodal distribution
# ---------------------------------------------------------------------------------------------------------------
def test_distribute_wrench_reproduces_force_and_moment_and_is_minimum_norm():
    rng = np.random.default_rng(3)
    X = rng.normal(size=(40, 3)) * [1.0, 0.3, 0.2] + [0, 0, 10]
    r0 = np.array([0.1, 0.0, 10.2])
    F, M = np.array([10.0, -20.0, 5.0]), np.array([3.0, 7.0, -4.0])
    f = K.distribute_wrench(X, r0, F, M)
    assert f.sum(0) == pytest.approx(F, abs=1e-9) and np.cross(X - r0, f).sum(0) == pytest.approx(M, abs=1e-9)
    # any other realisation (add a self-equilibrated perturbation from the null space) has a larger norm
    G = np.zeros((6, 120))
    for k in range(3):
        G[k, k::3] = 1.0
    d = X - r0
    G[3, 2::3], G[3, 1::3] = d[:, 1], -d[:, 2]
    G[4, 0::3], G[4, 2::3] = d[:, 2], -d[:, 0]
    G[5, 1::3], G[5, 0::3] = d[:, 0], -d[:, 1]
    null = np.linalg.svd(G)[2][6:]
    f2 = f.reshape(-1) + 0.5 * null[0]
    assert np.linalg.norm(f2) > np.linalg.norm(f)


def test_distribute_wrench_rejects_a_collinear_node_set():
    X = np.column_stack([np.zeros(5), np.zeros(5), np.arange(5.0)])
    with pytest.raises(ValueError, match="rank"):
        K.distribute_wrench(X, np.zeros(3), np.ones(3), np.zeros(3))


# ---------------------------------------------------------------------------------------------------------------
# reads
# ---------------------------------------------------------------------------------------------------------------
def test_torsion_stiffness_recovers_the_gj_of_a_uniform_torque_response():
    GJ, T = 2.5e8, 3.0e4
    z = np.arange(0.25, 80.0, 0.5)
    th = np.degrees(T / GJ * z)
    assert K.torsion_stiffness(z, th, T, 40.0, 2.5) == pytest.approx(GJ, rel=1e-9)
    with pytest.raises(ValueError, match="points within"):
        K.torsion_stiffness(z, th, T, 500.0, 2.5)


def test_axis_tangent_of_a_curved_axis_and_the_straight_one():
    assert K.axis_tangent(curved_axis, [0.0, 60.0])[:, 2] == pytest.approx([1.0, 1.0 / np.sqrt(1 + 0.06**2)], rel=1e-6)
    assert K.axis_tangent(curved_axis, [60.0])[0, 0] == pytest.approx(-0.06 / np.sqrt(1 + 0.06**2), rel=1e-6)


def test_section_resultants_split_torque_and_bending_by_the_tangent():
    z = np.array([80.0])
    F = np.array([[0.0, 1000.0, 0.0]])  # out of the prebend plane: torque about the tangent from the lateral arm
    res = K.section_resultants(curved_axis, z, F, np.zeros((1, 3)), 60.0)
    arm = curved_axis(80.0)[0] - curved_axis(60.0)[0]
    m = np.cross(arm, F[0])
    t0 = K.axis_tangent(curved_axis, [60.0])[0]
    assert res["M_Nm"] == pytest.approx(m) and res["torque_Nm"] == pytest.approx(m @ t0) and np.array(res["bending_Nm"]) == pytest.approx(m - (m @ t0) * t0)
    assert K.section_resultants(curved_axis, z, F, np.zeros((1, 3)), 90.0)["V_N"] == [0.0, 0.0, 0.0]  # nothing outboard


def test_at_fracs_interpolates_and_refuses_to_extrapolate():
    z = np.linspace(0.0, 117.0, 50)
    out = K.at_fracs(z, 2.0 * z, (0.6, 0.95))
    assert out["0.6"] == pytest.approx(2.0 * K.z_at(0.6), rel=1e-3) and set(out) == {"0.6", "0.95"}
    with pytest.raises(ValueError, match="outside the profile"):
        K.at_fracs(z[:20], z[:20], (0.6,))


def test_share_table_shares_of_an_exact_split_add_to_one():
    rows = K.share_table({"a": -0.1, "b": -0.3, "c": 0.2}, -0.2)
    assert sum(s for _, _, s in rows) == pytest.approx(1.0) and rows[0] == ("a", -0.1, pytest.approx(0.5))
    with pytest.raises(ValueError, match="zero total"):
        K.share_table({"a": 1.0}, 0.0)


def test_z_at_is_the_hub_datum_span_coordinate():
    assert K.z_at(0.6) == pytest.approx(0.6 * 120.97 - 3.97)
