"""L5 two-way T2 cause: the load-channel split and the twist reads (``tools/l5tw_t2c_core.py``, pure logic).

Closed forms: the split reproduces each strip resultant exactly (force at the axis with zero moment, pure couple, zero-resultant
residual, sum = load) and agrees with ``l5_oneway_bd_parity.bin_rows`` on the BeamDyn rows; the rigid read is exact for rigid
motions of tilted strips; the chord read recovers a rotation and ignores a stretch; the closed-form torsion integral matches
``m L^2 / 2GJ``."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t2c_core as C  # noqa: E402

RNG = np.random.default_rng(7)
KP = np.array([[0.0, 0.0, 0.0], [0.05, 0.1, 5.0], [0.2, 0.35, 10.0]])  # BeamDyn-frame key points (not used by r0 below, mesh frame)


def r0_of_z(z):
    """Reference axis in the mesh frame: a slanted line, so r0 depends on z (as the prebent key-point curve does)."""
    return np.array([0.1 * z / 10.0, -0.05 * z / 10.0 + 0.2, z])


def cloud(n_strips=4, n_per=40):
    """Nodes on elliptical rings (tilted: z varies on a ring) over ``n_strips`` strips of 0.5 m, a few web-like nodes (outside support)."""
    X = []
    for s in range(n_strips):
        for i in range(n_per):
            a = 2 * np.pi * i / n_per
            z = 0.5 * s + 0.05 + 0.4 * (i / n_per)  # spreads over the strip, 0.05..0.45
            X.append([1.5 * np.cos(a) + 0.2, 0.4 * np.sin(a) + 0.1, z])
    X = np.array(X)
    support = np.ones(len(X), bool)
    web = np.array([[0.0, 0.0, 0.3], [0.1, 0.1, 0.8]])  # unloaded nodes outside the support
    return np.vstack([X, web]), np.concatenate([support, [False, False]])


def test_split_reproduces_resultants_and_sums_to_the_load():
    X, sup = cloud()
    f = np.zeros_like(X)
    f[sup] = RNG.normal(size=(sup.sum(), 3))
    fa, fb, fc, info = C.split_loads(X, f, sup, r0_of_z)
    z, F, M = C.bin_resultants(X, f, r0_of_z)
    assert np.array(info["z"]) == pytest.approx(z, abs=0)
    za, Fa, Ma = C.bin_resultants(X, fa, r0_of_z)
    zb, Fb, Mb = C.bin_resultants(X, fb, r0_of_z)
    zc, Fc, Mc = C.bin_resultants(X, fc, r0_of_z)
    assert Fa == pytest.approx(F, abs=1e-12) and Ma == pytest.approx(0.0, abs=1e-12)
    assert Fb == pytest.approx(0.0, abs=1e-12) and Mb == pytest.approx(M, abs=1e-12)
    assert Fc == pytest.approx(0.0, abs=1e-12) and Mc == pytest.approx(0.0, abs=1e-12)
    assert fa + fb + fc == pytest.approx(f, abs=1e-14)
    assert not np.any(fa[~sup]) and not np.any(fb[~sup]) and not np.any(fc[~sup])


def test_two_loads_with_equal_resultants_differ_only_in_the_residual():
    X, sup = cloud()
    f1 = np.zeros_like(X)
    f1[sup] = RNG.normal(size=(sup.sum(), 3))
    # a second load with the SAME strip resultants but another distribution: add a zero-resultant perturbation (a residual of f1's split)
    _, _, fc, _ = C.split_loads(X, f1, sup, r0_of_z)
    f2 = f1 - 0.7 * fc
    a1, b1, _, _ = C.split_loads(X, f1, sup, r0_of_z)
    a2, b2, c2, _ = C.split_loads(X, f2, sup, r0_of_z)
    assert a2 == pytest.approx(a1, abs=1e-12) and b2 == pytest.approx(b1, abs=1e-12)
    assert np.linalg.norm(c2 - fc) > 0.1 * np.linalg.norm(fc)


def test_bin_resultants_match_the_beamdyn_rows_of_the_parity_tool():
    import l5_oneway_bd_parity as bp

    X, sup = cloud()
    f = np.zeros_like(X)
    f[sup] = RNG.normal(size=(sup.sum(), 3))
    kp_mesh = np.array([r0_of_z(0.0), r0_of_z(10.0)])  # straight mesh-frame axis
    kp_bd = kp_mesh @ np.linalg.inv(bp.tp.MESH_TO_BD)  # bin_rows / ref_axis_mesh map BD -> mesh with MESH_TO_BD
    z, F, M = C.bin_resultants(X, f, lambda zz: bp.ref_axis_mesh(kp_bd, zz)[0])
    _, F2, M2, z2 = bp.bin_rows(X, f, kp_bd)
    assert z == pytest.approx(z2, abs=1e-12) and F == pytest.approx(F2, abs=1e-12) and M == pytest.approx(M2, abs=1e-12)


def test_split_rejects_load_outside_the_support_and_an_underdetermined_strip():
    X, sup = cloud()
    f = np.zeros_like(X)
    f[sup] = 1.0
    f[-1] = 1.0  # a web node carries load
    with pytest.raises(ValueError, match="outside the support"):
        C.split_loads(X, f, sup, r0_of_z)
    f[-1] = 0.0
    few = sup.copy()
    few[np.flatnonzero(sup)[:38]] = False  # strip 0 keeps 2 support nodes
    f2 = np.where(few[:, None], 1.0, 0.0)
    with pytest.raises(ValueError, match="cannot carry"):
        C.split_loads(X, f2, few, r0_of_z)


def test_rigid_read_is_exact_for_rigid_motions_of_tilted_strips():
    X, sup = cloud()
    w = C.rigid_read_weights(X, r0_of_z, sup)
    assert len(w) == 4
    for om in ([0, 0, 0.013], [0.013, 0, 0], [0, 0.013, 0], [0.0078, 0.0052, 0.013], [-0.2, 0.1, 0.0]):
        U = np.array([np.array([0.02, -0.01, 0.03]) + np.cross(om, x - np.array([0.3, 0.1, 2.0])) for x in X])
        z, th = C.rigid_read(w, U)
        assert th == pytest.approx(om[2], abs=1e-12), om


def test_chord_read_recovers_in_plane_rotation_and_ignores_stretch_and_translation():
    a = np.linspace(0, 2 * np.pi, 80, endpoint=False)
    X = np.column_stack([2.0 * np.cos(a), 0.3 * np.sin(a), np.zeros_like(a)])
    th = 0.02
    U = np.column_stack([-th * X[:, 1], th * X[:, 0], np.zeros_like(a)]) + np.array([0.05, -0.02, 0.01])
    assert C.chord_rotation(X, U) == pytest.approx(th, rel=1e-3)
    stretch = np.column_stack([0.1 * X[:, 0], 0.05 * X[:, 1], np.zeros_like(a)])  # symmetric strain, no rotation
    assert C.chord_rotation(X, stretch) == pytest.approx(0.0, abs=1e-12)
    assert C.chord_rotation(X[:3], U[:3]) is None


def test_chord_read_tilt_leak_is_theta_x_times_dz_over_chord():
    a = np.linspace(0, 2 * np.pi, 120, endpoint=False)
    tilt = 0.03  # z = tilt * x on the ring: the LE-TE chord is 3D
    X = np.column_stack([2.0 * np.cos(a), 0.3 * np.sin(a), tilt * 2.0 * np.cos(a)])
    thx = 0.2  # rigid bending rotation about x: u = thx e_x x (X - c)
    U = np.cross([thx, 0, 0], X)
    leak = C.chord_rotation(X, U)
    dz = C.chord_dz_over_chord(X)
    assert dz == pytest.approx(tilt, rel=0.05)
    assert abs(leak) == pytest.approx(thx * dz, rel=0.1)  # rotation of a vector (4, 0, 4 tilt) about x moves y by -thx dz; angle ~ thx dz / chord


def test_closed_form_twist_uniform_torque_and_step():
    L, GJ, m = 100.0, 5.0e6, 2.0e3  # N m per m
    z_rows = np.arange(0.25, L, 0.5)
    t_rows = np.full_like(z_rows, m * 0.5)
    phi = C.closed_form_twist(np.array([50.0, L]), z_rows, t_rows, np.array([0.0, L]), np.array([GJ, GJ]))
    # T(s) = m (L - s): phi(z) = m (L z - z^2/2) / GJ
    assert phi == pytest.approx([m * (L * 50 - 50**2 / 2) / GJ, m * L**2 / 2 / GJ], rel=2e-3)
    step = C.closed_form_twist(np.array([40.0, 90.0]), np.array([80.0]), np.array([1.0e5]), np.array([0.0, 100.0]), np.array([1e7, 1e7]))
    assert step == pytest.approx([1.0e5 * 40 / 1e7, 1.0e5 * 80 / 1e7], rel=2e-3)


def test_shares_sum_to_one_for_additive_parts():
    p = {k: RNG.normal(size=30) for k in "abc"}
    tot = sum(p.values())
    s = C.shares(p, tot)
    assert sum(s.values()) == pytest.approx(1.0, abs=1e-12)
    assert C.shares({"x": tot}, tot)["x"] == pytest.approx(1.0)
