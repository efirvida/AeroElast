"""L5 two-way T53 (POST HOC mechanism check, README Part B.0): the pure functions of ``tools/l5tw_t53_arm.py``.

The candidate: an edgewise force acting on a blade that has bent in flap carries an arm ``delta(zeta) - delta(z)`` about the section axis at ``z``, a torque a linear beam (loads at the undeformed positions) does not have.
"""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t53_arm as A  # noqa: E402


def test_arm_torque_is_the_sum_of_the_arms_of_the_outboard_edge_forces():
    z = np.array([0.0, 10.0, 20.0, 30.0])
    delta = np.array([0.0, 1.0, 4.0, 9.0])  # flap displacement of the section axis at z
    z_rows = np.array([20.0, 30.0])
    fy = np.array([-2.0, -3.0])
    m = A.arm_torque(z, delta, z_rows, fy)
    # at z = 10: forces at 20 and 30 with arms (4 - 1) and (9 - 1)
    assert m[1] == pytest.approx(-2.0 * 3.0 + -3.0 * 8.0)
    # at z = 20 the row at 20 has no arm (and is not outboard of itself); the one at 30 has 9 - 4
    assert m[2] == pytest.approx(-3.0 * 5.0)
    assert m[3] == pytest.approx(0.0)
    assert m[0] == pytest.approx(-2.0 * 4.0 + -3.0 * 9.0)


def test_arm_torque_is_zero_for_a_straight_blade():
    z = np.linspace(0.0, 100.0, 11)
    assert np.allclose(
        A.arm_torque(z, np.zeros_like(z), np.array([50.0, 90.0]), np.array([1e5, 2e5])), 0.0
    )


def test_twist_is_the_integral_of_compliance_times_torque_up_to_the_station():
    z = np.linspace(0.0, 100.0, 101)
    m = np.full_like(z, 5.0e5)
    c = np.full_like(z, 2.0e-10)
    assert A.twist_deg(z, m, c, 50.0) == pytest.approx(math.degrees(5.0e5 * 2.0e-10 * 50.0))


def test_twist_interpolates_between_samples_at_the_station():
    z = np.array([0.0, 10.0, 20.0])
    assert A.twist_deg(
        z, np.array([1.0, 1.0, 1.0]), np.array([1e-3, 1e-3, 1e-3]), 15.0
    ) == pytest.approx(math.degrees(1e-3 * 15.0))


def test_criterion_is_sign_and_a_factor_of_two():
    assert A.consistent(-0.9, -0.919)["consistent"] is True
    assert A.consistent(-0.5, -0.919)["consistent"] is True
    assert (
        A.consistent(-0.45, -0.919)["consistent"] is False
    )  # 0.49 of the target: just outside the factor 2
    assert A.consistent(-1.9, -0.919)["consistent"] is False
    assert A.consistent(+0.9, -0.919)["consistent"] is False
    assert A.consistent(float("nan"), -0.919)["consistent"] is False


def test_distributed_rows_reproduce_the_arm_torque_below_each_cut():
    z = np.linspace(0.0, 100.0, 401)
    flap = 1.0e-3 * z**2  # delta' = 2e-3 z
    z_rows = np.arange(5.0, 100.0, 0.25)
    fy = np.full_like(z_rows, -100.0)
    h = 0.25
    mz = A.distributed_arm_rows(z, flap, z_rows, fy, h)
    m = A.arm_torque(z, flap, z_rows, fy)
    for zq in (0.0, 30.0, 60.0):
        assert mz[z_rows > zq].sum() == pytest.approx(np.interp(zq, z, m), rel=0.02)


def test_distributed_rows_vanish_without_flap_or_without_outboard_shear():
    z = np.linspace(0.0, 100.0, 101)
    zr = np.array([10.0, 20.0])
    assert np.allclose(
        A.distributed_arm_rows(z, np.zeros_like(z), zr, np.array([5.0, 6.0]), 0.25), 0.0
    )
    out = A.distributed_arm_rows(z, 0.01 * z, zr, np.array([5.0, 6.0]), 0.25)
    assert out[1] == 0.0  # nothing outboard of the last row
    assert out[0] == pytest.approx(0.01 * 6.0 * 0.25)


def _straight(zz):
    zz = np.asarray(zz, float)
    return np.column_stack([np.zeros_like(zz), np.zeros_like(zz), zz])


def test_section_moment_of_a_transverse_force_is_its_arm_cross_the_force():
    z_rows = np.array([100.0])
    F = np.array([[0.0, 5.0, 0.0]])
    r_rows = np.array([[2.0, 0.0, 100.0]])  # 2 m offset in x
    M = A.section_moment(
        np.array([0.0, 100.0]),
        z_rows,
        F,
        np.zeros((1, 3)),
        r_rows,
        np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 100.0]]),
    )
    assert M[0] == pytest.approx([-500.0, 0.0, 10.0])  # (2, 0, 100) x (0, 5, 0) = (-500, 0, 10)
    assert M[1] == pytest.approx([0.0, 0.0, 0.0])  # the row is not outboard of its own section


def test_torsion_change_vanishes_when_the_arm_lies_along_the_deformed_axis_and_not_when_it_does_not():
    z = np.linspace(0.0, 100.0, 201)
    z_rows = np.array([100.0 - 1e-6])
    F = np.array([[0.0, -3.0, 0.0]])
    zero = np.zeros((len(z), 2))
    assert np.allclose(
        A.torsion_change(z, z_rows, F, np.zeros((1, 3)), _straight, zero, z), 0.0, atol=1e-9
    )
    # a straight tilted axis (flap slope 0.01): the force at the tip has an arm (1, 0, 100) parallel to the tangent: no torque about it, though M_z about the z axis alone is -3
    tilted = np.column_stack([0.01 * z, np.zeros_like(z)])
    assert A.torsion_change(np.array([0.0]), z_rows, F, np.zeros((1, 3)), _straight, tilted, z)[
        0
    ] == pytest.approx(0.0, abs=1e-6)
    # a kinked axis (vertical at the root, 1 m of flap at the tip): the arm is perpendicular to the root tangent, T_nl = (r x F)_z = x Fy = -3
    kink = np.column_stack([np.where(z > 50.0, 0.02 * (z - 50.0), 0.0), np.zeros_like(z)])
    assert A.torsion_change(np.array([0.0]), z_rows, F, np.zeros((1, 3)), _straight, kink, z)[
        0
    ] == pytest.approx(-3.0, rel=2e-3)


def test_equivalent_rows_sum_to_the_torsion_change_at_the_root_edge():
    z = np.linspace(0.0, 100.0, 201)
    z_rows = np.arange(10.0, 100.0, 0.5)
    rng = np.random.default_rng(1)
    F = np.column_stack(
        [
            rng.normal(size=z_rows.size) * 1e3,
            rng.normal(size=z_rows.size) * 1e3,
            np.zeros(z_rows.size),
        ]
    )
    u = np.column_stack([0.002 * z**1.5, -0.001 * z])
    mz = A.equivalent_rows(z_rows, F, np.zeros((z_rows.size, 3)), _straight, u, z, 0.5)
    root = A.torsion_change(
        np.array([z_rows[0] - 0.25]), z_rows, F, np.zeros((z_rows.size, 3)), _straight, u, z
    )[0]
    assert mz.sum() == pytest.approx(root, rel=1e-9)
