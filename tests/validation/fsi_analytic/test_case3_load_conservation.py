"""Case 3 of the FSI analytic ladder, part C: load conservation through the production projector on the box wing.

Before any twist is read, the force and the moment the production ``ForceProjector`` hands the mesh must equal the analytic strip
load: lift ``F_k = q c a (alpha0 + theta_k) covered_k`` along ``+y`` at the aerodynamic centre, ``e`` ahead of the elastic axis
(``x = y = 0`` for this doubly symmetric box).  The aerodynamic centre offset is realised by the projector's own datum
(``AirfoilAero.aerodynamic_center`` of the station, ``force_projection.py:1096-1103``) and the nodal loads are statically
equivalent to the force at that point: per strip the resultant is ``(0, F_k, 0)`` and the moment about ``(0, 0, z_station)`` is
``(0, 0, e F_k)``; for the wing as a whole the root bending moment is ``-sum z_k F_k`` and the torque about the axis is ``e F``.
Tolerance 1e-9 (relative): an algebraic identity of the minimum-norm / wall-flow solve in float64.
"""

import logging

import numpy as np
import pytest

from tests.support.assertions import assert_residual_below
from tests.validation.fsi_analytic.case3_helpers import (
    CHORD,
    LIFT_SLOPE,
    SPAN,
    TOLERANCE_LOAD,
    build_wing,
    strip_resultants,
    strip_stations,
    wing_participant,
)

Q = 1.0e4
ALPHA0 = 2.0e-3
N_STRIPS = 20
MESH = (80, 4)


@pytest.fixture(scope="module")
def case():
    logging.disable(logging.WARNING)
    yield build_wing(*MESH)
    logging.disable(logging.NOTSET)


def _cover():
    cover = np.ones(N_STRIPS + 1)
    cover[[0, -1]] = 0.5
    return cover


def _rigid_field(participant, eps_tip):
    """Nodal displacement of a rigid section rotation about +z that grows linearly with z (a prescribed twist)."""
    coords = participant._ref_coords
    eps = eps_tip * coords[:, 2] / SPAN
    disp = np.zeros((len(coords), 3))
    disp[:, 0] = -coords[:, 1] * eps
    disp[:, 1] = coords[:, 0] * eps
    return disp


@pytest.mark.parametrize("wall_flow", [False, True], ids=["min_norm", "wall_flow"])
@pytest.mark.parametrize("ac, e", [(0.25, +0.25), (0.75, -0.25)], ids=["ac_ahead", "ac_behind"])
@pytest.mark.parametrize("eps_tip", [0.0, 4.0e-3], ids=["no_twist", "twisted"])
def test_strip_and_total_force_and_moment_equal_the_analytic_load(case, ac, e, eps_tip, wall_flow):
    participant = wing_participant(
        case[1],
        q=Q,
        alpha0=ALPHA0,
        n_strips=N_STRIPS,
        aerodynamic_center=ac,
        deformed_twist=True,
        wall_flow=wall_flow,
    )
    disp = _rigid_field(participant, eps_tip)
    forces, result = participant._compute_forces(disp)
    z_st = strip_stations(participant)
    theta = (
        eps_tip * z_st / SPAN
    )  # the production read of a rigid field is exact (test_case3_synthetic_law)
    dr = SPAN / N_STRIPS
    # F_k = L'_k * (span of strip k inside the wing): dr for the interior strips, dr / 2 for the two end strips, N
    expected_force = Q * CHORD * LIFT_SLOPE * (ALPHA0 + theta) * dr * _cover()
    # the BEM result carries it per production strip width: Np_k dr_k = F_k
    np.testing.assert_allclose(result.Np * dr, expected_force, rtol=1e-8)
    resultants = strip_resultants(participant, forces)
    zero = np.zeros_like(expected_force)
    force_err = np.max(np.abs(resultants["force"] - np.column_stack([zero, expected_force, zero])))
    moment_err = np.max(
        np.abs(resultants["moment"] - np.column_stack([zero, zero, e * expected_force]))
    )
    scale = np.max(np.abs(expected_force))
    assert_residual_below(
        force_err / scale,
        tol=TOLERANCE_LOAD,
        kind="analytical",
        reference_name="strip lift q c a (alpha0 + theta_k) covered_k along +y, no x or z force",
        what=f"per-strip force (e={e:+.2f}, wall_flow={wall_flow}, eps_tip={eps_tip})",
    )
    assert_residual_below(
        moment_err / (abs(e) * scale),
        tol=TOLERANCE_LOAD,
        kind="analytical",
        reference_name="moment of the strip lift about (0, 0, z_station): (0, 0, e F_k)",
        what=f"per-strip moment (e={e:+.2f}, wall_flow={wall_flow}, eps_tip={eps_tip})",
    )
    # whole wing: force, torque about the elastic axis, root bending moment about x (arm = the station z of each strip)
    total_force = forces.sum(axis=0)
    coords = participant._ref_coords
    torque = np.sum(coords[:, 0] * forces[:, 1] - coords[:, 1] * forces[:, 0])
    root_moment_x = np.sum(coords[:, 1] * forces[:, 2] - coords[:, 2] * forces[:, 1])
    assert_residual_below(
        abs(total_force[1] - expected_force.sum()) / expected_force.sum(),
        tol=TOLERANCE_LOAD,
        kind="analytical",
        reference_name="sum of strip lifts",
        what="total lift",
    )
    assert_residual_below(
        abs(torque - e * expected_force.sum()) / (abs(e) * expected_force.sum()),
        tol=TOLERANCE_LOAD,
        kind="analytical",
        reference_name="e times the total lift",
        what="total torque about the elastic axis",
    )
    assert_residual_below(
        abs(root_moment_x + np.sum(z_st * expected_force)) / np.sum(z_st * expected_force),
        tol=TOLERANCE_LOAD,
        kind="analytical",
        reference_name="-sum z_station F_k",
        what="root bending moment about x",
    )
    assert (
        abs(total_force[0]) < TOLERANCE_LOAD * expected_force.sum()
        and abs(total_force[2]) < TOLERANCE_LOAD * expected_force.sum()
    )


def test_uniform_untwisted_lift_integrates_to_the_closed_integrals(case):
    """One-way, no twist: F = q c a alpha0 l, torque e F, root bending moment q c a alpha0 l^2 / 2 (trapezoid is exact for z)."""
    participant = wing_participant(
        case[1],
        q=Q,
        alpha0=ALPHA0,
        n_strips=N_STRIPS,
        aerodynamic_center=0.25,
        deformed_twist=False,
    )
    forces, _ = participant._compute_forces(np.zeros((len(participant._ref_coords), 3)))
    coords = participant._ref_coords
    lift = Q * CHORD * LIFT_SLOPE * ALPHA0 * SPAN
    assert forces[:, 1].sum() == pytest.approx(lift, rel=TOLERANCE_LOAD)
    torque = np.sum(
        coords[:, 0] * forces[:, 1] - coords[:, 1] * forces[:, 0]
    )  # about the elastic axis x = y = 0
    assert torque == pytest.approx(0.25 * CHORD * lift, rel=TOLERANCE_LOAD)
    root_moment_x = np.sum(
        coords[:, 1] * forces[:, 2] - coords[:, 2] * forces[:, 1]
    )  # about the root x axis
    assert root_moment_x == pytest.approx(-lift * SPAN / 2.0, rel=TOLERANCE_LOAD)
