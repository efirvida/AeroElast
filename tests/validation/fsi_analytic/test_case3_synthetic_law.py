"""Case 3 of the FSI analytic ladder, part B: the synthetic strip law and its seam into the production participant.

The aerodynamic law is the only thing replaced (``tests/support/synthetic_strip_aero.py``).  These tests pin: what the law returns
(a hand computation), that the participant overrides nothing of the production pipeline but the law's entry points, that the
module-level seam is restored, and that the production twist read + the law have the sign the closed form needs (a nose-up
rotation about ``+z`` raises the load).  Coarse mesh, no solve.
"""

import logging

import numpy as np
import pytest

from aeroelast.solvers.bem import fsi_participant
from aeroelast.solvers.bem.engine import BEMSolver
from aeroelast.solvers.bem.force_projection import strip_edges
from tests.support.assertions import assert_residual_below
from tests.support.synthetic_strip_aero import (
    SyntheticStripParticipant,
    SyntheticStripSolver,
    straight_wing_aero,
)
from tests.validation.fsi_analytic.case3_helpers import (
    CHORD,
    LIFT_SLOPE,
    RHO_AIR,
    SPAN,
    build_wing,
    read_twist,
    strip_stations,
    wing_participant,
)

Q = 1.0e4  # Pa
ALPHA0 = 2.0e-3
N_STRIPS = 10
MESH = (40, 4)  # 4 rings per strip


@pytest.fixture(scope="module")
def case():
    logging.disable(logging.WARNING)
    yield build_wing(*MESH)
    logging.disable(logging.NOTSET)


def test_law_values_by_hand_including_the_end_strips():
    """Np_k = q c a (alpha0 - theta_bem_k) * covered_k / dr_k; Tp = Mp = 0; thrust = sum(Np dr)."""
    aero = straight_wing_aero(SPAN, CHORD, N_STRIPS)
    twist = np.linspace(-0.01, 0.02, N_STRIPS + 1)
    for station, theta in zip(aero.stations, twist, strict=True):
        station.twist = float(theta)
    v = np.sqrt(2.0 * Q / RHO_AIR)
    solver = SyntheticStripSolver(aero, lift_slope=LIFT_SLOPE, alpha0=ALPHA0, rho=RHO_AIR)
    result = solver.compute(v, omega=0.0, pitch=0.0, azimuth=0.0)
    lift = Q * CHORD * LIFT_SLOPE * (ALPHA0 - twist)
    cover = np.ones(N_STRIPS + 1)
    cover[[0, -1]] = 0.5  # the end strips reach half a strip beyond the wing
    np.testing.assert_allclose(result.Np, lift * cover, rtol=1e-13)
    assert (
        np.all(result.Tp == 0.0)
        and np.all(result.Mp == 0.0)
        and np.all(result.cm == 0.0)
        and np.all(result.cd == 0.0)
    )
    r_low, r_high = strip_edges(aero.r)
    dr = r_high - r_low
    assert np.sum(result.Np * dr) == pytest.approx(result.thrust, rel=1e-13)
    # a collective pitch (BEM sense, positive feather) lowers the angle of attack like the twist does
    pitched = solver.compute(v, 0.0, 1.0)
    np.testing.assert_allclose(
        pitched.Np, Q * CHORD * LIFT_SLOPE * (ALPHA0 - twist - np.deg2rad(1.0)) * cover, rtol=1e-13
    )


def test_participant_overrides_only_the_law_entry_points_and_restores_the_seam(case):
    """Nothing of the production loop, read or projection is overridden; ``BEMSolver`` is the real one outside the two calls."""
    base = fsi_participant.BEMFSIParticipant
    own = {
        k
        for k, v in vars(SyntheticStripParticipant).items()
        if callable(v) and not k.startswith("__")
    }
    assert own == {"_law", "_rebuild_bem_solver", "_write_timestep_output"}
    for name in (
        "run",
        "_compute_forces",
        "_compute_deformed_geometry",
        "_section_rotation",
        "_resolve_twist_sense",
        "_find_strip_rings",
        "_ring_weights",
        "_section_kinematics_table",
    ):
        assert getattr(SyntheticStripParticipant, name) is getattr(base, name), name
    participant = wing_participant(
        case[1], q=Q, alpha0=ALPHA0, n_strips=N_STRIPS, aerodynamic_center=0.25, deformed_twist=True
    )
    assert fsi_participant.BEMSolver is BEMSolver
    assert type(participant._bem_solver) is SyntheticStripSolver
    solver, _ = participant._rebuild_bem_solver(participant._ref_r, participant._ref_twist)
    assert type(solver) is SyntheticStripSolver and fsi_participant.BEMSolver is BEMSolver
    from aeroelast.solvers.bem.force_projection import ForceProjector

    assert (
        type(participant._projector) is ForceProjector
    )  # the production projector, not a stand-in


def test_production_read_and_law_have_the_sign_the_closed_form_needs(case):
    """A rigid nose-up rotation field (about +z, leading edge +x going downwind) is read back and raises Np by q c a eps.

    Pins: ``_twist_mesh_to_bem = -1`` on this box (leading edge at +x), the production read returns the imposed rotation, and
    ``alpha = alpha0 + eps`` reaches the projector.
    """
    participant = wing_participant(
        case[1], q=Q, alpha0=ALPHA0, n_strips=N_STRIPS, aerodynamic_center=0.25, deformed_twist=True
    )
    assert participant._twist_mesh_to_bem == -1.0
    coords = participant._ref_coords
    eps_of_z = 1.0e-3 * (coords[:, 2] / SPAN)  # rad, grows linearly to the tip
    disp = np.zeros((len(coords), 3))
    disp[:, 0] = -coords[:, 1] * eps_of_z  # u = eps (z) k x r : rotation about +z
    disp[:, 1] = coords[:, 0] * eps_of_z
    stations = strip_stations(participant)
    twist = read_twist(participant, disp)
    expected = 1.0e-3 * stations / SPAN
    assert_residual_below(
        np.max(np.abs(twist - expected)) / 1.0e-3,
        tol=1e-9,
        kind="analytical",
        reference_name="the imposed rigid rotation field (production read, skin tributary weights)",
        what="twist read of a rigid rotation",
    )
    _, result = participant._compute_forces(disp)
    cover = np.ones(N_STRIPS + 1)
    cover[[0, -1]] = 0.5
    np.testing.assert_allclose(
        result.Np, Q * CHORD * LIFT_SLOPE * (ALPHA0 + expected) * cover, rtol=1e-8
    )
    assert np.all(np.diff(result.Np[1:-1]) > 0.0)  # nose-up raises the load
