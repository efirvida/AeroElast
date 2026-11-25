"""One BEM tip radius on the rigid and the deformed path (L3 v2 closure T41, S24; finding T34-F4).

The windIO loader sets ``rotor_radius = rotor_diameter / 2``, the coned-and-prebent projection
(120.675 m for the official IEA-15 v2 yaml), while the stations run along the blade to
``hub_radius + blade_length`` (120.97 m).  CCBlade's ``Rtip`` is a radius along the blade, like its
stations: the rigid path ran with the tip station 0.29 m beyond ``Rtip`` and the deformed path with
``Rtip >= max(r)``, so a rigid vs one-way comparison carried a tip-loss difference.  User decision
(odd/tasks/l3-v2-closure.md L64): both paths use ``max(station r)``.
"""

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")

from aeroelast.models.blade.aerodynamics import load_blade_aero  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402
from aeroelast.solvers.bem.fsi_participant import BEMFSIParticipant  # noqa: E402
from tests.support.paths import V2_BLADE_YAML  # noqa: E402

KWARGS = {"rho": 1.225, "mu": 1.81206e-5}


@pytest.fixture(scope="module")
def blade_aero():
    return load_blade_aero(str(V2_BLADE_YAML))


def test_input_projection_is_inside_the_last_station(blade_aero):
    """The condition the fix addresses holds for the only blade input."""
    assert blade_aero.rotor_radius < float(blade_aero.r.max()) - 0.2


def test_rigid_path_tip_radius_is_the_last_station(blade_aero):
    solver = BEMSolver(blade_aero, **KWARGS)
    assert solver.rotor.Rtip == pytest.approx(float(blade_aero.r.max()), abs=1e-12)


def test_zero_displacement_path_has_the_rigid_tip_radius(blade_aero):
    participant = object.__new__(BEMFSIParticipant)
    participant._blade_aero = blade_aero
    participant._ref_r = np.asarray(blade_aero.r, dtype=float)
    participant._bem_solver_kwargs = dict(KWARGS)
    deformed, _ = participant._rebuild_bem_solver(blade_aero.r, blade_aero.twist)
    rigid = BEMSolver(blade_aero, **KWARGS)
    assert deformed.rotor.Rtip == pytest.approx(rigid.rotor.Rtip, abs=1e-12)


def test_deformed_path_rtip_moves_with_the_tip_station(blade_aero):
    """Away from zero displacement the deformed Rtip is the rigid one shifted by the tip motion."""
    participant = object.__new__(BEMFSIParticipant)
    participant._blade_aero = blade_aero
    participant._ref_r = np.asarray(blade_aero.r, dtype=float)
    participant._bem_solver_kwargs = dict(KWARGS)
    r_def = np.asarray(blade_aero.r, dtype=float).copy()
    r_def[-1] -= 0.5  # tip moves inward
    deformed, _ = participant._rebuild_bem_solver(r_def, blade_aero.twist)
    assert deformed.rotor.Rtip == pytest.approx(blade_aero.tip_radius - 0.5, abs=1e-12)
    assert deformed.rotor.Rtip >= float(r_def.max())
