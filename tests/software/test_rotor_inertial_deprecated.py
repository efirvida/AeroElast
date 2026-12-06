"""The inertial-frame rotor solver is deprecated (user, 2026-12-05): only the corotational rotor
solver carries accepted validation, so building the inertial one must say so before anything else."""

import pytest


def test_inertial_rotor_solver_warns_deprecated_on_construction():
    rotor_inertial = pytest.importorskip("aeroelast.solvers.fsi.rotor_inertial")
    with pytest.warns(DeprecationWarning, match="LinearDynamicFSIRotorCorotationalSolver"):
        with pytest.raises(Exception):  # noqa: B017 - the dummy arguments fail after the warning
            rotor_inertial.LinearDynamicFSIRotorInertialSolver(None, {})
