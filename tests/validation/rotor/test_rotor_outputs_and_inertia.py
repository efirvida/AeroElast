"""Rotor coefficients in the output file, estimated inertia, and refusal of what the compiled loop cannot do.

The structural model usually holds one blade. These tests fix which quantities refer to that blade and
which refer to the whole rotor:

- ``Cp``, ``Cq``, ``Ct`` of ``rotor_performance.csv`` are rotor coefficients (all blades over the full disc);
- the inertia estimated with ``moment_of_inertia: auto`` is that of the modelled structure, because the
  torque that accelerates it is the torque on the modelled structure.

They also check that a prescribed speed history, which the compiled loop does not follow, is refused, and
that switching spin softening off announces the loss of the Coriolis matrix.
"""

from __future__ import annotations

import csv
import logging
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("petsc4py", reason="PETSc not available")
_aeroelast = pytest.importorskip("_aeroelast", reason="Rust backend not available")

from petsc4py import PETSc  # noqa: E402  (after the importorskip above)

from tests.support.assertions import assert_relative_error, assert_residual_below  # noqa: E402

try:
    from aeroelast.solvers.fsi.corotational import (
        ConstantOmega,
        CoordinateTransforms,
        FunctionOmega,
        TableOmega,
    )
    from aeroelast.solvers.fsi.rotor import LinearDynamicFSIRotorCorotationalSolver as RotorSolver
except (ImportError, OSError):
    pytest.skip("rotor solver import unavailable", allow_module_level=True)


# ── Rotor coefficients in rotor_performance.csv ─────────────────────────────

RHO, V, R = 1.225, 10.0, 60.0
OMEGA = 1.3
Q_BLADE, T_BLADE = 1.2e6, 1.5e5  # mean torque [N m] and thrust [N] of one blade
AREA_Q = 0.5 * RHO * V**2 * np.pi * R**2


def _blade_modulation(psi):
    """Load of one blade over its mean. Only the harmonic 3 survives the sum over three blades."""
    return 1.0 + 0.3 * np.sin(psi) + 0.1 * np.cos(2.0 * psi) + 0.05 * np.cos(3.0 * psi)


def _run_loop_with_prescribed_loads(monkeypatch, output_folder, times, n_blades):
    """Run the solver's own per-window output on prescribed loads; only the compiled loop is replaced."""
    solver = object.__new__(RotorSolver)
    solver.solver_params = {
        "output_folder": str(output_folder), "start_time": 0.0, "beta": 0.25, "gamma": 0.5, "dt": 0.01,
        "rotor": {"omega": OMEGA, "rotation_axis": [0.0, 1.0, 0.0], "gravity": [0.0, 0.0, 0.0], "radius": R},
        "performance": {"fluid_density": RHO, "flow_velocity": V, "n_blades": n_blades},
    }
    solver._init_rotor_config()
    solver._init_state_tracking()
    solver._include_geometric_stiffness = False
    solver._eta_k = solver._eta_m = 0.0
    solver._stress_output_interval = 1
    solver._checkpoint_manager = None
    solver.K = SimpleNamespace(getSize=lambda: (3, 3))
    solver.M = None
    one = np.array([0], dtype=np.int32)
    solver._petsc_to_coo = lambda _mat: (one, one, np.array([1.0]))
    solver._is_primary_rank = lambda: True
    solver._try_restore_checkpoint = lambda: None
    solver._peek_checkpoint_omega = lambda: None
    solver._compute_stress_fields = lambda _u: {}
    solver._write_restart_state = lambda **_k: None
    solver._log_structural_report = lambda **_k: None
    solver._interface_coords = np.array([[0.0, 0.0, R]])
    dofs = np.arange(3, dtype=np.int64)
    solver.domain = SimpleNamespace(
        nodes=[SimpleNamespace(coords=np.array([0.0, 0.0, R]))], dofs_per_node=3, spatial_dim=3,
        _rust=SimpleNamespace(assemble_m=lambda: (dofs, dofs, np.ones(3))),
    )
    solver._coupling_cfg = {
        "participant": "Solid", "config_file": "unused.xml", "coupling_mesh": "SolidMesh",
        "write_data": "Displacement", "read_data": "Force",
    }

    def fake_loop(*_args, step_callback, **_kwargs):
        zeros = np.zeros(3)
        for i, t in enumerate(times):
            theta = OMEGA * t
            m = float(_blade_modulation(theta))
            # Axis +y, node at +z: a force along +x gives a positive torque.
            f_rotating = np.array([[Q_BLADE * m / R, T_BLADE * m, 0.0]])
            f_global = solver._coord_transforms.to_inertial(f_rotating, theta).ravel()
            step_callback(t, i + 1, 0.01, zeros, zeros, zeros, 1.0, f_global, OMEGA, 0.0, theta,
                          (Q_BLADE * m, 0.0, 0.0, 0.0, 0.0))
        return zeros, zeros, zeros, list(times)

    monkeypatch.setattr(_aeroelast, "run_rotor_fsi_solver", fake_loop)
    solver._solve_via_rust(
        bc_manager=SimpleNamespace(free_dofs=np.arange(3), fixed_dofs={}),
        interface_coords_flat=np.array([0.0, 0.0, R]),
        interface_dofs_global_flat=np.arange(3, dtype=np.uint64),
    )
    with open(output_folder / "rotor_performance.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def test_csv_coefficients_are_those_of_the_three_bladed_rotor(tmp_path, monkeypatch):
    period = 2.0 * np.pi / OMEGA
    times = np.arange(1, int(2.0 * period / 0.01)) * 0.01
    out = _run_loop_with_prescribed_loads(monkeypatch, tmp_path, times, n_blades=3)

    settled = times > 0.7 * period  # the history covers 2T/3
    rotor_modulation = 3.0 * (1.0 + 0.05 * np.cos(3.0 * OMEGA * times[settled]))
    for name, blade_value in (
        ("Cp", Q_BLADE * OMEGA / (AREA_Q * V)),
        ("Cq", Q_BLADE / (AREA_Q * R)),
        ("Ct", T_BLADE / AREA_Q),
    ):
        reference = blade_value * rotor_modulation
        assert_residual_below(
            float(np.max(np.abs(out[name][settled] - reference) / reference)),
            tol=1e-3,
            kind="analytical",
            reference_name="sum of the closed-form load over three blades 120 deg apart",
            what=f"instantaneous rotor {name}",
        )

    # The coefficients agree with the rotor power written on the same row, from the first row on.
    np.testing.assert_allclose(
        out["Cp"], out["Aero Power Rotor Equivalent [W]"] / (AREA_Q * V), atol=2e-6, rtol=0
    )
    np.testing.assert_allclose(out["Cp"], out["Cq"] * out["TSR"], atol=2e-5, rtol=0)
    # The load columns still refer to the modelled blade.
    np.testing.assert_allclose(
        out["Aero Torque [Nm]"], Q_BLADE * _blade_modulation(OMEGA * times), rtol=1e-5
    )
    np.testing.assert_allclose(
        out["Aero Thrust [N]"], T_BLADE * _blade_modulation(OMEGA * times), rtol=1e-5
    )


def test_csv_coefficients_of_a_complete_rotor_model_are_not_multiplied(tmp_path, monkeypatch):
    times = np.arange(1, 20) * 0.01
    out = _run_loop_with_prescribed_loads(monkeypatch, tmp_path, times, n_blades=1)
    np.testing.assert_allclose(
        out["Ct"], T_BLADE * _blade_modulation(OMEGA * times) / AREA_Q, atol=1e-6, rtol=0
    )


# ── moment_of_inertia: auto ─────────────────────────────────────────────────

RHO_S, THICKNESS = 7850.0, 0.02
X0, LENGTH, WIDTH = 2.0, 10.0, 1.0  # the plate starts 2 m from the rotation axis


def _plate_solver(nx=20, ny=4):
    """Plate in the x-y plane clamped at its root, as the solver holds it after the boundary conditions."""
    xs = np.linspace(X0, X0 + LENGTH, nx + 1)
    ys = np.linspace(-0.5 * WIDTH, 0.5 * WIDTH, ny + 1)
    coords = np.array([[x, y, 0.0] for y in ys for x in xs])
    conn = [
        [j * (nx + 1) + i, j * (nx + 1) + i + 1, (j + 1) * (nx + 1) + i + 1, (j + 1) * (nx + 1) + i]
        for j in range(ny) for i in range(nx)
    ]
    prop = {"type": "isotropic", "e": 210e9, "nu": 0.3, "rho": RHO_S, "thickness": THICKNESS}
    asm = _aeroelast.PyMeshAssembler(coords, conn, [4] * len(conn), [prop] * len(conn))
    rows, cols, vals = (np.asarray(a) for a in asm.assemble_m())

    n_dofs = 6 * len(coords)
    mass = PETSc.Mat().createAIJ((n_dofs, n_dofs), nnz=60, comm=PETSc.COMM_SELF)
    mass.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, False)
    for r, c, v in zip(rows, cols, vals, strict=True):
        mass.setValue(int(r), int(c), float(v), addv=PETSc.InsertMode.ADD_VALUES)
    mass.assemble()
    clamped = [6 * j * (nx + 1) + d for j in range(ny + 1) for d in range(6)]
    mass.zeroRows(clamped, 0.0)  # what applying the clamp does to the solver's mass matrix

    solver = object.__new__(RotorSolver)
    solver.M = mass
    solver.domain = SimpleNamespace(
        _rust=asm, nodes=[SimpleNamespace(coords=c) for c in coords], dofs_per_node=6
    )
    solver._coord_transforms = CoordinateTransforms([0.0, 1.0, 0.0], [0.0, 0.0, 0.0])
    return solver


def test_auto_inertia_of_a_plate_about_a_parallel_axis():
    exact = RHO_S * THICKNESS * WIDTH * ((X0 + LENGTH) ** 3 - X0**3) / 3.0
    assert_relative_error(
        _plate_solver()._compute_estimated_inertia(),
        exact,
        tol=0.01,
        kind="analytical",
        reference_name="integral of rho h x^2 over the plate",
        what="estimated moment of inertia",
    )


def test_auto_inertia_uses_nodal_masses_that_add_up_to_the_plate_mass():
    solver = _plate_solver()
    exact = RHO_S * THICKNESS * WIDTH * LENGTH
    assert_relative_error(
        float(np.sum(solver._nodal_masses())),
        exact,
        tol=1e-12,
        kind="analytical",
        reference_name="rho h L b",
        what="sum of the nodal masses",
    )


# ── Speed histories the compiled loop does not follow ───────────────────────


def _solver_with(provider):
    solver = object.__new__(RotorSolver)
    solver._omega_provider = provider
    return solver


@pytest.mark.parametrize(
    "provider",
    [TableOmega([0.0, 1.0, 2.0], [0.5, 0.8, 0.8]), FunctionOmega(lambda t: 0.5 + 0.1 * t)],
    ids=["table", "function"],
)
def test_prescribed_speed_history_is_refused_before_any_assembly(provider):
    solver = _solver_with(provider)
    solver._try_restore_checkpoint = lambda: pytest.fail("the refusal must come first")
    with pytest.raises(NotImplementedError, match="constant, ramped and torque-driven"):
        solver.solve()
    with pytest.raises(NotImplementedError, match=type(provider).__name__):
        solver._map_omega_provider()


def test_table_with_one_repeated_speed_is_a_constant_speed():
    mapped = _solver_with(TableOmega([0.0, 5.0], [0.8, 0.8]))._map_omega_provider()
    assert mapped == _solver_with(ConstantOmega(0.8))._map_omega_provider()


# ── include_spin_softening: false drops the Coriolis matrix ─────────────────


@pytest.mark.parametrize(
    "spin_softening, coriolis, expected",
    [(False, True, 1), (False, None, 1), (False, False, 0), (True, True, 0), (None, None, 0)],
)
def test_warning_when_spin_softening_off_also_drops_coriolis(spin_softening, coriolis, expected, caplog):
    rotor = {"omega": OMEGA}
    if spin_softening is not None:
        rotor["include_spin_softening"] = spin_softening
    if coriolis is not None:
        rotor["include_coriolis"] = coriolis
    solver = object.__new__(RotorSolver)
    solver.solver_params = {"rotor": rotor}
    with caplog.at_level(logging.WARNING, logger="aeroelast.solvers.fsi.rotor"):
        solver._init_rotor_config()
    hits = [r for r in caplog.records if "Coriolis" in r.getMessage()]
    assert len(hits) == expected
    assert all(r.levelno == logging.WARNING and "include_spin_softening" in r.getMessage() for r in hits)
