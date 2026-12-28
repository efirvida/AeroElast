"""Supports, loads, transient runs and restarts of a case file, on small plates with a closed-form answer.

Every case goes through ``FSIRunner``, as a case file does.
"""

from __future__ import annotations

import subprocess
import sys
import textwrap
from pathlib import Path

import numpy as np
import pytest

from aeroelast.core.config import FSISimulationConfig
from aeroelast.solvers.fsi.runner import FSIRunner

L, B, T = 1.0, 0.1, 0.01  # m, a strip along x, from x = -L/2 (node set "left") to x = L/2 ("right")
E, RHO = 1.0e7, 1000.0
EI = E * B * T**3 / 12.0


def _case(kind="LinearStatic", *, nu=0.0, size=(L, B, 20, 2), dirichlet=None, nodal=None, body=None, solver=None, output=None):
    width, height, nx, ny = size
    case = {
        "mesh": {
            "source": "generator",
            "generator": {"type": "SquareShapeMesh", "params": {"width": width, "height": height, "nx": nx, "ny": ny}},
        },
        "material": {"type": "isotropic", "E": E, "nu": nu, "rho": RHO},
        "elements": {"family": "SHELL", "thickness": T},
        "solver": {"type": kind, **(solver or {})},
        "boundary_conditions": {
            "dirichlet": dirichlet if dirichlet is not None else [{"nodeset": "left"}],
            "body_forces": [{"value": v} for v in body or []],
        },
        "loads": {"nodal": nodal or []},
    }
    if output:
        case["output"] = output
    return case


def _run(case, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return FSIRunner(FSISimulationConfig.from_dict(case)).run()


def _at(solver, x, y=None, dof=2, u=None):
    """Displacement component ``dof`` at the node closest to ``(x, y)`` (``y`` absent: mean over the nodes at that x)."""
    xyz = solver.mesh_obj.coords_array
    u = np.asarray(solver.u if u is None else u).reshape(len(xyz), -1)
    near = np.isclose(xyz[:, 0], x) & (True if y is None else np.isclose(xyz[:, 1], y))
    assert near.any()
    return float(u[near, dof].mean())


# --- supports --------------------------------------------------------------------------------------------------------------

EDGES = ("left", "right", "top", "bottom")
D_PLATE = E * T**3 / (12.0 * (1.0 - 0.3**2))


@pytest.mark.parametrize(
    ("components", "coefficient"),
    [([0, 1, 2], 0.004062), (None, 0.001265)],  # Timoshenko: w = coefficient * q a^4 / D, simply supported and clamped
    ids=["translations fixed", "default clamps all"],
)
def test_support_components_of_a_square_plate(tmp_path, monkeypatch, components, coefficient):
    bcs = [{"nodeset": edge, **({"components": components} if components else {})} for edge in EDGES]
    solver = _run(_case(nu=0.3, size=(1.0, 1.0, 16, 16), dirichlet=bcs, body=[[0.0, 0.0, 9.81]]), tmp_path, monkeypatch)
    expected = coefficient * RHO * 9.81 * T / D_PLATE
    assert _at(solver, 0.0, 0.5) == pytest.approx(expected, rel=0.02)


def test_support_components_reach_the_modal_solver(tmp_path, monkeypatch):
    bcs = [{"nodeset": edge, "components": [0, 1, 2]} for edge in EDGES]
    monkeypatch.chdir(tmp_path)
    runner = FSIRunner(FSISimulationConfig.from_dict(
        _case("Modal", nu=0.3, size=(1.0, 1.0, 16, 16), dirichlet=bcs, solver={"num_modes": 1})
    ))
    runner.run()
    f1 = np.loadtxt(tmp_path / "modal_frequencies.csv", delimiter=",", skiprows=1, ndmin=2)[0, 1]
    assert f1 == pytest.approx(np.pi * np.sqrt(D_PLATE / (RHO * T)), rel=0.02)


@pytest.mark.parametrize("components", [[6], [-1], [], ["uz"]])
def test_support_components_that_do_not_exist_are_refused(tmp_path, monkeypatch, components):
    with pytest.raises(ValueError, match="components"):
        _run(_case(dirichlet=[{"nodeset": "left", "components": components}]), tmp_path, monkeypatch)


@pytest.mark.parametrize("dirichlet", [[], [{"nodeset": "left", "components": [2]}], [{"nodeset": "left", "components": [0, 1, 2]}]])
def test_supports_that_allow_a_rigid_motion_are_refused_in_statics(tmp_path, monkeypatch, dirichlet):
    with pytest.raises(ValueError, match="rigid body"):
        _run(_case(dirichlet=dirichlet, body=[[0.0, 0.0, 9.81]]), tmp_path, monkeypatch)


def test_imposed_end_displacement_of_a_cantilever(tmp_path, monkeypatch):
    delta = 0.02
    solver = _run(
        _case(dirichlet=[{"nodeset": "left"}, {"nodeset": "right", "value": delta, "components": [2]}]), tmp_path, monkeypatch
    )
    assert _at(solver, L / 2) == pytest.approx(delta, rel=1e-12)
    for s in (0.25, 0.5, 0.75):  # clamped at 0, moved by delta without a moment at the end
        assert _at(solver, (s - 0.5) * L) == pytest.approx(delta * (1.5 * s**2 - 0.5 * s**3), rel=0.01)
    assert _at(solver, L / 2, dof=4) == pytest.approx(-1.5 * delta / L, rel=0.01)


@pytest.mark.parametrize("kind", ["NonlinearStatic", "LinearDynamic", "Modal"])
def test_imposed_displacement_is_refused_where_it_cannot_be_applied(tmp_path, kind):
    """In a process of its own: after the error the program must end, not wait for a writer thread."""
    case = _case(kind, dirichlet=[{"nodeset": "left"}, {"nodeset": "right", "value": 0.02}], solver={"total_time": 1.0, "time_step": 0.1})
    code = (
        "from aeroelast.core.config import FSISimulationConfig\n"
        "from aeroelast.solvers.fsi.runner import FSIRunner\n"
        f"FSIRunner(FSISimulationConfig.from_dict({case!r})).run()\n"
    )
    done = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, capture_output=True, text=True, timeout=60)
    assert done.returncode == 1
    assert "ValueError" in done.stderr and "LinearStatic" in done.stderr and "right" in done.stderr


# --- transient ------------------------------------------------------------------------------------------------------------


def _first_period():
    return 2.0 * np.pi / (1.875104**2 * np.sqrt(EI / (RHO * B * T)) / L**2)


@pytest.mark.parametrize("load", ["nodal", "body"])
def test_step_load_on_a_cantilever(tmp_path, monkeypatch, load):
    loads = {"nodal": [{"nodeset": "right", "value": [0.0, 0.0, 1.0e-3]}]} if load == "nodal" else {"body": [[0.0, 0.0, 0.01]]}
    static = _at(_run(_case(**loads), tmp_path, monkeypatch), L / 2)
    closed_form = 1.0e-3 * L**3 / (3 * EI) if load == "nodal" else RHO * B * T * 0.01 * L**4 / (8 * EI)
    assert static == pytest.approx(closed_form, rel=0.01)

    _run(_case("Modal", solver={"num_modes": 1}), tmp_path, monkeypatch)
    period = 1.0 / np.loadtxt(tmp_path / "modal_frequencies.csv", delimiter=",", skiprows=1, ndmin=2)[0, 1]
    assert period == pytest.approx(_first_period(), rel=0.01)

    dt = period / 80
    solver = _run(
        _case("LinearDynamic", **loads, solver={"time_step": dt, "total_time": 4 * period, "damping": {"enabled": False}}),
        tmp_path, monkeypatch,
    )
    times = np.array(sorted(solver.time_history))
    w = np.array([_at(solver, L / 2, u=solver.time_history[t]) for t in times])
    assert times[0] == 0.0 and w[0] == 0.0
    assert times[-1] == pytest.approx(4 * period)
    assert w[:-1].mean() == pytest.approx(static, rel=0.02)
    assert w.max() == pytest.approx(2.0 * static, rel=0.05)
    above = w > static
    up = np.flatnonzero(~above[:-1] & above[1:])
    crossings = times[up] + dt * (static - w[up]) / (w[up + 1] - w[up])
    assert len(crossings) == 4
    assert np.diff(crossings).mean() == pytest.approx(period, rel=0.01)


def test_transient_damping_follows_the_damping_block(tmp_path, monkeypatch):
    """5 % of critical damping in the first mode: the overshoot falls by exp(-2 pi zeta) per period."""
    period, zeta = _first_period(), 0.05
    solver = _run(
        _case("LinearDynamic", nodal=[{"nodeset": "right", "value": [0.0, 0.0, 1.0e-3]}],
              solver={"time_step": period / 80, "total_time": 3 * period, "damping": {"zeta": zeta}}),
        tmp_path, monkeypatch,
    )
    w = np.array([_at(solver, L / 2, u=solver.time_history[t]) for t in sorted(solver.time_history)])
    static = 1.0e-3 * L**3 / (3 * EI)
    peaks = [w[k] - static for k in range(1, len(w) - 1) if w[k - 1] < w[k] >= w[k + 1] and w[k] > static]
    assert peaks[1] / peaks[0] == pytest.approx(np.exp(-2 * np.pi * zeta), rel=0.05)


def test_transient_without_a_time_step_is_refused(tmp_path, monkeypatch):
    with pytest.raises(ValueError, match="time_step"):
        _run(_case("LinearDynamic", solver={"total_time": 1.0}), tmp_path, monkeypatch)


# --- restart --------------------------------------------------------------------------------------------------------------


def _transient(total, output):
    return _case("LinearDynamic", nodal=[{"nodeset": "right", "value": [0.0, 0.0, 0.05]}],
                 solver={"time_step": 0.05, "total_time": total}, output={"write_interval": 0.5, **output})


def test_restart_continues_the_run(tmp_path, monkeypatch):
    whole = _run(_transient(2.0, {"folder": "whole"}), tmp_path, monkeypatch)
    _run(_transient(1.0, {"folder": "parts"}), tmp_path, monkeypatch)
    assert (tmp_path / "parts" / "1" / "deformed_mesh.h5").is_file()  # written by default
    second = _run(_transient(2.0, {"folder": "parts", "start_from": "latestTime"}), tmp_path, monkeypatch)
    assert min(second.time_history) == pytest.approx(1.0)
    assert np.abs(whole.u).max() > 0.1  # a deformation that would matter if it were counted twice
    np.testing.assert_allclose(second.u, whole.u, rtol=0, atol=1e-10 * np.abs(whole.u).max())
    np.testing.assert_array_equal(second.mesh_obj.coords_array, whole.mesh_obj.coords_array)


@pytest.mark.parametrize("save_deformed_mesh", [True, False])
def test_restart_mesh_is_the_reference_geometry(tmp_path, monkeypatch, save_deformed_mesh):
    monkeypatch.chdir(tmp_path)
    case = _transient(1.0, {"save_deformed_mesh": save_deformed_mesh, "start_from": "latestTime"})
    reference = FSIRunner(FSISimulationConfig.from_dict(_transient(1.0, {})))._setup_mesh()
    bent = reference.get_deformed_copy(np.full(6 * reference.node_count, 0.3), scale=1.0, dofs_per_node=6)
    folder = tmp_path / "results" / "1"
    folder.mkdir(parents=True)
    np.savez(folder / "state.npz", t=1.0, time_step=20, dt=0.05)
    if save_deformed_mesh:
        bent.save(str(folder / "deformed_mesh.h5"), format="hdf5")
    restarted = FSIRunner(FSISimulationConfig.from_dict(case))._setup_mesh()
    np.testing.assert_array_equal(restarted.coords_array, reference.coords_array)
    assert set(restarted.node_sets) == set(reference.node_sets)


PRECICE = """<?xml version="1.0"?>
<precice-configuration>
  <data:vector name="Displacement" />
  <data:vector name="Force" />
  <mesh name="Solid-Mesh" dimensions="3"><use-data name="Displacement" /><use-data name="Force" /></mesh>
  <mesh name="Fluid-Mesh" dimensions="3"><use-data name="Displacement" /><use-data name="Force" /></mesh>
  <participant name="Fluid">
    <provide-mesh name="Fluid-Mesh" /><receive-mesh name="Solid-Mesh" from="Solid" />
    <write-data name="Force" mesh="Fluid-Mesh" /><read-data name="Displacement" mesh="Fluid-Mesh" />
    <mapping:nearest-neighbor direction="write" from="Fluid-Mesh" to="Solid-Mesh" constraint="conservative" />
    <mapping:nearest-neighbor direction="read" from="Solid-Mesh" to="Fluid-Mesh" constraint="consistent" />
  </participant>
  <participant name="Solid">
    <provide-mesh name="Solid-Mesh" />
    <write-data name="Displacement" mesh="Solid-Mesh" /><read-data name="Force" mesh="Solid-Mesh" />
  </participant>
  <m2n:sockets acceptor="Fluid" connector="Solid" exchange-directory="." />
  <coupling-scheme:serial-explicit>
    <participants first="Fluid" second="Solid" />
    <max-time value="{duration}" /><time-window-size value="0.05" />
    <exchange data="Force" mesh="Solid-Mesh" from="Fluid" to="Solid" />
    <exchange data="Displacement" mesh="Solid-Mesh" from="Solid" to="Fluid" />
  </coupling-scheme:serial-explicit>
</precice-configuration>
"""

PARTNER = """
import numpy as np, precice
p = precice.Participant("Fluid", "precice-config.xml", 0, 1)
ids = p.set_mesh_vertices("Fluid-Mesh", np.load("tip.npy"))
p.initialize()
while p.is_coupling_ongoing():
    p.write_data("Fluid-Mesh", "Force", ids, np.tile([0.0, 0.0, 0.05 / len(ids)], (len(ids), 1)))
    p.advance(p.get_max_time_step_size())
p.finalize()
"""


def _coupled_part(folder: Path, duration, start_from):
    """One coupled run of the strip with a partner that applies a constant tip force; returns the last displacement."""
    (folder / "precice-config.xml").write_text(PRECICE.format(duration=duration))
    case = _case("LinearDynamicFSI", output={"write_interval": 0.5, "start_from": start_from},
                 solver={"damping": {"enabled": False}})
    case["coupling"] = {"participant": "Solid", "config_file": "precice-config.xml", "coupling_mesh": "Solid-Mesh", "boundaries": ["right"]}
    solid = textwrap.dedent(f"""
        import numpy as np
        from aeroelast.core.config import FSISimulationConfig
        from aeroelast.solvers.fsi.runner import FSIRunner
        s = FSIRunner(FSISimulationConfig.from_dict({case!r})).run()
        np.savez("last.npz", u=s.u, x=s.mesh_obj.coords_array)
    """)
    partner = subprocess.Popen([sys.executable, "-c", PARTNER], cwd=folder, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        done = subprocess.run([sys.executable, "-c", solid], cwd=folder, capture_output=True, text=True, timeout=100)
    finally:
        partner.kill()
        partner.wait()
    assert done.returncode == 0, done.stderr[-2000:]
    with np.load(folder / "last.npz") as data:
        return data["u"], data["x"], done.stdout


def test_restart_of_a_coupled_run_continues_it(tmp_path):
    pytest.importorskip("precice")
    xs = np.linspace(-0.5, 0.5, 3) * B
    results = {}
    for name in ("whole", "parts"):
        folder = tmp_path / name
        folder.mkdir()
        np.save(folder / "tip.npy", np.array([[L / 2, B / 2 + y, 0.0] for y in xs]))
        if name == "whole":
            results[name] = _coupled_part(folder, 2.0, "startTime")
        else:
            _coupled_part(folder, 1.0, "startTime")
            results[name] = _coupled_part(folder, 1.0, "latestTime")
    (u, x, _), (u2, x2, log) = results["whole"], results["parts"]
    assert "Restored from checkpoint at t = 1.0" in log
    assert np.abs(u).max() > 0.1
    np.testing.assert_array_equal(x2, x)
    np.testing.assert_allclose(u2, u, rtol=0, atol=1e-8 * np.abs(u).max())
