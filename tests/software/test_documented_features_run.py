"""Features of the user guide that used to stop with an error: they run, or say what to use instead."""

from __future__ import annotations

import logging
from pathlib import Path
from types import SimpleNamespace

import meshio
import numpy as np
import pytest
import yaml

from aeroelast.core.bc import DirichletCondition, NodalLoad
from aeroelast.core.material import IsotropicMaterial
from aeroelast.core.mesh import BoxSurfaceMesh, MultiFlapMesh, SquareShapeMesh
from aeroelast.elements import ElementFamily
from aeroelast.solvers.linear import LinearStaticSolver
from aeroelast.solvers.modal import ModalSolver

L, B, T, E = 1.0, 0.1, 0.01, 1.0e7


def _model(**solver):
    material = IsotropicMaterial(name="m", E=E, nu=0.0, rho=1000.0)
    return {"solver": solver, "elements": {"element_family": ElementFamily.SHELL, "material": material, "thickness": T}}


def _bent_strip(force=1.0e-3):
    mesh = SquareShapeMesh(L, B, 20, 2).generate()
    solver = LinearStaticSolver(mesh, _model())
    solver.add_dirichlet_conditions([DirichletCondition(solver.get_dofs_by_nodeset_name("left"), 0.0)])
    tip = sorted(solver.get_nodeids_by_nodeset_name("right"))
    index = mesh.node_id_to_index
    solver.add_nodal_loads([NodalLoad([6 * index[n] + 2], [force / len(tip)]) for n in tip])
    solver.solve()
    return solver


# --- stresses and output of a static solution -------------------------------------------------------------------------------


def test_stress_and_strain_of_a_static_solution():
    force = 1.0e-3
    solver = _bent_strip(force)
    top, middle = solver.compute_stresses(location="top"), solver.compute_stresses(location="middle")
    x = solver.mesh_obj.coords_array[:, 0]
    at_middle = np.isclose(x, 0.0)
    expected = 6.0 * force * (L / 2) / (B * T**2)  # M / W at half the length
    assert np.abs(top.sigma_xx[at_middle]).mean() == pytest.approx(expected, rel=0.02)
    assert np.abs(middle.sigma_xx).max() < 1e-6 * expected
    strain = solver.compute_strains(location="top")
    assert np.abs(strain.epsilon_xx[at_middle]).mean() == pytest.approx(expected / E, rel=0.02)
    assert solver.compute_stresses(location="top", nodal=False).von_mises.shape == (len(solver.mesh_obj.elements),)
    np.testing.assert_array_equal(solver.compute_von_mises_stress("top"), top.von_mises)


def test_write_results_of_a_static_solution(tmp_path):
    solver = _bent_strip()
    solver.write_results(str(tmp_path / "strip.vtk"), include_stresses=True)
    data = meshio.read(tmp_path / "strip.vtk")
    assert sum(len(block.data) for block in data.cells) == len(solver.mesh_obj.elements)
    np.testing.assert_allclose(data.point_data["Uz"].ravel(), solver.u[2::6])
    assert np.abs(data.point_data["von_mises_top"]).max() > 0.0


# --- meshes -----------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("quadratic", [False, True])
@pytest.mark.parametrize("kind", ["box", "flaps"])
def test_a_mesh_does_not_depend_on_the_meshes_made_before_it(kind, quadratic):
    def build():
        if kind == "box":
            return BoxSurfaceMesh((0, 0, 0), (1, 2, 3), 2, 3, 4, quadratic=quadratic).generate()
        return MultiFlapMesh(n_flaps=2, flap_width=0.1, flap_height=1.0, x_spacing=1.0, quadratic=quadratic).generate()

    SquareShapeMesh(1.0, 1.0, 2, 2).generate()
    first = build()
    second = build()
    np.testing.assert_array_equal(first.coords_array, second.coords_array)
    assert [e.node_ids for e in first.elements] == [e.node_ids for e in second.elements]
    assert {k: v.node_ids for k, v in first.node_sets.items()} == {k: v.node_ids for k, v in second.node_sets.items()}
    if kind == "box":
        top = np.array([first.get_node_by_id(i).coords for i in first.node_sets["top"].node_ids])
        assert np.ptp(top, axis=0).min() == 0.0  # a face
        for element in first.elements:  # inside one face each: the nodes are the right ones
            assert np.ptp(element.node_coords, axis=0).min() == pytest.approx(0.0, abs=1e-12)
            assert np.ptp(element.node_coords, axis=0).max() < 1.0


@pytest.mark.parametrize("triangular", [False, True])
@pytest.mark.parametrize("solver", [LinearStaticSolver, ModalSolver])
def test_quadratic_shells_are_refused(solver, triangular):
    mesh = SquareShapeMesh(1.0, 1.0, 2, 2, quadratic=True, triangular=triangular).generate()
    with pytest.raises(ValueError, match="quadratic: false"):
        solver(mesh, _model())


# --- rigid rotor ------------------------------------------------------------------------------------------------------------


def test_standalone_bem_writes_its_three_files(tmp_path):
    from aeroelast.solvers.bem.standalone import BEMStandaloneSolver

    mesh = SquareShapeMesh(1.0, 1.0, 2, 2).generate()
    SquareShapeMesh(1.0, 1.0, 2, 2).generate()
    solver = BEMStandaloneSolver(mesh, {"bem": {}})
    ones = np.ones(3)
    solver.bem_result = SimpleNamespace(
        r=ones, Np=ones, Tp=ones, alpha=ones, cl=ones, cd=ones, a=ones, ap=ones, thrust=1.0, torque=2.0, power=3.0
    )
    solver.nodal_forces = np.arange(3.0 * mesh.node_count).reshape(-1, 3)
    solver._export(str(tmp_path), {"force_error": 0.0})
    assert (tmp_path / "bem_sectional_loads.csv").is_file() and (tmp_path / "bem_global_loads.csv").is_file()
    data = meshio.read(tmp_path / "bem_nodal_forces.vtu")
    np.testing.assert_array_equal(data.point_data["Force"], solver.nodal_forces)
    assert [block.type for block in data.cells] == ["quad"]
    np.testing.assert_array_equal(data.cells[0].data, [e.node_ids for e in mesh.elements])


# --- small ------------------------------------------------------------------------------------------------------------------


def test_window_log_states_the_iterations_of_the_window(caplog):
    fp = pytest.importorskip("aeroelast.solvers.bem.fsi_participant")
    p = object.__new__(fp.BEMFSIParticipant)
    p._tip_node_idx, p._window_count = 0, 7
    result = SimpleNamespace(thrust=1.0, torque=1.0, power=1.0)
    with caplog.at_level(logging.INFO, logger=fp.logger.name):
        p._log_window(result, np.zeros((1, 3)), 0.07, iterations=4)
    assert "window=7 | iters=4" in caplog.text


def test_template_body_force_is_an_acceleration():
    from aeroelast.cli.run_fsi import render_template

    text = render_template("SquareShapeMesh")
    line = next(line for line in text.splitlines() if "body_forces" in line)
    assert "-9.81" in line and "m/s2" in line and "9810" not in text
    assert yaml.safe_load(text)["mesh"]["generator"]["params"]["quadratic"] is False


@pytest.mark.parametrize("generator", ["SquareShapeMesh", "BoxSurfaceMesh", "MultiFlapMesh"])
def test_the_mesh_and_material_of_each_simple_template_solve(generator, tmp_path, monkeypatch):
    """The template is a coupled case; without the partner its mesh, material and supports must run in the uncoupled dynamic solver."""
    from aeroelast.cli.run_fsi import render_template
    from aeroelast.solvers.fsi.runner import FSIRunner

    case = yaml.safe_load(render_template(generator))
    case["solver"].update(type="LinearDynamic", total_time=0.005, time_step=0.001)
    case.pop("coupling")
    tip = "flaps_top" if generator == "MultiFlapMesh" else "top"
    case["loads"] = {"nodal": [{"nodeset": tip, "value": [0.0, 0.0, 1.0, 0.0, 0.0, 0.0]}]}
    monkeypatch.chdir(tmp_path)
    (tmp_path / "case.yaml").write_text(yaml.safe_dump(case))
    runner = FSIRunner(str(tmp_path / "case.yaml"), str(tmp_path))
    runner.run()
    u = np.asarray(runner.solver.u).reshape(-1, 6)
    assert np.all(np.isfinite(u)) and u[:, 2].max() > 0.0


def test_rotor_documentation_names_no_dead_key():
    from aeroelast.solvers.fsi.rotor import LinearDynamicFSIRotorCorotationalSolver as Rotor

    source = Path(__import__("inspect").getsourcefile(Rotor)).read_text(encoding="utf-8")
    assert "restart_force_grace_windows" not in source
    assert "solver.solver_type" not in Rotor.__doc__
