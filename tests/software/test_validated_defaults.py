"""The options a case file leaves out take the validated values; case data left out is an error, never a silent number.

Software contract only (which value an absent key gives, which message an incomplete case gets); no physics is judged here.
No blade is meshed: the generators are replaced by stand-ins that record what they were asked to build.
"""

from __future__ import annotations

import logging
from types import SimpleNamespace

import numpy as np
import pytest
import yaml

from aeroelast.core.config import BEMConfig, FSISimulationConfig, GmshBladeMeshParams
from aeroelast.core.mesh.cone import structure_precone
from aeroelast.core.mesh.gmsh_blade import GmshBladeMesh, gmsh_blade_from_config
from aeroelast.solvers.fsi.runner import FSIRunner

YAML = "blade.yaml"  # never read


def _case(**blocks):
    case = {
        "mesh": {"source": "generator", "generator": {"type": "GmshBladeMesh", "params": {"yaml_file": YAML, "chord_divisions": 20}}},
        "solver": {"type": "Modal"},
    }
    case.update(blocks)
    return case


# --- deformed blade axis and coned structure -------------------------------------------------------------------------------


def test_deformed_precurve_and_cone_structure_default_on():
    assert BEMConfig().deformed_precurve is True
    assert BEMConfig().cone_structure is True


def test_participant_feeds_the_deformed_axis_when_the_key_is_absent():
    fp = pytest.importorskip("aeroelast.solvers.bem.fsi_participant")
    u = np.array([[0.0, 2.0, 0.0]])
    for cfg, expected in (({}, [1.5]), ({"deformed_precurve": False}, None)):
        p = object.__new__(fp.BEMFSIParticipant)
        p._bem_cfg = cfg
        p._blade_aero = SimpleNamespace(stations=[SimpleNamespace(prebend=-0.5)])
        p._normal_dir = np.array([0.0, 1.0, 0.0])
        p._strip_node_indices = [np.array([0])]
        fed = p._compute_deformed_prebend(u)
        assert fed is None if expected is None else fed.tolist() == expected


def test_follower_load_is_accepted_without_naming_the_precurve_key():
    fp = pytest.importorskip("aeroelast.solvers.bem.fsi_participant")
    assert fp.follower_load_direction_enabled({"deformed_load_direction": True}) is True
    with pytest.raises(ValueError, match="deformed_precurve"):
        fp.follower_load_direction_enabled({"deformed_load_direction": True, "deformed_precurve": False})


def test_structure_is_coned_by_the_precone_unless_the_case_says_no():
    assert structure_precone({"precone": -4.0}) == -4.0
    assert structure_precone({"precone": -4.0, "cone_structure": False}) == 0.0
    assert structure_precone({"precone": 0.0}) == 0.0 and structure_precone({}) == 0.0


@pytest.mark.parametrize("side", ["structure", "fluid"])
def test_a_rotor_mesh_is_never_tilted_as_one_body(side):
    """The cone is one rigid rotation: right for one blade, wrong for a whole rotor."""
    from aeroelast.core.mesh.cone import check_cone_generator

    with pytest.raises(ValueError, match="cone_structure: false"):
        check_cone_generator(-4.0, "RotorMesh")
    check_cone_generator(0.0, "RotorMesh")
    check_cone_generator(-4.0, "GmshBladeMesh")

    params = {"yaml_file": YAML, "chord_divisions": 20}
    bem = {"precone": -4.0, "hub_radius": 3.97, "wind_speed": 10.0}
    mesh = {"source": "generator", "generator": {"type": "RotorMesh", "params": params}}
    with pytest.raises(ValueError, match="cone_structure: false"):
        if side == "fluid":
            from aeroelast.cli.run_bem_fsi import _build_mesh

            _build_mesh({"mesh": mesh, "bem": bem}, SimpleNamespace(parent=None))
        else:
            from aeroelast.solvers.fsi.runner import FSIRunner

            FSIRunner(FSISimulationConfig.from_dict(_case(mesh=mesh, bem=bem)))._structure_precone()


# --- the two meshes of one interface ---------------------------------------------------------------------------------------


@pytest.mark.parametrize("gen_type", ["GmshBladeMesh", "BladeMesh"])
@pytest.mark.parametrize(("stated", "expected"), [(None, "mid"), ("oml", "oml")])
def test_fluid_mesh_is_built_on_the_structure_surface(monkeypatch, tmp_path, gen_type, stated, expected):
    from aeroelast.cli.run_bem_fsi import _build_mesh

    calls = []

    class _Stop(Exception):
        pass

    def _record(**kwargs):
        calls.append(kwargs)
        raise _Stop

    monkeypatch.setattr("aeroelast.core.mesh.gmsh_blade.GmshBladeMesh", _record)
    monkeypatch.setattr("aeroelast.core.mesh.BladeMesh", _record)
    params = {"yaml_file": "/abs/blade.yaml", "chord_divisions": 20, **({"skin_reference": stated} if stated else {})}
    with pytest.raises(_Stop):
        _build_mesh({"mesh": {"source": "generator", "generator": {"type": gen_type, "params": params}}}, tmp_path / "case.yaml")
    assert calls[0]["skin_reference"] == expected


def test_case_file_mesh_gets_the_web_floor_and_the_class_does_not():
    assert gmsh_blade_from_config(YAML, {"chord_divisions": 20}, default_skin="mid").web_min_thickness == 0.001
    assert GmshBladeMeshParams(yaml_file=YAML).web_min_thickness == 0.001
    assert gmsh_blade_from_config(YAML, {"chord_divisions": 20, "web_min_thickness": None}, default_skin="mid").web_min_thickness is None
    assert GmshBladeMesh(YAML, chord_divisions=20).web_min_thickness is None


def test_a_blade_the_floor_cannot_be_applied_to_says_how_to_switch_it_off(monkeypatch):
    gen = gmsh_blade_from_config(YAML, {"chord_divisions": 20}, default_skin="mid")
    monkeypatch.setattr(gen, "_arrays", lambda: {})

    def _refuse(arrays, floor):
        raise ValueError("web0: no symmetric core")

    monkeypatch.setattr("aeroelast.core.mesh.gmsh_blade.floor_web_thickness", _refuse)
    with pytest.raises(ValueError, match="web0: no symmetric core.*web_min_thickness: null"):
        gen.generate()


def test_the_mesh_size_is_still_required():
    with pytest.raises(ValueError, match="element_size or chord_divisions"):
        gmsh_blade_from_config(YAML, {}, default_skin="mid")


# --- element family --------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("gen_type", "family"),
    [("BladeMesh", "SHELL"), ("GmshBladeMesh", "SHELL"), ("RotorMesh", "SHELL"), ("SquareShapeMesh", "PLANE")],
)
def test_element_family_follows_the_generator(gen_type, family):
    mesh = {"source": "generator", "generator": {"type": gen_type, "params": {}}}
    assert FSISimulationConfig.from_dict(_case(mesh=mesh)).elements.family == family
    for stated in ("PLANE", "SHELL"):
        assert FSISimulationConfig.from_dict(_case(mesh=mesh, elements={"family": stated})).elements.family == stated


def test_element_family_of_a_mesh_file_stays_plane():
    assert FSISimulationConfig.from_dict(_case(mesh={"source": "file", "file": {"path": "m.h5"}})).elements.family == "PLANE"


# --- wind speed ------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("solver", [{"type": "BEMStandalone"}, {"type": "BEMFSI"}, {}])
@pytest.mark.parametrize("bem", [{"omega": 0.79}, {"omega": 0.79, "wind_speed": None}])
def test_an_aerodynamic_case_without_wind_speed_is_refused(solver, bem):
    with pytest.raises(ValueError, match="bem.wind_speed"):
        FSISimulationConfig.from_dict(_case(solver=solver, bem=bem))


def test_standalone_without_a_bem_block_is_refused():
    with pytest.raises(ValueError, match="bem.wind_speed"):
        FSISimulationConfig.from_dict(_case(solver={"type": "BEMStandalone"}))


def test_a_structure_case_states_only_the_cone():
    """The structure of a coupled case carries ``bem`` for the precone and the hub; it computes no aerodynamics."""
    bem = {"precone": -4.0, "hub_radius": 3.97}
    assert FSISimulationConfig.from_dict(_case(bem=bem)).bem.wind_speed is None


def test_participant_without_wind_speed_is_refused_before_the_blade_is_read():
    fp = pytest.importorskip("aeroelast.solvers.bem.fsi_participant")
    with pytest.raises(ValueError, match="bem.wind_speed"):
        fp.build_from_config(None, {"blade_file": "missing.yaml", "bem": {"omega": 0.79}})
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = {}
    with pytest.raises(ValueError, match="bem.wind_speed"):
        p._compute_forces(np.zeros((1, 3)))


def test_participant_command_refuses_the_case_before_meshing(monkeypatch, tmp_path, caplog):
    from aeroelast.cli import run_bem_fsi

    monkeypatch.setattr(run_bem_fsi, "_build_mesh", lambda *a: pytest.fail("the mesh was built"))
    monkeypatch.chdir(tmp_path)
    (tmp_path / "fluid.yaml").write_text("bem:\n  omega: 0.79\n")
    with caplog.at_level(logging.ERROR):
        assert run_bem_fsi.main([str(tmp_path / "fluid.yaml")]) == 1
    assert "bem.wind_speed" in caplog.text


# --- nonlinear static ------------------------------------------------------------------------------------------------------


def test_nonlinear_static_case_runs_without_continuation_steps(tmp_path, monkeypatch):
    """The runner hands the solver ``None`` for every option the case leaves out; the solver then uses its own defaults."""
    pytest.importorskip("petsc4py", reason="PETSc not available")
    pytest.importorskip("_aeroelast", reason="Rust backend not available")
    from aeroelast.solvers.fsi.runner import FSIRunner

    monkeypatch.chdir(tmp_path)  # the runner writes a tip-displacement csv in the current directory

    def tip(**options):
        case = {
            "mesh": {
                "source": "generator",
                "generator": {"type": "SquareShapeMesh", "params": {"width": 1.0, "height": 0.2, "nx": 6, "ny": 2}},
            },
            "material": {"type": "isotropic", "name": "m", "E": 1.0e7, "nu": 0.3, "rho": 1.0},
            "elements": {"family": "SHELL", "thickness": 0.02},
            "solver": {"type": "NonlinearStatic", "total_time": 1.0, "time_step": 1.0, **options},
            "boundary_conditions": {"dirichlet": [{"nodeset": "left", "value": 0.0}]},
            "loads": {"nodal": [{"nodeset": "right", "value": [0.0, 0.0, 0.05]}]},
            "output": {"folder": str(tmp_path / "out"), "write_vtk": False},
        }
        path = tmp_path / "case.yaml"
        path.write_text(yaml.safe_dump(case))
        runner = FSIRunner(str(path), str(tmp_path))
        runner.run()
        return np.asarray(runner.solver.u)

    u = tip()
    assert np.max(np.abs(u)) > 0.0
    np.testing.assert_array_equal(u, tip(continuation_steps=8, continuation_max_steps=64, diagnostics=False))


# --- keys that nothing reads -----------------------------------------------------------------------------------------------

UNREAD = ("solver_type", "atol", "rtol", "stol", "max_it", "continuation", "diagnostics_every", "debug_interface")


def test_unread_solver_keys_give_one_warning_that_names_them(caplog):
    with caplog.at_level(logging.WARNING):
        FSISimulationConfig.from_dict(_case(solver={"type": "Modal", "num_modes": 4, **dict.fromkeys(UNREAD, 1)}))
    assert len(caplog.records) == 1
    for key in UNREAD:
        assert f"solver.{key}" in caplog.text
    assert "num_modes" not in caplog.text


def test_no_warning_without_unread_solver_keys(caplog):
    with caplog.at_level(logging.WARNING):
        FSISimulationConfig.from_dict(_case(solver={"type": "NonlinearStatic", "continuation_steps": 8, "diagnostics": True}))
    assert not caplog.records


@pytest.mark.parametrize("value", ["direct", "auto"])
def test_no_warning_for_a_solver_type_that_describes_what_is_done(caplog, value):
    """Existing cases carry ``solver_type: direct``; every solver factorises directly, so there is nothing to warn about."""
    with caplog.at_level(logging.WARNING):
        FSISimulationConfig.from_dict(_case(solver={"type": "Modal", "solver_type": value}))
    assert not caplog.records


# --- blades that the modelled structure stands for --------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("generator", "stated", "expected"),
    [("GmshBladeMesh", None, None), ("RotorMesh", None, 1), ("RotorMesh", 3, 3), ("GmshBladeMesh", 2, 2)],
)
def test_rotor_coefficients_count_the_blades_of_the_mesh(generator, stated, expected):
    """``None`` reaches the solver as its own default, three blades for one modelled blade; a RotorMesh holds them all."""
    rotor = {"omega": 0.8, **({} if stated is None else {"n_blades": stated})}
    config = FSISimulationConfig.from_dict(
        _case(
            mesh={"source": "generator", "generator": {"type": generator, "params": {"yaml_file": "b.yaml", "chord_divisions": 20}}},
            solver={"type": "LinearDynamicFSIRotor", "total_time": 1.0, "time_step": 0.1, "rotor": rotor},
        )
    )
    runner = object.__new__(FSIRunner)
    runner.config, runner.config_path = config, None
    runner._material, runner._blade_properties = None, None
    runner._console = SimpleNamespace(print=lambda *a, **k: None)
    assert runner._build_model_config()["solver"]["rotor"].get("n_blades") == expected


# --- templates -------------------------------------------------------------------------------------------------------------


def _printed(capsys, main, argv, monkeypatch):
    monkeypatch.setattr("sys.argv", ["prog", *argv])
    assert main() == 0
    return yaml.safe_load(capsys.readouterr().out)


def _assert_validated_blade_mesh(case):
    gen = case["mesh"]["generator"]
    assert gen["type"] == "GmshBladeMesh"
    assert gen["params"]["chord_divisions"] == 20
    assert gen["params"]["web_min_thickness"] == 0.001
    assert gen["params"]["skin_reference"] == "mid"


@pytest.mark.parametrize("command", ["aeroelast", "run_fsi"])
def test_structure_template_is_the_validated_blade(capsys, monkeypatch, caplog, command):
    import importlib

    main = importlib.import_module(f"aeroelast.cli.{command}").main
    case = _printed(capsys, main, ["--template"], monkeypatch)
    _assert_validated_blade_mesh(case)
    assert case["bem"]["cone_structure"] is True and case["bem"]["precone"] != 0.0
    with caplog.at_level(logging.WARNING):
        cfg = FSISimulationConfig.from_dict(case)
    assert not caplog.records
    assert cfg.validate() == [] and cfg.elements.family == "SHELL"
    assert cfg.solver.rotor.rotation_center == [0.0, 0.0, -case["bem"]["hub_radius"]]


@pytest.mark.parametrize("gen_type", ["SquareShapeMesh", "BoxSurfaceMesh", "MultiFlapMesh", "BladeMesh", "GmshBladeMesh", "RotorMesh"])
def test_template_of_each_generator_is_one_case_that_loads(capsys, monkeypatch, caplog, gen_type):
    from aeroelast.cli.run_fsi import main

    case = _printed(capsys, main, ["--template", "--generator", gen_type], monkeypatch)
    assert case["mesh"]["generator"]["type"] == gen_type
    with caplog.at_level(logging.WARNING):
        cfg = FSISimulationConfig.from_dict(case)
    assert not caplog.records and cfg.validate() == []


def test_fluid_template_states_a_rotor_speed_that_a_spinning_rotor_accepts():
    """A plain number is refused for a spinning rotor: it brings no rotor angle.  The template must not print one."""
    fp = pytest.importorskip("aeroelast.solvers.bem.fsi_participant")
    from aeroelast.cli import run_bem_fsi

    omega = yaml.safe_load(run_bem_fsi._TEMPLATE)["bem"]["omega"]
    fp._check_theta_source(omega["mesh"], omega["initial"])
    with pytest.raises(ValueError, match="theta"):
        fp._check_theta_source(None, omega["initial"])


def test_fluid_template_is_the_validated_blade_and_matches_the_structure(capsys, monkeypatch):
    from aeroelast.cli import run_bem_fsi, run_fsi
    from aeroelast.solvers.bem.case_keys import unread_case_keys

    assert run_bem_fsi.main(["--template"]) == 0
    fluid = yaml.safe_load(capsys.readouterr().out)
    _assert_validated_blade_mesh(fluid)
    assert fluid["bem"]["deformed_precurve"] is True and fluid["bem"]["cone_structure"] is True
    assert unread_case_keys(fluid) == {}
    structure = yaml.safe_load(run_fsi.render_template())
    for key in ("precone", "hub_radius", "cone_structure"):
        assert fluid["bem"][key] == structure["bem"][key], key
    omega = fluid["bem"]["omega"]
    assert omega == {
        "initial": structure["solver"]["rotor"]["omega"],
        "mesh": "GlobalFluidMesh",
        "data": "AngularVelocity",
        "vertex": [0.0, 0.0, 0.0],
    }
    assert fluid["mesh"]["generator"]["params"] == structure["mesh"]["generator"]["params"]
