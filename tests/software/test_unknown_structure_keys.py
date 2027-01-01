"""A key of the structure file that nothing reads is named in one warning; a key that is read never is."""

from __future__ import annotations

import logging
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

from aeroelast.core import config as config_module
from aeroelast.core.config import FSISimulationConfig

REPO = Path(__file__).resolve().parents[2]


def _case():
    return {
        "mesh": {"source": "generator", "generator": {"type": "GmshBladeMesh", "params": {"yaml_file": "b.yaml", "chord_divisions": 20}}},
        "solver": {"type": "LinearStatic"},
        "boundary_conditions": {"dirichlet": [{"nodeset": "RootNodes", "value": 0.0}], "body_forces": [{"value": [0, 0, -9.81]}]},
        "loads": {"nodal": [{"nodeset": "TipNodes", "value": [0.0, 1.0, 0.0]}]},
        "elements": {"family": "SHELL"},
        "output": {"folder": "results"},
        "postprocess": {"flow_velocity": 10.0},
    }


def _warnings(case, caplog):
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        FSISimulationConfig.from_dict(case)
    return [r.getMessage() for r in caplog.records]


def test_every_misspelled_key_is_named_with_its_path_in_one_warning(caplog):
    case = _case()
    case["mesh"]["generator"]["params"]["web_min_thicknes"] = 0.002
    case["mesh"]["renumbr"] = "rcm"
    case["solver"]["num_mode"] = 3
    case["boundary_conditions"]["dirichlet"][0]["component"] = [0]
    case["loads"]["nodal"][0]["valeu"] = 1
    case["elements"]["thicknes"] = 0.1
    case["output"]["write_intervall"] = 1.0
    case["postproces"] = {}
    messages = _warnings(case, caplog)
    assert len(messages) == 1
    for path in (
        "mesh.generator.params.web_min_thicknes", "mesh.renumbr", "solver.num_mode", "boundary_conditions.dirichlet[0].component",
        "loads.nodal[0].valeu", "elements.thicknes", "output.write_intervall", "postproces",
    ):
        assert path in messages[0]
    assert "did you mean web_min_thickness?" in messages[0]


def test_a_correct_case_gives_no_warning(caplog):
    assert _warnings(_case(), caplog) == []


def test_generator_keys_are_those_the_runner_forwards():
    from aeroelast.core.mesh import gmsh_blade
    from aeroelast.solvers.fsi import runner

    keys = config_module.GENERATOR_PARAM_KEYS
    assert set(runner._BLADE_MESH_FORWARD_KEYS) <= keys["BladeMesh"]
    assert set(runner._ROTOR_MESH_FORWARD_KEYS) <= keys["RotorMesh"]
    assert set(gmsh_blade._GMSH_SIZING_KEYS) <= keys["GmshBladeMesh"]


def test_templates_and_tracked_cases_have_only_keys_that_are_read():
    from aeroelast.cli.run_fsi import GENERATOR_TEMPLATES, render_template

    for name in GENERATOR_TEMPLATES:
        assert config_module.unknown_case_keys(yaml.safe_load(render_template(name))) == []
    if shutil.which("git") is None:  # some compute nodes have no git
        pytest.skip("git is not installed here")
    listed = subprocess.run(["git", "ls-files", "cases/*.yaml", "examples/*.yaml"], cwd=REPO, capture_output=True, text=True)
    if listed.returncode != 0:
        pytest.skip("not a git checkout")
    unknown = {}
    for name in listed.stdout.split():
        case = yaml.safe_load((REPO / name).read_text(encoding="utf-8"))
        if isinstance(case, dict) and "solver" in case and "mesh" in case:
            found = config_module.unknown_case_keys(case)
            if found:
                unknown[name] = found
    assert unknown == {}


# --- the blade file decides the blade count and the hub radius --------------------------------------------------------------

BLADE = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"  # 3 blades, hub radius 3.97 m


@pytest.mark.parametrize(
    ("stated", "named"),
    [({"n_blades": 2}, ("n_blades", "2", "3")), ({"hub_radius": 5.0}, ("hub_radius", "5", "3.97")),
     ({"n_blades": 3, "hub_radius": 3.97}, None), ({}, None)],
)
def test_a_value_that_differs_from_the_blade_file_is_reported_and_not_used(caplog, stated, named):
    from aeroelast.models.blade.aerodynamics import load_blade_aero

    with caplog.at_level(logging.WARNING, logger="aeroelast.models.blade.aerodynamics"):
        aero = load_blade_aero(str(BLADE), **stated)
    assert aero.n_blades == 3 and aero.hub_radius == pytest.approx(3.97)
    messages = [r.getMessage() for r in caplog.records]
    if named is None:
        assert messages == []
    else:
        assert len(messages) == 1 and all(text in messages[0] for text in named)


# --- rotor keys -------------------------------------------------------------------------------------------------------------


def test_rotor_keys_the_solver_reads_are_accepted_and_reach_it():
    stated = {"omega_mesh_name": "HubMesh", "omega_write_data": "Speed", "ksp_omega_threshold": 1e-3}
    case = _case()
    case["solver"] = {"type": "LinearDynamicFSIRotor", "rotor": {"omega": 1.0, **stated}}
    rotor = FSISimulationConfig.from_dict(case).solver.rotor.to_dict()
    assert {key: rotor[key] for key in stated} == stated
    case["solver"]["rotor"] = {"omega": 1.0}
    rotor = FSISimulationConfig.from_dict(case).solver.rotor.to_dict()
    assert [rotor[key] for key in stated] == ["GlobalSolidMesh", "AngularVelocity", 1e-4]


# --- round trip -------------------------------------------------------------------------------------------------------------


def test_a_case_without_material_is_saved_and_read_back(tmp_path):
    case = _case()
    case["boundary_conditions"]["dirichlet"].append({"nodeset": "TipNodes", "value": 0.1, "components": [1]})
    case["bem"] = {"precone": -4.0, "hub_radius": 3.97}
    case["solver"]["rotor"] = {"omega": 1.0}
    config = FSISimulationConfig.from_dict(case)
    config.save_yaml(tmp_path / "saved.yaml")
    again = FSISimulationConfig.from_yaml(tmp_path / "saved.yaml")
    assert again.material is None
    assert again.to_dict() == config.to_dict()
    assert again.boundary_conditions == config.boundary_conditions
    assert again.loads == config.loads and again.bem == config.bem and again.elements == config.elements
