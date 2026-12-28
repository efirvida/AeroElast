"""The case files of ``examples/`` load, name files that exist, use keys that are read, and agree with each other.

Nothing is meshed and nothing is solved: these tests keep the examples from going stale when a key, a default or a path changes.
"""

from __future__ import annotations

import logging
import os
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
import yaml

from aeroelast.core.config import FSISimulationConfig, PreciceConfigInfo
from aeroelast.core.mesh.cone import cone_pivot, structure_precone
from aeroelast.core.mesh.gmsh_blade import gmsh_blade_from_config
from aeroelast.solvers.bem.case_keys import unread_case_keys

EXAMPLES = Path(__file__).resolve().parents[2] / "examples"
STRUCTURAL = EXAMPLES / "blade_static_modal"
COUPLED = EXAMPLES / "rotor_bem_coupled"
SOLID_CASES = [STRUCTURAL / "modal.yaml", STRUCTURAL / "static_tip_load.yaml", COUPLED / "solid.yaml"]
ALL_CASES = [*SOLID_CASES, COUPLED / "fluid.yaml"]
BLADE_NODE_SETS = {"RootNodes", "TipNodes", "allOuterShellNods", "allWebNods"}


def _read(path: Path) -> dict:
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def _ids(path: Path) -> str:
    return f"{path.parent.name}/{path.name}"


def _precice() -> ET.Element:
    """The preCICE file with the namespace prefixes, which it does not declare, turned into plain names."""
    text = (COUPLED / "precice-config.xml").read_text(encoding="utf-8")
    text = re.sub(r"<(/?)([\w-]+):([\w-]+)", r"<\1\2-\3", re.sub(r"<!--.*?-->", "", text, flags=re.DOTALL))
    return ET.fromstring(text.encode("utf-8"))


def test_every_case_file_of_the_examples_is_tested():
    assert sorted(p for p in EXAMPLES.rglob("*.yaml")) == sorted(ALL_CASES)


@pytest.mark.parametrize("path", SOLID_CASES, ids=_ids)
def test_structure_case_loads_without_a_warning(path, caplog):
    with caplog.at_level(logging.WARNING):
        config = FSISimulationConfig.from_yaml(path)
    assert not caplog.records
    assert config.validate() == []
    assert config.elements.family == "SHELL"


@pytest.mark.parametrize("path", ALL_CASES, ids=_ids)
def test_blade_file_is_a_relative_path_that_exists_and_the_mesh_is_accepted(path):
    case = _read(path)
    params = case["mesh"]["generator"]["params"]
    for name in filter(None, (params["yaml_file"], case.get("blade_file"))):
        assert not Path(name).is_absolute()
        assert (path.parent / name).is_file()
    generator = gmsh_blade_from_config(params["yaml_file"], params, default_skin="mid")
    assert generator.chord_divisions == 8 and generator.web_min_thickness == 0.001
    assert generator.skin_reference == "mid"


@pytest.mark.parametrize("path", SOLID_CASES, ids=_ids)
def test_node_sets_are_those_of_a_blade_mesh(path):
    config = FSISimulationConfig.from_yaml(path)
    used = {bc.nodeset for bc in config.boundary_conditions.dirichlet} | {load.nodeset for load in config.loads.nodal}
    used |= set(config.coupling.boundaries) if config.coupling else set()
    assert used and used <= BLADE_NODE_SETS


def test_fluid_case_has_only_keys_that_are_read():
    assert unread_case_keys(_read(COUPLED / "fluid.yaml")) == {}


def test_fluid_case_states_a_rotor_speed_that_a_spinning_rotor_accepts():
    fp = pytest.importorskip("aeroelast.solvers.bem.fsi_participant")
    omega = _read(COUPLED / "fluid.yaml")["bem"]["omega"]
    fp._check_theta_source(omega["mesh"], omega["initial"])


def test_both_sides_of_the_coupled_case_describe_the_same_rotor():
    solid, fluid = _read(COUPLED / "solid.yaml"), _read(COUPLED / "fluid.yaml")
    rotor = solid["solver"]["rotor"]
    assert solid["mesh"]["generator"]["params"] == fluid["mesh"]["generator"]["params"]
    for key in ("precone", "hub_radius", "cone_structure"):
        assert solid["bem"][key] == fluid["bem"][key], key
    assert structure_precone(solid["bem"]) == -4.0
    cone_pivot(solid["bem"]["hub_radius"], rotor["rotation_center"])  # raises when the two disagree
    assert rotor["omega"] == fluid["bem"]["omega"]["initial"]
    assert rotor["n_blades"] == fluid["bem"]["n_blades"]
    assert solid["postprocess"]["flow_velocity"] == fluid["bem"]["wind_speed"]
    assert solid["postprocess"]["fluid_density"] == fluid["bem"]["air_density"]


def test_precice_configuration_matches_the_two_cases():
    solid, fluid = _read(COUPLED / "solid.yaml"), _read(COUPLED / "fluid.yaml")
    root = _precice()
    meshes = {m.get("name"): {u.get("name") for u in m.findall("use-data")} for m in root.findall("mesh")}
    assert {p.get("name") for p in root.findall("participant")} == {solid["coupling"]["participant"], fluid["participant"]}
    exchanged = {solid["coupling"]["write_data"], solid["coupling"]["read_data"], "Velocity"}
    assert meshes[solid["coupling"]["coupling_mesh"]] == exchanged
    assert meshes[fluid["coupling_mesh"]] == exchanged
    assert meshes[fluid["bem"]["omega"]["mesh"]] == {fluid["bem"]["omega"]["data"], "Theta"}
    for path in (COUPLED / "solid.yaml", COUPLED / "fluid.yaml"):
        case = _read(path)
        assert ((case.get("coupling") or case)["config_file"]) == "precice-config.xml"

    info = PreciceConfigInfo.from_xml(COUPLED / "precice-config.xml", participant="Solid")
    assert info.time.time_window_size == 0.01 and info.time.max_time == 0.2
    assert [w.name for w in info.watchpoints] == ["tip"]
    config = FSISimulationConfig.from_yaml(COUPLED / "solid.yaml")
    config.auto_complete_from_precice()
    config.validate_complete()
    assert (config.solver.total_time, config.solver.time_step) == (0.2, 0.01)


@pytest.mark.parametrize("script", ["run.sh", "clean.sh"])
def test_scripts_are_executable_and_parse(script):
    path = COUPLED / script
    assert os.access(path, os.X_OK)
    subprocess.run(["bash", "-n", str(path)], check=True)


@pytest.mark.parametrize("folder", [EXAMPLES, STRUCTURAL, COUPLED], ids=lambda p: p.name)
def test_readme_links_resolve(folder):
    text = (folder / "README.md").read_text(encoding="utf-8")
    for target in re.findall(r"\]\(([^)#]+)(?:#[^)]*)?\)", text):
        if not target.startswith("http"):
            assert (folder / target).exists(), target
