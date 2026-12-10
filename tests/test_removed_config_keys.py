"""Yaml keys that were removed because they never had an effect (odd/tasks/remove-inertial-rotor-solver.md, S5).

A yaml that still sets one of them fails at config load with a ValueError that names the key, says it never
had an effect and says to delete it; the keys that survive keep loading, and the message of the key that
belonged to the removed inertial solver is unchanged.
"""

from __future__ import annotations

from dataclasses import fields
from pathlib import Path

import pytest
import yaml

from aeroelast.core.config import FSISimulationConfig, RotorConfig
from aeroelast.solvers.fsi.linear_dynamic import LinearDynamicFSISolver

REPO = Path(__file__).resolve().parents[1]
BASE_YAML = REPO / "tests/IEA15MW/ch6_prepared_cases/solid_corotational_dlc_1.1.yaml"
SOLVER_TYPES = ["LinearDynamicFSIRotor", "LinearDynamicFSIRotorCorotational"]


def _config_dict(solver_type: str = "LinearDynamicFSIRotorCorotational") -> dict:
    data = yaml.safe_load(BASE_YAML.read_text())
    data["solver"]["type"] = solver_type
    return data


def _load(data: dict) -> FSISimulationConfig:
    return FSISimulationConfig.from_dict(data, base_path=BASE_YAML.parent)


@pytest.mark.parametrize("name", SOLVER_TYPES)
def test_rotor_key_kg_deflection_rebuild_rel_low_is_refused_at_load(name):
    data = _config_dict(name)
    data["solver"].setdefault("rotor", {})["kg_deflection_rebuild_rel_low"] = 0.005
    with pytest.raises(ValueError) as err:
        _load(data)
    assert str(err.value) == (
        "solver.rotor.kg_deflection_rebuild_rel_low never had an effect (the solver never read it) "
        "and must be deleted from the yaml; the live threshold is solver.rotor.kg_deflection_rebuild_rel_high"
    )


@pytest.mark.parametrize("name", SOLVER_TYPES)
def test_solver_option_probes_is_refused_at_load(name):
    data = _config_dict(name)
    data["solver"]["probes"] = [[0.0, 0.0, 10.0]]
    with pytest.raises(ValueError) as err:
        _load(data)
    assert str(err.value) == (
        "solver.probes was removed because it had no effect (nothing has filled its node list since 2026-04-28) "
        "and must be deleted from the yaml; to record a point of the solid over time use a <watch-point> of the "
        "participant in the preCICE config"
    )


def test_removed_inertial_rotor_key_message_is_unchanged():
    data = _config_dict()
    data["solver"].setdefault("rotor", {})["precice_displacement_mode"] = "total"
    with pytest.raises(ValueError) as err:
        _load(data)
    assert str(err.value) == (
        "solver.rotor.precice_displacement_mode belonged to the removed inertial rotor solver and must be "
        "deleted from the yaml"
    )


def test_the_high_threshold_twin_survives():
    data = _config_dict()
    data["solver"].setdefault("rotor", {})["kg_deflection_rebuild_rel_high"] = 0.02
    rotor = _load(data).solver.rotor
    assert rotor.kg_deflection_rebuild_rel_high == pytest.approx(0.02)
    d = rotor.to_dict()
    assert d["kg_deflection_rebuild_rel_high"] == pytest.approx(0.02)
    assert "kg_deflection_rebuild_rel_low" not in d


def test_removed_fields_are_gone_from_the_python_side():
    assert "kg_deflection_rebuild_rel_low" not in {f.name for f in fields(RotorConfig)}
    assert not hasattr(LinearDynamicFSISolver, "_log_probe_data")


def test_the_base_yaml_still_loads():
    assert _load(_config_dict()).solver.type == "LinearDynamicFSIRotorCorotational"
