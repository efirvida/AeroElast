"""The inertial rotor FSI solver was removed (odd/tasks/remove-inertial-rotor-solver.md, S1-S3).

A yaml that still asks for ``LinearDynamicFSIRotorInertial`` is refused at config load, naming the solver to use;
the corotational solver and its legacy alias ``LinearDynamicFSIRotor`` load and dispatch as before.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from aeroelast.core.config import FSISimulationConfig, SolverConfig, SolverType

REPO = Path(__file__).resolve().parents[1]
BASE_YAML = REPO / "tests/IEA15MW/ch6_prepared_cases/solid_corotational_dlc_1.1.yaml"
REMOVED = "LinearDynamicFSIRotorInertial"


def _config_dict(solver_type: str) -> dict:
    data = yaml.safe_load(BASE_YAML.read_text())
    data["solver"]["type"] = solver_type
    return data


def test_yaml_asking_for_the_inertial_solver_is_rejected_at_load():
    with pytest.raises(ValueError) as err:
        FSISimulationConfig.from_dict(_config_dict(REMOVED), base_path=BASE_YAML.parent)
    message = str(err.value)
    assert REMOVED in message
    assert "removed" in message
    assert "LinearDynamicFSIRotorCorotational" in message


def test_the_inertial_name_is_no_longer_a_solver_type():
    assert not hasattr(SolverType, "LINEAR_DYNAMIC_FSI_ROTOR_INERTIAL")
    assert REMOVED not in [s.value for s in SolverType]
    with pytest.raises(ValueError, match="LinearDynamicFSIRotorCorotational"):
        SolverConfig(type=REMOVED)


@pytest.mark.parametrize("name", ["LinearDynamicFSIRotor", "LinearDynamicFSIRotorCorotational"])
def test_corotational_names_still_load(name):
    config = FSISimulationConfig.from_dict(_config_dict(name), base_path=BASE_YAML.parent)
    assert config.solver.type == name


def test_corotational_alias_still_dispatches_to_the_corotational_solver(monkeypatch):
    from rich.console import Console

    from aeroelast.solvers.fsi import rotor
    from aeroelast.solvers.fsi.runner import FSIRunner

    assert rotor.LinearDynamicFSIRotorSolver is rotor.LinearDynamicFSIRotorCorotationalSolver

    built = []

    class Recorder:
        def __init__(self, mesh, model_config):
            built.append((mesh, model_config))

    monkeypatch.setattr(rotor, "LinearDynamicFSIRotorSolver", Recorder)
    runner = object.__new__(FSIRunner)
    runner.config = FSISimulationConfig.from_dict(
        _config_dict("LinearDynamicFSIRotor"), base_path=BASE_YAML.parent
    )
    runner.mesh = mesh = object()
    runner._console = Console(quiet=True)

    solver = runner._create_solver({"marker": 1})

    assert isinstance(solver, Recorder)
    assert built == [(mesh, {"marker": 1})]
