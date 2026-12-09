"""Default of the structural-velocity exchange (odd/tasks/l5-two-way.md L60, L62).

The solid write (``solver.rotor.send_velocity_to_precice``), the BEM read (``bem.structural_velocity``) and the
``Velocity`` data of the shared preCICE configuration must agree, or preCICE fails at initialize.
"""

import re
from pathlib import Path

import pytest

from aeroelast.solvers.fsi.rotor import resolve_velocity_write_data

REPO = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    ("rotor_cfg", "expected"),
    [
        ({}, "Velocity"),
        ({"send_velocity_to_precice": None}, "Velocity"),
        ({"send_velocity_to_precice": True, "velocity_write_data": "V"}, "V"),
        ({"send_velocity_to_precice": False}, None),
    ],
)
def test_rotor_solver_writes_velocity_unless_switched_off(rotor_cfg, expected):
    assert resolve_velocity_write_data(rotor_cfg) == expected


def _switch(text: str, key: str) -> bool:
    """Value of a boolean yaml key read from the text (the templates are not valid yaml); absent means on."""
    found = re.findall(rf"^\s+{key}:\s*(true|false)\b", text, flags=re.MULTILINE)
    assert len(found) <= 1, f"{key} set {len(found)} times"
    return found != ["false"]


CASES = [
    ("cases/l5_twoway_rated", "fluid/fluid.yaml", "solid/solid.yaml", "precice-config.xml", True),
    ("cases/l5_twoway_rated/smoke", "fluid.yaml", "solid.yaml", "precice-config.xml", True),
    ("tools/l5tw_t5_cases", "fluid.yaml.in", "solid.yaml.in", "precice-config.xml.in", True),
    ("cases/l5_oneway_rated", "fluid/fluid.yaml", "solid/solid.yaml", "precice-config.xml", False),
    ("cases/l5_oneway_rated/smoke", "fluid.yaml", "solid.yaml", "precice-config.xml", False),
    ("tools/ladder_case3_cases", "fluid.yaml.in", "solid.yaml.in", "precice-config.xml.in", False),
]


@pytest.mark.parametrize(("case", "fluid", "solid", "xml", "on"), CASES, ids=[c[0] for c in CASES])
def test_case_velocity_exchange_is_consistent(case, fluid, solid, xml, on):
    root = REPO / case
    assert _switch((root / fluid).read_text(), "structural_velocity") is on
    assert _switch((root / solid).read_text(), "send_velocity_to_precice") is on
    config = (root / xml).read_text()
    expected = {
        '<data:vector name="Velocity" />': 1,
        '<use-data name="Velocity" />': 2,
        '<read-data name="Velocity" mesh="Fluid-Mesh" />': 1,
        '<write-data name="Velocity" mesh="Solid-Mesh" />': 1,
        '<exchange data="Velocity" mesh="Solid-Mesh" from="Solid" to="Fluid" />': 1,
    }
    for element, count in expected.items():
        assert config.count(element) == (count if on else 0), element
    # never a convergence measure nor an acceleration data: 6 quoted mentions in all
    assert config.count('"Velocity"') == (6 if on else 0)


def test_unset_key_stays_off_for_the_inertial_and_stress_stiffened_solvers():
    """``RotorConfig`` hands ``None`` when the key is unset; those two solvers read it with ``bool(get(..., False))``."""
    from aeroelast.core.config import RotorConfig

    rotor = RotorConfig().to_dict()
    assert rotor["send_velocity_to_precice"] is None
    assert bool(rotor.get("send_velocity_to_precice", False)) is False
    assert resolve_velocity_write_data(rotor) == "Velocity"
