"""Bend-twist coupled glass beams with published dimensions, solid-model values and tests (V. Maes, PhD thesis, University of Bristol, tables 4.4 to 4.8).

The compliances are magnitudes in 1e-6 / (N m^2): S44 bending, S66 torsion, S46 coupling. Both the quadratic solid of the thesis and an independent thin-walled beam
theory must be met within 5 %. The sign of S46 only depends on which way a ply angle is counted, so its magnitude is compared. Mesh study: logs/maes_beams.
"""
import importlib.util
from pathlib import Path

import pytest

from tests.support.assertions import assert_residual_below

TOOL = Path(__file__).resolve().parents[3] / "tools/maes_beams.py"
SOLID = {"D1": (321, 499, 90.8), "D2": (449, 650, 204), "D3": (316, 455, 96.4), "D5": (571, 759, 200)}


@pytest.fixture(scope="module")
def beams():
    spec = importlib.util.spec_from_file_location("maes_beams", TOOL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("name", ["D1", "D2", "D3", "D5"])
def test_section_compliance(beams, name):
    branches = beams.section(name)
    theory = abs(beams.theory(branches)) * 1e6
    shell = abs(beams.shell(branches, 5e-3)[0]) * 1e6
    solid = SOLID[name]
    pairs = ((0, 0), (1, 1), (0, 1))
    to_solid = max(abs(shell[ij] / ref - 1) for ij, ref in zip(pairs, solid, strict=True))
    to_theory = max(abs(shell[ij] / theory[ij] - 1) for ij in pairs)
    assert_residual_below(to_solid, tol=0.05, reference_name="quadratic solid model of the thesis (tables 4.4 to 4.8)",
                          kind="paper", what=f"{name}: S44, S66, S46, largest difference")
    assert_residual_below(to_theory, tol=0.05, reference_name="thin-walled laminated beam theory",
                          kind="analytical", what=f"{name}: S44, S66, S46, largest difference")
