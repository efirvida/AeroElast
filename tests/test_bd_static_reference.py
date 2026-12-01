"""Deterministic BeamDyn static input/output checks; never launches BeamDyn."""
import importlib.util
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
SPEC = importlib.util.spec_from_file_location(
    "bd_static_reference", Path(__file__).resolve().parents[1] / "tools/bd_static_reference.py"
)
bd = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(bd)


@pytest.mark.parametrize("case,index,value", [("LC1", 0, -9.81), ("LC2", 1, 1e6), ("LC4", 2, 5e3)])
def test_loads(case, index, value):
    loads = bd.case_loads(case, 0.01)
    assert loads[index] == pytest.approx((value * 0.01, 0, 0))
    assert all(v == (0, 0, 0) for i, v in enumerate(loads) if i != index)


def test_lc3_is_the_shell_edgewise_tip_load_in_bd_axes():
    # shell (+1 MN, 0, 0) = BD (0, -1 MN, 0): BD (x,y,z) -> shell (-y,x,z)
    gravity, tip, distributed = bd.case_loads("LC3", 0.01)
    assert tip == pytest.approx((0, -1e4, 0))
    assert gravity == (0, 0, 0) and distributed == (0, 0, 0)
    assert "-10000 TipFy" in bd.driver_text("LC3", 0.01, Path("beam.dat"))


@pytest.mark.parametrize("scale", [0, -1, float("nan"), float("inf")])
def test_invalid_scale(scale):
    with pytest.raises(ValueError):
        bd.case_loads("LC2", scale)


def test_parser_reordered_channels_and_fortran_exponent():
    text = "header\nTime TipTDyr TipTDzr TipTDxr\n(s) (m) (m) (m)\n0 0 0 0\n1 -2D-3 3e-4 7.5e-2\n"
    assert bd.parse_output(text) == {"TipTDxr": 0.075, "TipTDyr": -0.002, "TipTDzr": 0.0003}


@pytest.mark.parametrize("text", ["", "Time TipTDxr\n(s) (m)\n1 2", "Time TipTDxr TipTDyr TipTDzr\n(s) (m) (m) (m)\n1 NaN 0 0"])
def test_parser_rejects_incomplete_or_nonfinite(text):
    with pytest.raises(ValueError):
        bd.parse_output(text)


@pytest.mark.parametrize("units,row", [
    ("(s) (N) (m) (m)", "1 1 0 0"),
    ("(s) (m) (m) (m)", "0 0 0 0"),
])
def test_parser_rejects_wrong_units_or_unsolved_initial_state(units, row):
    with pytest.raises(ValueError):
        bd.parse_output(f"Time TipTDxr TipTDyr TipTDzr\n{units}\n{row}\n")


def test_build_preserves_geometry_and_matrices(tmp_path, monkeypatch):
    monkeypatch.setattr(bd, "INPUTS", tmp_path)
    name = bd.build("LC4", 15, 0.001)
    beam = (tmp_path / name / 'beam.dat').read_text()
    source = bd.GEOMETRY.read_text()
    assert beam.split('(deg)\n')[1].split('---')[0] == source.split('(deg)\n')[1].split('---')[0]
    assert '1   member_total' in beam
    assert '15   order_elem' in beam
    assert 'True   SumPrint' in beam or 'True          SumPrint' in beam
    assert 'PITCH ACTUATOR' not in beam
    prop = (tmp_path / name / 'blade.dat').read_text()
    assert prop.count('MODAL DAMPING') == 1
    assert prop.split('DISTRIBUTED PROPERTIES')[1] == bd.PROPERTIES.read_text().split('DISTRIBUTED PROPERTIES')[1]
    with pytest.raises(FileExistsError):
        bd.build("LC4", 15, 0.001)


def test_driver_static_clamped_identity():
    text = bd.driver_text("LC2", 0.01, Path("beam.dat"))
    assert "False DynamicSolve" in text
    assert "1 0 0\n0 1 0\n0 0 1" in text
    assert "10000 TipFx" in text
    assert "0 omega_x\n0 omega_y\n0 omega_z" in text


def _old_build_blade(text):
    """The blade text as ``build`` produced it before the MODAL DAMPING skip (kept verbatim to prove IEA-15/22 are unchanged)."""
    import re

    from of_bd_blade_modal import replace

    prop = replace(text, 'damp_type', 0)
    prop, count = re.subn(r'^([ \t]*-+ DISTRIBUTED PROPERTIES)',
                          lambda m: ' ---------------------- MODAL DAMPING ---------------------\n'
                                    '1 n_modes - unused\n0 zeta - unused\n' + m[1], prop, count=1, flags=re.M)
    assert count == 1
    return prop


@pytest.mark.parametrize("blade", ["iea15", "iea22"])
def test_build_blade_file_is_byte_identical_to_before_for_iea15_and_iea22(tmp_path, monkeypatch, blade):
    _geometry, properties, _inputs, _logs = bd.BLADES[blade]
    assert properties.is_file()
    # the blade file does not depend on the primary file; the IEA-15 primary lives outside the repository, so any tracked primary stands in
    stand_in = Path(__file__).resolve().parents[1] / "tests/IEA34/reference/openfast/v5/IEA-3.4-130-RWT_BeamDyn_v5.dat"
    monkeypatch.setattr(bd, "INPUTS", tmp_path)
    monkeypatch.setattr(bd, "GEOMETRY", stand_in)
    monkeypatch.setattr(bd, "PROPERTIES", properties)
    assert 'MODAL DAMPING' not in properties.read_text()
    name = bd.build("LC1", 15, 0.001)
    assert (tmp_path / name / 'blade.dat').read_text() == _old_build_blade(properties.read_text())


def test_build_skips_the_modal_damping_block_when_the_blade_file_has_one(tmp_path, monkeypatch):
    v5 = Path(__file__).resolve().parents[1] / "tests/IEA34/reference/openfast/v5/IEA-3.4-130-RWT_BeamDyn_Blade_v5.dat"
    v5_primary = v5.with_name("IEA-3.4-130-RWT_BeamDyn_v5.dat")
    monkeypatch.setattr(bd, "INPUTS", tmp_path)
    monkeypatch.setattr(bd, "GEOMETRY", v5_primary)
    monkeypatch.setattr(bd, "PROPERTIES", v5)
    name = bd.build("LC1", 15, 0.001)
    prop = (tmp_path / name / 'blade.dat').read_text()
    source = v5.read_text()
    assert source.count('MODAL DAMPING') == 1 and prop.count('MODAL DAMPING') == 1
    # only the damp_type line differs (rewritten to 0); everything else, the existing MODAL DAMPING block included, is the file as written
    diff = [(a, b) for a, b in zip(prop.splitlines(), source.splitlines(), strict=True) if a != b]
    assert len(prop.splitlines()) == len(source.splitlines()) and len(diff) == 1
    assert diff[0][0].split()[:2] == ['0', 'damp_type'] and diff[0][1].split()[:2] == ['1', 'damp_type']


def test_with_modal_damping_requires_the_properties_header():
    with pytest.raises(ValueError, match="DISTRIBUTED PROPERTIES"):
        bd.with_modal_damping("no sections here\n")
    with pytest.raises(ValueError, match="DISTRIBUTED PROPERTIES"):
        bd.with_modal_damping(" ---------------------- MODAL DAMPING ----\n1 n\n0 z\n")
    text = "x\n --- DISTRIBUTED PROPERTIES\n"
    once = bd.with_modal_damping(text)
    assert once.count("MODAL DAMPING") == 1 and bd.with_modal_damping(once) == once
