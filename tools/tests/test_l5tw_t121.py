"""L5 two-way T121 (pre-set ``logs/l5_twoway/t121/README.md``): the pure rules of ``tools/l5tw_t121.py``: the out-of-gate matrix, the process-local gate bypass (narrow, recorded, restored), the location of the
offending elements, the locality flags, the row spacing and the outcome rule."""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(REPO))
import l5tw_t121 as M  # noqa: E402


def strip_arrays(widths, dz=0.1):
    """A flat one-column strip of quads, one per width (x) with span step dz (z), skin only."""
    nodes, elements, params = [], [], []
    for k, w in enumerate(widths):
        b = len(nodes)
        z = k * dz
        nodes += [[0, 0, z], [w, 0, z], [w, 0, z + dz], [0, 0, z + dz]]
        elements.append([b, b + 1, b + 2, b + 3])
        params.append([[z, 0.0], [z, 0.01], [z + dz, 0.01], [z + dz, 0.0]])
    n = len(widths)
    return {"nodes": np.array(nodes, float), "elements": np.array(elements), "surfaces": np.array(["skin"] * n), "normals": np.tile([0.0, -1.0, 0.0], (n, 1)), "params": np.array(params, float)}


# ------------------------------------------------------------------------------------------------ matrix and pre-set
def test_the_out_of_gate_meshes_are_the_four_built_but_rejected_ones_and_never_a_matrix_mesh():
    assert set(M.OUT_OF_GATE) == {"N20_S35", "N20_S40", "N30_S35", "N30_S40"}
    assert not set(M.OUT_OF_GATE) & set(M.D.MESHES)
    assert M.EXPECTED_AR == {"N20_S35": 41, "N20_S40": 41, "N30_S35": 5, "N30_S40": 5, "N20_S30": 0}
    assert M.stamp_of("N20_S35").startswith("OUT-OF-GATE") and M.stamp_of("N20_S30").startswith("CONTROL")
    with pytest.raises(KeyError):
        M.stamp_of("N30_S20")
    assert "OUT-OF-GATE" in M.product_name("N30_S40", "K") and "CONTROL" in M.product_name("N20_S30", "Keff")


def test_check_preset_refuses_a_missing_or_altered_document(tmp_path, monkeypatch):
    monkeypatch.setattr(M, "T121", tmp_path)
    with pytest.raises(SystemExit):
        M.check_preset()
    (tmp_path / "README.md").write_text("a")
    (tmp_path / "preset_sha256.txt").write_text(hashlib.sha256(b"a").hexdigest() + "  README.md\n")
    assert M.check_preset() == hashlib.sha256(b"a").hexdigest()
    (tmp_path / "README_addendum1.md").write_text("b")
    with pytest.raises(SystemExit) as e:
        M.check_preset()
    assert e.value.code == 3


# ------------------------------------------------------------------------------------------------ the bypass
def test_the_bypass_lets_the_expected_aspect_violations_pass_records_them_and_restores_the_gate():
    import aeroelast.core.mesh.gmsh_blade as GB

    a = strip_arrays([0.1, 0.005, 0.1])
    orig = GB.final_quality_gate
    with pytest.raises(Exception, match="quality gate rejected"):
        orig(a, a["nodes"])
    with M.gate_bypassed(expected_ar=1) as reports:
        GB.final_quality_gate(a, a["nodes"])
    assert GB.final_quality_gate is orig
    assert len(reports) == 1 and reports[0]["passed"] is False and reports[0]["violations"]["ar_above_limit"] == 1
    assert reports[0]["limits"]["max_ar"] == 10.0  # the gate's own limits, not moved
    assert [e["element"] for e in reports[0]["offending"]] == [1]
    with pytest.raises(Exception, match="quality gate rejected"):
        GB.final_quality_gate(a, a["nodes"])


def test_the_bypass_still_rejects_another_count_or_another_kind_of_violation_and_restores_on_error():
    import aeroelast.core.mesh.gmsh_blade as GB

    orig = GB.final_quality_gate
    a = strip_arrays([0.1, 0.005, 0.1])
    with pytest.raises(Exception, match="quality gate rejected"), M.gate_bypassed(expected_ar=2):
        GB.final_quality_gate(a, a["nodes"])
    assert GB.final_quality_gate is orig
    b = strip_arrays([0.1, 0.005, 0.1])
    b["normals"][0] *= -1.0  # a non-positive Jacobian
    with pytest.raises(Exception, match="quality gate rejected"), M.gate_bypassed(expected_ar=1):
        GB.final_quality_gate(b, b["nodes"])
    assert GB.final_quality_gate is orig


def test_no_source_file_of_the_package_is_written_by_the_tool():
    text = (REPO / "tools/l5tw_t121.py").read_text()
    assert "raise_on_fail=False" in text and "DEFAULT_LIMITS[" not in text


# ------------------------------------------------------------------------------------------------ where they are
def test_the_offending_elements_are_located_with_their_aspect_height_and_chart_position():
    a = strip_arrays([0.1, 0.005, 0.1, 0.008])
    off = M.offending_elements(a, a["nodes"])
    assert [e["element"] for e in off] == [1, 3]
    assert off[0]["aspect"] == pytest.approx(20.0) and off[0]["z_min_m"] == pytest.approx(0.1) and off[0]["z_max_m"] == pytest.approx(0.2)
    assert off[0]["surface"] == "skin" and off[0]["chart_q"] == pytest.approx([0.0, 0.01])
    assert off[0]["shortest_edge_m"] == pytest.approx(0.005)


def test_the_locality_flags_are_direct_near_and_clear():
    f = M.strip_flags([5.0, 7.2, 9.0, 10.0, 14.0, 60.0], (7.156, 9.601), 5.0)
    assert f == ["NEAR", "DIRECT", "DIRECT", "NEAR", "NEAR", "CLEAR"]
    assert M.strip_flags([5.0, 60.0], None, 5.0) == ["CLEAR", "CLEAR"]


def test_a_radius_takes_the_worst_flag_of_its_two_strips_and_of_the_reference_strips():
    r = np.array([10.0, 20.0, 30.0, 40.0, 50.0])
    flags = ["DIRECT", "CLEAR", "CLEAR", "CLEAR", "CLEAR"]
    assert M.radius_flag(r, flags, r_read=45.0, r_ref=25.0) == "CLEAR"
    assert M.radius_flag(r, flags, r_read=45.0, r_ref=15.0) == "DIRECT"
    assert M.radius_flag(r, ["CLEAR", "NEAR", "CLEAR", "CLEAR", "CLEAR"], r_read=45.0, r_ref=25.0) == "NEAR"


def test_the_mean_rows_per_chord_count_the_rows_of_a_segment():
    rows = np.arange(0.0, 10.01, 0.1)
    assert M.mean_spacing(rows, 2.0, 8.0) == pytest.approx(0.1)
    rows2 = np.concatenate([np.arange(0.0, 5.0, 0.1), np.arange(5.0, 10.01, 0.05)])
    assert M.mean_spacing(rows2, 6.0, 8.0) == pytest.approx(0.05)
    assert 0.05 < M.mean_spacing(rows2, 2.0, 8.0) < 0.1


def test_the_rows_are_those_of_the_trailing_edge_line_not_every_distinct_node_height():
    a = strip_arrays([0.1, 0.1, 0.1])
    a["params"][:, 1:3, 0] += 0.003  # the other corners of a slightly inclined row: not rows of their own
    a["params"][:, :, 0] /= M.T112.L_BLADE
    assert M.skin_rows_z(a) == pytest.approx([0.0, 0.1, 0.2, 0.3], abs=1e-6)


# ------------------------------------------------------------------------------------------------ the outcome
def test_the_outcome_is_settled_only_with_both_levels_inside_the_band_of_s30():
    assert M.outcome(-2.0, -2.01, -1.99, "CLEAR")["label"] == M.WITHIN
    o = M.outcome(-2.0, -2.01, -2.05, "CLEAR")
    assert o["label"] == M.OUTSIDE and o["pattern"] == "ONE-SIGNED" and o["band_deg"] == pytest.approx(0.02) and o["d40_deg"] == pytest.approx(-0.05)
    assert M.outcome(-2.0, -2.05, -2.0, "CLEAR")["label"] == M.OUTSIDE
    assert M.outcome(-2.0, -2.05, -2.0, "CLEAR")["pattern"] == "ALTERNATING"
    assert M.outcome(-0.27, -0.2795, -0.27, "CLEAR")["label"] == M.WITHIN  # the absolute floor, 0.01 deg
    assert M.outcome(-2.0, float("nan"), -2.0, "CLEAR")["label"] == "NOT EVALUABLE"


def test_a_flagged_read_is_never_labelled_as_within_or_outside():
    for flag in ("DIRECT", "NEAR"):
        assert M.outcome(-2.0, -2.0, -2.0, flag)["label"] == M.FLAGGED
