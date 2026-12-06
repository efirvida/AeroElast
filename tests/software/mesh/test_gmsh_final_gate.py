"""``final_quality_gate`` on hand-built flat strips (no mesher run): it gates the coordinates the model is built on."""

import json

import numpy as np
import pytest

from aeroelast.core.mesh.gmsh_blade import element_areas, final_quality_gate, mesh_from_arrays
from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import DEFAULT_LIMITS, MeshQualityError

TABLES = {
    "layups": [[["m", 0.01, 0.0]]],
    "materials": {"m": {"E": 3e10, "nu": 0.3, "G": 1.2e10, "rho": 1800.0}},
    "surfaces": ["skin", "tip_cap"],
}


def strip(surfaces=("skin", "skin")):
    """Two unit quads in the xy plane, normals +z, zero mid-plane offset."""
    nodes = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [1, 1, 0], [2, 1, 0]], float)
    elements = np.array([[0, 1, 4, 3], [1, 2, 5, 4]])
    params = np.array([[[0, 0.1], [0, 0.4], [1, 0.4], [1, 0.1]], [[0, 0.4], [0, 0.7], [1, 0.7], [1, 0.4]]], float)
    return {
        "nodes": nodes, "elements": elements, "surfaces": np.array(surfaces), "params": params,
        "layup_id": np.zeros(2, dtype=np.int64), "normals": np.tile([0.0, 0.0, 1.0], (2, 1)), "offsets": np.zeros(2),
        "areas": element_areas(nodes, elements), "tables_json": np.frombuffer(json.dumps(TABLES).encode(), dtype=np.uint8),
    }


def test_clean_mesh_passes_with_the_mesher_limits():
    a = strip()
    report = final_quality_gate(a, a["nodes"])
    assert report["passed"] and report["limits"] == DEFAULT_LIMITS
    assert not any(report["per_surface"]["skin"].values())
    mesh_from_arrays(a, "mid", renumber=None)


def test_inverted_element_is_rejected_and_attributed_to_its_surface():
    a = strip(("skin", "tip_cap"))
    a["elements"][1] = a["elements"][1][::-1]  # against its stored normal
    with pytest.raises(MeshQualityError) as err:
        final_quality_gate(a, a["nodes"])
    report = err.value.report
    assert report["per_surface"]["tip_cap"]["non_positive_jacobian"] == 1
    assert not any(report["per_surface"]["skin"].values())
    assert "tip_cap" in str(err.value) and "'skin'" not in str(err.value)


def test_the_gate_sees_the_final_coordinates_not_the_arrays_nodes():
    a = strip()
    x = a["nodes"].copy()
    x[2, 1], x[5, 1] = 0.0, 0.02  # the second quad collapses to AR 50 only at the final coordinates
    assert final_quality_gate(a, a["nodes"])["passed"]
    report = final_quality_gate(a, x, raise_on_fail=False)
    assert not report["passed"] and report["violations"]["ar_above_limit"] == 1


def test_mesh_from_arrays_enforces_the_gate_unless_told_otherwise():
    a = strip()
    a["elements"][0] = a["elements"][0][::-1]
    with pytest.raises(MeshQualityError):
        mesh_from_arrays(a, "mid", renumber=None)
    mesh, _ = mesh_from_arrays(a, "mid", renumber=None, enforce_gate=False)
    assert len(mesh.elements) == 2
