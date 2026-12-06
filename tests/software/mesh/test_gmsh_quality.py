"""``gmsh_quality.mesh_quality_report`` on hand-built arrays with known answers (no mesher run)."""

import json

import numpy as np
import pytest

from aeroelast.core.mesh.gmsh_blade import element_areas
from aeroelast.core.mesh.gmsh_quality import element_measures, mesh_quality_report, skin_eccentricity


def _arrays(nodes, elements, offsets, thickness, surfaces=None):
    nodes, elements = np.asarray(nodes, float), np.asarray(elements, dtype=np.int64)
    ne = len(elements)
    p = nodes[np.where(elements >= 0, elements, elements[:, :1])]
    normals = np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 1])
    tri = elements[:, 3] < 0
    normals[tri] = np.cross(p[tri, 1] - p[tri, 0], p[tri, 2] - p[tri, 0])
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    params = np.zeros((ne, 4, 2))
    params[:, :, 0] = p[:, :, 2]  # eta = z
    tables = {"layups": [[["m", float(t), 0.0]] for t in thickness], "materials": {}, "surfaces": ["skin"]}
    return {"nodes": nodes, "elements": elements, "surfaces": np.array(surfaces or ["skin"] * ne), "params": params,
            "layup_id": np.arange(ne), "normals": normals, "offsets": np.asarray(offsets, float), "areas": element_areas(nodes, elements),
            "tables_json": np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8)}


def test_two_squares_folded_by_a_known_angle():
    """Two unit squares sharing the edge x = 1, the second folded up by 30 deg, laminates 0.1 and 0.3 m thick."""
    c, s = np.cos(np.radians(30.0)), np.sin(np.radians(30.0))
    nodes = [[0, 0, 0], [1, 0, 0], [1, 0, 1], [0, 0, 1], [1 + c, s, 0], [1 + c, s, 1]]
    arrays = _arrays(nodes, [[0, 3, 2, 1], [1, 2, 5, 4]], offsets=[-0.05, -0.15], thickness=[0.1, 0.3])
    report = mesh_quality_report(arrays)
    assert (report["nodes"], report["elements"], report["triangles"]) == (6, 2, 0)
    skin = report["surfaces"]["skin"]
    assert skin["aspect"]["p100"] == pytest.approx(1.0)
    assert skin["skew_deg"]["p100"] == pytest.approx(0.0, abs=1e-9)
    assert skin["warp"]["p100"] == pytest.approx(0.0, abs=1e-12)
    assert skin["t_over_h"]["p100"] == pytest.approx(0.3)
    pair = report["skin_neighbours"]
    assert pair["dihedral_deg"]["p100"] == pytest.approx(30.0)
    assert pair["sagitta_m"]["p100"] == pytest.approx(np.radians(30.0) / 8.0)
    assert pair["midplane_step_m"]["p100"] == pytest.approx(0.1)
    assert pair["size_jump"]["p100"] == pytest.approx(1.0)
    # the shared nodes average the two offsets: -0.10; each element's own corners: (own, own, -0.10, -0.10)
    assert skin_eccentricity(arrays) == pytest.approx([0.025, -0.025])


def test_stretched_skewed_quad_and_a_triangle_are_measured_separately():
    nodes = [[0, 0, 0], [2, 0, 0], [3, 0, 1], [1, 0, 1], [4, 0, 0]]
    arrays = _arrays(nodes, [[0, 3, 2, 1], [1, 2, 4, -1]], offsets=[0.0, 0.0], thickness=[0.01, 0.01])
    m = element_measures(arrays)
    assert m["quad"].tolist() == [True, False]
    assert m["aspect"][0] == pytest.approx(2.0 / np.sqrt(2.0))
    assert m["skew_deg"][0] == pytest.approx(45.0)
    assert np.isnan(m["aspect"][1]) and np.isnan(m["skew_deg"][1])
    report = mesh_quality_report(arrays)
    assert report["triangles"] == 1 and report["surfaces"]["skin"]["triangles"] == 1


def test_web_elements_do_not_enter_the_skin_pair_measures():
    nodes = [[0, 0, 0], [1, 0, 0], [1, 0, 1], [0, 0, 1], [1, 1, 0], [1, 1, 1]]
    arrays = _arrays(nodes, [[0, 3, 2, 1], [1, 2, 5, 4]], offsets=[-0.05, 0.0], thickness=[0.1, 0.02], surfaces=["skin", "web0"])
    report = mesh_quality_report(arrays)
    assert set(report["surfaces"]) == {"skin", "web0"}
    assert np.isnan(report["skin_neighbours"]["dihedral_deg"]["p100"])
    assert np.isnan(skin_eccentricity(arrays)[1])
