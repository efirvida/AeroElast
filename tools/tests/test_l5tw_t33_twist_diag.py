"""T140 item 5: two defects of ``tools/l5tw_t33_twist_diag.py`` found at the L5 closure (T137 B1, B2).

(a) ``production_skin_edges_inside_full_mesh`` compared SORTED skin edges with the UNSORTED edge list of the full mesh: an edge stored
    as ``(5, 2)`` was not found as ``(2, 5)`` and the flag was False on meshes where every skin edge is in the full mesh.
(b) ``junction_window`` took any ring with exactly four nodes of in-ring degree >= 3 for the two webs.  The ring at z 114.22 m (outboard
    of the web ends, z 112.22 m) has four such nodes and no web: its "window" was lent to strips 48 / 49, whose "TE-excluded" reads were
    therefore cut at a chord fraction that is no web junction.
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
T33 = pytest.importorskip("l5tw_t33_twist_diag")


def test_edges_inside_does_not_depend_on_the_orientation_of_either_list():
    full = np.array([[5, 2], [2, 3], [9, 3], [7, 8]])  # as mesh_corner_edges + an index map leave them: not ascending
    assert T33.edges_inside(np.array([[2, 5], [3, 9]]), full)
    assert T33.edges_inside(np.array([[5, 2], [9, 3]]), full)
    assert not T33.edges_inside(np.array([[2, 5], [3, 7]]), full)
    assert T33.edges_inside(np.zeros((0, 2), int), full)


def _g(deg, f, web):
    return {"deg": np.asarray(deg), "f": np.asarray(f, float), "web": np.asarray(web, bool)}


def test_four_web_junctions_give_the_window_as_before():
    g = _g([2, 3, 3, 2, 3, 3, 2], [0.0, 0.30, 0.32, 0.5, 0.70, 0.72, 1.0], [0, 1, 1, 0, 1, 1, 0])
    assert T33.junction_window(g) == pytest.approx((0.71, 0.31, 0.72, 0.30))


def test_four_degree_three_nodes_that_touch_no_web_are_not_a_window():
    g = _g([2, 3, 3, 2, 3, 3, 2], [0.0, 0.30, 0.32, 0.5, 0.70, 0.72, 1.0], [0, 0, 0, 0, 0, 0, 0])
    assert T33.junction_window(g) is None
    g["web"][[1, 2, 4]] = True  # three of the four on a web: still not the two webs
    assert T33.junction_window(g) is None


def test_the_count_rule_is_unchanged_a_seam_ring_gets_no_window_from_the_web_mask():
    """Five degree-3 nodes, four of them on webs: ``None`` as before the fix (the fix only REMOVES windows, it never creates one)."""
    g = _g([2, 3, 3, 3, 3, 3, 2], [0.0, 0.30, 0.32, 0.5, 0.70, 0.72, 1.0], [0, 1, 1, 0, 1, 1, 0])
    assert T33.junction_window(g) is None


def test_a_geometry_without_the_web_mask_is_refused():
    with pytest.raises(KeyError):
        T33.junction_window({"deg": np.array([3, 3, 3, 3]), "f": np.array([0.1, 0.2, 0.8, 0.9])})


def test_ring_geometry_carries_the_web_mask_of_the_ring():
    ring = np.array([0, 1, 2, 3])
    X = np.array([[0.0, 0.0, 1.0], [1.0, 0.1, 1.0], [2.0, -0.1, 1.0], [3.0, 0.0, 1.0], [9.0, 9.0, 9.0]])
    m = SimpleNamespace(Xb=X, st={"all_edges": np.array([[0, 1], [2, 1], [2, 3]])}, touches_web=np.array([False, True, False, True, True]))
    g = T33.ring_geometry(m, ring)
    assert g["web"].tolist() == [False, True, False, True] and g["deg"].tolist() == [1, 2, 2, 1]
