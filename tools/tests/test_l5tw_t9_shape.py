"""L5 two-way T9 (eigen gap): closed forms for ``tools/l5tw_t9_shape.py`` (no ``aeroelast`` import)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t9_shape as S  # noqa: E402

SQUARE = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])


def test_normals_of_a_plane_and_a_cylinder_patch():
    n = S.nodal_normals(SQUARE, [(0, 1, 2, 3)])
    assert np.allclose(n, [[0, 0, 1]] * 4)
    # two triangles folded about the x axis: the shared edge nodes get the bisector
    X = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    n2 = S.nodal_normals(X, [(0, 1, 2), (0, 3, 1)])
    assert np.allclose(np.linalg.norm(n2, axis=1), 1.0)
    assert np.allclose(n2[0], np.array([0, 1, 1]) / np.sqrt(2)) and np.allclose(n2[1], n2[0])


def test_node_without_element_has_zero_normal():
    n = S.nodal_normals(np.vstack([SQUARE, [5.0, 5, 5]]), [(0, 1, 2, 3)])
    assert np.all(n[4] == 0.0)


def test_warp_ratio_flat_is_zero_and_lifted_corner_matches_hand_value():
    assert S.warp_ratio(SQUARE) == 0.0
    P = SQUARE.copy()
    P[3, 2] = 0.1
    assert S.warp_ratio(P) == pytest.approx(0.1 / np.sqrt(2.01), rel=1e-14)


def test_family_split_drilling_is_rotation_about_the_normal():
    n = np.array([[0.0, 0, 1], [0, 1, 0]])
    v = np.array([[1.0, 2, 3, 0.3, 0.4, 0.5], [1, 2, 3, 0.3, 0.4, 0.5]])
    t, d, b = S.family_split(v, n)
    assert np.allclose(d, [0.5, 0.4]) and np.allclose(b, [[0.3, 0.4, 0.0], [0.3, 0.0, 0.5]]) and np.allclose(t, v[:, :3])
    sh = S.family_shares(v, n)
    assert sum(sh.values()) == pytest.approx(1.0, rel=1e-14)
    assert sh["translation"] == pytest.approx(28.0 / 29.0, rel=1e-14) and sh["drilling"] == pytest.approx(0.41 / 29.0, rel=1e-14)


def test_support_nodes_is_the_smallest_set_reaching_the_fraction():
    w = np.array([0.1, 5.0, 0.2, 3.0, 1.7])  # total 10
    assert list(S.support_nodes(w, 0.5)) == [1]
    assert list(S.support_nodes(w, 0.8)) == [1, 3]
    assert list(S.support_nodes(w, 0.99)) == [1, 3, 4, 2]


def test_element_footprint():
    conn = [(0, 1, 2, 3), (2, 3, 4, 5), (6, 7, 8)]
    f = S.element_footprint(conn, [0, 1, 2, 3, 4])
    assert f["touching"] == [0, 1] and f["inside"] == [0]


# --- l5tw_t9_eigreport helpers that need only M.X / M.conn / M.dpn ------------------------------------------------------------------------
from types import SimpleNamespace  # noqa: E402

import l5tw_t9_eigreport as ER  # noqa: E402


def test_chord_fraction_runs_zero_to_one_along_the_major_axis_of_the_slice():
    xs = np.linspace(0.0, 4.0, 9)
    X = np.array([[x, 0.1 * (i % 2), 5.0] for i, x in enumerate(xs)] + [[0.0, 0.0, 50.0]])
    M = SimpleNamespace(X=X)
    f = ER.chord_fraction(M, [0, 4, 8])
    assert sorted(np.round(f, 12).tolist()) in ([0.0, 0.5, 1.0],) or np.allclose(sorted(f), [0.0, 0.5, 1.0], atol=1e-12)


def test_rigid_in_plane_rotation_has_zero_drilling_mismatch_and_a_pure_translation_has_zero_rotation():
    X = SQUARE.copy()
    M = SimpleNamespace(X=X, conn=[[0, 1, 2, 3]], dpn=6)
    ang = 0.05
    u = np.zeros(24)
    for k in range(4):  # rigid rotation about z through the origin: u = ang * (-y, x), theta_z = ang
        u[6 * k], u[6 * k + 1], u[6 * k + 5] = -ang * X[k, 1], ang * X[k, 0], ang
    r = ER.MeshInfo.inplane_rotation_mismatch(M, u, [0])
    assert r["median_abs_inplane_rotation"] == pytest.approx(ang, rel=1e-12) and r["median_abs_theta_n"] == pytest.approx(ang, rel=1e-12)
    assert r["median_abs_mismatch"] < 1e-12
    t = np.zeros(24)
    t[0::6] = 1.0
    r0 = ER.MeshInfo.inplane_rotation_mismatch(M, t, [0])
    assert r0["median_abs_inplane_rotation"] < 1e-12 and r0["median_abs_theta_n"] == 0.0
