"""Arithmetic of ``tools/l5tw_t134_section.py`` (L5 T134): the cut, rigid-section kinematics, the rigid fit, the R load and the shear-centre formula, on synthetic sections."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t134_section as T  # noqa: E402


def box_tube(n_layers: int = 4, dz: float = 1.0):
    """A 3 x 1 box section with two one-element-high webs at x = 1 and x = 2 (caps two elements wide): ``(X, cells (E, 4), is_skin_node)``; every node is a skin node."""
    ring = np.array(
        [[0, 0], [1, 0], [1.5, 0], [2, 0], [3, 0], [3, 1], [2, 1], [1.5, 1], [1, 1], [0, 1]], float
    )
    m = len(ring)
    X = np.array([[x, y, k * dz] for k in range(n_layers + 1) for x, y in ring])
    cells = []
    for k in range(n_layers):
        lo, hi = m * k, m * (k + 1)
        cells += [[lo + i, lo + (i + 1) % m, hi + (i + 1) % m, hi + i] for i in range(m)]
        cells += [[lo + 1, lo + 8, hi + 8, hi + 1], [lo + 3, lo + 6, hi + 6, hi + 3]]
    return X, np.array(cells), np.ones(len(X), bool)


def rigid_field(X, a, th, c):
    return np.asarray(a, float) + np.cross(np.asarray(th, float), np.asarray(X, float) - c)


def test_skin_classification_and_closed_cut_with_four_corners():
    X, cells, skin_node = box_tube()
    skin = T.skin_elements(cells, skin_node)
    assert skin.sum() == 10 * 4 and (~skin).sum() == 2 * 4
    cut = T.cut_plane(X, cells[skin], 1.5, T.junction_edges(cells))
    assert cut["closed"] and len(cut["P"]) == 10
    assert np.allclose(cut["P"][:, 2], 1.5) and np.isclose(cut["w"].sum(), 8.0)
    pts = T.section_points(cut)
    assert sorted(np.round(cut["P"][pts["corners"], 0]).tolist()) == [1.0, 1.0, 2.0, 2.0]
    assert np.isclose(cut["P"][pts["te"], 0], 0.0) and np.isclose(cut["P"][pts["le"], 0], 3.0)
    assert len(pts["box"]) == 6 and len(pts["te1"]) == 2 and len(pts["te2"]) == 2


def test_cut_displacement_is_the_edge_interpolation():
    X, cells, skin_node = box_tube()
    cut = T.cut_plane(X, cells[T.skin_elements(cells, skin_node)], 1.25, T.junction_edges(cells))
    U = np.column_stack([X[:, 2] ** 1, 2.0 * X[:, 2], 0.0 * X[:, 2]])
    assert np.allclose(T.cut_values(cut, U), [1.25, 2.5, 0.0])


def test_rigid_fit_recovers_a_rigid_motion_and_a_known_distortion():
    X, cells, skin_node = box_tube()
    cut = T.cut_plane(X, cells[T.skin_elements(cells, skin_node)], 2.5, T.junction_edges(cells))
    P, w = cut["P"], cut["w"]
    c = np.array([1.5, 0.5, 2.5])
    u = rigid_field(P, [0.01, -0.02, 0.003], [0.0, 0.0, 0.004], c)
    fit = T.rigid_fit(P, u, w)
    assert np.isclose(fit["theta"], 0.004) and np.abs(fit["residual"]).max() < 1e-15
    assert np.allclose(T.rigid_at(fit, c[:2]), [0.01, -0.02])
    # a pure in-plane strain about the centroid of a doubly symmetric cut is orthogonal to the three rigid modes
    d = 1e-3 * np.column_stack([P[:, 0] - 1.5, -(P[:, 1] - 0.5)])
    fit = T.rigid_fit(P, u + np.column_stack([d, np.zeros(len(P))]), w)
    assert np.isclose(fit["theta"], 0.004) and np.allclose(fit["residual"], d, atol=1e-15)
    assert np.isclose(T.affine_rotation(P, u, w), 0.004)
    # a shear strain has an antisymmetric part: the affine read sees half of it, the rigid fit a weighted share
    g = 1e-3 * np.column_stack([P[:, 1] - 0.5, np.zeros(len(P)), np.zeros(len(P))])
    assert np.isclose(T.affine_rotation(P, u + g, w), 0.004 - 0.5e-3)


def test_beam_kinematics_at_a_point_off_a_sloped_axis():
    z = np.linspace(0.0, 10.0, 21)
    axis = np.column_stack([0.02 * z, 0.1 * z, z])  # straight, sloped
    u_ax = np.column_stack([0.0 * z, 0.01 * z**2, 0.0 * z])
    th = np.column_stack([-0.02 * z, 0.0 * z, 0.003 * z])
    beam = T.BeamAxis(z, axis, u_ax, th)
    s = 4.0
    a = np.array([0.02 * s, 0.1 * s, s])
    t = np.array([0.02, 0.1, 1.0]) / np.linalg.norm([0.02, 0.1, 1.0])
    off = (
        np.cross(t, [0.0, 1.0, 0.0]) * 0.7 + np.cross(t, np.cross(t, [0.0, 1.0, 0.0])) * 0.2
    )  # in the section normal to t
    want = np.array([0.0, 0.01 * s**2, 0.0]) + np.cross([-0.02 * s, 0.0, 0.003 * s], off)
    assert np.allclose(beam.displacement(a + off), want, atol=1e-10)
    assert np.isclose(beam.foot_z(a + off), s, atol=1e-9)


def test_rotation_vector_of_wiener_milenkovic_parameters():
    phi = 0.3
    c = 4.0 * np.tan(phi / 4.0) * np.array([[0.0, 0.6, 0.8]])
    assert np.allclose(T.wm_to_rotvec(c), phi * np.array([[0.0, 0.6, 0.8]]))
    assert np.allclose(T.wm_to_rotvec(np.zeros((2, 3))), 0.0)


def test_rigid_loads_have_exact_resultants_before_and_after_the_nodal_split():
    X, cells, skin_node = box_tube()
    cut = T.cut_plane(X, cells[T.skin_elements(cells, skin_node)], 1.3, T.junction_edges(cells))
    ref = np.array([0.4, 0.2, 1.3])
    for kind, f_want, m_want in (
        ("force", [0.0, 1.0, 0.0], None),
        ("torque", [0.0, 0.0, 0.0], 1.0),
    ):
        fp = T.rigid_loads(cut["P"], cut["w"], kind)
        fn = T.to_nodes(cut, fp, len(X))
        for pos, f in ((cut["P"], fp), (X, fn)):
            F, M = T.resultant(pos, f, ref)
            assert np.allclose(F, f_want, atol=1e-14)
            if kind == "force":  # through the weighted centroid of the cut
                cen = (cut["w"] @ cut["P"]) / cut["w"].sum()
                assert np.isclose(M[2], (cen[0] - ref[0]) * 1.0, atol=1e-14)
            else:
                assert np.isclose(M[2], m_want, atol=1e-14)
    assert np.isclose(
        T.line_of_action(cut["P"], T.rigid_loads(cut["P"], cut["w"], "force"), ref), 1.5 - 0.4
    )


def test_shear_centre_formula_on_a_section_with_a_known_shear_centre():
    # a rigid section on two flap springs k1 at x1, k2 at x2: stiffness centre x_sc = (k1 x1 + k2 x2) / (k1 + k2)
    k1, x1, k2, x2 = 3.0e6, -1.0, 1.0e6, 2.0
    x_sc = (k1 * x1 + k2 * x2) / (k1 + k2)
    K = np.array(
        [[k1 + k2, k1 * x1 + k2 * x2], [k1 * x1 + k2 * x2, k1 * x1**2 + k2 * x2**2]]
    )  # dofs: flap translation at x = 0, rotation
    for x_a in (-0.5, 0.0, 0.9):
        th_f = np.linalg.solve(K, [1.0, x_a])[1]
        th_t = np.linalg.solve(K, [0.0, 1.0])[1]
        assert np.isclose(T.shear_centre_position(x_a, th_f, th_t), x_sc)
    with pytest.raises(ValueError):
        T.shear_centre_position(0.0, 1.0, 0.0)


def test_compliance_weighted_shear_centre_line():
    z = np.linspace(0.0, 10.0, 101)
    assert np.allclose(T.weighted_sc(z, np.full(101, 0.12), 1.0 + z)[1:], 0.12)
    x = np.where(z < 5.0, 0.0, 1.0)
    got = T.weighted_sc(z, x, np.ones(101))
    assert np.isclose(got[-1], 0.5, atol=0.01) and np.isclose(got[40], 0.0)
    # band-local value from increments
    th_t = np.cumsum(np.ones(101)) * 0.1
    th_f = -np.cumsum(x) * 0.1  # force on the axis: theta_F' = -x_sc theta_T'
    assert np.isclose(T.band_sc(0.0, th_f[[60, 90]], th_t[[60, 90]]), 1.0)


def test_lever_fit_separates_a_shear_centre_from_a_bend_twist_slope():
    lever = np.array([5.0, 17.0, 29.0, 41.0])
    got = T.lever_fit(0.12 - 0.004 * lever, lever)
    assert (
        np.isclose(got["x_sc"], 0.12)
        and np.isclose(got["b"], 0.004)
        and got["residual_max"] < 1e-12
    )
