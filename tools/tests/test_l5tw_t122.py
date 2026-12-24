"""T122 pure functions: normals, drilling / bending split, slope implied by the translations, panel deflection, mode location, modal split, verdict words."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t122 as T


def plate(n=6, h=0.1, rot=None):
    x, y = np.meshgrid(np.arange(n) * h, np.arange(n) * h, indexing="ij")
    X = np.column_stack([x.ravel(), y.ravel(), np.zeros(n * n)])
    conn = np.array([[i * n + j, (i + 1) * n + j, (i + 1) * n + j + 1, i * n + j + 1] for i in range(n - 1) for j in range(n - 1)])
    return (X if rot is None else X @ rot.T), conn


def rotation(axis, a):
    k = np.asarray(axis, float) / np.linalg.norm(axis)
    S = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(a) * S + (1 - np.cos(a)) * S @ S


def test_element_normals_quad_and_triangle():
    X, conn = plate(3)
    c = np.vstack([conn, [0, 3, 4, -1]])
    n, a = T.element_normals(X, c)
    assert np.allclose(np.abs(n[:, 2]), 1.0) and np.allclose(a, [0.01] * 4 + [0.005])


def test_node_normals_flat_and_folded():
    X, conn = plate(5)
    n, spread = T.node_normals(X, conn)
    assert np.allclose(np.abs(n[:, 2]), 1) and spread.max() < 1e-5
    fold = X.copy()
    right = X[:, 0] > 0.2 + 1e-9
    fold[right, 2] = X[right, 0] - 0.2  # 45 deg fold at x = 0.2
    _, spread = T.node_normals(fold, conn)
    at = np.isclose(X[:, 0], 0.2)
    assert np.allclose(spread[at], 45.0, atol=1e-6) and np.all(spread[~at] < 1e-5)


def test_node_normals_do_not_depend_on_element_orientation():
    X, conn = plate(4)
    flipped = conn.copy()
    flipped[::2] = flipped[::2, ::-1]
    _, spread = T.node_normals(X, flipped)
    assert spread.max() < 1e-5


def test_split_rotation():
    n = np.array([[0, 0, 1.0], [0, 0, 1.0], [1.0, 0, 0]])
    th = np.array([[0, 0, 2.0], [3.0, 4.0, 0], [1.0, 1.0, 0]])
    d, b = T.split_rotation(th, n)
    assert np.allclose(d, [2, 0, 1]) and np.allclose(np.linalg.norm(b, axis=1), [0, 5, 1])


@pytest.mark.parametrize("axis,ang", [((1, 2, 3), 0.7), ((0, 1, 0), 1.2)])
def test_slope_rotation_recovers_a_rigid_rotation_tangent_part(axis, ang):
    X, conn = plate(6, rot=rotation(axis, ang))
    th = np.array([0.03, -0.02, 0.05])
    U = np.cross(th, X)
    n, _ = T.node_normals(X, conn)
    nodes = np.arange(len(X))
    got = T.slope_rotation(X, U, conn, n, nodes)
    want = th - (n @ th)[:, None] * n
    assert np.allclose(got, want, atol=1e-10)


def test_slope_rotation_of_a_bent_plate_matches_the_kirchhoff_slope():
    X, conn = plate(9, h=0.05)
    U = np.zeros_like(X)
    U[:, 2] = X[:, 0] ** 2
    n, _ = T.node_normals(X, conn)
    k = 4 * 9 + 4
    got = T.slope_rotation(X, U, conn, n, np.array([k]))[0]
    assert np.allclose(got, [0, -2 * X[k, 0], 0], atol=1e-9)  # theta = grad w x n


def test_match_statistics_words():
    rng = np.random.default_rng(1)
    a = rng.normal(size=(400, 3))
    assert T.match_stats(a, a * 1.02)["word"] == "REAL PANEL SLOPE"
    assert T.match_stats(a, rng.normal(size=(400, 3)) * 0.01)["word"] == "DECOUPLED"
    assert T.match_stats(a, a * 0.5)["word"] == "PARTLY"


def test_drilling_word():
    d, b = np.array([1, 1, 0.0]), np.array([[0, 0, 0], [0.1, 0, 0], [1, 0, 0.0]])
    r = T.drilling_word(d, b, np.zeros(3, bool))
    assert r["word"] == "DRILLING" and r["n_drilling"] == 2
    r = T.drilling_word(d, b, np.array([True, True, False]))
    assert r["word"] == "BENDING" and r["n_edge"] == 2


def test_panel_deflection_is_zero_for_rigid_and_reads_a_bulge():
    t = np.linspace(0, 2 * np.pi, 40, endpoint=False)
    X = np.column_stack([np.cos(t), 0.2 * np.sin(t), np.zeros(40)])
    cap = np.abs(X[:, 0]) < 0.4
    span = np.array([0, 0, 1.0])
    U = np.array([0.1, 0.2, 0.3]) + np.cross([0, 0, 0.02], X)
    r = T.panel_deflection(X, U, cap, span)
    assert np.abs(r["residual"]).max() < 1e-12 and r["box_rotation_deg"] == pytest.approx(np.degrees(0.02))
    U2 = U.copy()
    U2[0, 1] += 0.05
    r = T.panel_deflection(X, U2, cap, span)
    assert np.linalg.norm(r["residual"][0]) == pytest.approx(0.05) and np.abs(r["residual"][1:]).max() < 1e-12


def test_mode_location():
    t = np.array([0, 3.0, 1.0, 0])
    loc = T.mode_location(t, np.array([10.0, 95.0, 96.0, 112.0]), np.array(["cap", "te", "te", "noweb"]))
    assert loc["region"] == "te" and loc["region_share"]["te"] == 1.0 and loc["z_peak_m"] == 95.0 and loc["z_mean_m"] == pytest.approx(95.25)


def test_modal_removal_is_exact_on_a_small_system():
    rng = np.random.default_rng(3)
    A = rng.normal(size=(8, 8))
    K = A @ A.T + 8 * np.eye(8)
    B = rng.normal(size=(8, 8))
    G = -0.3 * (B + B.T)
    import scipy.linalg as sl

    mu, V = sl.eigh(K + G, K)
    f = rng.normal(size=8)
    u = np.linalg.solve(K + G, f)
    a = T.modal_amplitudes(V, mu, f)
    assert np.allclose(V @ a, u)
    left = T.remove_modes(u, V, a, np.arange(8) != 0)
    assert np.allclose(left, V[:, 0] * a[0])


def test_mu_words():
    assert [T.mu_word(m) for m in (-0.1, 0.0, 0.1, 0.3, 0.8)] == ["INDEFINITE", "INDEFINITE", "NEAR-CRITICAL", "STRONGLY AMPLIFIED", "NOT AN ISSUE"]


def test_shrink_words():
    assert T.shrink_word(0.13, 0.05) == "MAIN CAUSE" and T.shrink_word(0.13, -0.05) == "MAIN CAUSE"
    assert T.shrink_word(0.13, 0.12) == "NOT THE CAUSE" and T.shrink_word(0.13, 0.08) == "PARTLY"
    assert T.shrink_word(0.13, 0.20) == "NOT THE CAUSE (GROWS)"
    assert T.shrink_word(0.004, 0.001) == "NOTHING TO EXPLAIN"


def test_principal_stress():
    p = T.principal(np.array([[2.0, 0.0, 0.0], [0.0, 0.0, 1.0]]))
    assert np.allclose(p, [[0, 2], [-1, 1]])


def test_cap_only_load_conserves_force_and_moment():
    rng = np.random.default_rng(0)
    X = rng.normal(size=(30, 3))
    f = rng.normal(size=(30, 3))
    cap = np.arange(30) < 12
    g = T.move_load(X, f, cap)
    assert np.allclose(g[~cap], 0) and np.allclose(g.sum(0), f.sum(0)) and np.allclose(np.cross(X, g).sum(0), np.cross(X, f).sum(0))


def test_node_areas_sum_to_the_skin_area_and_leave_webs_out():
    X, conn = plate(3)
    c = np.vstack([conn, [0, 3, 4, -1]])
    a = T.node_areas(X, c, np.array([True] * 4 + [False]))
    assert a.sum() == pytest.approx(0.04) and a[4] == pytest.approx(0.01) and a[0] == pytest.approx(0.0025)
