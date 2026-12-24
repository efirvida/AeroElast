"""T122 read stage: the pure pieces."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t122_read as R


def test_element_shape_quad_and_triangle():
    X = np.array([[0, 0, 0], [0.3, 0, 0], [0.3, 0.1, 0], [0, 0.1, 0.0]])
    size, ar = R.element_shape(X, np.array([[0, 1, 2, 3], [0, 1, 2, -1]]))
    assert ar[0] == pytest.approx(3.0) and size[0] == pytest.approx(0.2)
    assert ar[1] == pytest.approx(np.hypot(0.3, 0.1) / 0.1)


def test_node_reduce_min_max():
    conn = np.array([[0, 1, 2, 3], [2, 3, 4, -1]])
    lo = R.node_reduce(conn, np.array([5.0, 1.0]), 6, np.minimum, np.inf)
    assert lo[:5].tolist() == [5, 5, 1, 1, 1] and np.isinf(lo[5])


def test_split_difference_adds_up():
    d = R.split_difference({"ring": -2.0, "box": -1.9}, {"ring": -1.8, "box": -1.89})
    assert d["ring"] == pytest.approx(0.2) and d["box"] + d["panel"] == pytest.approx(d["ring"]) and d["panel_share"] == pytest.approx(0.95)


def test_same_reads_gate_nan_pattern():
    a = [1.0, float("nan"), 2.0]
    assert R.same_reads(a, [1.0 + 1e-9, float("nan"), 2.0], 1e-6)["pass"]
    assert not R.same_reads(a, [1.0, 3.0, 2.0], 1e-6)["pass"]
    assert not R.same_reads(a, [1.1, float("nan"), 2.0], 1e-6)["pass"]


def test_zbins():
    assert R.bin_counts(np.array([1.0, 81, 93, 95, 112]), ((0, 80), (80, 92), (92, 96), (96, 118))) == {"0-80": 1, "80-92": 1, "92-96": 2, "96-118": 1}


def tube(n=48, m=9, wiggle=0.0):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    z = np.linspace(0, 1, m)
    X = np.array([[1.5 * np.cos(a), 0.3 * np.sin(a), zz + wiggle * np.sin(3 * a) * (0 < zz < 1)] for zz in z for a in t])
    conn = np.array([[j * n + i, j * n + (i + 1) % n, (j + 1) * n + (i + 1) % n, (j + 1) * n + i] for j in range(m - 1) for i in range(n)])
    return X, conn


def test_cut_twist_is_exact_for_rigid_motion_whatever_the_rows():
    X, conn = tube(wiggle=0.04)
    span = np.array([0, 0, 1.0])
    th = np.array([0.2, -0.1, 0.03])
    U = np.array([1.0, 2, 3]) + np.cross(th, X)
    r = R.cut_twist(X, U, conn, span, [0.43, 0.5001])
    assert np.allclose(r["deg"], np.degrees(0.03), atol=1e-9)


def test_cut_twist_reads_linear_twist_at_the_cut_height():
    X, conn = tube()
    U = np.column_stack([-0.1 * X[:, 2] * X[:, 1], 0.1 * X[:, 2] * X[:, 0], 0 * X[:, 0]])
    r = R.cut_twist(X, U, conn, np.array([0, 0, 1.0]), [0.33])
    assert r["deg"][0] == pytest.approx(np.degrees(0.033), abs=1e-9) and r["perimeter"][0] == pytest.approx(6.2, abs=0.2)
