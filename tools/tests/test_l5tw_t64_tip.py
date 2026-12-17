"""L5 T64: helpers of ``tools/l5tw_t64_tip.py`` (strip moments, shares, the report rows)."""

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t64_tip as K  # noqa: E402


def test_strip_moments_hand_case():
    X = np.array([[0.0, 0.0, 10.0], [0.0, 0.0, 20.0]])
    F = np.array([[3.0, 5.0, 0.0], [0.0, 2.0, 0.0]])
    strips = [SimpleNamespace(node_indices=np.array([0])), SimpleNamespace(node_indices=np.array([1])), SimpleNamespace(node_indices=np.array([], dtype=int))]
    m = K.strip_moments(X, F, strips, c0=[0.0, 0.0, 0.0], span=[0.0, 0.0, 1.0], t_hat=[1.0, 0.0, 0.0])
    # (0,0,z) x (fx, fy, 0) = (-z fy, z fx, 0): flap about +x = -z fy, torsion about +z = 0
    np.testing.assert_allclose(m["flap"], [-50.0, -40.0, 0.0])
    np.testing.assert_allclose(m["tors"], [0.0, 0.0, 0.0])
    np.testing.assert_allclose(m["force"][2], 0.0)


def test_shares_and_table():
    s = K.shares([1.0, 1.0, 2.0, 4.0], last=2)
    assert s["last"] == pytest.approx(0.5) and s["last2"] == pytest.approx(0.75) and s["total"] == pytest.approx(8.0)
    rows = {"force": np.array([[0.0, 1.0, 0.0]] * 4), "flap": np.array([1.0, 1.0, 2.0, 4.0]), "tors": np.array([1.0, 0.0, 0.0, 1.0])}
    out = K.table(rows, rows, np.arange(4.0), np.arange(4.0), np.arange(4.0), np.ones(4), np.ones(4), np.array([0.0, 1.0, 0.0]), np.array([1.0, 0.0, 0.0]), last=2)
    assert [o["strip"] for o in out[:-1]] == [2, 3] and out[0]["Fn_old"] == 1.0
    assert out[-1]["shares"]["torsion_new"]["last"] == pytest.approx(0.5)
