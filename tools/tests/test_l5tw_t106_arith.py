"""L5 T106 stage 1 (``tools/l5tw_t106_arith.py``): the pure parts.  Written BEFORE the module existed (RED first).

* ``to_local``: a global vector at angle 0 appears at the local angle +twist (the frame is rotated by -twist, T102);
* ``strip_moments``: bending-moment resultants from strip forces and couples by statics (``M(s) = sum_j [ (z_j - s) z x F_j + C_j ]`` in BeamDyn axes);
* ``predicted_increment``: ``deg int_0^{z_s} (M1 x' + M2 y') / GJ dz`` (constant integrand = closed form; zero without slope);
* ``plane_keys``: the through-thickness line of every node of a solid section plane (flange lines along y, vertical-wall lines along x): equal weights per line;
  and the equalised read of a rigid in-plane motion of a real level-Z plane is exact.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t105_solid as S  # noqa: E402
import l5tw_t106_arith as A  # noqa: E402
import l5tw_t106_core as C  # noqa: E402


def test_to_local_rotates_by_plus_twist():
    v = A.to_local(np.array([[1.0, 0.0]]), np.array([30.0]))
    assert v[0] == pytest.approx([np.cos(np.radians(30)), np.sin(np.radians(30))], rel=1e-14)
    assert A.to_local(np.array([[0.3, -0.2]]), np.array([0.0]))[0] == pytest.approx([0.3, -0.2], rel=1e-14)


def test_strip_moments_statics():
    z_s = np.array([10.0, 20.0])
    F = np.array([[2.0, 0.0, 0.0], [0.0, 3.0, 0.0]])  # BeamDyn axes: strip 1 Fx = 2, strip 2 Fy = 3
    C_ = np.array([[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]])
    zg = np.array([0.0, 5.0, 15.0, 25.0])
    M1, M2 = A.strip_moments(zg, z_s, F, C_)
    # at s = 5: strip 1 (lever 5): M2 = +5 * 2 = 10 ; strip 2 (lever 15): M1 = -15 * 3 = -45 plus the couple 0.5
    assert M2[1] == pytest.approx(5.0 * 2.0) and M1[1] == pytest.approx(-15.0 * 3.0 + 0.5)
    assert M1[3] == 0.0 and M2[3] == 0.0  # nothing outboard of s = 25
    assert M2[2] == pytest.approx(0.0) and M1[2] == pytest.approx(-5.0 * 3.0 + 0.5)  # s = 15: only strip 2 outboard


def test_predicted_increment_closed_form():
    z = np.linspace(0.0, 50.0, 501)
    M1, M2 = np.full_like(z, 2.0e4), np.full_like(z, -1.0e4)
    xs_p, ys_p = np.full_like(z, 1.0e-3), np.full_like(z, 1.0e-3)
    gj = np.full_like(z, 1.0e8)
    d = A.predicted_increment(z, M1, M2, xs_p, ys_p, gj, 30.0)
    assert d == pytest.approx(np.degrees((2.0e4 * 1e-3 - 1.0e4 * 1.0e-3) / 1.0e8 * 30.0), abs=1e-12)
    assert A.predicted_increment(z, M1, M2, 0 * xs_p, 0 * ys_p, gj, 30.0) == 0.0


def test_plane_keys_and_equalised_read_on_a_solid_plane():
    m = S.build("Z", True)
    idx = m["lattice_idx"]
    nodes = np.flatnonzero(idx[:, 2] == 2 * 10)
    keys = A.plane_keys("Z", idx[nodes, 0], idx[nodes, 1])
    assert len(np.unique(keys)) < len(nodes) and np.all(np.bincount(np.unique(keys, return_inverse=True)[1]) >= 2)
    X = m["nodes"][nodes]
    w = 4e-4
    U = np.column_stack([-w * X[:, 1] + 1e-3, w * X[:, 0] - 2e-3, np.zeros(len(X))])
    assert C.equalised_twist(X, U, keys) == pytest.approx(w, rel=1e-10)
