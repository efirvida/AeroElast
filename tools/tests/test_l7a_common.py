"""Unit tests of the S35 helpers (``tools/l7a_common.py``) on synthetic rings: the measurement harness must itself be right."""

from __future__ import annotations

import sys
import types
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "tools"))

l7a = pytest.importorskip("l7a_common")


def _participant(rings_xyz):
    """Minimal stand-in with the attributes ``BEMFSIParticipant._section_rotation`` and the helpers read."""
    from aeroelast.solvers.bem.fsi_participant import BEMFSIParticipant

    pts = np.vstack(rings_xyz)
    idx, start = [], 0
    for r in rings_xyz:
        idx.append(np.arange(start, start + len(r)))
        start += len(r)
    # ``_skin_edges = None``: bare point rings, no wall lengths, equal nodal weights (the named fallback; the warning is not under test)
    p = types.SimpleNamespace(_span_dir=np.array([0.0, 0.0, 1.0]), _ref_coords=pts, _strip_ring_indices=idx, _skin_edges=None, _warned_no_skin_edges=True)
    for name in ("_section_rotation", "_section_kinematics_table", "_ring_bending_rotation", "_ring_weights", "_warn_no_skin_edges"):  # the real methods (the last four since 2c248d10 / S46)
        setattr(p, name, types.MethodType(getattr(BEMFSIParticipant, name), p))
    return p


def _ellipse(z, n=24, a=1.0, b=0.2, tilt=(0.0, 0.0)):
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    x, y = a * np.cos(t), b * np.sin(t)
    return np.column_stack([x, y, z + tilt[0] * x + tilt[1] * y])


def test_rigid_rotation_field_is_phi_axis_cross_r():
    X = np.array([[1.0, 2.0, 3.0]])
    u = l7a.rigid_rotation_field(X, (1.0, 0.0, 0.0), 0.1, X0=(0.0, 0.0, 1.0))
    assert np.allclose(u, 0.1 * np.cross([1.0, 0.0, 0.0], [1.0, 2.0, 2.0]))


def test_planar_perpendicular_rings_read_zero_leak():
    p = _participant([_ellipse(z) for z in (1.0, 5.0, 9.0)])
    for axis in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0)):
        assert np.max(np.abs(l7a.bending_leak(p, axis, 0.3))) < 1e-12


@pytest.mark.parametrize("axis, slope_index", [((1.0, 0.0, 0.0), 0), ((0.0, 1.0, 0.0), 1)])
def test_tilted_ring_leaks_minus_half_phi_times_slope(axis, slope_index):
    tilt = (0.08, -0.05)
    p = _participant([_ellipse(4.0, tilt=tilt)])
    leak = l7a.bending_leak(p, axis, 0.3)[0]
    assert leak == pytest.approx(-0.5 * 0.3 * tilt[slope_index], abs=1e-12)
    assert l7a.ring_plane_slopes(p._ref_coords) == pytest.approx(tilt, abs=1e-12)


def test_torsion_about_z_is_read_back_exactly():
    p = _participant([_ellipse(2.0)])
    theta = 0.02
    X = p._ref_coords
    U = theta * np.column_stack([-X[:, 1], X[:, 0], np.zeros(len(X))])
    assert l7a.production_twist(p, U)[0] == pytest.approx(theta, abs=1e-12)


def test_tangent_twist_equals_z_fit_on_a_straight_axis_and_moves_on_a_leaning_one():
    rings = [_ellipse(z) for z in (1.0, 5.0, 9.0)]
    p = _participant(rings)
    X = p._ref_coords
    theta = 0.02
    U = theta * np.column_stack([-X[:, 1], X[:, 0], np.zeros(len(X))])
    t_straight = np.tile([0.0, 0.0, 1.0], (3, 1))
    assert np.allclose(l7a.tangent_twist(p, U, t_straight), l7a.production_twist(p, U), atol=1e-12)
    lean = np.array([np.sin(0.3), 0.0, np.cos(0.3)])
    read = l7a.tangent_twist(p, U, np.tile(lean, (3, 1)))
    assert np.all(read > 0.0) and np.all(np.abs(read - theta) > 1e-6)  # a different axis is a different reading


def test_strip_tangents_follow_the_centroid_line():
    rings = [_ellipse(z) + np.array([0.5 * z, 0.0, 0.0]) for z in (0.0, 2.0, 4.0, 6.0)]
    p = _participant(rings)
    t = l7a.strip_tangents(p, np.zeros((len(p._ref_coords), 3)), deformed=False)
    assert np.allclose(t, np.tile(np.array([0.5, 0.0, 1.0]) / np.hypot(0.5, 1.0), (4, 1)), atol=1e-12)
    U = np.zeros((len(p._ref_coords), 3))
    U[:, 1] = np.repeat([0.0, 0.2, 0.8, 1.8], len(rings[0]))
    td = l7a.strip_tangents(p, U, deformed=True)
    assert td[-1, 1] > 0.0 and np.allclose(np.linalg.norm(td, axis=1), 1.0)


def test_windowed_tangent_is_exact_on_a_line_and_calmer_than_the_gradient_on_a_noisy_centroid_line():
    rings = [_ellipse(z) + np.array([0.5 * z, 0.0, 0.0]) for z in np.arange(0.0, 8.0, 1.0)]
    p = _participant(rings)
    U0 = np.zeros((len(p._ref_coords), 3))
    exact = np.array([0.5, 0.0, 1.0]) / np.hypot(0.5, 1.0)
    assert np.allclose(l7a.strip_tangents(p, U0, False, window=5), np.tile(exact, (8, 1)), atol=1e-12)
    U = np.zeros_like(U0)
    U[len(rings[0]) * 7 :, 0] = 0.3  # the last ring jumps sideways
    g = l7a.strip_tangents(p, U, True)
    w = l7a.strip_tangents(p, U, True, window=5)
    assert np.linalg.norm(w[-1] - exact) < np.linalg.norm(g[-1] - exact)
