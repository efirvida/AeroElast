"""Tilt-aware section rotation of one ring (L3 v2 closure S42, T65, L107 D4): closed forms on synthetic helical rings.

``section_contour.ring_section_rotation`` reads the antisymmetric part of the ring's in-plane affine fit.  A ring whose
nodes sit at different span coordinates ``z`` (layer-following, helical, tilted) maps a rigid *bending* rotation into
in-plane displacement correlated with ``z`` (``u_x = +theta_y z``, ``u_y = -theta_x z``) and, through the tilt, into a
spurious twist ``-(theta_x a + theta_y b) / 2`` (planar ring ``z = a x + b y + c``, L93 (d)).  A ``z`` regressor fitted
ring by ring is exact on rigid fields but ill-posed on the real rings (docstring of the function, numbers from
``tools/l7j_slopes.py``), so the ``z`` coefficient is given: ``bending`` is the section's rigid rotation from the span-smooth
centroid line (``span_bending_rotations``).  These tests pin the contract:

* with the bending rotation given, a rigid bending about ex / ey (and every combination with torsion) reads zero twist
  (<= 1e-9 rad) on a helical ring, while the same ring without it leaks (the RED: 0.57 deg here);
* pure torsion, rigid translation and symmetric in-plane strain are recovered exactly on a helical ring;
* ``bending=None`` or zero, a planar ring and an exactly tilted plane return the pre-S42 value **bit for bit**;
* ``span_bending_rotations`` recovers the rigid rotation of a stack of helical rings (torsion does not leak into it, the
  span component of ``bending`` is ignored) and then every ring reads exactly its own torsion;
* the weights are not touched: arc weights and equal weights both reach the exact value.
"""

from __future__ import annotations

import numpy as np
import pytest

from aeroelast.solvers.bem.section_contour import (
    ring_section_rotation,
    ring_tributary_lengths,
    span_bending_rotations,
)

SPAN = np.array([0.0, 0.0, 1.0])
R = 2.0
Z0 = 30.0


def _old_estimator(points, disp, weights=None):  # noqa: D103
    """The estimator as it was before S42 (3 regressors ``x, y, 1``), copied verbatim for the bit-identity checks."""
    u_axis, v_axis = np.array([1.0, 0, 0]), np.array([0.0, 1, 0])
    w = np.ones(points.shape[0]) if weights is None else np.asarray(weights, dtype=float).ravel()
    keep = w > 0.0
    pts, d, root_w = points[keep], disp[keep], np.sqrt(w[keep])
    design = np.column_stack([pts @ u_axis, pts @ v_axis, np.ones(pts.shape[0])]) * root_w[:, None]
    a12 = float(np.linalg.lstsq(design, (d @ u_axis) * root_w, rcond=None)[0][1])
    a21 = float(np.linalg.lstsq(design, (d @ v_axis) * root_w, rcond=None)[0][0])
    return 0.5 * (a21 - a12)


def _ring(n=60, tilt=(0.06, -0.12), wave=0.04, planar=False, pitch=True):
    """Ellipse-ish ring (semi-axes 2.5 x 0.6) with a tilted-plane plus a closed non-planar helical z."""
    t = np.arange(n) / n * 2.0 * np.pi
    x, y = 2.5 * np.cos(t), 0.6 * np.sin(t) + 0.1 * np.cos(2 * t)
    z = Z0 + tilt[0] * x + tilt[1] * y
    if not planar:
        z = z + wave * np.sin(t + 0.4) + 0.3 * wave * np.cos(2 * t) + (0.02 * t / (2 * np.pi) if pitch else 0.0)
    pts = np.column_stack([x, y, z])
    edges = np.column_stack([np.arange(n), (np.arange(n) + 1) % n])
    return pts, edges


def _rigid(points, theta, trans=(0.0, 0.0, 0.0)):
    """Linearised rigid rotation about the ring centroid: ``u = t + theta x (X - Xc)``."""
    return np.asarray(trans) + np.cross(np.asarray(theta), points - points.mean(0))


@pytest.mark.parametrize("weighted", [True, False])
def test_pure_torsion_translation_and_in_plane_strain_are_exact_on_a_helical_ring(weighted):
    pts, edges = _ring()
    w = ring_tributary_lengths(np.arange(len(pts)), edges, pts) if weighted else None
    theta = 2.5e-3
    u = _rigid(pts, (0.0, 0.0, theta), (0.3, -0.2, 0.1))
    assert ring_section_rotation(pts, u, SPAN, w) == pytest.approx(theta, rel=1e-10, abs=1e-14)
    xc = pts - pts.mean(0)
    strain = np.column_stack([1e-3 * xc[:, 0] + 4e-4 * xc[:, 1], 4e-4 * xc[:, 0] - 7e-4 * xc[:, 1], np.zeros(len(pts))])
    assert ring_section_rotation(pts, u + strain, SPAN, w) == pytest.approx(theta, rel=1e-10, abs=1e-14)
    assert ring_section_rotation(pts, u + strain, SPAN, w, bending=np.zeros(3)) == pytest.approx(theta, rel=1e-10, abs=1e-14)


@pytest.mark.parametrize("axis", [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0)], ids=["ex", "ey"])
@pytest.mark.parametrize("weighted", [True, False])
def test_rigid_bending_rotation_reads_zero_twist_on_a_helical_ring(axis, weighted):
    pts, edges = _ring()
    w = ring_tributary_lengths(np.arange(len(pts)), edges, pts) if weighted else None
    theta = 0.3 * np.asarray(axis)
    u = _rigid(pts, theta)
    leak = ring_section_rotation(pts, u, SPAN, w)
    fixed = ring_section_rotation(pts, u, SPAN, w, bending=theta)
    print(f"\n  bending about {axis}: without bending {np.rad2deg(leak):+.4f} deg, with it {np.rad2deg(fixed):+.3e} deg")
    assert abs(leak) > 1e-3, "the ring must be tilted enough for the plain fit to leak (else the test proves nothing)"
    assert abs(fixed) < 1e-9


def test_torsion_is_recovered_with_bending_present_and_the_span_component_is_ignored():
    pts, edges = _ring()
    w = ring_tributary_lengths(np.arange(len(pts)), edges, pts)
    torsion = 1.7e-3
    u = _rigid(pts, (0.3, -0.25, torsion), (0.1, 0.2, -0.3))
    assert ring_section_rotation(pts, u, SPAN, w, bending=(0.3, -0.25, 0.0)) == pytest.approx(torsion, rel=1e-9)
    # a span component in ``bending`` must not remove torsion
    assert ring_section_rotation(pts, u, SPAN, w, bending=(0.3, -0.25, 9.0)) == pytest.approx(torsion, rel=1e-9)


def test_a_tilted_plane_is_corrected_too():
    pts, _ = _ring(planar=True, tilt=(0.06, -0.12))
    theta = np.array([0.3, -0.2, 0.0])
    u = _rigid(pts, theta + [0.0, 0.0, 1.0e-3])
    assert abs(ring_section_rotation(pts, u, SPAN)) > 1e-3 * 1.0  # leaks without it
    assert ring_section_rotation(pts, u, SPAN, bending=theta) == pytest.approx(1.0e-3, rel=1e-9)


@pytest.mark.parametrize("weighted", [True, False])
def test_a_planar_ring_keeps_the_old_result_bit_for_bit(weighted):
    pts, edges = _ring(planar=True, tilt=(0.0, 0.0))
    w = ring_tributary_lengths(np.arange(len(pts)), edges, pts) if weighted else None
    rng = np.random.default_rng(3)
    u = _rigid(pts, (0.0, 0.0, 2.0e-3), (0.1, 0.0, 0.0)) + 1e-4 * rng.standard_normal(pts.shape)  # noisy, non-affine
    old = _old_estimator(pts, u, w)
    assert ring_section_rotation(pts, u, SPAN, w) == old
    assert ring_section_rotation(pts, u, SPAN, w, bending=np.zeros(3)) == old


def test_bending_none_is_the_old_estimator_on_a_helical_ring():
    pts, edges = _ring()
    rng = np.random.default_rng(7)
    u = _rigid(pts, (0.3, -0.2, 1.0e-3)) + 1e-4 * rng.standard_normal(pts.shape)
    w = ring_tributary_lengths(np.arange(len(pts)), edges, pts)
    assert ring_section_rotation(pts, u, SPAN, w) == _old_estimator(pts, u, w)
    assert ring_section_rotation(pts, u, SPAN) == _old_estimator(pts, u)


def _stack(n_rings=9, dz=0.5):
    """Helical rings stacked along z (each its own phase of the non-planar z), centroid z = 30 + k dz."""
    rings = []
    for k in range(n_rings):
        pts, _ = _ring(n=48, wave=0.04 * (1 + 0.1 * k))
        rings.append(pts + [0.0, 0.0, k * dz])
    return rings


def test_span_bending_rotations_recover_the_rigid_rotation_of_a_stack_and_every_ring_reads_its_torsion():
    rings = _stack()
    theta = np.array([0.3, -0.25, 1.7e-3])  # one rigid body: bending + torsion about a common origin
    x0 = np.array([0.0, 0.0, 28.0])
    fields = [np.cross(theta, p - x0) + [0.05, -0.02, 0.0] for p in rings]
    cen = np.array([p.mean(0) for p in rings])
    dis = np.array([u.mean(0) for u in fields])
    th = span_bending_rotations(cen, dis, SPAN, window=5)
    np.testing.assert_allclose(th, np.tile([0.3, -0.25, 0.0], (len(rings), 1)), atol=1e-12)
    for p, u, t in zip(rings, fields, th, strict=True):
        assert ring_section_rotation(p, u, SPAN, bending=t) == pytest.approx(1.7e-3, rel=1e-9)
        assert abs(ring_section_rotation(p, u, SPAN) - 1.7e-3) > 1e-3  # plain fit leaks


def test_span_bending_rotations_degenerate_inputs():
    assert not span_bending_rotations(np.zeros((1, 3)), np.zeros((1, 3)), SPAN).any()
    cen = np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 2.0]])
    np.testing.assert_allclose(span_bending_rotations(cen, np.array([[0.0, 0.0, 0], [0.1, 0.0, 0]]), SPAN), [[0, 0.1, 0]] * 2, atol=1e-14)


def test_degenerate_rings_still_have_no_rotation():
    pts, _ = _ring()
    assert ring_section_rotation(pts[:2], np.zeros((2, 3)), SPAN, bending=(0.1, 0.0, 0.0)) is None
    collinear = np.column_stack([np.arange(5.0), np.zeros(5), np.linspace(0.0, 0.1, 5)])
    assert ring_section_rotation(collinear, np.zeros((5, 3)), SPAN) is None
    w = np.ones(len(pts))
    w[2:] = 0.0
    assert ring_section_rotation(pts, np.zeros_like(pts), SPAN, w) is None


# ---------------------------------------------------------------------------
# T65 follow-up (L108): a prebent / curved centroid line, and degenerate strips
# ---------------------------------------------------------------------------
#
# The bending rotation is the part of the section rotation perpendicular to the LOCAL tangent of the centroid line (the
# slope of the displaced centroid line is ``du/ds = theta x t``).  Taken as perpendicular to the global span instead, a
# rigid rotation of the whole blade about the span reads a spurious "bending" ``-theta (t_x, t_y)`` on a prebent blade
# and the section twist is off by ~0.9 % (``test_nose_up_rotation_lowers_theta``).  The tangent also leaves the
# component of the rotation ALONG the tangent unobserved; ``ring_section_rotation(..., tangent=)`` closes it with the
# ring's own twist, self-consistently (the field is affine in the unknown), so a rigid rotation is exact whatever the
# curvature.


def _prebent_stack(n_rings=9, dz=0.5, slope=(0.10, -0.03), curv=(0.004, 0.0015)):
    """Helical rings stacked along z whose centroid line is prebent and curved (``x_c, y_c`` quadratic in ``z - Z0``)."""
    rings = []
    for k in range(n_rings):
        pts, _ = _ring(n=48, wave=0.04 * (1 + 0.1 * k))
        zk = k * dz
        shift = [slope[0] * zk + curv[0] * zk**2, slope[1] * zk + curv[1] * zk**2, zk]
        pts = pts - [pts[:, 0].mean(), pts[:, 1].mean(), 0.0] + shift
        rings.append(pts)
    return rings


def _stack_participant(rings):
    """A participant with exactly the attributes ``_compute_deformed_geometry`` reads (one strip = one 48-node ring)."""
    from aeroelast.solvers.bem import fsi_participant as fp

    counts = np.cumsum([0] + [len(r) for r in rings])
    nodes = [np.arange(counts[k], counts[k + 1]) for k in range(len(rings))]
    centre_z = np.array([r[:, 2].mean() for r in rings])
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = {}
    p._span_dir = SPAN.copy()
    p._ref_coords = np.vstack(rings)
    p._strip_node_indices = nodes
    p._strip_ring_indices = [n.copy() for n in nodes]
    p._ref_r = centre_z.copy()
    p._ref_twist = np.zeros(len(rings))
    p._twist_mesh_to_bem = -1.0
    p._strip_span = centre_z.copy()
    p._root_span = float(centre_z[0]) - 1.0
    # S46: the production weights are the skin tributary lengths; each 48-node ring is one closed skin polygon
    p._skin_edges = np.vstack([np.column_stack([n, np.roll(n, -1)]) for n in nodes])
    p.section_weights_mode = fp.SECTION_WEIGHTS_SKIN_ARC
    return p


@pytest.mark.parametrize("theta_xy", [(0.0, 0.0), (0.3, -0.25)], ids=["pure_span_rotation", "with_bending"])
def test_a_rigid_rotation_of_a_prebent_blade_is_read_as_its_twist_at_every_strip(theta_xy):
    """The 2 deg nose-up rigid rotation of ``test_nose_up_rotation_lowers_theta`` on a prebent, curved centroid line."""
    rings = _prebent_stack()
    p = _stack_participant(rings)
    angle = np.deg2rad(2.0)
    theta = np.array([theta_xy[0], theta_xy[1], angle])
    u = np.cross(theta, p._ref_coords) + [0.05, -0.02, 0.01]
    _, twist = p._compute_deformed_geometry(u)
    np.testing.assert_allclose(twist - p._ref_twist, -angle, rtol=1e-9)


def test_a_rigid_rotation_of_a_prebent_blade_has_no_leak_through_the_kinematics_helpers():
    from aeroelast.solvers.bem.section_contour import span_section_kinematics

    rings = _prebent_stack()
    theta = np.array([0.3, -0.25, 1.7e-3])
    fields = [np.cross(theta, p) + [0.05, -0.02, 0.0] for p in rings]
    cen = np.array([p.mean(0) for p in rings])
    dis = np.array([u.mean(0) for u in fields])
    th, tan = span_section_kinematics(cen, dis, SPAN, window=5)
    np.testing.assert_allclose(np.linalg.norm(tan, axis=1), 1.0, atol=1e-14)
    assert np.all(tan[:, 2] > 0.9) and np.abs(tan[:, :2]).max() > 0.05, "the stack must be prebent for this to prove anything"
    np.testing.assert_allclose(np.einsum("ij,ij->i", th, tan), 0.0, atol=1e-12)  # the bending is perpendicular to the tangent
    for p, u, b, t in zip(rings, fields, th, tan, strict=True):
        assert ring_section_rotation(p, u, SPAN, bending=b, tangent=t) == pytest.approx(1.7e-3, rel=1e-9)
        assert abs(ring_section_rotation(p, u, SPAN, bending=b) - 1.7e-3) > 1e-6  # perpendicular to the span only: leaks


def test_the_tangent_of_a_straight_stack_is_the_span_and_the_result_is_the_span_perpendicular_one():
    from aeroelast.solvers.bem.section_contour import span_section_kinematics

    rings = _stack()
    theta = np.array([0.3, -0.25, 1.7e-3])
    fields = [np.cross(theta, p) for p in rings]
    cen = np.array([p.mean(0) for p in rings])
    dis = np.array([u.mean(0) for u in fields])
    th, tan = span_section_kinematics(cen, dis, SPAN)
    np.testing.assert_allclose(tan, np.tile(SPAN, (len(rings), 1)), atol=1e-12)
    np.testing.assert_allclose(th, span_bending_rotations(cen, dis, SPAN), atol=1e-15)


@pytest.mark.parametrize("hole", ["empty_strip", "two_node_strip"])
def test_a_degenerate_strip_does_not_poison_the_centroid_line(hole):
    """An empty strip (no node) or a 2-node "ring" has no centroid line entry: no NaN reaches the fit (L108 (a))."""
    rings = _prebent_stack(n_rings=7)
    p = _stack_participant(rings)
    if hole == "empty_strip":
        p._strip_ring_indices[3] = np.array([], dtype=int)
        p._strip_node_indices[3] = np.array([], dtype=int)
    else:
        p._strip_ring_indices[3] = p._strip_ring_indices[3][:2]
    angle = 1.0e-3
    u = np.cross([0.2, -0.1, angle], p._ref_coords)
    _, twist = p._compute_deformed_geometry(u)
    assert np.all(np.isfinite(twist))
    read = [k for k in range(7) if k != 3]
    np.testing.assert_allclose(twist[read] - p._ref_twist[read], -angle, rtol=1e-9)
    assert twist[3] == p._ref_twist[3]  # keeps its reference twist


@pytest.mark.parametrize("bad_ring", [0, 3, 6], ids=["first_ring", "middle_ring", "last_ring"])
def test_a_nan_node_displacement_never_reads_as_a_finite_or_a_reference_twist(bad_ring):
    """One NaN displacement poisons the twist of the strips that read it (S44, advisory A of L111): NaN, never a number.

    The centroid line of a strip's ring window averages the nodal displacements, so a single NaN node reaches the bending
    of every strip whose 5-ring window contains that ring (``window // 2 = 2`` strips each side).  Those strips must read
    NaN: not 0 and not the reference twist (the ``None`` / empty-strip fallbacks, which would hide the defect), and not a
    finite value.  The strips farther than the window are not touched and still read the exact rigid twist.
    """
    rings = _prebent_stack(n_rings=7)
    p = _stack_participant(rings)
    angle = 1.0e-3
    u = np.cross([0.2, -0.1, angle], p._ref_coords)
    u[p._strip_ring_indices[bad_ring][7], 0] = np.nan
    _, twist = p._compute_deformed_geometry(u)
    affected = np.array([abs(k - bad_ring) <= 2 for k in range(7)])
    assert np.isnan(twist[bad_ring])
    assert np.all(np.isnan(twist[affected]))
    assert not np.any(twist == p._ref_twist), "a NaN displacement read as the reference twist (silent fallback)"
    assert not np.any(twist[affected] == 0.0)
    np.testing.assert_allclose(twist[~affected] - p._ref_twist[~affected], -angle, rtol=1e-9)


@pytest.mark.parametrize("readable", [0, 1], ids=["no_readable_ring", "one_readable_ring"])
def test_without_two_readable_rings_there_is_no_table_and_the_section_rotation_is_the_plain_estimator(readable):
    """Fewer than two rings of >= 3 nodes: no centroid line, so ``_section_kinematics_table`` is None and the strip read
    falls back to the plain (pre-S42) estimator -- bit for bit, leak included (review finding: missing-table path untested)."""
    rings = _prebent_stack(n_rings=4)
    p = _stack_participant(rings)
    for k in range(4):
        if k >= readable:
            p._strip_ring_indices[k] = p._strip_ring_indices[k][:2]  # a 2-node "ring" is not readable
    u = np.cross([0.3, -0.25, 1.0e-3], p._ref_coords)
    assert p._section_kinematics_table(u) is None
    if readable:
        ring = p._strip_ring_indices[0]
        weights = ring_tributary_lengths(ring, p._skin_edges, p._ref_coords)  # S46: the skin arc weights, same fit
        plain = _old_estimator(p._ref_coords[ring], u[ring], weights)
        assert p._section_rotation(u, ring) == plain
        assert abs(plain - 1.0e-3) > 1e-4, "the helical ring must leak for the fallback to be distinguishable from the S42 value"
        _, twist = p._compute_deformed_geometry(u)
        assert twist[0] == p._ref_twist[0] + p._twist_mesh_to_bem * plain
    else:
        assert p._section_rotation(u, p._strip_ring_indices[0]) is None
        _, twist = p._compute_deformed_geometry(u)
        np.testing.assert_array_equal(twist, p._ref_twist)  # every strip keeps its reference twist


def test_a_tangent_without_bending_is_ignored_and_returns_the_plain_estimate_bit_for_bit():
    """Documented behaviour, pinned (review finding: tangent without bending): ``tangent=`` only acts together with
    ``bending=``; alone it changes nothing and the along-tangent closure is silently NOT applied."""
    pts, edges = _ring()
    rng = np.random.default_rng(11)
    u = _rigid(pts, (0.3, -0.2, 1.0e-3)) + 1e-4 * rng.standard_normal(pts.shape)
    w = ring_tributary_lengths(np.arange(len(pts)), edges, pts)
    tangent = np.array([0.1, -0.03, 1.0])
    tangent = tangent / np.linalg.norm(tangent)
    for weights in (None, w):
        plain = ring_section_rotation(pts, u, SPAN, weights)
        assert plain == _old_estimator(pts, u, weights)
        assert ring_section_rotation(pts, u, SPAN, weights, tangent=tangent) == plain
        assert ring_section_rotation(pts, u, SPAN, weights, bending=None, tangent=tangent) == plain
