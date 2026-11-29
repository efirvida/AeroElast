"""Skin wall-length weights of the production section rotation (L3 v2 closure S46, T69, user D8 of L111): closed forms.

``BEMFSIParticipant._section_rotation`` fits the in-plane displacement of a ring by weighted least squares.  Equal nodal
weights follow the node density (a step where the ring's node count changes); the tributary **skin** wall length of
``section_contour.ring_tributary_lengths`` does not.  This file pins the production choice on a ring whose nodes are
unevenly spaced, where the two weightings give *different* and analytically known twists.

The ring: radius ``R = 1`` in the ``x, y`` plane, 12 nodes at the angles ``90 k + {0, 10, 20}`` deg (``k = 0..3``): four
clusters of three nodes, gaps of 10 deg, 10 deg and 70 deg.  The field is a rigid section rotation ``theta`` about ``+z``
plus a tangential displacement ``eps`` on the four **middle** nodes only (non-affine, 4-fold symmetric).  With a 4-fold
symmetric weight set ``w`` on a circle, the design ``(x, y, 1)`` is weighted-orthogonal, ``sum w x^2 = sum w y^2 = R^2 W / 2``
(``W = sum w``), and the fitted rotation ``0.5 (a21 - a12) = sum w (x u_y - y u_x) / (2 sum w x^2)`` is

    theta_fit = theta + (eps / R) * (sum of the middle nodes' weights) / W .

* equal weights: ``theta + eps / (3 R)``  (4 of 12 nodes);
* skin arc weights (half of each adjacent **chord** ``2 R sin(gap / 2)``): the middle node has two 10 deg chords ->
  ``c10``; the end nodes have ``(c10 + c70) / 2``; ``W = 4 (2 c10 + c70)``, so ``theta + (eps / R) c10 / (2 c10 + c70)``
  = ``theta + 0.11653 eps / R``.

The two differ by a factor 2.9, far above the float64 noise.  Production must give the second.
"""

from __future__ import annotations

import logging

import numpy as np
import pytest

from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
from aeroelast.core.mesh.model import MeshModel
from aeroelast.solvers.bem import fsi_participant as fp
from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths

SPAN = np.array([0.0, 0.0, 1.0])
R = 1.0
THETA = 0.01
EPS = 0.03
N_PER_RING = 12
N_RINGS = 3

ANGLES_DEG = np.array([90.0 * k + a for k in range(4) for a in (0.0, 10.0, 20.0)])
MIDDLE = np.array([a % 90.0 == 10.0 for a in ANGLES_DEG])
C10 = 2.0 * R * np.sin(np.deg2rad(5.0))
C70 = 2.0 * R * np.sin(np.deg2rad(35.0))
FRACTION_EQUAL = 1.0 / 3.0
FRACTION_ARC = C10 / (2.0 * C10 + C70)
TWIST_EQUAL = THETA + EPS / R * FRACTION_EQUAL
TWIST_ARC = THETA + EPS / R * FRACTION_ARC


def _ring_points(z: float) -> np.ndarray:
    phi = np.deg2rad(ANGLES_DEG)
    return np.column_stack([R * np.cos(phi), R * np.sin(phi), np.full(N_PER_RING, z)])


def _field(points: np.ndarray) -> np.ndarray:
    """Rigid rotation THETA about +z plus the tangential EPS on the middle nodes of every ring."""
    phi = np.tile(np.deg2rad(ANGLES_DEG), len(points) // N_PER_RING)
    mid = np.tile(MIDDLE, len(points) // N_PER_RING)
    u = THETA * np.column_stack([-points[:, 1], points[:, 0], np.zeros(len(points))])
    u[mid, 0] += -EPS * np.sin(phi[mid])
    u[mid, 1] += EPS * np.cos(phi[mid])
    return u


def _tube(n_rings: int = N_RINGS, with_web: bool = False, rings_with_elements: int | None = None) -> MeshModel:
    """``n_rings`` identical rings stacked along ``z``, joined by quads (skin); optionally a web across each ring."""
    Node._id_counter = 0
    MeshElement._id_counter = 0
    mesh = MeshModel()
    nodes = []
    for k in range(n_rings):
        ring = [Node(list(p)) for p in _ring_points(float(k))]
        for node in ring:
            mesh.add_node(node)
        nodes.append(ring)
    skin, web = set(), set()
    last = n_rings - 1 if rings_with_elements is None else rings_with_elements - 1
    for k in range(last):
        for i in range(N_PER_RING):
            j = (i + 1) % N_PER_RING
            element = MeshElement([nodes[k][i], nodes[k][j], nodes[k + 1][j], nodes[k + 1][i]], ElementType.quad)
            mesh.add_element(element)
            skin.add(element)
        if with_web:  # a web across the section: nodes 0 and 6 of the ring (a chord of length 2 R)
            element = MeshElement([nodes[k][0], nodes[k][6], nodes[k + 1][6], nodes[k + 1][0]], ElementType.quad)
            mesh.add_element(element)
            web.add(element)
    if skin:
        mesh.add_element_set(ElementSet("allOuterShellEls", skin))
    if web:
        mesh.add_element_set(ElementSet("allWebEls", web))
    return mesh


def _participant(mesh: MeshModel, init: bool = True):
    """A participant with the attributes ``_compute_deformed_geometry`` reads; one strip = one ring."""
    coords = mesh.coords_array
    rings = [np.arange(k * N_PER_RING, (k + 1) * N_PER_RING) for k in range(len(coords) // N_PER_RING)]
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = {}
    p._span_dir = SPAN.copy()
    p._ref_coords = coords.copy()
    p._strip_node_indices = [r.copy() for r in rings]
    p._strip_ring_indices = [r.copy() for r in rings]
    centre_z = np.array([coords[r, 2].mean() for r in rings])
    p._ref_r = centre_z.copy()
    p._ref_twist = np.zeros(len(rings))
    p._twist_mesh_to_bem = -1.0
    p._strip_span = centre_z.copy()
    p._root_span = float(centre_z[0]) - 1.0
    if init:
        p._init_section_weights(mesh)
    return p


# ---------------------------------------------------------------------------
# the closed form itself (the estimator, no participant)
# ---------------------------------------------------------------------------


def test_the_closed_form_separates_equal_and_arc_weights_on_the_estimator():
    pts = _ring_points(0.0)
    edges = np.column_stack([np.arange(N_PER_RING), (np.arange(N_PER_RING) + 1) % N_PER_RING])
    w = ring_tributary_lengths(np.arange(N_PER_RING), edges, pts)
    u = _field(pts)
    np.testing.assert_allclose(w[MIDDLE], C10, rtol=1e-12)
    assert ring_section_rotation(pts, u, SPAN, None) == pytest.approx(TWIST_EQUAL, rel=1e-10)
    assert ring_section_rotation(pts, u, SPAN, w) == pytest.approx(TWIST_ARC, rel=1e-10)
    assert (TWIST_EQUAL - THETA) / (TWIST_ARC - THETA) == pytest.approx(2.86, abs=0.02)


# ---------------------------------------------------------------------------
# production: skin arc weights from the mesh topology
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bending", [False, True], ids=["pure", "with_rigid_bending"])
def test_production_section_rotation_uses_skin_arc_weights(bending):
    """Every strip reads the arc-weighted twist, not the equal-weight one (S46); the S42 bending path stays active."""
    mesh = _tube()
    p = _participant(mesh)
    assert p.section_weights_mode == fp.SECTION_WEIGHTS_SKIN_ARC
    u = _field(p._ref_coords)
    if bending:  # rigid bending about x, y: uniform in-plane translation per ring, removed by the S42 kinematics
        u = u + np.cross([0.3, -0.2, 0.0], p._ref_coords)
    table = p._section_kinematics_table(u)
    assert table is not None
    for k, ring in enumerate(p._strip_ring_indices):
        got = p._section_rotation(u, ring, table)
        assert got == pytest.approx(TWIST_ARC, rel=1e-9), f"ring {k}: {got!r} (equal weights would read {TWIST_EQUAL})"
        assert abs(got - TWIST_EQUAL) > 1e-3
    _, twist = p._compute_deformed_geometry(u)
    np.testing.assert_allclose(twist, -TWIST_ARC, rtol=1e-9)  # BEM sense = - mesh sense


def test_web_elements_do_not_weight_the_fit_and_skin_edges_exclude_them():
    """A web across the section (set ``allWebEls``) adds a 2 R chord to its two junction nodes if it is counted as a wall."""
    mesh = _tube(with_web=True)
    edges = fp.skin_wall_edges(mesh)
    pairs = {tuple(e) for e in edges.tolist()}
    for k in range(N_RINGS):
        assert (k * N_PER_RING + 0, k * N_PER_RING + 6) not in pairs, f"web chord of ring {k} is a skin edge"
        assert (k * N_PER_RING + 0, k * N_PER_RING + 1) in pairs
    p = _participant(mesh)
    u = _field(p._ref_coords)
    for ring in p._strip_ring_indices:
        assert p._section_rotation(u, ring) == pytest.approx(TWIST_ARC, rel=1e-9)
    # the skin+web weights would read another value: the test is not vacuous
    ring = p._strip_ring_indices[1]
    all_edges = np.vstack([edges, [[N_PER_RING + 0, N_PER_RING + 6]]])
    w_web = ring_tributary_lengths(ring, all_edges, p._ref_coords)
    leaky = ring_section_rotation(p._ref_coords[ring], u[ring], SPAN, w_web)
    assert abs(leaky - TWIST_ARC) > 1e-4, "counting the web wall must move the twist (7e-4 rad here), else this proves nothing"


# ---------------------------------------------------------------------------
# missing information: named and logged, never silent
# ---------------------------------------------------------------------------


def test_a_mesh_without_element_connectivity_falls_back_to_equal_weights_by_name_and_with_a_warning(caplog):
    mesh = _tube()
    nodes_only = MeshModel()
    for node in mesh.nodes:
        nodes_only.add_node(node)
    assert not nodes_only.elements
    with caplog.at_level(logging.WARNING, logger=fp.logger.name):
        p = _participant(nodes_only)
    assert p.section_weights_mode == fp.SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES
    assert p._ring_weights(p._strip_ring_indices[0]) is None
    messages = [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]
    assert any("equal nodal weights" in m and fp.SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES in m for m in messages), messages
    u = _field(p._ref_coords)
    assert p._section_rotation(u, p._strip_ring_indices[0]) == pytest.approx(TWIST_EQUAL, rel=1e-9)


def test_a_participant_that_never_ran_the_weight_setup_reads_the_named_fallback_and_logs_it_at_debug_once(caplog):
    """Only reachable without ``__init__`` (hand-built participants of the unit tests): named mode, logged, not a WARNING."""
    p = _participant(_tube(), init=False)
    u = _field(p._ref_coords)
    assert p.section_weights_mode == fp.SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES
    with caplog.at_level(logging.DEBUG, logger=fp.logger.name):
        got = p._section_rotation(u, p._strip_ring_indices[0])
        p._section_rotation(u, p._strip_ring_indices[1])
    assert got == pytest.approx(TWIST_EQUAL, rel=1e-9)
    named = [r for r in caplog.records if fp.SECTION_WEIGHTS_EQUAL_NO_SKIN_EDGES in r.getMessage()]
    assert len(named) == 1 and named[0].levelno == logging.DEBUG


def test_a_ring_without_in_ring_skin_edges_reads_none_and_is_counted_not_replaced_by_equal_weights():
    """Rings 0-1 are joined by quads, ring 2 has no element: no weighted node, so no twist (``twist_none``), never equal."""
    mesh = _tube(rings_with_elements=2)
    p = _participant(mesh)
    assert p.section_weights_mode == fp.SECTION_WEIGHTS_SKIN_ARC
    u = _field(p._ref_coords)
    assert p._section_rotation(u, p._strip_ring_indices[2]) is None
    _, twist = p._compute_deformed_geometry(u)
    assert p.last_twist_diagnostics.twist_none == 1
    assert twist[2] == p._ref_twist[2]
    np.testing.assert_allclose(twist[:2], -TWIST_ARC, rtol=1e-9)


def test_weights_are_cached_per_ring_and_depend_only_on_the_reference_geometry():
    p = _participant(_tube())
    ring = p._strip_ring_indices[1]
    first = p._ring_weights(ring)
    assert p._ring_weights(ring.copy()) is first
    np.testing.assert_allclose(first.sum(), 4.0 * (2.0 * C10 + C70), rtol=1e-12)
