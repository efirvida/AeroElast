"""Pure ordering of a blade/tube section ring for thin-walled shear flow.

A closed thin-walled section under a torque ``M`` about the span axis carries the
Bredt wall shear flow ``q = M / (2A)`` where ``A`` is the enclosed area.  That
formula is only meaningful on a ring that is *closed*, *simple* (no
self-intersections) and *consistently oriented*.  Stored FE node rings are none of
these in general, so this module:

* builds the section frame ``(u, v)`` perpendicular to the span axis,
* orders the ring by increasing polar angle about its in-plane centroid,
* checks closure / simplicity / area with exact predicates (no tolerances),
* reports whether the ordering is usable for ``q = M / (2A)``.

Sign convention
---------------
``section_plane_axes`` returns ``(u, v)`` with ``u x v = +span``.  A positive
shoelace area therefore means the ring runs counter-clockwise **as seen from
``+span``**, and the reported ``orientation`` is ``+1`` for that case.

Limitations
-----------
The angle sort is exact for a star-shaped/convex section and is only a
*candidate* for a concave one: a naive angular order can connect across a notch
that a hand-built wall contour would not.  Utilisation is therefore decided by
the checks below, never assumed.  Note also that for a set of distinct points the
angular order about the centroid is always a simple polygon, so a convex bow-tie
*input* is repaired by ordering; the checks flag rings that ordering cannot
repair (self-overlap / zero-length wall edges) and degenerate inputs.

Every function is pure and never mutates its inputs.  numpy only; no I/O, no
class state.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

__all__ = [
    "ContourReport",
    "SectionCell",
    "section_plane_axes",
    "order_ring",
    "signed_area",
    "is_simple",
    "contour_report",
    "section_cells",
    "cell_adjacency",
    "merge_span_stations",
    "rings_in_band",
    "flat_cut_rotation_operator",
]


def _as_points(points: np.ndarray) -> np.ndarray:
    """Validate and copy an ``(n, 3)`` point array as float."""
    arr = np.asarray(points, dtype=float)
    if arr.ndim != 2 or arr.shape[1] != 3:
        raise ValueError(f"points must have shape (n, 3), got {arr.shape}")
    return arr


def _reference_axis(span: np.ndarray) -> np.ndarray:
    """Deterministic coordinate axis least aligned with ``span`` (lowest index wins)."""
    axis = np.zeros(3)
    axis[int(np.argmin(np.abs(span)))] = 1.0
    return axis


def section_plane_axes(span_dir: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return orthonormal ``(u, v)`` spanning the plane perpendicular to ``span_dir``.

    The frame is built so that ``u x v = +span``; consequently a positive
    shoelace area in ``(u, v)`` is counter-clockwise as seen from ``+span``.
    The choice is deterministic: the in-plane ``u`` is the coordinate axis least
    aligned with the span (ties broken by lowest index), orthogonalised against
    the span, and ``v = span x u``.

    Raises ``ValueError`` if ``span_dir`` is zero-length.
    """
    span = np.asarray(span_dir, dtype=float).reshape(3)
    norm = float(np.linalg.norm(span))
    if norm == 0.0:
        raise ValueError("span_dir must be non-zero")
    s = span / norm
    ref = _reference_axis(s)
    u = ref - s * float(ref @ s)
    u = u / float(np.linalg.norm(u))
    v = np.cross(s, u)
    return u, v


def _in_plane(points: np.ndarray, span_dir: np.ndarray) -> np.ndarray:
    """Project ``(n, 3)`` points into the section frame, returning ``(n, 2)``."""
    u, v = section_plane_axes(span_dir)
    return np.column_stack((points @ u, points @ v))


def order_ring(points: np.ndarray, span_dir: np.ndarray) -> np.ndarray:
    """Return an int permutation visiting ``points`` by increasing polar angle.

    The angle is measured about the points' in-plane centroid using
    :func:`section_plane_axes`, so the resulting ring is always the ``+span``-CCW
    one.  The tie-break is deterministic: equal angle -> smaller in-plane radius
    -> smaller original index.  The result is stable under a shuffle of the
    input (the ordered *point sequence* is unchanged).  A permutation is also
    returned for fewer than three points; the caller decides usability.

    As documented in the module, the angle sort is exact for a star-shaped or
    convex section and only a *candidate* for a concave one.
    """
    pts = _as_points(points)
    n = pts.shape[0]
    if n == 0:
        return np.empty(0, dtype=np.intp)
    u, v = section_plane_axes(span_dir)
    rel = pts - pts.mean(axis=0)
    pu = rel @ u
    pv = rel @ v
    angle = np.arctan2(pv, pu)
    radius = np.hypot(pu, pv)
    index = np.arange(n)
    return np.lexsort((index, radius, angle)).astype(np.intp)


def signed_area(points: np.ndarray, span_dir: np.ndarray) -> float:
    """Shoelace area of the closed polygon through ``points`` in their given order.

    Positive means counter-clockwise as seen from ``+span`` (see
    :func:`section_plane_axes`).  Fewer than three points yields ``0.0``.
    """
    pts = _as_points(points)
    if pts.shape[0] < 3:
        return 0.0
    plane = _in_plane(pts, span_dir)
    x = plane[:, 0]
    y = plane[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def _orient(p: np.ndarray, q: np.ndarray, r: np.ndarray) -> float:
    """Twice the signed area of triangle ``(p, q, r)`` (exact zero test)."""
    return float((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))


def _on_segment(p: np.ndarray, q: np.ndarray, r: np.ndarray) -> bool:
    """Is ``r``, known collinear with ``pq``, inside segment ``pq``?"""
    return min(p[0], q[0]) <= r[0] <= max(p[0], q[0]) and min(p[1], q[1]) <= r[1] <= max(p[1], q[1])


def _segments_intersect(p1, p2, p3, p4) -> bool:
    """Exact inclusive segment intersection (proper crossings, touches, overlaps)."""
    d1 = _orient(p3, p4, p1)
    d2 = _orient(p3, p4, p2)
    d3 = _orient(p1, p2, p3)
    d4 = _orient(p1, p2, p4)
    if ((d1 > 0.0 and d2 < 0.0) or (d1 < 0.0 and d2 > 0.0)) and (
        (d3 > 0.0 and d4 < 0.0) or (d3 < 0.0 and d4 > 0.0)
    ):
        return True
    if d1 == 0.0 and _on_segment(p3, p4, p1):
        return True
    if d2 == 0.0 and _on_segment(p3, p4, p2):
        return True
    if d3 == 0.0 and _on_segment(p1, p2, p3):
        return True
    if d4 == 0.0 and _on_segment(p1, p2, p4):
        return True
    return False


def is_simple(points: np.ndarray, span_dir: np.ndarray) -> tuple[bool, tuple[int, int] | None]:
    """Is the closed polygon through ``points`` a simple ring?

    Returns ``(False, (i, j))`` for the first offending edge pair when two
    non-adjacent edges intersect (proper crossings plus collinear overlap or
    touching) or when an edge has zero in-plane length.  Adjacent edges sharing
    one endpoint are allowed.  Predicates are exact: comparisons are against
    ``0.0``, never an epsilon.  Fewer than three points is not a ring and returns
    ``(False, None)``.
    """
    pts = _as_points(points)
    n = pts.shape[0]
    if n < 3:
        return False, None
    plane = _in_plane(pts, span_dir)

    for i in range(n):
        j = (i + 1) % n
        if plane[i, 0] == plane[j, 0] and plane[i, 1] == plane[j, 1]:
            return False, (i, j)

    for i in range(n):
        for j in range(i + 1, n):
            if j == i + 1 or (i == 0 and j == n - 1):
                continue
            if _segments_intersect(plane[i], plane[(i + 1) % n], plane[j], plane[(j + 1) % n]):
                return False, (i, j)
    return True, None


def _clustered_spans(sorted_values: np.ndarray, gap_tolerance: float) -> list[list[float]]:
    """Single-linkage clusters of sorted, adjacent span values.

    A new cluster starts when the gap to the previous value is at least
    ``gap_tolerance``, so a chain of values each within ``gap_tolerance`` of its
    neighbour merges into one physical station.  Exact duplicates always merge,
    even at ``gap_tolerance == 0`` (a planar section, where every ring node has
    the same span coordinate).
    """
    if sorted_values.size == 0:
        return []
    clusters: list[list[float]] = [[float(sorted_values[0])]]
    for value in sorted_values[1:]:
        gap = float(value) - clusters[-1][-1]
        if gap < gap_tolerance or gap == 0.0:
            clusters[-1].append(float(value))
        else:
            clusters.append([float(value)])
    return clusters


def merge_span_stations(span_coords: np.ndarray, gap_tolerance: float) -> list[float]:
    """Merge adjacent span coordinates into physical section stations, as means.

    ``span_coords`` is a flat set of scalar span positions (one per section
    node).  They are sorted and clustered by single linkage: consecutive values
    closer than ``gap_tolerance`` belong to the same physical station, and each
    station is reported as the mean of its members.  The result is in increasing
    span order.  On this repo's prebent IEA-15MW blade one physical ring spreads
    over ~1e-3 m of span while neighbouring BEM stations sit ~0.44 m apart, so a
    scale-relative ``gap_tolerance`` separates rings without splitting one.

    Deterministic and pure: the input is never mutated.
    """
    values = np.asarray(span_coords, dtype=float).ravel()
    if values.size == 0:
        return []
    clusters = _clustered_spans(np.sort(values), gap_tolerance)
    return [float(np.mean(cluster)) for cluster in clusters]


def rings_in_band(span_coords: np.ndarray, gap_tolerance: float) -> list[np.ndarray]:
    """Group section-node indices into physical rings by their span coordinate.

    Uses the same single-linkage rule as :func:`merge_span_stations`.  Returns
    one int index array per merged station, in increasing span order, and every
    input index appears in exactly one group.  The indices index into
    ``span_coords`` itself (for a projector strip, into ``strip.offsets``); no
    mesh connectivity is used or needed.

    Deterministic and pure: the input is never mutated.
    """
    values = np.asarray(span_coords, dtype=float).ravel()
    if values.size == 0:
        return []
    order = np.argsort(values, kind="stable")
    sorted_values = values[order]
    clusters = _clustered_spans(sorted_values, gap_tolerance)

    groups: list[np.ndarray] = []
    start = 0
    for cluster in clusters:
        groups.append(order[start : start + len(cluster)].astype(np.intp))
        start += len(cluster)
    return groups


@dataclass(frozen=True)
class ContourReport:
    """Outcome of ordering and validating one section ring."""

    order: np.ndarray
    area: float
    orientation: int
    perimeter: float
    closed: bool
    simple: bool
    usable: bool
    reason: str
    witness: tuple[int, int] | None


def _perimeter(ordered: np.ndarray) -> float:
    """Sum of Euclidean edge lengths around the closed ordered ring."""
    if ordered.shape[0] < 2:
        return 0.0
    edges = ordered - np.roll(ordered, -1, axis=0)
    return float(np.sum(np.linalg.norm(edges, axis=1)))


def _is_closed(ordered: np.ndarray) -> bool:
    """At least three points and no two consecutive points coincident (3-D exact)."""
    n = ordered.shape[0]
    if n < 3:
        return False
    return all(not np.array_equal(ordered[i], ordered[(i + 1) % n]) for i in range(n))


def contour_report(points: np.ndarray, span_dir: np.ndarray) -> ContourReport:
    """Order ``points`` and report whether the ordered ring can carry ``q = M / (2A)``.

    ``order`` is :func:`order_ring`; ``area``/``orientation``/``perimeter`` come
    from the ordered ring; ``closed`` and ``simple`` are the exact predicates
    above applied to that ring.  ``usable`` is ``closed and simple and
    abs(area) > 0``.  ``reason`` names the first failing condition in plain words
    (``closed``, ``simple`` or ``area``), or ``"ok"`` when usable; ``witness``
    carries the offending edge pair when the ring is not simple.
    """
    pts = _as_points(points)
    order = order_ring(pts, span_dir)
    ordered = pts[order]

    area = signed_area(ordered, span_dir)
    orientation = 1 if area > 0.0 else (-1 if area < 0.0 else 0)
    perimeter = _perimeter(ordered)
    closed = _is_closed(ordered)
    simple, witness = is_simple(ordered, span_dir)

    if not closed:
        return ContourReport(
            order,
            area,
            orientation,
            perimeter,
            closed,
            simple,
            False,
            "ring is not closed: fewer than three points or coincident consecutive points",
            witness,
        )
    if not simple:
        return ContourReport(
            order,
            area,
            orientation,
            perimeter,
            closed,
            simple,
            False,
            "ring is not simple: intersecting edges or a zero-length wall edge",
            witness,
        )
    if not abs(area) > 0.0:
        return ContourReport(
            order,
            area,
            orientation,
            perimeter,
            closed,
            simple,
            False,
            "ring encloses zero area",
            witness,
        )
    return ContourReport(order, area, orientation, perimeter, closed, simple, True, "ok", witness)


@dataclass(frozen=True)
class SectionCell:
    """One bounded face (cell) of a thin-walled section's planar wall graph.

    A thin-walled section bounded by an outer skin plus internal webs splits
    into several closed cells; each one carries its own Bredt shear flow in the
    multi-cell torsional problem.  ``boundary`` is the cell's node indices in
    traversal order, a closed loop whose first index is **not** repeated at the
    end and is the smallest index in the loop, so the dataclass is stable and
    independent of the input edge order.  ``area`` is the positive shoelace area
    of that loop in the section frame (see :func:`section_plane_axes`): every
    bounded face is stored counter-clockwise as seen from ``+span``.
    ``edges`` lists the loop's boundary edges as ordered ``(a, b)`` pairs in the
    same traversal direction (``b = (a + 1)`` around the cell).
    """

    boundary: np.ndarray
    area: float
    edges: tuple[tuple[int, int], ...]


def _wall_edges(edges, n_points: int) -> set[tuple[int, int]]:
    """Normalise the wall graph to a set of undirected ``(min, max)`` pairs.

    Self-loops are dropped (a wall always joins two distinct nodes) and repeated
    edges are collapsed.  Out-of-range indices raise ``ValueError``.
    """
    normalised: set[tuple[int, int]] = set()
    for pair in edges:
        a, b = pair
        a = int(a)
        b = int(b)
        if a == b:
            continue
        if not (0 <= a < n_points) or not (0 <= b < n_points):
            raise ValueError(f"edge ({a}, {b}) is out of range for {n_points} points")
        normalised.add((a, b) if a < b else (b, a))
    return normalised


def _clockwise_successor(
    plane: np.ndarray, wall_edges: set[tuple[int, int]], n_points: int
) -> dict[tuple[int, int], int]:
    """Map each directed wall edge ``u -> v`` to the next edge ``v -> w``.

    Around every node the incident neighbours are sorted by increasing polar
    angle in the section plane; neighbours on the same ray (not angularly
    distinguishable) are ordered farthest-first, then by node index.  That
    deterministic tie-break treats a collinear wall as perturbed slightly
    clockwise, which keeps a dangling stub on the same ray as an existing wall
    in the outer face instead of cutting into a cell.  The successor of
    ``u -> v`` is the neighbour immediately *clockwise* from ``u`` about ``v`` --
    the previous element of the counter-clockwise angular order.  This keeps the
    cell interior on the left of each directed edge, so every bounded face is
    traversed counter-clockwise and has positive shoelace area.  A node whose
    incident edges are collinear is not an error: the tie-break above just picks
    one of the possible planar embeddings of the degenerate drawing.
    """
    neighbours: list[list[int]] = [[] for _ in range(n_points)]
    for a, b in wall_edges:
        neighbours[a].append(b)
        neighbours[b].append(a)

    successor: dict[tuple[int, int], int] = {}
    for node, incident in enumerate(neighbours):
        if not incident:
            continue
        rel = plane[incident] - plane[node]
        angle = np.arctan2(rel[:, 1], rel[:, 0])
        radius = np.hypot(rel[:, 0], rel[:, 1])
        # Primary key: angle.  Ties (same ray): farthest first (``-radius``),
        # then the node index, so the embedding is deterministic and collinear
        # stubs stay in the outer face.
        order = np.lexsort((np.asarray(incident, dtype=np.intp), -radius, angle))
        ring = [incident[i] for i in order]
        for i, incoming in enumerate(ring):
            successor[(incoming, node)] = ring[i - 1]
    return successor


def _face_loops(
    wall_edges: set[tuple[int, int]], successor: dict[tuple[int, int], int]
) -> list[list[int]]:
    """Traverse the planar embedding, returning one node loop per face.

    Every directed edge belongs to exactly one face walk.  The order in which
    walks are started is made deterministic (sorted undirected edges, each with
    both directions); the final cell order does not depend on it.
    """
    directed: list[tuple[int, int]] = []
    for a, b in sorted(wall_edges):
        directed.append((a, b))
        directed.append((b, a))

    visited: set[tuple[int, int]] = set()
    loops: list[list[int]] = []
    for start in directed:
        if start in visited:
            continue
        loop: list[int] = []
        current = start
        while current not in visited:
            visited.add(current)
            loop.append(current[0])
            current = (current[1], successor[current])
        loops.append(loop)
    return loops


def section_cells(points: np.ndarray, edges, span_dir: np.ndarray) -> list[SectionCell]:
    """Extract the bounded faces (cells) of a section's planar wall graph.

    ``points`` is an ``(n, 3)`` node array and ``edges`` a sequence of undirected
    index pairs: the in-plane wall graph of the section, made of skin segments
    and web segments.  ``span_dir`` is the span axis; the section frame comes
    from :func:`section_plane_axes`, so ``+span`` counter-clockwise is positive.

    The graph is embedded in that frame and its faces are traversed with the
    successor rule of :func:`_clockwise_successor`: from ``u -> v`` the next edge
    is ``v -> w`` with ``w`` the neighbour immediately clockwise from ``u`` about
    ``v``.  That keeps the interior on the left, so **bounded faces are
    counter-clockwise (positive shoelace) and only they are returned**; the
    single unbounded outer face of a connected graph is clockwise and is dropped
    by the ``area > 0`` filter (a graph with no closed loop yields only
    non-positive faces and returns ``[]``).

    Every returned cell's ``boundary`` starts at its lowest node index and runs
    counter-clockwise, and cells are ordered by that index, so the result is
    deterministic and independent of the input edge order.  Dangling walls (a
    stub that leads nowhere) are traversed into and back out of as part of the
    dropped outer face and never appear in a returned cell.

    The graph is assumed planar and drawn without crossing walls; a crossing
    graph is **not** detected here (no full geometric validation is performed).
    Degenerate input (no edges, fewer than three nodes, no closed loop) returns
    ``[]``.  Pure: ``points`` and ``edges`` are never mutated.
    """
    pts = _as_points(points)
    n_points = pts.shape[0]
    wall_edges = _wall_edges(edges, n_points)
    if n_points < 3 or not wall_edges:
        return []

    plane = _in_plane(pts, span_dir)
    successor = _clockwise_successor(plane, wall_edges, n_points)

    cells: list[SectionCell] = []
    for loop in _face_loops(wall_edges, successor):
        boundary = np.asarray(loop, dtype=np.intp)
        cell_plane = plane[boundary]
        x = cell_plane[:, 0]
        y = cell_plane[:, 1]
        area = 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))
        if not area > 0.0:
            continue
        # Normalise the loop to start at its lowest node index.  All kept cells
        # are already counter-clockwise, so the direction needs no reversal.
        boundary = np.roll(boundary, -int(np.argmin(boundary)))
        boundary_edges = tuple(
            (int(boundary[i]), int(boundary[(i + 1) % boundary.shape[0]]))
            for i in range(boundary.shape[0])
        )
        cells.append(SectionCell(boundary, area, boundary_edges))

    cells.sort(key=lambda cell: int(cell.boundary[0]))
    return cells


def cell_adjacency(cells: list[SectionCell]) -> dict[tuple[int, int], list[int]]:
    """Map each bounded wall edge to the cell indices that use it.

    The key is the undirected edge ``(min, max)`` and the value lists the indices
    of the cells whose boundary contains that edge, in :func:`section_cells`
    output order.  A skin edge bounds one cell, a web shared by two cells appears
    with two owners; this is exactly the incidence the multi-cell Bredt shear
    flow system needs.  Edges that bound no cell (dangling stubs) are absent.
    Deterministic and pure.
    """
    adjacency: dict[tuple[int, int], list[int]] = {}
    for cell_index, cell in enumerate(cells):
        for a, b in cell.edges:
            key = (a, b) if a < b else (b, a)
            adjacency.setdefault(key, []).append(cell_index)
    return adjacency


def ring_edge_positions(ring: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """``(E', 2)`` positions **in** ``ring`` of the edges with both ends in ``ring`` (rows in the order of ``edges``).

    ``ring`` holds global node indices and ``edges`` the ``(E, 2)`` undirected element edges of the mesh in the same index
    space.  The one lookup of the in-ring walls: :func:`ring_tributary_lengths` and :func:`web_junction_window` both read it.
    """
    ring = np.asarray(ring, dtype=np.intp).ravel()
    edges = np.asarray(edges, dtype=np.intp).reshape(-1, 2)
    if ring.size == 0 or edges.size == 0:
        return np.zeros((0, 2), dtype=np.intp)
    order = np.argsort(ring, kind="stable")
    sorted_ring = ring[order]
    pos = np.searchsorted(sorted_ring, edges).clip(max=ring.size - 1)
    inside = (sorted_ring[pos] == edges).all(axis=1)
    return order[pos[inside]]


def ring_tributary_lengths(ring: np.ndarray, edges: np.ndarray, coords: np.ndarray) -> np.ndarray:
    """Tributary wall length [m] of every node of one ring: half of each in-ring wall edge it ends.

    ``ring`` holds global node indices, ``edges`` the ``(E, 2)`` undirected element edges of the mesh
    in the same index space and ``coords`` the ``(N, 3)`` node coordinates.  Only the edges with both
    ends in ``ring`` are walls of the section (skin and webs); a spanwise edge leaves the ring and
    carries none.  The lengths sum to the ring's total wall length, so a fit weighted by them
    approximates a wall-length integral and does not follow the node density.  A node that ends no
    in-ring edge gets zero.
    """
    ring = np.asarray(ring, dtype=np.intp).ravel()
    weights = np.zeros(ring.size)
    local = ring_edge_positions(ring, edges)
    if local.size == 0:
        return weights
    coords = np.asarray(coords, dtype=float)
    half = 0.5 * np.linalg.norm(coords[ring[local[:, 0]]] - coords[ring[local[:, 1]]], axis=1)
    np.add.at(weights, local[:, 0], half)
    np.add.at(weights, local[:, 1], half)
    return weights


def ring_chord_fractions(points: np.ndarray, span_dir: np.ndarray) -> np.ndarray:
    """Chord fraction of every node of one ring: ``0`` and ``1`` at the extremes of its principal in-plane axis.

    The nodes are projected on the section plane (:func:`section_plane_axes`), the principal axis of their covariance is the
    chord line, and the fraction is the coordinate along it scaled to the ring's extent.  Which end is ``0`` is arbitrary
    (the sign of an eigenvector); the fractions of the web junctions are read as a window, which does not depend on it.
    """
    pts = _as_points(points)
    u_axis, v_axis = section_plane_axes(span_dir)
    plane = np.column_stack([pts @ u_axis, pts @ v_axis])
    centred = plane - plane.mean(axis=0)
    axis = np.linalg.eigh(np.cov(centred.T))[1][:, -1]
    chord = centred @ axis
    return (chord - chord.min()) / (chord.max() - chord.min())


def web_junction_window(fractions: np.ndarray, wall_positions: np.ndarray) -> tuple[float, float] | None:
    """Chord-fraction window ``(f_lo, f_hi)`` of the outer shear-web junctions of one full ring, ``None`` without one.

    ``fractions`` are :func:`ring_chord_fractions` of the full ring (skin nodes plus the interior nodes of its web rows) and
    ``wall_positions`` the ``(E', 2)`` in-ring wall edges as positions in the ring (:func:`ring_edge_positions`).  A junction is a
    node of in-ring degree three or more (two skin walls and a web wall).  The ring has a window iff it has exactly four
    junctions (two webs): a seam where the ring steps leaves three or five and no window of its own.
    """
    fractions = np.asarray(fractions, dtype=float)
    degree = np.bincount(np.asarray(wall_positions, dtype=np.intp).ravel(), minlength=fractions.size)
    junction = degree >= 3
    if int(junction.sum()) != 4:
        return None
    return float(fractions[junction].min()), float(fractions[junction].max())


def box_window_mask(fractions: np.ndarray, window: tuple[float, float], tolerance: float = 1.0e-9) -> np.ndarray:
    """Nodes whose chord fraction lies between the outer web junctions, junctions included (the box between the webs)."""
    fractions = np.asarray(fractions, dtype=float)
    return (fractions >= window[0] - tolerance) & (fractions <= window[1] + tolerance)


def span_section_kinematics(
    ref_centroids: np.ndarray,
    centroid_displacements: np.ndarray,
    span_dir: np.ndarray,
    window: int = 5,
) -> tuple[np.ndarray, np.ndarray]:
    r"""Rigid bending rotation and local tangent of each section from the centroid line, both ``(n, 3)``.

    A rigid section moves as ``u = t + theta x (X - X0)``; with ``t_vec = dX_c/ds`` the tangent of the (prebent, curved)
    reference centroid line per unit span coordinate ``s = X . span``, its centroid displacement has
    ``du/ds = theta x t_vec``.  Hence the part of ``theta`` perpendicular to the **local** tangent ``t = t_vec / |t_vec|``
    is ``theta_perp = (t x du/ds) / |t_vec|`` (the flap and edge slopes along the beam); the part along ``t`` is not
    observable from the centroid line (it is the twist) and is closed by :func:`ring_section_rotation` (``tangent=``).
    Taking the slope against the global span instead (``theta_perp = span x du/ds``) reads a rigid rotation about the span
    of a prebent blade as bending ``-theta (t_x, t_y)``.  Both slopes are those of a least-squares line through the
    ``window`` nearest sections (clipped at the ends) against ``ref_centroids @ span`` -- exact for a rigid field whatever
    the curvature (``du/ds`` is the same linear map of ``dX_c/ds``) -- and span-smooth, which a ring's own ``z`` spread
    is not (see :func:`ring_section_rotation`).  Fewer than two sections give zero rotations and the span as tangent.
    """
    c = np.asarray(ref_centroids, dtype=float)
    d = np.asarray(centroid_displacements, dtype=float)
    s = np.asarray(span_dir, dtype=float).reshape(3)
    s = s / np.linalg.norm(s)
    theta = np.zeros((c.shape[0], 3))
    tangent = np.tile(s, (c.shape[0], 1))
    if c.shape[0] < 2:
        return theta, tangent
    pos = c @ s
    order = np.argsort(pos, kind="stable")
    half = max(int(window), 2) // 2
    for rank, k in enumerate(order):
        sel = order[max(0, rank - half) : min(len(order), rank + half + 1)]
        if sel.size < 2:
            continue
        t_vec = np.array([np.polyfit(pos[sel], c[sel, a], 1)[0] for a in range(3)])
        slope = np.array([np.polyfit(pos[sel], d[sel, a], 1)[0] for a in range(3)])
        norm = float(np.linalg.norm(t_vec))
        if not norm > 0.0:
            continue
        tangent[k] = t_vec / norm
        theta[k] = np.cross(tangent[k], slope) / norm
    return theta, tangent


def span_bending_rotations(
    ref_centroids: np.ndarray,
    centroid_displacements: np.ndarray,
    span_dir: np.ndarray,
    window: int = 5,
) -> np.ndarray:
    """Rigid bending rotation vector of each section from the centroid line, ``(n, 3)`` [rad]: see
    :func:`span_section_kinematics` (the rotation perpendicular to the local tangent; the tangent is its second output)."""
    return span_section_kinematics(ref_centroids, centroid_displacements, span_dir, window)[0]


def _prebent_ring_rotation(
    design: np.ndarray,
    d: np.ndarray,
    rel: np.ndarray,
    root_w: np.ndarray,
    u_axis: np.ndarray,
    v_axis: np.ndarray,
    span: np.ndarray,
    bending: np.ndarray,
    tangent: np.ndarray,
) -> float:
    """Twist of one ring with ``bending`` perpendicular to ``tangent`` and the along-tangent part solved (see
    :func:`ring_section_rotation`)."""
    t = np.asarray(tangent, dtype=float).reshape(3)
    t = t / np.linalg.norm(t)
    t_perp = t - (t @ span) * span
    b_perp = bending - (bending @ span) * span
    # one lstsq per in-plane axis with two right-hand sides: [the field with the perpendicular bending removed, the
    # unit-tau field (rotation about the tangent's span-perpendicular part)]
    fields = (d - np.cross(b_perp, rel), np.cross(t_perp, rel))
    block_u = np.column_stack([f @ u_axis for f in fields]) * root_w[:, None]
    block_v = np.column_stack([f @ v_axis for f in fields]) * root_w[:, None]
    coef_u = np.linalg.lstsq(design, block_u, rcond=None)[0]
    coef_v = np.linalg.lstsq(design, block_v, rcond=None)[0]
    f_b = 0.5 * (coef_v[0, 0] - coef_u[1, 0])  # twist of the field with the perpendicular bending removed
    gain = 0.5 * (coef_v[0, 1] - coef_u[1, 1])  # twist read from a unit rotation about the tangent's perpendicular part
    b_span, t_span = float(bending @ span), float(t @ span)
    denom = t_span + gain
    if abs(denom) < 1.0e-8:  # tangent ~ perpendicular to the span: not a beam section, keep the perpendicular part only
        return float(f_b)
    tau = (f_b - b_span) / denom
    return float(b_span + tau * t_span)


def ring_section_rotation(
    points: np.ndarray,
    displacements: np.ndarray,
    span_dir: np.ndarray,
    weights: np.ndarray | None = None,
    bending: np.ndarray | None = None,
    tangent: np.ndarray | None = None,
) -> float | None:
    r"""Rotation [rad] of one ring about ``span_dir``: the antisymmetric part of its affine fit, tilt-aware via ``bending``.

    The in-plane field is fitted by least squares to ``u = A x + t`` in the section frame of
    :func:`section_plane_axes`; ``0.5 (a21 - a12)`` is the section rotation, invariant to the in-plane origin and to a
    rotation of the frame, with the sense of the shell's rotational DOF about ``+span``.  ``weights`` are per-node
    least-squares weights, normally :func:`ring_tributary_lengths`: they make the fit a wall-length integral that does
    not depend on where the nodes sit.  ``None`` weights every node equally, which follows the node density (l3-closure
    T19: a step of the order of the true twist increment where the ring node count changes).  The weights are the caller's
    choice; production (``BEMFSIParticipant._section_rotation``) uses the skin tributary lengths since S46 (L3 v2 closure,
    user D8).  Returns ``None`` when the positively weighted nodes cannot define a 2-D
    section (fewer than three, or a rank-deficient design).

    **Tilt and bending (S42, T65).**  A beam section moves as ``u = u0 + theta x (X - Xc)`` plus in-plane deformation.
    With the span along ``z`` and the ring nodes at ``(x, y, z)``::

        u_x = u0x + theta_y (z - zc) - theta_z (y - yc)        u_y = u0y + theta_z (x - xc) - theta_x (z - zc)

    The affine fit on ``(x, y, 1)`` equals ``theta_z`` only if ``z`` is constant on the ring.  On a tilted ring
    ``z = a x + b y + c`` the bending terms alias into ``a12 -> -theta_z + b theta_y``, ``a21 -> theta_z - a theta_x``:
    a spurious twist ``-(a theta_x + b theta_y) / 2`` (the planar-ring formula of L93 (d)); the layer-following, helical
    rings of the repaired grouping (L105) carry such a tilt.  Adding a ``z`` regressor to the ring's own fit separates
    them (``a_z = theta_y`` on ``u_x``, ``-theta_x`` on ``u_y``; exact for any rigid motion and symmetric in-plane
    strain) but is **ill-posed ring by ring**: the part of ``z`` that ``x, y, 1`` cannot explain is ~1e-2 of the
    section radius on these rings, so the non-affine in-plane displacement of the shell (warping, ovalisation) is
    divided by it -- on the rated field ``a_z`` reads +-4 rad against beam slopes of 0.02-0.3 rad, the twist profile's
    roughness (rms second difference, z >= 90 m) goes 0.98 -> 4.07 deg (min-norm) and 1.22 -> 5.34 deg (wall-flow)
    (``tools/l7j_slopes.py``, ``tools/l7j_variants.py``).  The ``z`` coefficient is therefore *given*, not fitted:
    ``bending`` is the section's rigid rotation vector ``theta`` (shape ``(3,)``, global components, from the span-smooth
    centroid line, :func:`span_bending_rotations`); its component along ``span_dir`` is ignored, and the field
    ``theta_perp x (X - Xc)`` is subtracted from ``displacements`` before the fit -- the ``z`` regressor with its
    coefficient fixed.  A rigid bending rotation then reads zero twist exactly (any tilt, planar or helical), torsion
    ``theta_z`` and every rigid translation or symmetric in-plane strain are untouched, and the estimate is
    bit-for-bit the pre-S42 value when ``bending`` is ``None`` or zero (no ``z`` column enters, so a planar ring needs
    no conditioning guard).

    **Prebent sections (``tangent``, T65 follow-up).**  ``bending`` taken perpendicular to the *span* misreads a rigid
    rotation about the span of a prebent blade (its centroid line has a slope).  With ``tangent`` (the unit tangent of the
    centroid line, :func:`span_section_kinematics`), ``bending`` is instead the part of the rotation vector perpendicular
    to that tangent (its span component is then **kept**) and the unobserved part ``tau * tangent`` is closed
    self-consistently: removing ``(bending + tau tangent)_perp-to-span x (X - Xc)`` from the field is affine in ``tau``, so
    ``T(tau) = F(bending) - tau L`` (``F`` and ``L`` are two fits of the same design) must equal the span component of the
    rotation, ``bending . span + tau tangent . span``; solved exactly, no iteration.  A rigid rotation of any prebend or
    curvature is then recovered exactly, bending and torsion alike.
    """
    points = _as_points(points)
    disp = np.asarray(displacements, dtype=float)
    w = np.ones(points.shape[0]) if weights is None else np.asarray(weights, dtype=float).ravel()
    keep = w > 0.0
    if keep.sum() < 3:
        return None
    u_axis, v_axis = section_plane_axes(span_dir)
    pts, d, root_w = points[keep], disp[keep], np.sqrt(w[keep])
    design = np.column_stack([pts @ u_axis, pts @ v_axis, np.ones(pts.shape[0])]) * root_w[:, None]
    if np.linalg.matrix_rank(design) < 3:
        return None
    if bending is not None:
        span = np.asarray(span_dir, dtype=float).reshape(3)
        span = span / np.linalg.norm(span)
        theta = np.asarray(bending, dtype=float).reshape(3)
        rel = pts - (w[keep] @ pts) / w[keep].sum()
        if tangent is not None:
            return _prebent_ring_rotation(design, d, rel, root_w, u_axis, v_axis, span, theta, tangent)
        theta = theta - (theta @ span) * span
        if np.any(theta):
            d = d - np.cross(theta, rel)
    a12 = float(np.linalg.lstsq(design, (d @ u_axis) * root_w, rcond=None)[0][1])
    a21 = float(np.linalg.lstsq(design, (d @ v_axis) * root_w, rcond=None)[0][0])
    return 0.5 * (a21 - a12)


def flat_cut_rotation_operator(
    coords: np.ndarray, corners: np.ndarray, span_dir: np.ndarray, height: float
) -> tuple[np.ndarray, np.ndarray] | None:
    r"""Section rotation about ``span_dir`` read on the flat cut ``X . span = height``, as a linear functional of the nodal displacement.

    Returns ``(nodes (m,), gains (m, 3))`` with ``rotation [rad] = sum(gains * U[nodes])``, or ``None`` when the cut cannot define a
    2-D section (no element is cut, the cut contour is shorter than the mean edge of the elements it cuts -- a plane that only grazes
    the mesh --, or the cut points are collinear).  ``corners`` are the ``(E, 4)`` positional corner indices of the
    elements to cut (the skin), ``-1`` in the fourth column of a triangle.

    **Definition** (L5 two-way T123 ``cut_operator``, the read whose mesh convergence T125 measured; ``odd/tasks/l5-two-way.md`` L273 /
    L274).  An element is cut when exactly two of its edges cross the plane; a node exactly on the plane counts as above it, so a
    planar node ring at ``height`` is read once, through the elements below it.  The crossing point of an edge ``a -> b`` is
    ``X_a + t (X_b - X_a)`` and carries the displacement ``(1 - t) U_a + t U_b`` (the linear interpolation of the element edge).  The two
    points of a cut element span one wall segment and each takes half its length as least-squares weight, so the fit is a wall-length
    integral over the cut contour.  The rotation is the antisymmetric part ``(a21 - a12) / 2`` of the weighted affine fit
    ``u = A x + t`` of the in-plane displacement in the frame of :func:`section_plane_axes`: the estimator of
    :func:`ring_section_rotation`, on a different support.  On a planar node ring the two are the same number.

    **Why a cut.**  The support is a plane perpendicular to the span, so the bending terms that alias into a tilted or helical node
    ring (:func:`ring_section_rotation`, "Tilt and bending") vanish identically: any rigid motion reads ``theta . span`` exactly with no
    centroid-line table.  And the support does not depend on which nodes a mesh ring holds, which is what the nearest-ring read does
    (the ring read's mesh spread at 0.8 R is a read error of that kind, L274).
    """
    points = _as_points(coords)
    corners = np.asarray(corners, dtype=np.intp).reshape(-1, 4)
    if corners.shape[0] == 0:
        return None
    span = np.asarray(span_dir, dtype=float).reshape(3)
    span = span / float(np.linalg.norm(span))
    u_axis, v_axis = section_plane_axes(span)
    cycle = np.where(corners < 0, corners[:, :1], corners)  # a triangle repeats its first corner: the extra edges never cross
    distance = (points @ span)[cycle] - float(height)
    below = distance < 0.0
    crossed = below != np.roll(below, -1, axis=1)
    cut = np.flatnonzero(crossed.sum(axis=1) == 2)
    if cut.size < 2:
        return None
    edge = np.array([np.flatnonzero(row) for row in crossed[cut]])  # (m, 2) edge numbers of each cut element
    row = cut[:, None]
    a, b = cycle[row, edge], cycle[row, (edge + 1) % 4]
    da, db = distance[row, edge], distance[row, (edge + 1) % 4]
    t = da / (da - db)
    crossing = points[a] + t[..., None] * (points[b] - points[a])
    weight = np.repeat(0.5 * np.linalg.norm(crossing[:, 1] - crossing[:, 0], axis=1), 2)
    # A plane that only grazes the mesh (the lowest node of a root ring that is not flat) cuts a few elements by round-off: a contour
    # shorter than one element edge is not a section (T126: N20 strip 0, 2 elements, gains 1e5 times those of the next strip).
    ring = points[cycle[cut]]
    mean_edge = float(np.linalg.norm(np.roll(ring, -1, axis=1) - ring, axis=2).sum() / np.count_nonzero(np.roll(cycle[cut], -1, axis=1) != cycle[cut]))
    if 2.0 * weight.sum() < mean_edge:
        return None
    a, b, t, crossing = a.ravel(), b.ravel(), t.ravel(), crossing.reshape(-1, 3)
    x, y = crossing @ u_axis, crossing @ v_axis
    x, y = x - (weight @ x) / weight.sum(), y - (weight @ y) / weight.sum()
    design = np.column_stack([x, y, np.ones(len(x))])
    normal = design.T @ (weight[:, None] * design)
    scale = np.sqrt(np.diag(normal))
    if scale.min() <= 0.0 or np.linalg.matrix_rank(normal / np.outer(scale, scale)) < 3:
        return None
    fit = np.linalg.solve(normal, design.T * weight)  # (3, m): the affine coefficients per unit point displacement
    point_gain = 0.5 * (fit[0][:, None] * v_axis - fit[1][:, None] * u_axis)  # (a21 - a12) / 2
    nodes, inverse = np.unique(np.concatenate([a, b]), return_inverse=True)
    gains = np.zeros((len(nodes), 3))
    np.add.at(gains, inverse, np.concatenate([(1.0 - t)[:, None] * point_gain, t[:, None] * point_gain]))
    return nodes, gains
