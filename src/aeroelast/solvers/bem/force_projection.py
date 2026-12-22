"""Conservative force projection from BEM stations onto 3D shell mesh.

Maps per-span-station aerodynamic loads (Np, Tp) from a BEM computation
onto the finite-element mesh nodes, preserving the total integrated force
and moment on each chordwise strip.

Load frame and section datum
----------------------------
``Np``/``Tp`` come from ``ccblade.rotor.distributedAeroLoads``, which
resolves the section force **in the rotor plane**: ``cn = cl*cos(phi) +
cd*sin(phi)`` and ``ct = cl*sin(phi) - cd*cos(phi)`` with ``phi`` the inflow
angle measured from that plane.  ``Np`` therefore rides the rotor-axis normal
and ``Tp`` the in-plane tangential, one frame for the whole blade.  Measured on
this tree's own ``BEMSolver`` output the identity ``atan2(Tp, Np) +
atan2(cd, cl) - twist = alpha`` holds to ``max |residual| = 1.4e-14 deg`` over
the 50 stations, while the section reading is off by the local twist - up to
``15.6 deg`` at the root (``tools/diagnose_zhou_tp_frame.py``).  The load is
applied on ``_rotor_normal_dir``/``_rotor_tangential_dir``, built once from the
configured pair.

``Np`` is normal to the **local undeformed blade tangent**, not to the blade's global span
(S40, D1; ``odd/tasks/l3-v2-closure.md`` L102).  CCBlade integrates
``T = int Np cos(cone) ds`` (``bem.f90::thrustTorque``) with ``cone`` the total cone angle at
each station - the precone plus the local prebend slope (``defineCurvature``) - so the load
vector of strip ``k`` is ``Np (cos(a_k) n0 - sin(a_k) span)``: the rotor normal ``n0`` (normal to
the blade's own, already coned, span) turned about the tangential axis by the prebend part
``a_k`` of the cone (:func:`ccblade_prebend_cone`).  The precone part rides in the coned
structure's ``span_direction`` / ``normal_direction``.  ``Tp`` stays on the rotor tangential (the
cone and the prebend are about that axis).  A blade with no prebend takes the single frame it took
before, bit for bit.  ``project(..., prebend_cone=a_def)`` (``bem.deformed_load_direction``, L5 T58) replaces the per-strip ``a_k``
of the construction by the prebend cone angle of the DEFORMED axis the BEM was handed, so ``Np`` rides the deformed blade's normal; only the
direction changes, the projector is not rebuilt.

The pitching moment ``Mp`` acts about the section's axis in AeroDyn, i.e. about the tangent ``t_k = cos(a_k) span + sin(a_k) n0`` of the same axis
whose normal ``Np`` rides (``AeroDyn.f90:3839-3890``; ``logs/l5_twoway/t103/README.md`` section 1.1).  By default the projector keeps it on the constant
coned ``span`` axis; ``project(..., moment_axis_follows_load=True)`` (``bem.deformed_moment_axis``, L5 T107) turns it to ``t_k`` with the SAME ``a_k`` the
normal uses (the reference one, or ``prebend_cone`` when given), so the two stay perpendicular.  The angle is the slope of the axis from the strip-mean
displacements, the rigid part of the section's flap-plane rotation; toe and the twist about the span do not rotate the load or the axis (AeroDyn BEM_Mod 1).

The **section** frame and the aerodynamic-centre datum are taken from each strip's
**station ring** - the physical-ring group nearest ``strip.r_center`` - not from
the whole BEM band.  A band is ~2.4 m wide on the IEA-15MW blade and holds three
physical rings of a tapered, twisted, prebent blade, so a band-wide chord is not
any section's chord: measured on this tree's own blade, 12 of the 50 strips chose
their LE and TE on **different** physical rings (24%), and against the independent
AeroDyn chord the band datum is off by a median 1.517% / p90 5.538% (max 174.6%
at the tip) while the station-ring datum is off by a median 0.648% / p90 1.736%.

Pitching-moment sense
---------------------
The BEM polars define ``Cm`` (and therefore the per-unit-span ``Mp``) positive
**nose-up**: the aerodynamic moment vector rides ``n_hat x chord_le_to_te``, with
``n_hat`` the suction-side normal (AeroDyn's airfoil frame, ``z_a = x_a x y_a`` with
``x_a`` toward the suction side and ``y_a`` toward the trailing edge).  On the deck's
mesh the leading edge is at ``+x``, the suction side and thrust at ``+y`` and the span
at ``+z``, so ``+z`` is nose-UP (a rotation about ``+z`` carries the leading edge
downwind, toward stall) and a cambered section's ``Mp < 0`` is a torque about ``-z``.
The projector resolves ``_strip_chord_dirs`` from the tangential-force sense, and that
axis is not guaranteed to run leading-to-trailing - measured against the deck's own
WindIO aerofoils (``tools/diagnose_sign_chain.py``) it runs *trailing-to-leading* on
**every real station** of the IEA-15MW blade (``LE . c_hat = -1.0``).  The per-strip
handedness is read back from :meth:`_section_ends` and stored as
``_strip_moment_axis_sign`` (``-1`` when the leading edge is at the HIGH end of the
chord projection, as measured on this blade): with the measured handedness
``c_hat x n_hat = +span_hat`` the nose-up moment axis is ``-sign * span_hat``, i.e.
``+span_hat`` on every real station.  The rated section torque is then the polar
term ``-2.77e+05 N.m`` plus the AC lever ``+1.83e+05 N.m``, net ``-9.4e+04 N.m``
(nose-down), which an OpenFAST v5 AeroDyn+BeamDyn run confirms
(``logs/check/l3-bd-openfast/REPORT.md``).  Commit 1146265 had applied ``Mp`` on
``-span_hat`` here, which made the section torque ``+4.57e+05 N.m`` (nose-up); its
premise that ``+z`` is nose-down was wrong (it applied ``+sign * span_hat``).  The
force terms and the lever-arm transfer are frame-consistent and are left untouched;
only the aerodynamic moment term is applied on the axis that :meth:`_section_ends`
selects.
"""

import logging
from dataclasses import dataclass, field
from typing import List

import numpy as np
from scipy.linalg import lstsq
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from aeroelast.core.mesh.entities import ElementType
from aeroelast.core.mesh.model import MeshModel
from aeroelast.models.blade.aerodynamics import BladeAero
from aeroelast.solvers.bem.engine import BEMResult
from aeroelast.solvers.bem.section_contour import (
    SectionCell,
    cell_adjacency,
    contour_report,
    rings_in_band,
    section_cells,
)

logger = logging.getLogger(__name__)

#: Fraction of the **mesh's** span extent used as the ring-merging gap tolerance.
#: A strip is one BEM band (a few metres) and holds several physical mesh rings, each
#: of which is prebent: its nodes spread over ~1e-3 m of span instead of lying in one
#: plane.  Judging the ring gap against the strip's own extent puts the tolerance below
#: that spread and shears each physical ring into partial arcs - and an arc is still a
#: properly ordered, ``contour_report.usable`` polygon, so the gate below cannot catch
#: it and Bredt's flow is applied to a bogus, small-area "ring".  The tolerance must
#: therefore come from the mesh, whose extent it shares with the physical stations: on
#: the 117 m blade this is 0.0117 m, above the ~1e-3 m prebend spread and well below the
#: ~0.44 m station spacing.
RING_GAP_FRACTION = 1e-4

#: Fallback threshold of the ring grouping: an element edge lies **inside** a physical ring when ``|d span| / length`` is
#: below this.  It is read only for the nodes the topological grouping cannot place (:func:`physical_ring_labels`: a mesh with no
#: element, or a connected piece of it with no open boundary to start from); the grouping of a mesh with a boundary loop at its
#: root does not read it.  Why it was replaced as the primary rule (S41, ``odd/tasks/l3-v2-closure.md`` L100-L102): on the
#: production coupling mesh (gmsh chord-scaled N20 AR 1, 33091 nodes) the edge slopes form a continuum, 74 edges in 0.3-0.4, 32 in
#: 0.4-0.5, 29 in 0.5-0.6 (histogram of the 66210 edges, ``logs/l3v2/p7i``), so no value separates the in-ring edges of a skewed
#: ring from the spanwise edges of a sheared quad: at 0.3 it left 26 rings open and 22 stub groups, and any other value moves the
#: defect elsewhere.  Measured on the 0.25 m blade mesh of the first version (every in-ring edge <= 0.088, every edge between rings
#: >= 0.559) it separated the rings, which is why 0.3 stays as the fallback.
RING_EDGE_SLOPE = 0.3


#: Element sets that close the blade structurally and are **not** aerodynamic section walls: ``TipCapEls`` is the cap of the tip ring
#: (:func:`aeroelast.core.mesh.gmsh_blade.add_tip_cap`; shell elements over the nodes of the tip ring, no node added).  The BEM
#: coupling reads the element topology of the mesh for the ring grouping, the ring sections and the skin walls of the twist weights;
#: a cap turns the tube into a disc (one boundary loop: no root/tip layers to count between) and puts chords across the tip ring (no
#: closed cell), so none of the three may see it.  Every one of them reads the elements through :func:`coupling_elements`, the single
#: place the cap is excluded.  A node that only a cap element carries (the gmsh cap creates none) is not on any skin element, so the
#: topological rule leaves it unplaced and the fallback rule groups it (a stub of its own, never a member of a skin ring); it stays in
#: its strip by span, takes the strip's residual minimum-norm load, and its displacement is read by no ring fit, so the projected
#: force and moment are conserved and no coupling node is orphaned.
CAP_ELEMENT_SETS = ("TipCapEls",)


def _cap_element_ids(mesh: MeshModel) -> set:
    """Ids of the members of :data:`CAP_ELEMENT_SETS` (empty when the mesh has none)."""
    return {
        element.id
        for name in CAP_ELEMENT_SETS
        if name in mesh.element_sets
        for element in mesh.element_sets[name].elements
    }


def coupling_elements(mesh: MeshModel) -> list:
    """The elements of ``mesh`` that bound the BEM sections: every element except the members of :data:`CAP_ELEMENT_SETS`.

    The single definition of what the coupling topology reads (ring levels, ring sections, corner edges and so the skin walls of the
    twist weights).  A mesh without a cap set returns ``mesh.elements`` unchanged (same order).
    """
    cap_ids = _cap_element_ids(mesh)
    if not cap_ids:
        return list(mesh.elements)
    return [element for element in mesh.elements if element.id not in cap_ids]


def mesh_corner_edges(mesh: MeshModel, elements=None) -> np.ndarray:
    """``(E, 2)`` undirected corner edges of the shell elements, each once, as ``(min, max)`` rows.

    Positional indices into ``mesh.nodes``.  Only the corner cycle of the triangle / quad
    families is walked, never across it, so a quad diagonal or a quadratic element's mid-side
    node cannot make a spurious pair; other element types contribute nothing.  An edge shared
    by two elements (a ring's chordwise edge has one element on each side, except on the end
    rings) is returned once, so a tributary length never counts it twice.  Empty ``(0, 2)``
    for an element-less mesh.  ``elements`` restricts the walk to a subset of ``mesh.elements``
    (e.g. one element set's members); ``None`` walks :func:`coupling_elements`: all of them but the tip cap's.
    """
    pairs: list[tuple[int, int]] = []
    for element in coupling_elements(mesh) if elements is None else elements:
        if element.element_type in (ElementType.triangle, ElementType.triangle6):
            corner_count = 3
        elif element.element_type in (ElementType.quad, ElementType.quad8, ElementType.quad9):
            corner_count = 4
        else:
            continue
        corners = [mesh.node_id_to_index[node_id] for node_id in element.node_ids][:corner_count]
        pairs.extend(zip(corners, corners[1:] + corners[:1], strict=True))
    edges = np.sort(np.asarray(pairs, dtype=np.intp).reshape(-1, 2), axis=1)
    return np.unique(edges[edges[:, 0] != edges[:, 1]], axis=0)


def _corner_rows(mesh: MeshModel) -> tuple[np.ndarray, np.ndarray]:
    """Positional corner indices of the shell elements: ``(triangles (T, 3), quads (Q, 4))``.

    The same corner convention as :func:`mesh_corner_edges` (the corner cycle only, a quadratic element's mid-side
    nodes are not corners, other element types contribute nothing).
    """
    triangles: list[list[int]] = []
    quads: list[list[int]] = []
    index = mesh.node_id_to_index
    for element in coupling_elements(mesh):
        if element.element_type in (ElementType.triangle, ElementType.triangle6):
            triangles.append([index[node_id] for node_id in element.node_ids[:3]])
        elif element.element_type in (ElementType.quad, ElementType.quad8, ElementType.quad9):
            quads.append([index[node_id] for node_id in element.node_ids[:4]])
    return (
        np.asarray(triangles, dtype=np.intp).reshape(-1, 3),
        np.asarray(quads, dtype=np.intp).reshape(-1, 4),
    )


def topological_ring_levels(
    mesh: MeshModel, span_coords: np.ndarray, from_far_end: bool = False
) -> tuple[np.ndarray, np.ndarray]:
    """Ring index of every node from the element topology alone: ``(piece, level)``, ``-1`` where it is undefined.

    A thin-walled blade skin is a tube of shell elements between two boundary loops.  Its physical rings are the layers of that
    tube counted from the root loop, which needs neither a span coordinate nor a slope: ``level`` is the **number of elements
    crossed** from the nearest node of the root loop (the breadth-first distance in the graph whose edges join every pair of corner
    nodes that share an element, quad diagonals included), so every node of the root loop is at level 0, a node of the next ring
    at level 1, and so on.  A ring is then the set of nodes of one ``(piece, level)``: it closes by construction (the layer of a
    closed tube is a closed loop) whatever the skew of the ring in span, whereas a threshold on ``|d span| / length`` cannot separate
    the in-ring edges of a skewed ring from the spanwise edges of a sheared quad (:data:`RING_EDGE_SLOPE`).

    ``piece`` numbers the connected pieces of the element graph.  The loop the count starts from is, per piece, the boundary loop
    (a connected set of edges used by one element only) of **lowest mean** ``span_coords``: the root of a blade (the one of
    **highest** mean with ``from_far_end``: the tip); the boundary loop at the largest mean layer count (the far end) is one ring of
    its own, placed past the last counted layer, and any other loop (a hole or slit in the skin) keeps the layer of its nodes.  A piece with
    fewer than two boundary loops (a closed surface, or a disc: a flat plate, a tube closed at the tip, which has no second end
    to count layers towards), a node that belongs to no element corner, and a mid-side node of a quadratic element get
    ``-1`` for both; the caller groups those by the older rule.  The result depends on the connectivity and on which loop is
    the lowest, never on the order the nodes or the elements are listed in.
    """
    from scipy.sparse.csgraph import dijkstra

    span = np.asarray(span_coords, dtype=float).ravel()
    n_nodes = len(span)
    piece = np.full(n_nodes, -1, dtype=np.intp)
    level = np.full(n_nodes, -1, dtype=np.intp)
    triangles, quads = _corner_rows(mesh)
    if len(triangles) + len(quads) == 0:
        return piece, level

    cycle_edges = [
        np.stack([rows, np.roll(rows, -1, axis=1)], axis=-1).reshape(-1, 2)
        for rows in (triangles, quads)
        if len(rows)
    ]
    sides = np.sort(np.concatenate(cycle_edges), axis=1)
    sides = sides[sides[:, 0] != sides[:, 1]]
    unique_sides, multiplicity = np.unique(sides, axis=0, return_counts=True)
    boundary = unique_sides[multiplicity == 1]

    shared: list[np.ndarray] = []  # every pair of corners of one element
    for rows in (triangles, quads):
        k = rows.shape[1]
        for i in range(k):
            for j in range(i + 1, k):
                shared.append(np.stack([rows[:, i], rows[:, j]], axis=1))
    pairs = np.concatenate(shared)
    pairs = pairs[pairs[:, 0] != pairs[:, 1]]
    on_element = np.zeros(n_nodes, dtype=bool)
    on_element[np.unique(np.concatenate([triangles.ravel(), quads.ravel()]))] = True
    graph = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n_nodes, n_nodes))
    _, element_piece = connected_components(graph, directed=False)

    if len(boundary) == 0:
        return piece, level
    loops = coo_matrix(
        (np.ones(len(boundary)), (boundary[:, 0], boundary[:, 1])), shape=(n_nodes, n_nodes)
    )
    _, loop_of = connected_components(loops, directed=False)
    loop_nodes = np.unique(boundary)
    seeds: list[np.ndarray] = []
    far_loops: list[np.ndarray] = []  # the other boundary loops: candidates for the far end (the tip)
    for p in np.unique(element_piece[loop_nodes]):
        in_piece = loop_nodes[element_piece[loop_nodes] == p]
        loop_ids = np.unique(loop_of[in_piece])
        if len(loop_ids) < 2:
            continue  # one boundary loop is a disc (a plate, a capped tube): no root / tip to count layers between
        mean_span = [float(span[in_piece[loop_of[in_piece] == lid]].mean()) for lid in loop_ids]
        chosen = int(np.argmax(mean_span) if from_far_end else np.argmin(mean_span))
        seeds.append(in_piece[loop_of[in_piece] == loop_ids[chosen]])
        far_loops += [
            in_piece[loop_of[in_piece] == lid] for i, lid in enumerate(loop_ids) if i != chosen
        ]
    if not seeds:
        return piece, level
    seed_nodes = np.concatenate(seeds)

    # one virtual source (index n_nodes) joined to every seed: distance 1 = a seed, hence ``level = distance - 1``
    virtual = np.full(len(seed_nodes), n_nodes, dtype=np.intp)
    rows = np.concatenate([pairs[:, 0], virtual])
    cols = np.concatenate([pairs[:, 1], seed_nodes])
    full = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_nodes + 1, n_nodes + 1)).tocsr()
    distance = dijkstra(full, directed=False, indices=n_nodes, unweighted=True)[:n_nodes]
    reached = on_element & np.isfinite(distance)
    level[reached] = distance[reached].astype(np.intp) - 1
    piece[reached] = element_piece[reached]
    # The far end of the tube (the tip) is a closed chain of element edges, hence a ring by construction; the layer count reaches
    # some of its nodes one layer early (a skewed ring: on the production mesh 5 of the 43 tip nodes sit one layer below the rest,
    # which left the last layer an open chain), so that loop is placed on one level of its own, past every counted layer of its
    # piece.  Only ONE loop per piece is the far end: the one at the largest mean layer count.  The other boundary loops are holes
    # or slits inside the skin (the 0.25 m blade mesh has several 2-node ones, ``test_blade_twist_mechanism`` "free edges"); their
    # nodes also belong to the ring they sit on, which a level of their own would split into stubs.
    for p in np.unique(piece[piece >= 0]):
        candidates = [loop[reached[loop]] for loop in far_loops if len(loop) and reached[loop].any() and piece[loop[reached[loop]][0]] == p]
        if not candidates:
            continue
        tip = max(candidates, key=lambda loop: float(level[loop].mean()))
        level[tip] = int(level[piece == p].max()) + 1
    return piece, level


def _legacy_ring_labels(
    mesh: MeshModel, span: np.ndarray, gap_tolerance: float, subset: np.ndarray | None = None
) -> np.ndarray:
    """Span-gap plus flat-edge grouping (the pre-S41 rule), over ``subset`` (a boolean node mask) or every node.

    Labels outside ``subset`` are meaningless.  With ``subset=None`` the graph is exactly the one the first version built.
    """
    n_nodes = len(span)
    coords = mesh.coords_array
    nodes = np.arange(n_nodes) if subset is None else np.flatnonzero(subset)
    order = nodes[np.argsort(span[nodes], kind="stable")]
    close = np.diff(span[order]) < gap_tolerance
    rows = [order[:-1][close]]
    cols = [order[1:][close]]
    edges = mesh_corner_edges(mesh)
    if edges.size:
        a, b = edges[:, 0], edges[:, 1]
        length = np.linalg.norm(coords[a] - coords[b], axis=1)
        in_ring = (length > 0.0) & (np.abs(span[a] - span[b]) < RING_EDGE_SLOPE * length)
        if subset is not None:
            in_ring &= subset[a] & subset[b]
        rows.append(a[in_ring])
        cols.append(b[in_ring])
    r = np.concatenate(rows)
    c = np.concatenate(cols)
    graph = coo_matrix((np.ones(len(r)), (r, c)), shape=(n_nodes, n_nodes))
    return connected_components(graph, directed=False)[1]


def physical_ring_labels(
    mesh: MeshModel, span_coords: np.ndarray, gap_tolerance: float
) -> np.ndarray:
    """Label every mesh node with its physical ring (one integer per ring).

    **Topological rule** (S41, ``odd/tasks/l3-v2-closure.md`` L102): the rings of a mesh that has a boundary loop at its root are
    the element layers counted from that loop (:func:`topological_ring_levels`): two nodes share a ring when they are the same
    number of elements away from the root loop.  The layer count can be started from either end (the unstructured skin has
    seams where a ring steps up by one row, and the two counts then differ at a few rings); both readings are formed and the one
    with fewer defective rings (:func:`_ring_defects`: open or disconnected groups first, then extra independent loops) is kept,
    the reading from the root on a tie.  On the production coupling mesh (33091 nodes) this gives 663 rings, none open, none
    with fewer than 3 nodes, against 685 groups, 26 open chains and 22 stubs of the former slope rule.  The grouping never reads
    ``RING_EDGE_SLOPE`` or the span gap and does not depend on the order the nodes are listed in (a connectivity and a
    comparison of mean spans of whole loops, never of one node).  Nodes the rule cannot place (no element, a mid-side
    node, a piece of the mesh without an open boundary) are grouped by the **fallback rule**: consecutive values of the sorted span
    coordinate closer than *gap_tolerance* (single linkage, :func:`rings_in_band`; it keeps element-less nodes grouped) or joined
    by an element edge with ``|d span| / length < RING_EDGE_SLOPE`` among themselves.  A mesh with no element is therefore grouped
    exactly as before.
    """
    span = np.asarray(span_coords, dtype=float).ravel()
    n_nodes = len(span)
    labels = None
    best_score = None
    edges = None
    for from_far_end in (False, True):
        piece, level = topological_ring_levels(mesh, span, from_far_end)
        placed = level >= 0
        if not placed.any():
            return _legacy_ring_labels(mesh, span, gap_tolerance)
        if edges is None:
            edges = mesh_corner_edges(mesh)
        candidate = np.full(n_nodes, -1, dtype=np.intp)
        key = piece[placed] * (int(level.max()) + 1) + level[placed]
        _, candidate[placed] = np.unique(key, return_inverse=True)
        score = _ring_defects(candidate, edges)
        if best_score is None or score < best_score:  # a tie keeps the reading from the root
            best_score, labels = score, candidate
    placed = labels >= 0
    if not placed.all():
        n_placed = int(labels.max()) + 1
        rest = _legacy_ring_labels(mesh, span, gap_tolerance, subset=~placed)
        _, compact = np.unique(rest[~placed], return_inverse=True)
        labels[~placed] = n_placed + compact
    return labels


def _ring_defects(labels: np.ndarray, edges: np.ndarray) -> tuple[int, int]:
    """``(open rings, extra cycles)`` of a grouping, from the element-edge graph inside every group (``-1`` labels are skipped).

    A ring is one connected loop: ``C = 1`` connected component and cycle rank ``E - V + C >= 1`` (``E`` edges with both ends in
    the group, ``V`` nodes).  A group with ``C > 1`` or rank 0 is a forest or several pieces, which bounds no cell: it is
    counted as open.  A rank above 1 means more than one independent loop (a step of the ring that closes a small loop of
    its own); it is counted, not rejected.  Pure topology.
    """
    n_groups = int(labels.max()) + 1
    a, b = edges[:, 0], edges[:, 1]
    inside = (labels[a] == labels[b]) & (labels[a] >= 0)
    n_nodes = len(labels)
    graph = coo_matrix(
        (np.ones(int(inside.sum())), (a[inside], b[inside])), shape=(n_nodes, n_nodes)
    )
    n_components, component = connected_components(graph, directed=False)
    placed = np.flatnonzero(labels >= 0)
    component_group = np.full(n_components, -1, dtype=np.intp)
    component_group[component[placed]] = labels[placed]
    live = np.flatnonzero(component_group >= 0)
    components_per_group = np.bincount(component_group[live], minlength=n_groups)
    nodes_per_group = np.bincount(labels[placed], minlength=n_groups)
    edges_per_group = np.bincount(labels[a[inside]], minlength=n_groups)
    rank = edges_per_group - nodes_per_group + components_per_group
    open_group = (rank < 1) | (components_per_group != 1)
    return int(np.sum(open_group & (nodes_per_group > 0))), int(np.sum(np.maximum(rank - 1, 0)))


def _drawing_has_crossing(points: np.ndarray, edges, span_dir: np.ndarray) -> bool:
    """Do two wall edges of a ring cross in the section plane (the ring's drawing is not planar)?

    A ring that steps up by one row (a seam of the unstructured skin) is a helix of one turn; where the surface is steep
    against the span axis its two ends overlap in the projection on the section plane, and the planar face tracing of
    :func:`section_cells` then returns no usable cell although the ring is closed.  Edges sharing a node are not tested.
    """
    from aeroelast.solvers.bem.section_contour import _in_plane, _segments_intersect

    plane = _in_plane(np.asarray(points, dtype=float), span_dir)
    pairs = sorted((int(a), int(b)) for a, b in edges)
    for i, (a, b) in enumerate(pairs):
        for c, d in pairs[i + 1 :]:
            if len({a, b, c, d}) == 4 and _segments_intersect(
                plane[a], plane[b], plane[c], plane[d]
            ):
                return True
    return False


class PrebendError(ValueError):
    """The blade prebend the load frame needs cannot be read (S53 a, ``odd/tasks/l3-v2-closure.md`` L129)."""


class PrebendShapeError(PrebendError):
    """The prebend array does not have the shape of the stations: zeros would be a silently straight blade."""


class MissingPrebendError(PrebendError):
    """The blade object has no ``prebend`` and the caller did not declare a straight blade (``prebend=None``)."""


#: Default of ``ForceProjector(prebend=...)``: read ``blade_aero.prebend``.  ``None`` declares a straight blade, an array
#: supplies the per-station prebend for an object that has none.
_BLADE_PREBEND = object()


def ccblade_prebend_cone(
    r: np.ndarray,
    prebend: np.ndarray,
    hub_radius: float,
    tip_radius: float,
) -> np.ndarray:
    """The prebend part of CCBlade's cone angle at every station, in the shell's frame (rad, positive toward the downwind normal).

    The magnitude is exactly what CCBlade computes (``ccblade/src/bem.f90:166-207``, ``defineCurvature``) with ``precone = 0`` on
    the arrays it holds, the sign is the shell's.  CCBlade's frame has ``x`` downwind and its cone is positive *upwind*:
    on the path ``[Rhub, r_1 .. r_n, Rtip]`` (hub node at zero prebend, tip node at the last station's prebend) the angle of
    each segment is ``atan2(-d precurve, d r) = atan2(-d prebend, d r)`` there (the engine hands CCBlade ``precurve =
    +prebend``, ``engine.py``), and the station value is the mean of its two adjacent segment angles.  This function returns
    the opposite sign, ``atan2(d prebend, d r)``: the angle positive toward the downwind normal ``n0`` of the shell and of
    the deck's sign convention (negative prebend = upwind), the one the load frame rotates ``n0`` by.  CCBlade's total cone
    is ``precone`` plus its own angle, per segment, exactly (the precone is a rotation of the segment vector): the precone
    part is carried by the coned structure's span, only this part is needed here.  The shell numerics did not change when
    the engine's hand-off moved to CCBlade's own frame (L5 T45); only this statement of what CCBlade computes did.

    CCBlade's constructor (``ccblade.py:576-588``) first enforces unique points at hub and tip: a first station sitting
    on ``Rhub`` (a last one on ``Rtip``) is moved inward to the 1 % (99 %) point of the station span, and the last
    station's prebend is interpolated at the 99 % point.  The deck stations of the IEA 15 MW blade sit on both, and the moved stations carry the
    steepest prebend, so the same adjustment is applied here.  Zero for a blade whose prebend is zero at every station.

    Raises
    ------
    PrebendShapeError
        ``prebend.shape != r.shape``.  This used to return zeros, a straight blade that nothing flagged (the L37 bug class:
        thrust -1.1 %, torque -1.9 % at rated on the IEA 15 MW blade).
    """
    r = np.asarray(r, dtype=float)
    prebend = np.asarray(prebend, dtype=float)
    if prebend.shape != r.shape:
        raise PrebendShapeError(
            f"prebend shape {prebend.shape} does not match the station radii shape {r.shape}: the per-station local tangent "
            "cannot be built (pass one prebend value per station, or prebend=None to ForceProjector for a straight blade)"
        )
    if not np.any(prebend != 0.0):
        return np.zeros_like(r)
    r_full, p_full, _ = _ccblade_path(r, prebend, None, hub_radius, tip_radius)
    seg = np.arctan2(np.diff(p_full), np.diff(r_full))
    return 0.5 * (seg[:-1] + seg[1:])


def _ccblade_path(
    r: np.ndarray,
    prebend: np.ndarray,
    sweep: np.ndarray | None,
    hub_radius: float,
    tip_radius: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The path ``[Rhub, r_1 .. r_n, Rtip]`` CCBlade builds from the arrays it holds: ``(r, precurve, presweep)`` of the ``n + 2`` nodes.

    CCBlade's constructor (``ccblade.py:576-588``) first enforces unique points at hub and tip: a first station sitting on ``Rhub``
    (a last one on ``Rtip``) is moved inward to the 1 % (99 %) point of the station span, and the last station's precurve / presweep
    is interpolated at the 99 % point (``precurveTip`` / ``presweepTip`` are the last station's value, ``engine.py``, so its own test
    ``precurveTip == precurve[-1]`` always holds).  The hub node sits at precurve / presweep zero, the tip node at the last station's
    value.  ``sweep=None`` is a blade with no presweep.  ``prebend`` is CCBlade's ``precurve`` (the engine hands it ``+prebend``).
    """
    r_use, p_use = r.copy(), prebend.copy()
    w_use = np.zeros_like(r) if sweep is None else np.asarray(sweep, dtype=float).copy()
    r_nd = (r - r[0]) / (r[-1] - r[0])
    nd_hub = min(0.01, float(r_nd[:2].mean()))
    nd_tip = max(0.99, float(r_nd[-2:].mean()))
    if float(hub_radius) == r[0]:
        r_use[0] = np.interp(nd_hub, r_nd, r)
    if float(tip_radius) == r[-1]:
        r_use[-1] = np.interp(nd_tip, r_nd, r)
    # ``precurveTip`` is the last station's value (``engine.py``), so CCBlade's own test ``precurveTip == precurve[-1]``
    # always holds and the last station's prebend is interpolated at the 99 % point whether or not ``r[-1]`` moved.
    p_use[-1] = np.interp(nd_tip, r_nd, prebend)
    w_tip = float(w_use[-1])
    w_use[-1] = np.interp(nd_tip, r_nd, w_use)
    r_full = np.concatenate(([float(hub_radius)], r_use, [float(tip_radius)]))
    p_full = np.concatenate(([0.0], p_use, [prebend[-1]]))
    w_full = np.concatenate(([0.0], w_use, [w_tip]))
    return r_full, p_full, w_full


def ccblade_strip_lengths(
    r: np.ndarray,
    prebend: np.ndarray,
    sweep: np.ndarray | None,
    hub_radius: float,
    tip_radius: float,
) -> np.ndarray:
    """The length (m) CCBlade integrates each station's ``Np`` / ``Tp`` over: ``L_k = (ds_{k-1,k} + ds_{k,k+1}) / 2`` along the path.

    ``bem.f90::thrustTorque`` integrates the per-unit-length loads by the trapezoid over the path length ``s`` of
    ``[Rhub, r_1 .. r_n, Rtip]`` (``defineCurvature``: ``ds = sqrt(d precurve^2 + d presweep^2 + d r^2)``, the precone does not enter)
    with zero loads at the hub and tip nodes.  Station by station that trapezoid is ``sum_k f_k L_k`` with the ``L_k`` returned here, so
    ``sum_k Np_k L_k cos(cone_k)`` is CCBlade's ``T`` exactly.  The end stations weigh half of their neighbouring segment on the node side
    (the hub / tip nodes carry no load), which is not the mirrored half cell the radial strip widths use (:func:`strip_edges`).
    The arrays are the ones the CCBlade holds (:func:`_ccblade_path`); ``sweep=None`` is a blade with no presweep.

    Raises
    ------
    PrebendShapeError
        ``prebend.shape != r.shape`` (as :func:`ccblade_prebend_cone`).
    ValueError
        ``sweep`` given with a shape other than ``r.shape``.
    """
    r = np.asarray(r, dtype=float)
    prebend = np.asarray(prebend, dtype=float)
    if prebend.shape != r.shape:
        raise PrebendShapeError(
            f"prebend shape {prebend.shape} does not match the station radii shape {r.shape}: the path length of a strip "
            "cannot be built (pass one prebend value per station)"
        )
    if sweep is not None and np.shape(sweep) != r.shape:
        raise ValueError(f"sweep shape {np.shape(sweep)} does not match the station radii shape {r.shape}")
    r_full, p_full, w_full = _ccblade_path(r, prebend, sweep, hub_radius, tip_radius)
    ds = np.sqrt(np.diff(p_full) ** 2 + np.diff(w_full) ** 2 + np.diff(r_full) ** 2)
    return 0.5 * (ds[:-1] + ds[1:])


@dataclass
class _Strip:
    """Internal: a chordwise strip of mesh nodes."""

    node_indices: np.ndarray  # indices into mesh.nodes
    r_center: float  # span-wise centre (m, from hub)
    dr: float  # strip width (m)
    centroid: np.ndarray  # 3-D centroid of strip nodes
    offsets: np.ndarray  # (n, 3) node positions relative to centroid


def strip_edges(r_stations: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Lower and upper strip edges around BEM stations ``r_stations``.

    Interior edges sit at the midpoints between stations; the first and last strips
    are extended by a mirrored half-cell.  The strip widths ``r_high - r_low`` are
    invariant to a shift of the span datum of ``r_stations``.  The rule the
    projector uses to build its node grid (which nodes belong to which strip).  Since L5 T64 it is
    NOT the length a BEM result is integrated over: that is :func:`ccblade_strip_lengths`.
    """
    r = np.asarray(r_stations, dtype=float)
    r_mid = 0.5 * (r[:-1] + r[1:])
    r_low = np.empty(len(r))
    r_high = np.empty(len(r))
    r_low[0] = r[0] - (r_mid[0] - r[0])
    r_high[-1] = r[-1] + (r[-1] - r_mid[-1])
    r_low[1:] = r_mid
    r_high[:-1] = r_mid
    return r_low, r_high


@dataclass
class _RingSection:
    """One physical ring's wall graph, bound to the owning strip's local node space.

    ``cells`` / ``adjacency`` / ``edge_length`` / ``edge_shear_stiffness`` are the
    :func:`ring_section` output, whose node indices are **local to the ring**
    (``0 .. len(local_nodes) - 1``).  ``local_nodes`` maps each of those ring-local
    indices to the owning strip's own ``offsets`` index (a position in
    ``strip.node_indices``), so the multi-cell realisation can add a wall-flow half to
    ``f_shear[local_nodes[a]]``.  The two index spaces differ - a ring group is a
    permutation/subset of the strip's nodes - so the mapping is carried explicitly
    rather than assumed to be the identity.

    ``from_element_properties`` records whether the ring's wall stiffnesses came from
    the projector's ``element_properties`` map.  Without it :func:`ring_section`
    returns the uniform, geometric-only ``S = 1.0``; the multi-cell gate must refuse
    that case explicitly rather than infer it from a uniform stiffness.
    """

    cells: List[SectionCell]
    adjacency: dict
    edge_length: dict
    edge_shear_stiffness: dict
    local_nodes: np.ndarray
    from_element_properties: bool


def _cells_have_usable_area(
    cells: List[SectionCell], offsets: np.ndarray, span_dir: np.ndarray
) -> bool:
    """Are all of a ring's extracted cells large enough to solve on?

    :func:`section_cells` keeps every bounded face with a strictly positive shoelace
    area, but a projected drawing of a **deformed** wall graph can trace a
    self-overlapping loop whose area is a round-off residual (~1e-16 m^2).  Such a
    face carries a near-singular compliance and the multi-cell solve returns
    meaningless flows, so the ring is unusable.  The floor is a fraction of the
    ring's own in-plane size (``1e-12 * radius^2``, *radius* the largest in-plane
    distance from the ring's own mean), which is scale-free between meshes and far
    below any real wall cell.  A ring rejected here is recorded as a failed ring and
    its strip falls back to the minimum-norm realisation.
    """
    if not cells:
        return False
    pts = np.asarray(offsets, dtype=float)
    if pts.size == 0:
        return False
    rel = pts - pts.mean(axis=0)
    in_plane = rel - np.outer(rel @ span_dir, span_dir)
    radius = float(np.sqrt(np.max(np.sum(in_plane**2, axis=1))))
    floor = 1e-12 * radius**2
    return all(float(cell.area) > floor for cell in cells)


@dataclass
class SkippedRing:
    """One physical ring the wall-flow realisation skipped (S38 refined, L99): where it is and why.

    ``strip`` is the BEM strip index (``-1`` for a direct :func:`realise_section_load` call that has no
    strip index), ``z`` the ring's mean span coordinate [m] (NaN when it is unknown), ``condition`` one of
    ``no_closed_cell`` (:func:`ring_section` raised: the ring's walls bound no closed cell on this mesh),
    ``sliver_cell`` (a cell of round-off area, :func:`_cells_have_usable_area`), ``projection_crossing`` (the ring is
    closed but two of its wall edges cross in the section plane, :func:`_drawing_has_crossing`), ``no_section`` (a ``None``
    entry whose cause was not recorded), ``no_element_properties``, ``no_cells`` or
    ``nonpositive_wall_stiffness`` (the :func:`_ring_section_is_realisable` gate).  Descriptive only.
    """

    strip: int
    z: float
    condition: str


@dataclass
class ProjectionDiagnostics:
    """Counters of the strip paths that used to change the shell load without a trace (S25).

    One record per :meth:`ForceProjector.project` call (or per direct
    :func:`realise_section_load` call that is handed one).  Counting never alters a force.

    Attributes
    ----------
    empty_strips : int
        Strips with no mesh node: ``project`` skips them, their BEM load is not applied.
    distribute_fallbacks : int
        Strips whose wall-flow realisation fell back to the minimum-norm
        :meth:`ForceProjector._distribute` (no ring sections, no realisable ring, several
        rings without per-ring sections, an unusable contour).
    skipped_rings : int
        Unrealisable **rings** (physical rings, about nine per strip; not strips) skipped inside
        an otherwise usable (non-fallback) strip.
    skipped_ring_details : list of SkippedRing
        One entry per counted skipped ring: strip index, ring span z and the condition.
        Write-only like the counters.
    """

    empty_strips: int = 0
    distribute_fallbacks: int = 0
    skipped_rings: int = 0
    skipped_ring_details: list[SkippedRing] = field(default_factory=list)

    def any(self) -> bool:
        """True when at least one counter is nonzero."""
        return bool(self.empty_strips or self.distribute_fallbacks or self.skipped_rings)

    def as_dict(self) -> dict[str, int]:
        return {
            "empty_strips": self.empty_strips,
            "distribute_fallbacks": self.distribute_fallbacks,
            "skipped_rings": self.skipped_rings,
        }


class ForceProjector:
    """Project BEM distributed loads onto shell mesh nodes.

        Forces are distributed so that every chordwise strip conserves the
        total BEM force vector **and** moment about its centroid.

        Conventions (declared by the model owner, pinned by the downwind
        thrust-direction and positive-power assertions in
        ``tests/test_force_projection_load_frame.py``):

        * span runs along ``+Z``;
        * the section chord runs along ``+X`` on this repo's IEA-15MW mesh,
          with the leading edge at positive ``x``;
        * the out-of-plane (flapwise/section-normal) direction is ``+Y``, which
          is the fluid / downwind direction;
        * the rotor turns clockwise viewed from behind, i.e.
          ``Omega = +omega * y``.

        The mesh axes were **measured** on this tree's IEA-15MW blade mesh: a
        ring's ``x`` extent is the section chord and its ``y`` extent the
        airfoil thickness, and the tip ring's mean ``y`` is the documented
        prebend ``BlCrvAC``.  The *sense* (which of the two opposite
    directions along each axis the loads push) is the model owner's convention
        rather than something derivable from the geometry alone.

        Parameters
        ----------
        mesh : MeshModel
            The shell finite-element mesh (all nodes considered).
        blade_aero : BladeAero
            Aerodynamic blade definition (provides radial station positions).
        span_direction : array-like
            Unit vector along the blade span in global coordinates
            (default: z-axis ``[0, 0, 1]``).
        normal_direction : array-like
            Sense reference for the BEM normal force *Np* (default: y-axis
            ``[0, 1, 0]``, the fluid/downwind direction).  The *axis* *Np*
            rides is taken per strip from the section geometry (normal to the
            local chord); this vector only selects the sense, i.e. which of the
            two opposite in-plane directions is ``+normal_hat``.  It must be
            (nearly) parallel to the section normal - an orthogonal reference
            makes the sign a round-off decision.
        tangential_direction : array-like or None
            Optional cross-check of the sense of the BEM tangential force *Tp*.
            *Tp* follows the **measured leading edge**; a value on the opposite
            side raises ``ValueError``.  Leave it unset (default) unless a
            deliberate assertion is wanted.
        hub_radius : float or None
            Override hub radius for span coordinate calculation.
            If *None*, taken from *blade_aero*.
        prebend : array-like, None, or omitted
            Per-station prebend (m, signed along ``+normal_direction``) the local tangent of each strip is built from.
            Omitted (default): ``blade_aero.prebend``; a blade object without that attribute raises
            :class:`MissingPrebendError` (it used to take the straight-blade frame without a word).  ``None``: the
            declared straight blade (zero prebend at every station), for a caller whose blade object carries none on
            purpose.  An array: one value per station (any other shape raises :class:`PrebendShapeError`), for an object
            that has no ``prebend`` of its own.
    """

    def __init__(
        self,
        mesh: MeshModel,
        blade_aero: BladeAero,
        span_direction=None,
        normal_direction=None,
        tangential_direction=None,
        hub_radius: float | None = None,
        element_properties: dict | None = None,
        prebend=_BLADE_PREBEND,
    ):
        span_dir = np.asarray(
            span_direction if span_direction is not None else [0.0, 0.0, 1.0],
            dtype=float,
        )
        span_dir /= np.linalg.norm(span_dir)
        self._span_dir = span_dir

        self._mesh = mesh
        #: Counters of the last :meth:`project` call (S25); all zero before the first call.
        self.last_projection_diagnostics = ProjectionDiagnostics()
        #: ``{element_set_name: property}`` (the assembler's own map).  Fed to
        #: :func:`ring_section` so each wall's multi-cell flow sees its laminate's
        #: membrane shear stiffness ``S = G*t``.  When it is ``None``, or a ring's
        #: element set has no entry, every wall falls back to the uniform ``S = 1.0``
        #: and the cell-to-cell split is geometric-only; such a ring is marked
        #: non-physical and ``project()`` routes it to :meth:`_distribute` instead of
        #: claiming a physical split.
        self._element_properties = element_properties

        self._normal_dir = np.asarray(
            normal_direction if normal_direction is not None else [0.0, 1.0, 0.0],
            dtype=float,
        )
        self._normal_dir /= np.linalg.norm(self._normal_dir)

        # ``Tp`` points toward the measured leading edge (``Omega x r`` there), so the
        # key is only a cross-check: a configured sense that contradicts the measured
        # edge is refused below.  The chord-axis reference stays ``+x`` when it is absent.
        configured_tangential = (
            None if tangential_direction is None else np.asarray(tangential_direction, dtype=float)
        )
        self._tangential_dir = (
            configured_tangential.copy()
            if configured_tangential is not None
            else np.array([1.0, 0.0, 0.0])
        )
        self._tangential_dir /= np.linalg.norm(self._tangential_dir)

        # The frame ccblade's ``Np``/``Tp`` are *defined* in: the rotor plane.
        # ``distributedAeroLoads`` decomposes the section force as
        # ``cn = cl*cos(phi) + cd*sin(phi)`` with ``phi`` measured **from the rotor
        # plane**, so ``Np`` rides the rotor-axis normal and ``Tp`` the in-plane
        # tangential - one frame for the whole blade, not the twisting section's.
        # ``_load_frame`` orthonormalises the pair against the span and keeps the
        # blade-wide sense; the tangential sense is first the configured reference and
        # is replaced by the measured leading edge once the strip frames exist.  The
        # per-strip section frames built below stay
        # the datum for the aerodynamic centre and the pitching-moment axis, which
        # are genuine section quantities (issue #26).
        self._rotor_tangential_dir, self._rotor_normal_dir = self._load_frame(self._tangential_dir)

        # S40: the prebend part of CCBlade's cone angle at each station, in the (span, normal) plane of the
        # structure the projector is given.  The windIO prebend lies on ``+normal_direction`` (the mesh's +y), the shell's own sign; the
        # engine hands CCBlade the same value as ``precurve = +prebend`` in CCBlade's frame (``engine.py``).  Undeformed: the projector is built once on the
        # reference geometry, a deformed BEM only changes the integration lengths (T64).
        if prebend is _BLADE_PREBEND:
            try:
                station_prebend = blade_aero.prebend
            except AttributeError as exc:
                raise MissingPrebendError(
                    f"{type(blade_aero).__name__} has no 'prebend': the load frame would silently be the straight blade's. "
                    "Give the blade a per-station prebend, pass prebend=<array>, or declare a straight blade with prebend=None"
                ) from exc
        elif prebend is None:
            station_prebend = np.zeros(len(blade_aero.r))
        else:
            station_prebend = prebend
        self._strip_prebend_cone = ccblade_prebend_cone(
            blade_aero.r,
            station_prebend,
            blade_aero.hub_radius,
            blade_aero.tip_radius,
        )
        # What :meth:`integration_lengths` needs when the caller does not hand the path of the BEM it ran (T64): the reference prebend and
        # the reference hub / tip radii, the arrays the cone angle above was built on.
        self._reference_prebend = np.asarray(station_prebend, dtype=float).copy()
        self._reference_hub_radius = float(blade_aero.hub_radius)
        self._reference_tip_radius = float(blade_aero.tip_radius)

        coords = mesh.coords_array  # (N, 3)
        n_nodes = coords.shape[0]

        # Span coordinate for every mesh node (distance from hub centre
        # measured along the span direction)
        span_coords = coords @ span_dir  # projection

        # Ring-merging tolerance from the mesh's global span extent, never a
        # strip's (see RING_GAP_FRACTION).  The same value separates every strip's
        # physical rings.
        self._ring_gap_tolerance = RING_GAP_FRACTION * float(span_coords.max() - span_coords.min())

        # BEM station radial positions (measured from the hub centre).
        #
        # A single-blade shell mesh is referenced to the blade root (span
        # origin 0) while the BEM stations are hub-referenced; a rotor mesh is
        # hub-referenced like the stations.  Anchor the station grid on the
        # mesh's own span origin so both conventions line up: for a
        # blade-root mesh this is a shift by the hub radius, for a
        # hub-referenced mesh it is a no-op.  When the caller supplies
        # ``hub_radius`` explicitly it names that same datum.
        r_stations = np.asarray(blade_aero.r, dtype=float)
        mesh_span_min = float(span_coords.min())
        if hub_radius is None:
            r_stations = r_stations + (mesh_span_min - r_stations[0])
        else:
            r_stations = r_stations - float(hub_radius) + mesh_span_min

        # Build strip boundaries at midpoints between stations
        r_low, r_high = strip_edges(r_stations)

        # Snap assignment coordinates only: round-off on a strip edge must not
        # split a physical ring into open arcs.  Use the existing mesh-scaled
        # ring tolerance, leaving geometry, widths and nodes away from edges
        # unchanged.  An interior edge belongs to the higher half-open band.
        assignment_span = span_coords.copy()
        for edge in np.concatenate((r_low, r_high[-1:])):
            near_edge = np.abs(span_coords - edge) <= self._ring_gap_tolerance
            assignment_span[near_edge] = edge

        # Assign each node to a strip
        node_strip = np.full(n_nodes, -1, dtype=int)
        for k in range(len(r_stations)):
            mask = (assignment_span >= r_low[k]) & (assignment_span < r_high[k])
            node_strip[mask] = k
        # Handle nodes exactly at the tip boundary (including snapped nodes).
        node_strip[assignment_span == r_high[-1]] = len(r_stations) - 1

        # A physical ring whose span spread crosses a strip edge (the rings of an
        # unstructured skin mesh are not constant-span) goes whole to the strip of its
        # mean assignment span: a split ring is an open arc on each side, bounds no cell,
        # and sends both strips to the minimum-norm field (odd/tasks/gmsh-official-mesher.md
        # L-S14).  Rings already inside one strip keep their assignment.
        ring_labels = physical_ring_labels(mesh, span_coords, self._ring_gap_tolerance)
        assigned = node_strip >= 0
        for label in np.unique(ring_labels[assigned]):
            members = np.flatnonzero((ring_labels == label) & assigned)
            if np.unique(node_strip[members]).size < 2:
                continue
            mean_span = float(assignment_span[members].mean())
            k = int(np.searchsorted(r_low, mean_span, side="right")) - 1
            node_strip[members] = min(max(k, 0), len(r_stations) - 1)

        # Build strip objects
        self._strips: List[_Strip] = []
        self._n_nodes = n_nodes
        for k in range(len(r_stations)):
            idx = np.where(node_strip == k)[0]
            if len(idx) == 0:
                # Empty strip – create a placeholder
                self._strips.append(
                    _Strip(
                        node_indices=idx,
                        r_center=float(r_stations[k]),
                        dr=float(r_high[k] - r_low[k]),
                        centroid=np.zeros(3),
                        offsets=np.zeros((0, 3)),
                    )
                )
                continue
            strip_coords = coords[idx]
            centroid = strip_coords.mean(axis=0)
            self._strips.append(
                _Strip(
                    node_indices=idx,
                    r_center=float(r_stations[k]),
                    dr=float(r_high[k] - r_low[k]),
                    centroid=centroid,
                    offsets=strip_coords - centroid,
                )
            )

        # Group every strip's nodes into physical rings **once**, with the
        # mesh-scaled tolerance and the element topology (:func:`physical_ring_labels`).  ``project()`` hands these groups to
        # :func:`realise_section_load` so the strip's own (band-wide) extent can
        # never set a tolerance below its rings' prebend spread.
        self._strip_ring_groups: list[list[np.ndarray]] = []
        for strip in self._strips:
            if len(strip.node_indices) == 0:
                self._strip_ring_groups.append([])
                continue
            strip_span = (strip.centroid + strip.offsets) @ span_dir
            strip_labels = ring_labels[strip.node_indices]
            groups = [np.flatnonzero(strip_labels == label) for label in np.unique(strip_labels)]
            groups.sort(key=lambda g: float(strip_span[g].mean()))
            self._strip_ring_groups.append(groups)

        # Precompute each physical ring's multi-cell wall graph once, from the
        # mesh, so ``project()`` realises a strip's span moment through
        # :func:`multi_cell_shear_flow` instead of the minimum-norm field.  The
        # ring group holds **strip-local** offsets indices; :func:`ring_section`
        # wants **global** ``mesh.nodes`` indices, and its own cells index the ring
        # locally.  ``_RingSection.local_nodes`` keeps that local-vs-global mapping
        # explicit.  A ring that has fewer than three nodes, that bounds no closed
        # cell on this mesh (a degenerate/collinear outline, or a coupling mesh
        # stripped of its elements), or whose cells carry only a round-off-sized
        # area (see :func:`_cells_have_usable_area`) is recorded as ``None`` rather
        # than raising: :func:`realise_section_load` then skips that ring (and falls
        # back to :meth:`_distribute` only when no ring of the strip is usable).
        self._strip_ring_sections: list[list[_RingSection | None]] = []
        # Why each ``None`` section is None (parallel to ``_strip_ring_groups``; descriptive only).
        self._strip_ring_failures: list[list[str | None]] = []
        for k, strip in enumerate(self._strips):
            if len(strip.node_indices) == 0:
                self._strip_ring_sections.append([])
                self._strip_ring_failures.append([])
                continue
            sections: list[_RingSection | None] = []
            failures: list[str | None] = []
            for group in self._strip_ring_groups[k]:
                if len(group) < 3:
                    sections.append(None)
                    failures.append("fewer_than_3_nodes")
                    continue
                local = np.asarray(group, dtype=np.intp)
                try:
                    cells, adjacency, edge_length, edge_shear_stiffness = ring_section(
                        mesh,
                        strip.node_indices[local],
                        span_dir,
                        element_properties,
                        coords=coords,
                    )
                except ValueError as error:
                    sections.append(None)
                    failures.append(getattr(error, "cause", "no_closed_cell"))
                    continue
                if not _cells_have_usable_area(cells, strip.offsets[local], span_dir):
                    # A face with a round-off-sized area (a self-overlapping loop
                    # the projected, deformed wall graph can trace) makes the
                    # multi-cell solve ill-conditioned and its flows meaningless.  Such
                    # a ring is a failure to extract a usable section, not a section.
                    # Named by cause (S41): the ring is closed but its drawing in the
                    # section plane crosses itself, or the cell is a genuine sliver.
                    sections.append(None)
                    crossing = _drawing_has_crossing(
                        strip.offsets[local], edge_length.keys(), span_dir
                    )
                    failures.append("projection_crossing" if crossing else "sliver_cell")
                    continue
                failures.append(None)
                sections.append(
                    _RingSection(
                        cells,
                        adjacency,
                        edge_length,
                        edge_shear_stiffness,
                        local,
                        from_element_properties=element_properties is not None,
                    )
                )
            self._strip_ring_sections.append(sections)
            self._strip_ring_failures.append(failures)

        # The rings that carry the wall flow: every group of three or more nodes.  A
        # one- or two-node group (a stub the ring labelling leaves on an unstructured
        # mesh) defines no section and is not a ring; it takes only the residual
        # minimum-norm load.  A real ring that is unrealisable is skipped by the
        # projector (the strip keeps the wall flow on its other rings).
        self._strip_wall_flow_sections: list[list[_RingSection | None]] = [
            [s for g, s in zip(groups, sections, strict=True) if len(g) >= 3]
            for groups, sections in zip(
                self._strip_ring_groups, self._strip_ring_sections, strict=True
            )
        ]
        # (ring span z, construction failure or None) aligned with ``_strip_wall_flow_sections``:
        # names a skipped ring in the diagnostics.
        self._strip_wall_flow_ring_info: list[list[tuple[float, str | None]]] = []
        for k, strip in enumerate(self._strips):
            info: list[tuple[float, str | None]] = []
            if len(strip.node_indices) > 0:
                strip_span = (strip.centroid + strip.offsets) @ span_dir
                for group, failure in zip(
                    self._strip_ring_groups[k], self._strip_ring_failures[k], strict=True
                ):
                    if len(group) >= 3:
                        info.append((float(strip_span[group].mean()), failure))
            self._strip_wall_flow_ring_info.append(info)

        # ------------------------------------------------------------------
        # Per-strip load frames and AC-to-centroid offset vectors.
        #
        # The load *axis* is the section's own chord: the principal in-plane
        # direction of the strip's **station ring** (the physical-ring group
        # nearest ``strip.r_center``), not of the whole band.  A band holds
        # several physical rings of a tapered, twisted, prebent blade - on
        # this tree's IEA-15MW blade 12 of the 50 strips pick their LE and TE
        # on different rings (24%), so a band-wide chord is not any section's
        # chord.  Against the independent AeroDyn chord the band datum is off
        # by a median 1.517% / p90 5.538% (max 174.6% at the tip); the
        # station-ring datum by a median 0.648% / p90 1.736%.  The absolute
        # *sense* has no source in this tree, so it is taken from the caller's
        # configured directions.  That sense is resolved **once for the whole
        # blade**:
        # flipping each strip independently into a configured half-plane is
        # discontinuous wherever the twisting section rotates through the
        # reference direction, and the resulting 180 deg jump destroys
        # global force conservation - a uniform ``Np`` would no longer
        # integrate to ``sum_k Np_k L_k`` (the guard
        # ``tests/test_force_projection_load_frame.py`` pins that).  A single
        # global flip merely mirrors the whole load, which changes no
        # magnitude, and leaves every station's normal parallel to its
        # neighbours.
        #
        # BEM polars define Cm (and therefore Mp) about the aerodynamic
        # centre (AC, typically at c/4).  ForceProjector._distribute()
        # balances moments about the strip *centroid*, so the transfer is:
        #
        #   M_centroid = M_AC + (r_AC - r_centroid) x F_strip
        #              = M_AC - cross(ac_offset, F_strip)
        #
        # with ``ac_offset = r_centroid - r_AC``.  The moment arm term is
        # often larger than M_AC for typical wind-turbine blades and must
        # not be omitted; it is kept as the full 3-D vector so the applied
        # moment about the origin is reproduced exactly.
        # ------------------------------------------------------------------
        self._strip_chord_dirs: list[np.ndarray] = []
        self._strip_normal_dirs: list[np.ndarray] = []
        self._strip_ac_offsets: list[np.ndarray] = []
        #: Per strip, the handedness of ``_strip_chord_dirs``: ``+1.0`` when
        #: leading-to-trailing runs along ``_strip_chord_dirs[k]``, ``-1.0`` when it runs
        #: against it.  The polars' nose-up ``Mp`` rides ``-sign * span_dir``.  See the
        #: module docstring's "Pitching-moment sense" and ``project()``.
        self._strip_moment_axis_sign: list[float] = []

        # Pass 1: the per-strip chord axes, made continuous along the span
        # (the SVD leaves a +/- 180 deg ambiguity per strip).  The axis of
        # strip k is measured on its station-ring points, the same points the
        # AC datum below uses, so the frame and the datum share one section.
        raw_chords: list[np.ndarray | None] = []
        prev_chord: np.ndarray | None = None
        for k, strip in enumerate(self._strips):
            ring_pts = self._station_ring_points(k, strip, span_dir)
            chord_axis = self._points_chord_axis(ring_pts, span_dir)
            if chord_axis is not None and prev_chord is not None:
                if float(chord_axis @ prev_chord) < 0.0:
                    chord_axis = -chord_axis
            if chord_axis is not None:
                prev_chord = chord_axis
            raw_chords.append(chord_axis)

        # Resolve the load senses once from the configured directions.
        weight = np.array([strip.dr for strip in self._strips])
        chord_sum = np.zeros(3)
        normal_sum = np.zeros(3)
        for k, axis in enumerate(raw_chords):
            if axis is None:
                continue
            chord_sum += weight[k] * axis
            normal_sum += weight[k] * np.cross(axis, span_dir)
        chord_sign = 1.0 if float(chord_sum @ self._tangential_dir) >= 0.0 else -1.0
        normal_sign = 1.0 if float(normal_sum @ self._normal_dir) >= 0.0 else -1.0

        # Pass 2: identify the ends on the resolved axis (so the AC datum
        # shares the frame's orientation), build the frame and keep the arm.
        for k, strip in enumerate(self._strips):
            station = blade_aero.stations[k]
            axis = raw_chords[k]

            if axis is None:
                # Not enough nodes for PCA — fall back to the configured
                # sense, zero AC offset.
                c_hat, n_hat = self._load_frame(self._tangential_dir)
                self._strip_chord_dirs.append(c_hat)
                self._strip_normal_dirs.append(n_hat)
                self._strip_ac_offsets.append(np.zeros(3))
                # No section outline, hence no measured handedness to convert: keep
                # the pre-existing raw span axis rather than invent a flip.
                self._strip_moment_axis_sign.append(1.0)
                continue

            # The ends and the AC live on the strip's station ring, so the
            # chord the fraction is measured along is one physical section's
            # chord rather than a line between two different rings.  The arm
            # below still runs to the strip centroid, which is the point
            # ``_distribute`` balances moments about.
            ring_pts = self._station_ring_points(k, strip, span_dir)
            chord_hat = chord_sign * axis
            le_i, te_i = self._section_ends(ring_pts, chord_hat, span_dir)
            # The polars give Cm about the aerofoil chord ``chord_le_to_te`` (positive
            # nose-up).  ``_section_ends`` is sign-free and locates the leading edge;
            # comparing it with the HIGH end of the ring's projection on ``chord_hat``
            # reads the handedness of ``_strip_chord_dirs``.  ``le_at_hi`` means
            # leading-to-trailing runs AGAINST ``chord_hat``: the handedness is
            # recorded as ``-1`` (the measured case on every real station of this
            # blade; tools/diagnose_sign_chain.py).  The nose-up moment axis is
            # ``-sign * span_hat`` (see the module docstring and the ``M_ac`` line in
            # ``project``).
            le_at_hi = le_i == int(np.argmax(ring_pts @ chord_hat))
            self._strip_moment_axis_sign.append(-1.0 if le_at_hi else 1.0)
            normal_hat = normal_sign * np.cross(chord_hat, span_dir)
            n_norm = float(np.linalg.norm(normal_hat))
            if n_norm > 1e-12:
                normal_hat = normal_hat / n_norm
            else:
                normal_hat = self._normal_dir.copy()
            self._check_frame(chord_hat, normal_hat)
            self._strip_chord_dirs.append(chord_hat)
            self._strip_normal_dirs.append(normal_hat)

            ac_frac = station.airfoil.aerodynamic_center
            ac_point = ring_pts[le_i] + ac_frac * (ring_pts[te_i] - ring_pts[le_i])
            # Full 3-D vector from the aerodynamic centre to the strip
            # centroid.  Keeping the out-of-chord component (the span and
            # thickness offset) is required to reproduce the applied moment
            # about the origin; the chordwise part alone leaves a ~1 %
            # lever-arm error on the real blade.
            self._strip_ac_offsets.append(strip.centroid - ac_point)

        self._resolve_tangential_sense(configured_tangential)

    def _resolve_tangential_sense(self, configured: np.ndarray | None) -> None:
        """Point ``Tp`` toward the measured leading edge; refuse a contradicting key.

        With ``Omega = +omega * span x normal`` the blade velocity ``Omega x r`` at the
        leading edge is what ``Tp`` must follow for the power to be positive.  The
        leading-edge direction is ``-_strip_moment_axis_sign * _strip_chord_dirs``
        (the same measurement ``FSIParticipant._resolve_twist_sense`` uses), weighted
        by strip width.  A mesh without measurable sections keeps the configured or
        default reference.
        """
        leading_edge = np.zeros(3)
        for strip, chord, sign in zip(
            self._strips, self._strip_chord_dirs, self._strip_moment_axis_sign, strict=True
        ):
            leading_edge += strip.dr * -float(sign) * chord
        # The rotor-plane tangential is normal to both the span and the rotor normal;
        # the twisted sections tilt the mean leading edge out of that plane.
        for axis in (self._span_dir, self._normal_dir):
            leading_edge -= float(leading_edge @ axis) * axis
        norm = float(np.linalg.norm(leading_edge))
        if norm <= 1e-12:
            return
        leading_edge /= norm
        if configured is not None:
            cfg_in_plane = configured - float(configured @ self._span_dir) * self._span_dir
            if float(cfg_in_plane @ leading_edge) < 0.0:
                raise ValueError(
                    f"tangential_direction {configured.tolist()} points away from the measured "
                    f"leading edge {np.round(leading_edge, 3).tolist()}, which would reverse the "
                    "torque on the structure.  Drop the key (the projector derives the sense "
                    "from the mesh) or set it to the leading-edge side."
                )
        self._rotor_tangential_dir, self._rotor_normal_dir = self._load_frame(leading_edge)

    @staticmethod
    def _points_chord_axis(
        points: np.ndarray,
        span_dir: np.ndarray,
    ) -> np.ndarray | None:
        """Unit principal in-plane axis of a point set, or *None* if degenerate."""
        pts = np.asarray(points, dtype=float)
        if len(pts) < 2:
            return None
        off = pts - pts.mean(axis=0)
        off_plane = off - np.outer(off @ span_dir, span_dir)
        if np.linalg.norm(off_plane) < 1e-12:
            return None
        _, _, Vt = np.linalg.svd(off_plane, full_matrices=False)
        axis = Vt[0]
        norm = float(np.linalg.norm(axis))
        return axis / norm if norm > 1e-12 else None

    def _station_ring_points(
        self,
        k: int,
        strip: _Strip,
        span_dir: np.ndarray,
    ) -> np.ndarray:
        """The strip's station ring: the physical-ring group nearest ``r_center``.

        The aerodynamic centre is defined on a *station's section*, so it has to
        be read from one physical ring, not from the whole BEM band.  Of the
        groups in ``self._strip_ring_groups[k]`` pick the one whose mean span
        coordinate is nearest ``strip.r_center``, skipping any group with fewer
        than 3 nodes (a ring needs a plane outline for the chord axis and the
        blunt-end rule).  A strip with no such ring - an empty or a one-node
        strip - falls back to its whole node set, the pre-existing behaviour, so
        the caller keeps a defined datum.
        """
        ring_pts = strip.centroid + strip.offsets
        groups = self._strip_ring_groups[k]
        best: np.ndarray | None = None
        best_distance = np.inf
        for group in groups:
            if len(group) < 3:
                continue
            radius = float(np.mean(ring_pts[group] @ span_dir))
            distance = abs(radius - strip.r_center)
            if distance < best_distance:
                best_distance = distance
                best = group
        if best is None:
            return ring_pts
        return ring_pts[np.asarray(best, dtype=np.intp)]

    @staticmethod
    def _section_ends(
        strip_pts: np.ndarray,
        chord_dir: np.ndarray,
        span_dir: np.ndarray,
    ) -> tuple[int, int]:
        """Leading/trailing node indices from the section's own geometry.

        The blunt end (the larger in-plane spread inside the outer quarter
        of the chord) is the leading edge, the sharp end the trailing edge.
        Inferring the LE from ``min(chord_proj)`` would pick whichever end
        the unrelated reference axis happened to point away from; this rule
        is convention-free and sign-free.  Within 10 % the blunt/sharp split
        is ill-conditioned (e.g. a circular root section) and the
        ``+chord_dir`` end is kept - a symmetric section is where the two
        candidate AC placements are least distinguishable.
        """
        chord_proj = strip_pts @ chord_dir
        p_lo = float(chord_proj.min())
        p_hi = float(chord_proj.max())
        chord = p_hi - p_lo
        in_plane = np.cross(span_dir, chord_dir)
        in_plane_norm = float(np.linalg.norm(in_plane))
        le_at_hi = True
        if chord > 1e-12 and in_plane_norm > 1e-12:
            in_plane = in_plane / in_plane_norm
            slab = 0.25 * chord
            q_lo = strip_pts[chord_proj <= p_lo + slab] @ in_plane
            q_hi = strip_pts[chord_proj >= p_hi - slab] @ in_plane
            t_lo = float(q_lo.max() - q_lo.min()) if q_lo.size else 0.0
            t_hi = float(q_hi.max() - q_hi.min()) if q_hi.size else 0.0
            if t_lo > t_hi and (t_lo - t_hi) > 0.10 * max(t_lo, t_hi):
                le_at_hi = False
        i_hi = int(np.argmax(chord_proj))
        i_lo = int(np.argmin(chord_proj))
        return (i_hi, i_lo) if le_at_hi else (i_lo, i_hi)

    def _check_frame(self, chord_hat: np.ndarray, normal_hat: np.ndarray) -> None:
        """Validate a per-strip frame is orthonormal and in the section plane."""
        tol = 1e-9
        residuals = (
            ("load frame is not orthogonal", abs(float(normal_hat @ chord_hat))),
            ("chord_hat is not unit", abs(float(np.linalg.norm(chord_hat)) - 1.0)),
            ("normal_hat is not unit", abs(float(np.linalg.norm(normal_hat)) - 1.0)),
            ("chord_hat leaves the section plane", abs(float(chord_hat @ self._span_dir))),
            ("normal_hat leaves the section plane", abs(float(normal_hat @ self._span_dir))),
        )
        for message, residual in residuals:
            if residual >= tol:
                raise ValueError(f"{message}: residual {residual:.3e} >= {tol}")

    def _strip_load_normal(self, k: int, prebend_cone: np.ndarray | None = None) -> np.ndarray:
        """The direction ``Np`` rides on strip ``k``: the normal to the local undeformed tangent.

        ``t_k = cos(a_k) span + sin(a_k) n0`` with ``a_k`` the prebend part of CCBlade's cone angle, so
        ``n_k = cos(a_k) n0 - sin(a_k) span`` (unit, in the span/normal plane, sense of ``n0``).  Its component on the
        rotor axis is ``cos(precone + a_k)`` on a structure coned by ``precone``.  Without prebend ``n0`` itself.

        ``prebend_cone`` (``bem.deformed_load_direction``, :meth:`project`) replaces the reference ``a_k`` of the construction by the
        caller's per-strip angle; ``None`` is the reference angle, exactly the code before the argument existed.
        """
        a = float(self._strip_prebend_cone[k] if prebend_cone is None else prebend_cone[k])
        if a == 0.0:
            return self._rotor_normal_dir
        return np.cos(a) * self._rotor_normal_dir - np.sin(a) * self._span_dir

    def _strip_load_tangent(self, k: int, prebend_cone: np.ndarray | None = None) -> np.ndarray:
        """The axis ``Mp`` acts about on strip ``k`` when ``moment_axis_follows_load``: the tangent of the axis whose normal ``Np`` rides.

        ``t_k = cos(a_k) span + sin(a_k) n0`` with the SAME ``a_k`` as :meth:`_strip_load_normal` (so ``t_k . n_k = 0``): the coned span turned about the
        tangential axis by the prebend part of the cone.  Without prebend (or ``a_k = 0``) the coned ``span`` itself, the axis of the default.
        """
        a = float(self._strip_prebend_cone[k] if prebend_cone is None else prebend_cone[k])
        if a == 0.0:
            return self._span_dir
        return np.cos(a) * self._span_dir + np.sin(a) * self._rotor_normal_dir

    def _load_frame(self, chord_axis: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Fallback frame for a strip with no usable outline geometry.

        There is no section to follow, so the configured axis itself is
        used (projected into the plane normal to the span) and the
        configured normal direction sets its sense.
        """
        c = np.asarray(chord_axis, dtype=float)
        c = c - float(c @ self._span_dir) * self._span_dir
        if np.linalg.norm(c) < 1e-12:
            # Configured tangential axis parallel to the span: any in-plane
            # axis perpendicular to the configured normal will do.
            c = np.cross(self._span_dir, self._normal_dir)
        if np.linalg.norm(c) < 1e-12:
            helper = np.array([1.0, 0.0, 0.0])
            if abs(float(helper @ self._span_dir)) > 0.9:
                helper = np.array([0.0, 1.0, 0.0])
            c = np.cross(self._span_dir, helper)
        c = c / np.linalg.norm(c)

        n = np.cross(c, self._span_dir)
        n = n / np.linalg.norm(n)
        if float(n @ self._normal_dir) < 0.0:
            n = -n
        self._check_frame(c, n)
        return c, n

    # ------------------------------------------------------------------
    #  Public API
    # ------------------------------------------------------------------

    def project(
        self,
        bem_result: BEMResult,
        prebend_cone: np.ndarray | None = None,
        strip_lengths: np.ndarray | None = None,
        moment_axis_follows_load: bool = False,
    ) -> np.ndarray:
        """Map BEM loads onto mesh nodes.

        ``Np``/``Tp`` are applied on the **rotor-plane** frame
        (``_rotor_normal_dir``/``_rotor_tangential_dir``), the frame ccblade
        defines them in; the per-strip section frames are used for the
        aerodynamic-centre arm and the pitching-moment axis, never as the load
        axis (issue #26).

        Parameters
        ----------
        bem_result : BEMResult
            Output of :pymethod:`BEMSolver.compute`.
        prebend_cone : ndarray, shape (n_strips,), optional
            ``bem.deformed_load_direction`` (L5 T58): the prebend part of CCBlade's cone angle of the DEFORMED blade
            (:func:`ccblade_prebend_cone` on the deformed ``r`` / prebend the BEM was handed), per strip, in the shell's sign
            (positive toward ``n0``).  It REPLACES the reference ``a_k`` fixed at construction in :meth:`_strip_load_normal`, so
            ``Np`` rides the normal of the deformed axis; the precone stays in ``span`` / ``n0``.  Only the direction of ``Np``
            changes: strip membership, weights, the aerodynamic-centre arm (its couple follows the strip force) and the
            pitching-moment axis are the reference ones.  ``None`` (default) is the reference direction, bit for bit.
        strip_lengths : ndarray, shape (n_strips,), optional
            The length each station's ``Np`` / ``Tp`` / ``Mp`` is integrated over (:func:`ccblade_strip_lengths` on the ``r`` / prebend /
            sweep / ``Rhub`` / ``Rtip`` of the CCBlade that made ``bem_result``; the participant hands the reference or the deformed ones).
            ``None`` builds them from ``bem_result.r`` and the reference prebend (:meth:`integration_lengths`).
        moment_axis_follows_load : bool, optional
            ``bem.deformed_moment_axis`` (L5 T107): the pitching moment ``Mp`` acts about the tangent ``cos(a_k) span + sin(a_k) n0`` of the axis whose
            normal ``Np`` rides (:meth:`_strip_load_tangent`), with the same ``a_k`` as the normal: the reference one, or ``prebend_cone`` when given.
            ``False`` (default) is the constant coned span axis, bit for bit.  The aerodynamic-centre arm and the weights are unchanged.

        Returns
        -------
        forces : ndarray, shape (n_nodes, 3)
            Nodal force vectors in global coordinates.

        Raises
        ------
        ValueError
            ``prebend_cone`` or ``strip_lengths`` is given with a shape other than ``(n_strips,)``; ``moment_axis_follows_load`` is true and
            ``bem_result.Mp`` is ``None`` (the option would act on nothing: refused, not ignored).

        Notes
        -----
        The node grid, AC arm and moment axis stay on the reference stations the
        projector was built on; the per-strip integration length is the one CCBlade's
        own trapezoid uses (T64, :func:`ccblade_strip_lengths`): ``Np`` and ``Tp`` are forces per unit length ALONG THE BLADE
        (``ccblade.py`` ``distributedAeroLoads``) and ``bem.f90::thrustTorque`` integrates them over the path ``ds``, so
        ``sum_k Np_k L_k cos(cone_k)`` is CCBlade's ``T`` and ``sum_k Tp_k L_k z_az_k`` its ``Q``.  Until T64 the projector used the
        radial width ``dr`` of :func:`strip_edges` (the length of the unrolled axis, with mirrored half cells at both ends): 0.19 % short
        on the rigid IEA 15 MW blade and 0.7-0.9 % at 14 m of flap, partly hidden at the ends by the half cells (T63 Q3).  The
        pitching moment ``Mp`` is a per-unit-length moment of the same loading and takes the same length; its axis, sign and the
        aerodynamic-centre arm are unchanged, as are the directions of ``Np`` (:meth:`_strip_load_normal`) and ``Tp`` (the rotor tangent).
        A BEM run on a deformed, shortened span is integrated over its own path when the caller hands it (the participant does).
        """
        if moment_axis_follows_load and bem_result.Mp is None:
            raise ValueError(
                "bem.deformed_moment_axis: true needs the pitching moment, but the BEM result carries no Mp: the option would act on nothing"
            )
        forces = np.zeros((self._n_nodes, 3))
        length = self.integration_lengths(bem_result, strip_lengths)
        diagnostics = ProjectionDiagnostics()
        if prebend_cone is not None:
            prebend_cone = np.asarray(prebend_cone, dtype=float)
            if prebend_cone.shape != (len(self._strips),):
                raise ValueError(
                    f"prebend_cone shape {prebend_cone.shape} does not match the {len(self._strips)} strips of the projector"
                )

        for k, strip in enumerate(self._strips):
            n_k = len(strip.node_indices)
            if n_k == 0:
                diagnostics.empty_strips += 1
                continue

            # Total strip force in aero frame
            F_n = float(bem_result.Np[k]) * length[k]  # normal (N)
            F_t = float(bem_result.Tp[k]) * length[k]  # tangential (N)

            # Strip force on the rotor-plane frame the BEM pair is defined in:
            # ``Np`` along the rotor-axis normal, ``Tp`` along the in-plane
            # tangential.  Mounting the pair on the section's own axes - which are
            # this frame rotated by the local twist - would apply the physical
            # vector rotated by that twist (issue #26).  ``Np`` is normal to the strip's local undeformed
            # tangent (cone + prebend slope, CCBlade's convention: S40/D1), not to the blade's global span.
            F_strip = F_n * self._strip_load_normal(k, prebend_cone) + F_t * self._rotor_tangential_dir

            # Moment about strip centroid:
            #   M_centroid = M_AC + (r_AC - r_centroid) x F_strip
            #              = M_AC - cross(ac_offset, F_strip)
            # M_AC is the aerodynamic pitching moment from BEM polars (about
            # the aerodynamic centre).  The polars' Cm is positive nose-up about
            # ``n_hat x chord_le_to_te``; the raw span axis is only that chord axis
            # when leading-to-trailing runs along ``_strip_chord_dirs[k]``, so the
            # per-strip sign below carries the polars' sense onto this frame (see the
            # module docstring and ``_strip_moment_axis_sign``).  The geometric
            # transfer term accounts for the moment arm between the AC and the centroid
            # of the strip nodes and is always present regardless of Mp availability.
            # ``moment_axis_follows_load`` (T107): the axis is the tangent of the axis whose normal ``Np`` rides; default the constant coned span.
            moment_axis = self._strip_load_tangent(k, prebend_cone) if moment_axis_follows_load else self._span_dir
            M_ac = (
                float(bem_result.Mp[k])
                * length[k]
                * (-self._strip_moment_axis_sign[k] * moment_axis)
                if bem_result.Mp is not None
                else np.zeros(3)
            )
            M_strip = M_ac - np.cross(self._strip_ac_offsets[k], F_strip)

            # Distribute to nodes.  The precomputed per-ring wall graphs carry the
            # span moment as Bredt-Batho multi-cell wall flows, one tributary share of
            # the strip's torsion per physical ring; whatever force/transverse moment
            # is left goes through the unchanged minimum-norm solve.  ``ring_groups``
            # and ``ring_sections`` are the strip's own precomputed physical rings, so
            # the multi-cell branch never regroups with a strip-scaled tolerance.  A
            # strip whose rings could not be extracted - or that was built without
            # ``element_properties``, so its walls are only the uniform ``S = 1.0`` -
            # falls back to ``_distribute`` inside ``realise_section_load``; an
            # unrealisable ring of an otherwise usable strip is skipped there.
            n_named = len(diagnostics.skipped_ring_details)
            f_nodes = realise_section_load(
                strip,
                F_strip,
                M_strip,
                self._span_dir,
                ring_groups=self._strip_ring_groups[k],
                ring_sections=self._strip_wall_flow_sections[k],
                diagnostics=diagnostics,
                ring_info=self._strip_wall_flow_ring_info[k],
            )
            for ring in diagnostics.skipped_ring_details[n_named:]:
                ring.strip = k
            forces[strip.node_indices] = f_nodes

        self.last_projection_diagnostics = diagnostics
        if diagnostics.any():
            # The strip structure is fixed at construction, so a nonzero count repeats every
            # sub-iteration: WARNING when it first appears or changes, DEBUG while unchanged.
            counts = tuple(diagnostics.as_dict().values())
            level = (
                logging.DEBUG
                if counts == getattr(self, "_last_warned_counts", None)
                else logging.WARNING
            )
            self._last_warned_counts = counts
            skipped = diagnostics.skipped_ring_details
            logger.log(
                level,
                "BEM->shell projection strip diagnostics: empty_strips=%d distribute_fallbacks=%d "
                "skipped_rings=%d (rings, in %d of %d strips)%s; the loads are applied as before, but "
                "these strips did not take the full wall-flow path",
                diagnostics.empty_strips,
                diagnostics.distribute_fallbacks,
                diagnostics.skipped_rings,
                len({ring.strip for ring in skipped}),
                len(self._strips),
                (": " + "; ".join(f"strip {r.strip} z={r.z:.3f} {r.condition}" for r in skipped))
                if skipped
                else "",
            )
        return forces

    def integration_lengths(self, bem_result: BEMResult, strip_lengths: np.ndarray | None = None) -> np.ndarray:
        """Per-strip length (m) the BEM loads are integrated over: CCBlade's own trapezoid weights (T64).

        ``strip_lengths`` as handed by the caller (checked against the strip count), else :func:`ccblade_strip_lengths` on the
        stations of ``bem_result`` with the projector's reference prebend and hub / tip radii and no presweep.

        Raises
        ------
        ValueError
            ``bem_result.r`` does not carry one station per strip, or ``strip_lengths`` has a shape other than ``(n_strips,)``.
        """
        n = len(self._strips)
        if strip_lengths is not None:
            length = np.asarray(strip_lengths, dtype=float)
            if length.shape != (n,):
                raise ValueError(f"strip_lengths shape {length.shape} does not match the {n} strips of the projector")
            return length
        r = np.asarray(bem_result.r, dtype=float)
        if r.ndim != 1 or len(r) != n:
            raise ValueError(
                f"BEM result carries {r.size} stations but the projector has {n} strips; the loads cannot be paired with the strips"
            )
        return ccblade_strip_lengths(r, self._reference_prebend, None, self._reference_hub_radius, self._reference_tip_radius)

    def strip_widths(self, bem_result: BEMResult) -> np.ndarray:
        """Per-strip RADIAL widths (m) on the stations ``bem_result.r``: midpoints, mirrored half cells at both ends.

        The same rule (:func:`strip_edges`) that built the reference strip grid, applied
        to the stations the BEM was evaluated on.  On the reference stations this
        reproduces ``strip.dr``.  Since T64 this is NOT what :meth:`project` integrates over (that is
        :meth:`integration_lengths`, CCBlade's own path weights); it stays as the radial width of the strip band.

        Raises
        ------
        ValueError
            If ``bem_result.r`` does not carry one station per strip.
        """
        r = np.asarray(bem_result.r, dtype=float)
        if r.ndim != 1 or len(r) != len(self._strips):
            raise ValueError(
                f"BEM result carries {r.size} stations but the projector has "
                f"{len(self._strips)} strips; the loads cannot be paired with the strips"
            )
        r_low, r_high = strip_edges(r)
        return r_high - r_low

    def verify(self, bem_result: BEMResult, forces: np.ndarray, strip_lengths: np.ndarray | None = None) -> dict:
        """Check global force conservation across the discretised strips.

        The expected force is recomputed from the BEM loads and the *same*
        rotor-plane frame :meth:`project` uses,
        ``sum_k (Np_k * n_k + Tp_k * rotor_tangential) * dr_k`` (``n_k`` from
        :meth:`_strip_load_normal`: the rotor normal turned by the strip's prebend slope,
        the rotor normal itself on a blade without prebend), with the lengths ``dr_k``
        :meth:`project` integrates over (:meth:`integration_lengths`, ``strip_lengths`` as handed to ``project``).
        Because the frame is shared with :meth:`project`, ``force_error``
        measures only the fidelity of the per-strip nodal distribution (for
        example a dropped or clamped strip); it does **not** independently
        validate the load frame or the load sense - that is what
        ``tests/validation/bem/test_force_projection_load_frame.py`` does.

        Returns
        -------
        dict
            ``force_error`` – norm of residual (N).
            ``force_bem`` – expected total BEM force vector (N).
            ``force_mesh`` – actual summed mesh force vector (N).
        """
        # Discrete strip sum with the same per-strip frames as project().
        F_bem = np.zeros(3)
        dr = self.integration_lengths(bem_result, strip_lengths)
        for k, strip in enumerate(self._strips):
            if len(strip.node_indices) == 0:
                continue
            F_bem += (
                float(bem_result.Np[k]) * dr[k] * self._strip_load_normal(k)
                + float(bem_result.Tp[k]) * dr[k] * self._rotor_tangential_dir
            )

        F_mesh = forces.sum(axis=0)

        return {
            "force_error": float(np.linalg.norm(F_mesh - F_bem)),
            "force_bem": F_bem,
            "force_mesh": F_mesh,
        }

    # ------------------------------------------------------------------
    #  Internal
    # ------------------------------------------------------------------

    @staticmethod
    def _distribute(
        strip: _Strip,
        F_strip: np.ndarray,
        M_strip: np.ndarray,
    ) -> np.ndarray:
        """Minimum-norm nodal forces preserving total force and moment.

        Solves::

            min  Σ |f_j|²
            s.t. Σ f_j          = F_strip        (3 eqs)
                 Σ d_j × f_j   = M_strip        (3 eqs)

        via the pseudoinverse  f = Aᵀ (A Aᵀ)⁻¹ b.

        **Single-node strips:** when *n* == 1 there is no moment arm, so
        ``M_strip`` cannot be represented as a force couple.  Only
        ``F_strip`` is applied; if ``M_strip`` is non-negligible a
        ``WARNING`` is emitted advising to refine the mesh so that each
        BEM strip spans at least two coupling nodes.
        """
        n = len(strip.node_indices)
        if n == 1:
            # A single node has no moment arm — the aerodynamic pitching moment
            # M_strip cannot be represented as a force couple.  Apply F_strip
            # and warn once so that this situation is not silently ignored.
            m_mag = float(np.linalg.norm(M_strip))
            if m_mag > 1e-10:
                logger.warning(
                    "Strip with a single mesh node: aerodynamic pitching moment "
                    "‖M_strip‖ = %.3e N·m cannot be distributed and is dropped. "
                    "Refine the mesh so each BEM strip contains ≥ 2 nodes.",
                    m_mag,
                )
            return F_strip.reshape(1, 3)

        # Build constraint matrix A  (6 × 3n)
        A = np.zeros((6, 3 * n))
        for j in range(n):
            c = 3 * j
            # Force balance rows
            A[0, c] = 1.0
            A[1, c + 1] = 1.0
            A[2, c + 2] = 1.0
            # Moment balance rows:  d × f
            dx, dy, dz = strip.offsets[j]
            #  (d × f)_x =  dy * fz - dz * fy
            A[3, c + 1] += -dz
            A[3, c + 2] += dy
            #  (d × f)_y =  dz * fx - dx * fz
            A[4, c] += dz
            A[4, c + 2] += -dx
            #  (d × f)_z =  dx * fy - dy * fx
            A[5, c] += -dy
            A[5, c + 1] += dx

        b = np.concatenate([F_strip, M_strip])

        # Minimum-norm solution: f = Aᵀ (A Aᵀ)⁻¹ b
        AAT = A @ A.T
        # scipy's stubs type the return as optional although it never is for valid input;
        # narrow it explicitly instead of unpacking a possibly-None tuple.
        solution = lstsq(AAT, b)
        if solution is None:  # pragma: no cover - the stub's optional, not a real branch
            raise RuntimeError("scipy.linalg.lstsq returned no solution")
        lam = solution[0]
        f_flat = A.T @ lam

        return f_flat.reshape(n, 3)


def realise_section_load(
    strip: _Strip,
    F_strip: np.ndarray,
    M_strip: np.ndarray,
    span_dir,
    ring_groups: list[np.ndarray] | None = None,
    ring_sections: list[_RingSection | None] | None = None,
    diagnostics: ProjectionDiagnostics | None = None,
    ring_info: list[tuple[float, str | None]] | None = None,
) -> np.ndarray:
    """Realise a strip load with its span moment carried by a wall shear flow.

    A closed thin-walled section under a torque ``M`` about its span axis carries the
    Bredt wall shear flow ``q = M / (2A)`` along its wall mid-line.  The constrained
    minimum-norm solve :meth:`ForceProjector._distribute` instead spreads a pure span moment
    as the circle-tangential field ``f_j = omega x d_j``, which is not a Saint-Venant wall
    traction.  This function realises the span component of ``M_strip`` as wall flows and
    hands whatever is left to :meth:`ForceProjector._distribute`.

    There are two wall-flow modes, selected by ``ring_sections``:

    * **Multi-cell (production):** when ``ring_sections`` is given, every physical ring of
      the strip is realised with the Bredt-Batho **multi-cell** flow of its own wall graph
      (:func:`multi_cell_shear_flow`), so an internal web shared by two cells carries
      ``q_i - q_j``.  This is what :meth:`ForceProjector.project` passes.
    * **Single-cell (direct callers):** when ``ring_sections`` is ``None``, the pre-existing
      single-ring :func:`contour_report` / Bredt ``q = torsion / (2 * area)`` route below is
      used unchanged - byte-for-byte.  This is what the thin-walled-tube test
      (``tests/validation/parity/test_thin_walled_tube_moment_realization.py``) calls
      directly, and it is all a caller without a mesh can get.

    Steps, in order:

    1. **Split the moment.**  ``span_hat = span_dir / ||span_dir||``;
       ``torsion = M_strip . span_hat`` is the part the wall flow can carry, and
       ``transverse = M_strip - torsion * span_hat`` is left to the fallback.
    2. **Skip an unextractable or non-physical ring.**  In the multi-cell mode,
       ``ring_sections`` holds one entry per ring of the strip that has three or more nodes,
       in the strip's own ring order.  A ring is only realisable when it carries **real**
       wall stiffnesses (``_RingSection.from_element_properties``), bounds **at least one**
       closed cell, and every wall's ``edge_shear_stiffness`` is strictly positive.  A ring
       that fails any of those - an entry is ``None`` because :func:`ring_section` found no
       closed cell for it (a collinear/degenerate outline, or a coupling mesh stripped of its
       elements), or because a cell's shoelace area is a round-off residual rather than a wall
       cell (:func:`_cells_have_usable_area`), or the projector was built without
       ``element_properties`` so every wall is the uniform, geometric-only ``S = 1.0`` - is
       **skipped**: the span moment is realised on the remaining rings and the skipped
       ring's nodes carry only their share of the minimum-norm residual.  Only a strip with
       **no** realisable ring falls back to :meth:`ForceProjector._distribute`; a
       geometric-only ring is never given a physical split.
    3. **Tributary per-ring flow.**  Otherwise the strip's torsion is split over its realisable
       rings by their **tributary span weight**: sort the rings by their own mean span position
       ``t_0 < ... < t_{n-1}`` inside the strip and give ring ``i`` the trapezoidal
       length ``w_0 = (t_1 - t_0)/2``, ``w_i = (t_{i+1} - t_{i-1})/2``,
       ``w_{n-1} = (t_{n-1} - t_{n-2})/2``, normalised by ``sum w`` (weights renormalised over the realisable rings; a single ring takes
       all of ``torsion``; see :func:`_ring_tributary_weights`).  The trapezoid is the
       right quadrature here because the BEM ``Mp`` is a **per-unit-span** moment: a strip
       is one BEM band wider than one physical ring, so the band's moment per metre has to
       be integrated over each ring's own share of the span - an equal share would put the
       same moment on a short root ring and a long tip ring.  Each ring is then solved with
       :func:`multi_cell_shear_flow` on its own cells, adjacency, edge lengths and per-wall
       shear stiffness ``S = G*t``.
    4. **Per-cell walk.**  For every cell and every wall ``(a, b)`` of its boundary, in the
       cell's own (already ``+span``-CCW-normalised) traversal order, the load
       ``0.5 * q_cell * ell * tangent_hat`` is added to **both** endpoints.  A wall shared by
       cells ``i`` and ``j`` is traversed in opposite directions by the two cells, so it
       automatically receives ``q_i - q_j`` - this is exactly the wall flow the multi-cell
       system imposes, and it is why the per-cell walk is the right realisation and no
       shared-wall special case is needed.  Summing the cell moments, the realised span
       moment is ``sum_i 2 A_i q_i = torsion`` by the solver's own torque equilibrium.
    5. **Residual.**  The realised nodal moment ``M_shear = sum_j cross(offset_j, f_j)`` is
       read back about the strip centroid and the leftover force/moment
       ``F_strip - sum_j f_j`` and ``M_strip - M_shear`` are routed through
       :meth:`ForceProjector._distribute`.  The shear flow already delivers the span moment,
       so this keeps force and moment conservation exact (to the pseudoinverse) regardless
       of round-off in the shear-flow algebra.  The residual step and the signed span-moment
       guard below apply to the multi-cell mode as well: the realised span moment must still
       match the requested ``torsion`` or the call raises.

    In the single-cell mode the nodes are grouped as before: ``ring_groups`` (int index
    arrays into the strip's own ``offsets``) when given, otherwise :func:`rings_in_band`
    with ``1e-4 * (strip span extent)`` - which **assumes the strip is a single ring**, as it
    is for a tube cross-section.  A strip can hold several physical rings because the mesh's
    BEM band is wider than one ring; on a prebent blade one ring spreads over ~1e-3 m of span
    while stations are ~0.44 m apart, and a strip's own extent sets a tolerance below that
    spread, shearing the ring into arcs.  The single-cell mode is gated to **exactly one
    usable** group (the group is ordered and validated with :func:`contour_report`); anything
    else falls back to :meth:`ForceProjector._distribute`.

    Before adding the residual, the delivered span moment is checked against the requested one
    (when ``torsion != 0``).  The check is the **signed** difference
    ``abs(span_hat @ M_shear - torsion)``: a difference of magnitudes would accept an
    orientation bug that flips the delivered moment, and on the tube the signed difference is
    pure round-off because the flow's moment ``2 q A`` and the area ``A`` come from the same
    ordered polygon.  ``1e-9`` relative is therefore generous for the tube and hard for a sign
    or orientation error, which fails loudly instead of being absorbed by the residual.

    Pure over ``strip``: the ``_Strip`` and its arrays are read-only here.

    ``diagnostics`` is an optional collector (:class:`ProjectionDiagnostics`): a fallback to
    :meth:`ForceProjector._distribute` increments ``distribute_fallbacks`` and a skipped
    unrealisable ring ``skipped_rings``.  It is write-only; the returned forces do not depend
    on it.  ``ring_info`` (optional, one ``(ring span z, construction failure)`` per entry of
    ``ring_sections``) only names a skipped ring in ``diagnostics.skipped_ring_details``.

    Raises
    ------
    ValueError
        If ``span_dir`` is zero-length, or the wall flow's realised span moment disagrees with
        the requested one by more than 1e-9 relative.
    """
    span_hat = np.asarray(span_dir, dtype=float).reshape(3)
    span_norm = float(np.linalg.norm(span_hat))
    if span_norm == 0.0:
        raise ValueError("span_dir must be non-zero")
    span_hat = span_hat / span_norm

    M_strip = np.asarray(M_strip, dtype=float)
    F_strip = np.asarray(F_strip, dtype=float)
    torsion = float(M_strip @ span_hat)

    if ring_sections is not None:
        return _realise_multi_cell_section_load(
            strip, F_strip, M_strip, span_hat, torsion, list(ring_sections), diagnostics, ring_info
        )

    if ring_groups is None:
        # Fallback for direct callers: the strip's own extent.  This assumes the strip is
        # one physical ring (true for a tube cross-section).  ``project()`` never takes this
        # path - it always passes the mesh-scaled groups precomputed in __init__.
        points = strip.centroid + strip.offsets
        span_coords = points @ span_hat
        if span_coords.size:
            span_extent = float(span_coords.max() - span_coords.min())
        else:
            span_extent = 0.0
        ring_groups = rings_in_band(span_coords, RING_GAP_FRACTION * span_extent)

    groups = [np.asarray(g, dtype=np.intp).ravel() for g in ring_groups if len(g) > 0]
    if len(groups) != 1:
        # Several physical rings in one BEM band.  The multi-cell realisation needs each
        # ring's own wall graph, and only ``ring_sections`` carries it; without it there is
        # no per-ring system to solve, so fall back rather than ship an unvalidated
        # single-cell flow on one arbitrary ring.
        if diagnostics is not None:
            diagnostics.distribute_fallbacks += 1
        return ForceProjector._distribute(strip, F_strip, M_strip)

    group = groups[0]
    report = contour_report(strip.centroid + strip.offsets[group], span_hat)
    if not report.usable:
        if diagnostics is not None:
            diagnostics.distribute_fallbacks += 1
        return ForceProjector._distribute(strip, F_strip, M_strip)

    n = len(strip.node_indices)
    f_shear = np.zeros((n, 3))
    ordered = strip.centroid + strip.offsets[group][report.order]
    local = group[report.order]
    q = torsion / (2.0 * report.area)
    m = len(local)
    for k in range(m):
        i = int(local[k])
        j = int(local[(k + 1) % m])
        edge = ordered[(k + 1) % m] - ordered[k]
        ell = float(np.linalg.norm(edge))
        if ell == 0.0:  # unusable rings are already excluded; keep the guard local
            continue
        half = 0.5 * (q * ell) * (edge / ell)
        f_shear[i] = f_shear[i] + half
        f_shear[j] = f_shear[j] + half

    M_shear = np.cross(strip.offsets, f_shear).sum(axis=0)
    if torsion != 0.0:
        delivered = float(M_shear @ span_hat)
        if abs(delivered - torsion) > 1e-9 * abs(torsion):
            raise ValueError(
                "wall shear flow realised a span moment of "
                f"{delivered:.6e} N.m but {torsion:.6e} N.m was requested: the ring order or "
                "the span axis is wrong (this is not round-off)"
            )

    residual_force = F_strip - f_shear.sum(axis=0)
    residual_moment = M_strip - M_shear
    return f_shear + ForceProjector._distribute(strip, residual_force, residual_moment)


def _ring_section_is_realisable(section: _RingSection) -> bool:
    """Can this ring's multi-cell system be solved on **real** wall stiffnesses?

    Three conditions, all required: the ring was built from ``element_properties``
    (:func:`ring_section` returns a uniform, geometric-only ``S = 1.0`` without them, so
    a no-properties projector must not claim a physical split), it bounds at least one
    closed cell, and every wall's ``S = G*t`` is strictly positive (a zero-stiffness wall
    makes the compliance singular).  A ring that fails is skipped by
    :func:`_realise_multi_cell_section_load`; a strip with no realisable ring goes to
    :meth:`ForceProjector._distribute`.
    """
    return _ring_section_condition(section) is None


def _ring_section_condition(section: _RingSection) -> str | None:
    """``None`` when the ring passes the :func:`_ring_section_is_realisable` gate, else the failing condition."""
    if not section.from_element_properties:
        return "no_element_properties"
    if not section.cells:
        return "no_cells"
    if not all(float(value) > 0.0 for value in section.edge_shear_stiffness.values()):
        return "nonpositive_wall_stiffness"
    return None


def _ring_tributary_weights(positions: np.ndarray) -> np.ndarray:
    """Normalised trapezoidal tributary weights of rings at span ``positions``.

    A strip is one BEM band wider than one physical ring and the BEM ``Mp`` is a
    **per-unit-span** moment, so each ring carries the moment integrated over its own
    share of the span.  The shares are the composite trapezoid lengths of the rings' own
    span positions - ``w_0 = (t_1 - t_0)/2``, ``w_i = (t_{i+1} - t_{i-1})/2``,
    ``w_{n-1} = (t_{n-1} - t_{n-2})/2`` - normalised so they sum to one.  A single ring
    takes all of the torsion.  If the positions are coincident (a degenerate grouping)
    the weights fall back to an equal share so the row stays solvable rather than
    dividing by zero.
    """
    values = np.asarray(positions, dtype=float).ravel()
    count = values.size
    if count == 0:
        return np.zeros(0)
    if count == 1:
        return np.ones(1)
    order = np.argsort(values, kind="stable")
    sorted_values = values[order]
    sorted_weights = np.empty(count, dtype=float)
    sorted_weights[0] = 0.5 * (sorted_values[1] - sorted_values[0])
    sorted_weights[-1] = 0.5 * (sorted_values[-1] - sorted_values[-2])
    sorted_weights[1:-1] = 0.5 * (sorted_values[2:] - sorted_values[:-2])
    total = float(sorted_weights.sum())
    if total > 0.0:
        sorted_weights = sorted_weights / total
    else:
        sorted_weights = np.full(count, 1.0 / count)
    weights = np.empty(count, dtype=float)
    weights[order] = sorted_weights
    return weights


def _realise_multi_cell_section_load(
    strip: _Strip,
    F_strip: np.ndarray,
    M_strip: np.ndarray,
    span_hat: np.ndarray,
    torsion: float,
    ring_sections: list[_RingSection | None],
    diagnostics: ProjectionDiagnostics | None = None,
    ring_info: list[tuple[float, str | None]] | None = None,
) -> np.ndarray:
    """Multi-cell branch of :func:`realise_section_load`; see its docstring for the design.

    ``ring_sections`` is one entry per non-empty physical-ring group of the strip.  A
    ring is only realisable when it was built from ``element_properties`` (real wall
    stiffnesses), bounds at least one cell, and every wall stiffness is positive; a
    ``None`` entry, a no-cell ring or a non-positive wall fails the gate
    (:func:`_ring_section_is_realisable`) and that ring alone is skipped.  The torsion is
    split over the **realisable** rings by their tributary span weight
    (:func:`_ring_tributary_weights`, renormalised over them), ``multi_cell_shear_flow``
    solves each ring's cells, and the per-cell wall walk below (no shared-wall special case:
    the two cells traverse a shared wall in opposite directions, so it collects ``q_i - q_j``
    by construction) realises the field.
    """
    # An unrealisable ring is skipped, not fatal: the torsion is spread over the realisable
    # rings (tributary weights renormalised over them below) and the skipped ring's nodes
    # take only their share of the minimum-norm residual.
    sections = [
        section
        for section in ring_sections
        if section is not None and _ring_section_is_realisable(section)
    ]
    if not sections:
        if diagnostics is not None:
            diagnostics.distribute_fallbacks += 1
        return ForceProjector._distribute(strip, F_strip, M_strip)
    if diagnostics is not None:
        diagnostics.skipped_rings += len(ring_sections) - len(sections)
        for index, section in enumerate(ring_sections):
            if section is not None and _ring_section_is_realisable(section):
                continue
            z, failure = ring_info[index] if ring_info is not None else (float("nan"), None)
            if section is not None:
                z = float(
                    (strip.centroid + strip.offsets[section.local_nodes]).mean(axis=0) @ span_hat
                )
                condition = _ring_section_condition(section)
            else:
                condition = failure or "no_section"
            diagnostics.skipped_ring_details.append(SkippedRing(-1, z, condition or "no_section"))

    n = len(strip.node_indices)
    f_shear = np.zeros((n, 3))
    # Tributary weight from each ring's own mean span position inside the strip.
    positions = np.array(
        [
            float((strip.centroid + strip.offsets[section.local_nodes]).mean(axis=0) @ span_hat)
            for section in sections
        ]
    )
    weights = _ring_tributary_weights(positions)
    for section, weight in zip(sections, weights, strict=True):
        ring_torsion = torsion * float(weight)
        flows, _theta_rate = multi_cell_shear_flow(
            section.cells,
            section.adjacency,
            section.edge_length,
            section.edge_shear_stiffness,
            ring_torsion,
        )
        _accumulate_wall_flow_forces(
            f_shear, strip.offsets, section.local_nodes, section.cells, flows
        )

    M_shear = np.cross(strip.offsets, f_shear).sum(axis=0)
    if torsion != 0.0:
        delivered = float(M_shear @ span_hat)
        if abs(delivered - torsion) > 1e-9 * abs(torsion):
            raise ValueError(
                "multi-cell wall shear flows realised a span moment of "
                f"{delivered:.6e} N.m but {torsion:.6e} N.m was requested: the cell "
                "order or the span axis is wrong (this is not round-off)"
            )

    residual_force = F_strip - f_shear.sum(axis=0)
    residual_moment = M_strip - M_shear
    return f_shear + ForceProjector._distribute(strip, residual_force, residual_moment)


def _accumulate_wall_flow_forces(
    forces: np.ndarray,
    offsets: np.ndarray,
    local_nodes: np.ndarray,
    cells: list[SectionCell],
    flows: list[float],
) -> None:
    """Add the nodal forces of the per-cell wall shear flows to ``forces`` in place.

    Each cell's flow ``q`` acts along every wall of its boundary walk as the force
    ``q * edge`` (``edge`` = end minus start offset), half to each end node.  A wall
    shared by two cells is walked in opposite directions by them, so it collects
    ``q_i - q_j`` by construction.  ``local_nodes`` maps the ring-local indices of
    ``cells`` to rows of ``forces`` / ``offsets``.
    """
    for cell, flow in zip(cells, flows, strict=True):
        for a, b in cell.edges:
            ia = int(local_nodes[int(a)])
            ib = int(local_nodes[int(b)])
            edge = offsets[ib] - offsets[ia]
            ell = float(np.linalg.norm(edge))
            if ell == 0.0:
                continue
            half = 0.5 * (flow * ell) * (edge / ell)
            forces[ia] = forces[ia] + half
            forces[ib] = forces[ib] + half


def section_torque_wall_forces(
    mesh: MeshModel,
    ring_nodes,
    span_dir,
    element_properties: dict | None,
    torque: float,
    coords: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Nodal forces that load one ring with a pure torque as its Saint-Venant wall shear flow.

    The torque ``torque`` [N.m] about ``span_dir`` is split over the ring's cells by
    :func:`multi_cell_shear_flow` on the walls' real membrane stiffness ``S = G t`` and
    realised wall by wall exactly as :func:`realise_section_load` does (same walk,
    :func:`_accumulate_wall_flow_forces`).  Unlike a force couple ``~ t x r`` or ``~ x_off`` this
    is the field a closed thin-walled section carries under torsion, so it excites no section
    distortion; it is the right end load of a torsion test (S-1 GJ, S-7).

    Returns ``(ring_nodes, forces)``: the node indices as an ``intp`` array and the ``(n, 3)``
    force on each, self-equilibrated (zero net force; every force lies in the section plane).

    Raises ``ValueError`` when ``element_properties`` is missing or empty, when the wall
    stiffnesses are the geometric-only ``S = 1.0`` fallback of :func:`ring_section` or are not
    all positive, when the ring bounds no cell, or when the delivered span torque differs from
    ``torque`` by more than 1e-9 relative.
    """
    ring = np.asarray(ring_nodes, dtype=np.intp).ravel()
    if not element_properties:
        raise ValueError(
            "section_torque_wall_forces needs element_properties: without them the wall "
            "stiffness is the geometric-only S = 1.0 fallback and the flow split is not physical"
        )
    span_hat = np.asarray(span_dir, dtype=float).ravel()
    span_hat = span_hat / np.linalg.norm(span_hat)
    if coords is None:
        coords = mesh.coords_array
    cells, adjacency, edge_length, stiffness = ring_section(
        mesh, ring, span_hat, element_properties, coords
    )
    values = np.array(list(stiffness.values()), dtype=float)
    if not np.all(values > 0.0) or np.all(values == 1.0):
        raise ValueError(
            "section_torque_wall_forces: the wall stiffness is not positive membrane shear "
            "stiffness G*t (geometric-only fallback S = 1.0 or a zero-stiffness wall)"
        )
    flows, _theta_rate = multi_cell_shear_flow(cells, adjacency, edge_length, stiffness, torque)
    offsets = coords[ring] - coords[ring].mean(axis=0)
    forces = np.zeros((ring.size, 3))
    _accumulate_wall_flow_forces(forces, offsets, np.arange(ring.size), cells, flows)
    delivered = float(np.cross(offsets, forces).sum(axis=0) @ span_hat)
    if torque != 0.0 and abs(delivered - torque) > 1e-9 * abs(torque):
        raise ValueError(
            f"wall shear flows realised a span moment of {delivered:.6e} N.m but "
            f"{torque:.6e} N.m was requested: the cell order or the span axis is wrong"
        )
    return ring, forces


def _membrane_shear_stiffness(property_object) -> float | None:
    """Integrated membrane shear stiffness ``A66`` [N/m] of a shell property.

    The shell Voigt layout is ``[sigma_xx, sigma_yy, tau_xy]``, so index ``(2, 2)``
    of the merged membrane stiffness ``Cm = C * h`` is the wall's in-plane shear
    stiffness ``A66`` in N/m.  The property objects this tree produces are the
    Rust ``_aeroelast.Laminate`` (which exposes the classical-lamination A matrix
    as ``a_matrix()``) and the isotropic / composite dicts the assembler accepts
    (``{"type": "isotropic", ...}`` or a flat ``"cm"`` A matrix); a Python
    property exposing ``Cm()`` -- the historical element API the stress-recovery
    docstring names -- is accepted as well.  Returns ``None`` when the property is
    absent or unrecognised, so the caller can fall back to a uniform stiffness.
    """
    if property_object is None:
        return None
    cm = None
    material = getattr(property_object, "material", None)
    if material is not None and hasattr(material, "E") and hasattr(material, "nu"):
        # Python ShellProperty(IsotropicMaterial): A66 = G * t, as for the isotropic dict.
        return material.E / (2.0 * (1.0 + material.nu)) * float(property_object.thickness)
    cm_method = getattr(property_object, "Cm", None)
    if callable(cm_method):
        cm = np.asarray(cm_method(), dtype=float)
    elif hasattr(property_object, "a_matrix"):
        cm = np.asarray(property_object.a_matrix(), dtype=float)
    elif isinstance(property_object, dict):
        if "cm" in property_object:
            cm = np.asarray(property_object["cm"], dtype=float).reshape(3, 3)
        elif property_object.get("type") == "isotropic":
            # Plane-stress shear modulus G = E / (2 (1 + nu)); A66 = G * t.  The
            # shear correction factor is for transverse shear, not the membrane A66.
            e = float(property_object["e"])
            nu = float(property_object["nu"])
            thickness = float(property_object["thickness"])
            return e / (2.0 * (1.0 + nu)) * thickness
    if cm is None or cm.shape != (3, 3):
        return None
    return float(cm[2, 2])


def _element_property_by_id(mesh: MeshModel, element_properties: dict | None) -> dict[int, object]:
    """Map element id to its property, mirroring ``_to_rust_mesh``'s set convention.

    ``element_properties`` is the ``{element_set_name: property}`` mapping returned
    by ``Blade.get_element_properties()`` (a Rust ``Laminate`` or an isotropic /
    composite dict).  An element's property is reached through the very membership
    the assembler uses -- ``mesh.element_sets[set_name].elements`` -- rather than a
    second, element-id-keyed convention.  When two sets claim the same element the
    first set in ``element_properties`` order wins, deterministically.
    """
    mapping: dict[int, object] = {}
    if not element_properties:
        return mapping
    for set_name, prop in element_properties.items():
        element_set = mesh.element_sets.get(set_name)
        if element_set is None:
            continue
        for element in element_set.elements:
            mapping.setdefault(int(element.id), prop)
    return mapping


class RingSectionError(ValueError):
    """A ring whose wall graph bounds no usable cell; ``cause`` names why (S41).

    ``no_closed_cell``: the in-plane edges bound no face.  ``projection_crossing``: the ring is closed but two of its wall edges
    cross in the section plane, so the planar face tracing of :func:`section_cells` has no consistent embedding and returns
    no cell, or one of round-off area, depending on the order the nodes are listed in; the cause is read from the geometry
    (:func:`_drawing_has_crossing`), never from that tracing.
    """

    def __init__(self, message: str, cause: str = "no_closed_cell"):
        super().__init__(message)
        self.cause = cause


def ring_section(
    mesh: MeshModel,
    ring_nodes,
    span_dir,
    element_properties: dict | None = None,
    coords: np.ndarray | None = None,
) -> tuple[list[SectionCell], dict, dict, dict]:
    """Cells, adjacency, edge lengths and edge shear stiffness of one physical ring.

    A closed thin-walled section's torsional flow depends on the wall graph of the
    section -- its outer skin plus any internal webs -- and on each wall's membrane
    shear stiffness.  This function recovers both from the finite-element mesh for
    **one physical ring** (a strip's ring group, or any constant-span node set).

    Parameters
    ----------
    mesh : MeshModel
        The shell mesh.
    ring_nodes : array-like of int
        Global node indices of one physical ring: positional indices into
        ``mesh.nodes`` / ``mesh.coords_array`` (the same indices
        ``MeshModel.node_id_to_index`` yields), not node ids.
    span_dir : array-like
        Unit span axis; the section plane is normal to it.
    element_properties : dict or None
        ``{element_set_name: property}`` as returned by
        ``Blade.get_element_properties()``.  The property is read through the
        ``mesh.element_sets[set_name].elements`` membership the assembler itself
        uses (see :func:`_element_property_by_id`).  When it is ``None``, or an
        element's set has no entry, every wall falls back to a **uniform
        ``S = 1.0`` N/m** and the returned split is **geometric only**; the caller
        can therefore tell the two cases apart by inspecting the stiffness values.
    coords : ndarray or None
        Optional pre-materialized ``(N, 3)`` coordinate array for ``mesh``.  When
        ``None`` the mesh's ``coords_array`` property is read here, which rebuilds
        an ``(N, 3)`` array from the per-node objects on **every** access.  A caller
        that invokes this function once per ring (e.g. ``ForceProjector.__init__``)
        should read ``mesh.coords_array`` once and pass it in: the property cost is
        then bounded by a constant per build instead of one access per ring.

    The wall graph
    --------------
    For every mesh element the in-plane edges are the pairs of its nodes that
    **both** belong to ``ring_nodes``.  A shell element spans two rings, so exactly
    its chordwise edges lie in one ring (a quad ``[A_a, A_b, B_b, B_a]`` has the
    chordwise edges ``(A_a, A_b)`` and ``(B_b, B_a)``); its spanwise edges and
    diagonals do not.  Edges are enumerated along the element's node cycle, never
    across it, so a quad's ``(n0, n2)`` / ``(n1, n3)`` diagonals cannot arise, and
    only the corner cycle of the triangle / quad families is used so a quadratic
    element's mid-side nodes cannot manufacture a spurious pair.

    Per-edge shear stiffness
    ------------------------
    ``S = G * t`` (N/m) is read from the owning element's property via index
    ``(2, 2)`` of the merged membrane stiffness ``Cm = C * h`` (``a_matrix()[2, 2]``
    for the Rust laminate, the ``"cm"`` entry or ``G * t`` for the assembler dicts).
    A chordwise edge is shared by the element above and the element below the ring;
    adjacent elements across a ring normally share the same laminate, and the first
    element encountered in ``mesh.elements`` order is taken as the owner.

    Returns
    -------
    (cells, adjacency, edge_length, edge_shear_stiffness)
        ``cells`` and ``adjacency`` come from
        :func:`section_contour.section_cells` / :func:`section_contour.cell_adjacency`.
        ``edge_length`` (m) and ``edge_shear_stiffness`` (N/m) are keyed by the
        **undirected local ring edge** ``(min(a, b), max(a, b))`` with ``a, b`` local
        indices into ``ring_nodes`` -- the same indexing the cells use.

    Raises
    ------
    ValueError
        When the ring has fewer than three nodes, when no element joins two ring
        nodes, or when the wall graph bounds no cell (:class:`RingSectionError`,
        whose ``cause`` is ``no_closed_cell`` or ``projection_crossing``).

    The elements of the tip cap (:data:`CAP_ELEMENT_SETS`) are not walked: they close the blade structurally and are not walls of
    any section, so the tip ring is the closed loop of the skin it is on an uncapped blade.

    Pure: the mesh and ``element_properties`` are read, never written.
    """
    ring = np.asarray(ring_nodes, dtype=np.intp).ravel()
    if ring.size < 3:
        raise ValueError(f"ring_section needs at least 3 ring nodes, got {ring.size}")

    if coords is None:
        coords = mesh.coords_array
    ring_points = coords[ring]
    local_of_global = {int(global_index): local for local, global_index in enumerate(ring)}
    element_property = _element_property_by_id(mesh, element_properties)

    edge_owner: dict[tuple[int, int], int] = {}
    inside_elements: set[frozenset[int]] = set()
    cap_ids = _cap_element_ids(mesh)  # the tip cap is not a wall of any section (see :data:`CAP_ELEMENT_SETS`)
    for element in mesh.elements:
        if element.id in cap_ids:
            continue
        if element.element_type in (ElementType.triangle, ElementType.triangle6):
            corner_count = 3
        elif element.element_type in (
            ElementType.quad,
            ElementType.quad8,
            ElementType.quad9,
        ):
            corner_count = 4
        else:
            continue
        element_indices = [mesh.node_id_to_index[node_id] for node_id in element.node_ids]
        corners = element_indices[:corner_count]
        if all(c in local_of_global for c in corners):
            inside_elements.add(frozenset(local_of_global[c] for c in corners))
        for a, b in zip(corners, corners[1:] + corners[:1], strict=True):
            if a not in local_of_global or b not in local_of_global or a == b:
                continue
            la, lb = local_of_global[a], local_of_global[b]
            key = (la, lb) if la < lb else (lb, la)
            edge_owner.setdefault(key, int(element.id))

    if not edge_owner:
        raise ValueError(
            "ring_section found no in-plane edge: no element chordwise edge joins two ring nodes"
        )

    cells = section_cells(ring_points, list(edge_owner), span_dir)
    # A face of the wall graph that is one shell element is the wall itself, not a cavity: a ring that steps up by one row
    # (a seam of the unstructured skin) holds an element with every corner in the ring, and its four edges bound a tiny
    # face beside the real cell.  Such a face carries no Bredt flow of its own and is dropped (S41: 10 rings of the
    # production coupling mesh; the edges stay walls of the cell they border).
    cells = [
        cell for cell in cells if frozenset(int(i) for i in cell.boundary) not in inside_elements
    ]
    if not cells:
        crossing = _drawing_has_crossing(ring_points, edge_owner, span_dir)
        raise RingSectionError(
            "ring_section found no closed cell: the ring's in-plane edges bound no face"
            + (" (two wall edges cross in the section plane)" if crossing else ""),
            "projection_crossing" if crossing else "no_closed_cell",
        )

    adjacency = {key: tuple(owners) for key, owners in cell_adjacency(cells).items()}
    edge_length: dict[tuple[int, int], float] = {}
    edge_shear_stiffness: dict[tuple[int, int], float] = {}
    for key in edge_owner:
        a, b = key
        edge_length[key] = float(np.linalg.norm(ring_points[a] - ring_points[b]))
        stiffness = _membrane_shear_stiffness(element_property.get(edge_owner[key]))
        edge_shear_stiffness[key] = 1.0 if stiffness is None else float(stiffness)

    return cells, adjacency, edge_length, edge_shear_stiffness


def multi_cell_shear_flow(
    cells: list[SectionCell],
    adjacency: dict[tuple[int, int], tuple[int, ...]],
    edge_length: dict[tuple[int, int], float],
    edge_shear_stiffness: dict[tuple[int, int], float],
    torsion: float,
) -> tuple[list[float], float]:
    """Bredt-Batho shear flows of a multi-cell thin-walled section under torque ``T``.

    A singly closed section carries the one wall flow ``q = T / (2 A)``.  A
    section split by internal webs into several cells carries one flow per cell,
    coupled through the shared webs.  For every cell the solver enforces

        sum over the walls of cell i of  q_wall * ell_wall / S_wall = 2 * A_i * theta'

    where the wall flow is ``q_i`` on a wall that bounds only cell i and
    ``q_i - q_j`` on a wall shared by cells i and j, and ``S = G * t`` is the
    wall's **membrane shear stiffness** in N/m.  Together with the torque
    equilibrium ``sum_i 2 * A_i * q_i = T`` this is the ``(n + 1)`` linear system

        [ D       -2 a ] [ q   ]   [ 0 ]
        [ 2 a^T    0   ] [ theta'] = [ T ]

    with ``D[i, i] = sum ell / S`` over cell i's walls, ``D[i, j] = -ell_ij / S_ij``
    on a wall shared by cells i and j (subtracted once per owner), ``a_i = A_i``
    and ``theta'`` the last unknown.  It is solved in one call to
    :func:`numpy.linalg.solve` -- no iteration, no tolerance, no regularisation.

    Units.  ``q * ell / S`` is dimensionless (it is ``gamma`` integrated along the
    wall), so the compatibility equation puts ``q`` and ``2 A theta'`` on the same
    footing: ``q`` comes out in N/m and ``theta'`` in rad/m.  Using one ``S`` per
    wall -- rather than one ``G`` and one ``t`` -- is what lets the spar caps, the
    skin and the webs carry their own laminates and split the flow accordingly; the
    torsion constant ``J`` is then the caller's business, recovered as
    ``J = T / theta'`` for the section's effective ``G``.

    Parameters
    ----------
    cells : list[SectionCell]
        Bounded faces of the section's planar wall graph, as returned by
        :func:`section_contour.section_cells`.  ``cell.edges`` are the walls and
        ``cell.area`` the enclosed area in m^2.
    adjacency : dict[tuple[int, int], tuple[int, ...]]
        Wall-to-owner map from :func:`section_contour.cell_adjacency`: each
        undirected wall key maps to the one cell it bounds or to the two cells
        that share it.
    edge_length, edge_shear_stiffness : dict[tuple[int, int], float]
        Per-wall length (m) and membrane shear stiffness ``S = G * t`` (N/m),
        keyed by the undirected edge ``(min(a, b), max(a, b))``.
    torsion : float
        Torque about the section's span axis in N.m.

    Returns
    -------
    (flows, theta_rate)
        ``flows[i]`` is the shear flow of cell ``i`` in N/m, in ``cells`` order;
        ``theta_rate`` is the twist rate in rad/m (``= T / (G_eff * J)``).

    Raises
    ------
    ValueError
        For fewer than one cell, a non-positive cell area, a non-positive wall
        stiffness, a wall missing from ``edge_length``/``edge_shear_stiffness``, a
        wall owned by more than two cells, or a singular system.

    Pure: ``cells``, ``adjacency`` and both dicts are read, never written.
    """
    n_cells = len(cells)
    if n_cells < 1:
        raise ValueError(f"multi_cell_shear_flow needs at least one cell, got {n_cells}")

    matrix = np.zeros((n_cells + 1, n_cells + 1), dtype=float)
    rhs = np.zeros(n_cells + 1, dtype=float)

    for i, cell in enumerate(cells):
        area = float(cell.area)
        if not area > 0.0:
            raise ValueError(f"cell {i} has non-positive area {area!r}")
        for a, b in cell.edges:
            key = (a, b) if a < b else (b, a)
            if key not in edge_length:
                raise ValueError(f"cell {i} wall {key} is missing from edge_length")
            if key not in edge_shear_stiffness:
                raise ValueError(f"cell {i} wall {key} is missing from edge_shear_stiffness")
            stiffness = float(edge_shear_stiffness[key])
            if not stiffness > 0.0:
                raise ValueError(
                    f"cell {i} wall {key} has non-positive shear stiffness {stiffness!r}"
                )
            ratio = float(edge_length[key]) / stiffness
            matrix[i, i] += ratio
            owners = adjacency.get(key, (i,))
            if len(owners) > 2:
                raise ValueError(
                    f"cell {i} wall {key} is owned by {len(owners)} cells; a thin-walled "
                    "section wall is shared by at most two"
                )
            others = [int(owner) for owner in owners if int(owner) != i]
            if len(others) == 1:
                matrix[i, others[0]] -= ratio
        # Compatibility row i: sum_j D[i, j] q_j - 2 A_i theta' = 0, so the
        # `-2 A_i` coefficient lives in theta''s (last) column.
        matrix[i, n_cells] = -2.0 * area
        matrix[n_cells, i] = 2.0 * area

    # Equilibrium row: sum_i 2 A_i q_i = T.
    rhs[n_cells] = float(torsion)

    try:
        solution = np.linalg.solve(matrix, rhs)
    except np.linalg.LinAlgError as exc:
        raise ValueError(
            "multi-cell shear-flow system is singular: the cell/wall graph is degenerate"
        ) from exc

    flows = [float(solution[i]) for i in range(n_cells)]
    return flows, float(solution[n_cells])
