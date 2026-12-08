"""S41 (D3, L102, T63): the projector's ring grouping closes every physical ring and does not depend on the node order.

Why (``odd/tasks/l3-v2-closure.md`` L99-L101).  ``physical_ring_labels`` grouped a node with its neighbours across every element edge
whose ``|dz| / length`` is below ``RING_EDGE_SLOPE = 0.3``.  On the production coupling mesh (gmsh chord-scaled N20 AR 1 mid-surface,
33091 skin nodes) the rings of the unstructured skin are not constant-z (span spread 0.02-0.2 m against a 0.12 m ring spacing): in-ring
edges at 0.31-0.44 sit above the threshold and the nodes behind them fall into a neighbour group (strip 44, z 104.983: 42 + 50 = 2 x 46
nodes), while real spanwise edges as flat as 0.49 sit below the range of the in-ring ones.  The result was 26 rings that are open chains
(14 labelled ``no_closed_cell``, 12 ``sliver_cell``: one defect seen through a ring search that depends on the coupling-node order), 22
groups of 1-2 nodes (the stolen nodes) and a few multi-ring patches (cycle rank 20-224).

What is asserted, on the **production coupling mesh** (``tools/l7a_common.load_coupling``, the mesh ``run_bem_fsi.main`` builds from
``cases/l5_oneway_rated/fluid/fluid.yaml``; 33091 nodes, 33138 elements (incl. the 19 tip-cap ones) are asserted, rule 9: the mesh is named):

1. every group of the grouping is a ring: >= 3 nodes, one connected piece, its element-edge graph holds a cycle (cycle rank >= 1), and
   ``ring_section`` finds a closed cell of usable area for all but the rings named below (no ``no_closed_cell``, no ``sliver_cell``);
   the residual is **one** ring (z 92.4 m) whose drawing in the section plane crosses itself (two wall edges at spans 0.14 m apart
   overlap in the projection of a helical step): closed, connected, named ``projection_crossing`` -- not an open chain;
2. the wall-flow projector skips at most that one ring, by that name (was 26 of the strips' rings, L93/L100);
3. the grouping does not depend on ``RING_EDGE_SLOPE``: the fallback threshold of meshes with no element topology is the only place it is
   read; the partition of the production mesh is the same at 0.2, 0.3 and 0.5;
4. the grouping, the per-ring failure labels and the nodal forces are invariant under a permutation of the coupling-node order
   (the label flip ``no_closed_cell`` <-> ``sliver_cell`` of L100/L101 followed the node order).

The synthetic tests pin the mechanism without the 2 min mesh build: a ring whose nodes sit at two spans (a step), joined by an
in-ring edge steeper than the threshold, is one ring.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
from aeroelast.core.mesh.model import MeshModel
from aeroelast.solvers.bem import force_projection as fp
from aeroelast.solvers.bem.force_projection import (
    RING_GAP_FRACTION,
    _cells_have_usable_area,
    mesh_corner_edges,
    physical_ring_labels,
    ring_section,
)

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "tools"))

SPAN = np.array([0.0, 0.0, 1.0])
N_COUPLING_NODES = 33091
N_COUPLING_ELEMENTS = 33138  # 33119 skin + web elements + 19 tip-cap elements (tip_cap default True since 5bf56275; no node added)
FORCE_RTOL = 1e-9  # a permutation reorders float sums (centroids, tributary weights): ~1e-13 relative; 1e-9 is four decades above


# ---------------------------------------------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------------------------------------------
def _groups(labels):
    """The partition as a set of frozensets of positional node indices."""
    return {frozenset(np.flatnonzero(labels == lab).tolist()) for lab in np.unique(labels)}


def _cycle_rank(edges, nodes):
    """``E - V + C`` of the element-edge graph restricted to ``nodes`` (0 = a tree/chain, >= 1 holds a cycle)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    nodes = np.asarray(sorted(nodes))
    local = {int(g): i for i, g in enumerate(nodes)}
    inside = [(local[a], local[b]) for a, b in edges.tolist() if a in local and b in local]
    if not inside:
        return 0  # no edge: a forest, rank 0
    r, c = np.asarray(inside).T
    graph = coo_matrix((np.ones(len(r)), (r, c)), shape=(len(nodes), len(nodes)))
    n_comp = connected_components(graph, directed=False)[0]
    return len(inside) - len(nodes) + n_comp


def _components(edges, nodes):
    """Number of connected components of the element-edge graph restricted to ``nodes``."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    nodes = np.asarray(sorted(nodes))
    local = {int(g): i for i, g in enumerate(nodes)}
    inside = [(local[a], local[b]) for a, b in edges.tolist() if a in local and b in local]
    if not inside:
        return len(nodes)
    r, c = np.asarray(inside).T
    graph = coo_matrix((np.ones(len(r)), (r, c)), shape=(len(nodes), len(nodes)))
    return connected_components(graph, directed=False)[0]


def _ring_failures(mesh, labels, span_dir=SPAN):
    """``{frozenset(ring node ids): cause}`` for every group of >= 3 nodes whose section cannot be realised, cause by name.

    The causes are the projector's own (``ForceProjector.__init__``): ``no_closed_cell``, ``projection_crossing``, ``sliver_cell``.
    """
    coords = mesh.coords_array
    ids = np.array([n.id for n in mesh.nodes])
    out = {}
    for lab in np.unique(labels):
        group = np.flatnonzero(labels == lab)
        if len(group) < 3:
            continue
        try:
            cells, _, edge_length, _ = ring_section(mesh, group, span_dir, None, coords=coords)
        except ValueError as error:
            out[frozenset(ids[group].tolist())] = getattr(error, "cause", "no_closed_cell")
            continue
        if not _cells_have_usable_area(cells, coords[group], span_dir):
            crossing = fp._drawing_has_crossing(coords[group], edge_length.keys(), span_dir)
            out[frozenset(ids[group].tolist())] = (
                "projection_crossing" if crossing else "sliver_cell"
            )
    return out


def _permuted(mesh, seed):
    """The same mesh (same ids, elements, sets) with the node list in another order; returns ``(mesh, perm)``.

    ``perm[i]`` is the original positional index of the new node ``i``.
    """
    perm = np.random.default_rng(seed).permutation(len(mesh.nodes))
    new = MeshModel(nodes=[mesh.nodes[i] for i in perm], elements=list(mesh.elements))
    for name, es in mesh.element_sets.items():
        new.add_element_set(ElementSet(name=name, elements=set(es.elements)))
    return new, perm


# ---------------------------------------------------------------------------------------------------------------
# synthetic: the mechanism, no mesh build
# ---------------------------------------------------------------------------------------------------------------
N_RING = 16


def _stepped_tube(spacing=0.12, step=0.05, raised=range(5, 9), n_levels=8):
    """Rings of 16 nodes on an ellipse; the nodes ``raised`` of every ring sit ``step`` higher (a skewed ring).

    With ``spacing`` 0.12 and ``step`` 0.05 the two in-ring edges that join the raised arc to the rest have ``|dz| / length`` of about
    0.5 (ellipse edge ~0.1 m): above ``RING_EDGE_SLOPE``, while a spanwise edge is ~1.  A root ring at 0 and a tip ring at 117 give the
    mesh the span extent of the blade (gap tolerance 0.0117 m < ``step``, so the span gap alone cannot join the arc either).
    """
    nodes, rings = [], []
    z0 = np.concatenate([[0.0], 100.0 + spacing * np.arange(n_levels), [117.0]])
    for z in z0:
        ring = []
        for j in range(N_RING):
            a = 2.0 * np.pi * j / N_RING
            ring.append(
                Node([0.2 * np.cos(a), 0.1 * np.sin(a), z + (step if j in raised else 0.0)])
            )
        rings.append(ring)
        nodes += ring
    elements = []
    for lo, hi in zip(rings[:-1], rings[1:], strict=True):
        for j in range(N_RING):
            k = (j + 1) % N_RING
            elements.append(MeshElement([lo[j], lo[k], hi[k], hi[j]], ElementType.quad))
    mesh = MeshModel(nodes=nodes, elements=elements)
    mesh.add_element_set(ElementSet(name="shell", elements=set(elements)))
    expected = np.repeat(np.arange(len(z0)), N_RING)
    return mesh, expected


def _same_partition(labels, expected):
    return len(np.unique(labels)) == len(np.unique(expected)) and all(
        len(set(labels[expected == r])) == 1 for r in np.unique(expected)
    )


def test_a_ring_with_a_steep_in_ring_edge_stays_one_ring():
    """A stepped ring whose in-ring edges exceed ``RING_EDGE_SLOPE`` is still one ring (S41: the threshold is not the topology)."""
    mesh, expected = _stepped_tube()
    coords = mesh.coords_array
    edges = mesh_corner_edges(mesh)
    length = np.linalg.norm(coords[edges[:, 0]] - coords[edges[:, 1]], axis=1)
    slope = np.abs(coords[edges[:, 0], 2] - coords[edges[:, 1], 2]) / length
    in_ring = expected[edges[:, 0]] == expected[edges[:, 1]]
    assert slope[in_ring].max() > fp.RING_EDGE_SLOPE, (
        "premise: some in-ring edge is steeper than the threshold"
    )
    span = coords @ SPAN
    gap = RING_GAP_FRACTION * float(np.ptp(span))

    labels = physical_ring_labels(mesh, span, gap)

    assert _same_partition(labels, expected)


@pytest.mark.parametrize("slope", [0.1, 0.3, 0.6, 0.9])
def test_the_partition_does_not_depend_on_the_edge_slope_constant(slope, monkeypatch):
    mesh, expected = _stepped_tube()
    span = mesh.coords_array @ SPAN
    monkeypatch.setattr(fp, "RING_EDGE_SLOPE", slope)
    labels = fp.physical_ring_labels(mesh, span, RING_GAP_FRACTION * float(np.ptp(span)))
    assert _same_partition(labels, expected)


def test_the_synthetic_grouping_is_invariant_under_a_node_permutation():
    mesh, expected = _stepped_tube()
    pmesh, perm = _permuted(mesh, 7)
    span = mesh.coords_array @ SPAN
    gap = RING_GAP_FRACTION * float(np.ptp(span))
    ref = physical_ring_labels(mesh, span, gap)
    got = physical_ring_labels(pmesh, pmesh.coords_array @ SPAN, gap)
    ids = np.array([n.id for n in mesh.nodes])
    pids = np.array([n.id for n in pmesh.nodes])
    ref_groups = {frozenset(ids[list(g)].tolist()) for g in _groups(ref)}
    got_groups = {frozenset(pids[list(g)].tolist()) for g in _groups(got)}
    assert ref_groups == got_groups


def test_an_interior_hole_in_the_skin_does_not_split_the_rings():
    """A missing element (a hole: a 4-node boundary loop inside the skin) leaves the rings it touches whole (S41, 0.25 m blade mesh).

    The first version of the rule gave every boundary loop other than the root's a level of its own, which turned the hole's
    4 nodes into stub groups taken from the two rings they sit on (the 0.25 m test mesh: strip 47, 2 + 2 + 14 of 18 nodes).  Only the
    far end of the tube (the loop at the largest layer count) is a ring of its own.
    """
    mesh, expected = _stepped_tube(step=0.0)
    hole = mesh.elements[4 * N_RING + 3]  # between rings 4 and 5, quad 3
    mesh = MeshModel(
        nodes=list(mesh.nodes), elements=[e for e in mesh.elements if e is not hole]
    )
    mesh.add_element_set(ElementSet(name="shell", elements=set(mesh.elements)))
    span = mesh.coords_array @ SPAN
    labels = physical_ring_labels(mesh, span, RING_GAP_FRACTION * float(np.ptp(span)))
    assert _same_partition(labels, expected)


def _plate(n_span=6, n_chord=9):
    """A flat rectangular quad mesh in the xz plane: ONE boundary loop (a disc), rows of nodes at constant z."""
    nodes = [Node([i * 0.1, 0.0, j * 0.5]) for j in range(n_span) for i in range(n_chord)]
    elements = [
        MeshElement(
            [
                nodes[j * n_chord + i],
                nodes[j * n_chord + i + 1],
                nodes[(j + 1) * n_chord + i + 1],
                nodes[(j + 1) * n_chord + i],
            ],
            ElementType.quad,
        )
        for j in range(n_span - 1)
        for i in range(n_chord - 1)
    ]
    return MeshModel(nodes=nodes, elements=elements), np.repeat(np.arange(n_span), n_chord)


def test_a_plate_with_one_boundary_loop_keeps_its_span_rows():
    """PRESERVE: a mesh with no root / tip pair of loops (a plate: one boundary loop) is grouped as before, by rows of constant span.

    Layers counted from its single boundary loop would be concentric frames, not sections: the topological rule does not apply
    and every node takes the fallback rule (``RING_EDGE_SLOPE`` and the span gap).
    """
    mesh, expected = _plate()
    span = mesh.coords_array @ SPAN
    piece, level = fp.topological_ring_levels(mesh, span)
    assert (level == -1).all() and (piece == -1).all()
    labels = physical_ring_labels(mesh, span, RING_GAP_FRACTION * float(np.ptp(span)))
    assert _same_partition(labels, expected)


# ---------------------------------------------------------------------------------------------------------------
# the production coupling mesh
# ---------------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def coupling():
    import l7a_common as c

    cfg, cmesh, viz, ep = c.load_coupling()
    assert len(cmesh.nodes) == N_COUPLING_NODES and len(cmesh.elements) == N_COUPLING_ELEMENTS, (
        f"not the production coupling mesh: {len(cmesh.nodes)} nodes, {len(cmesh.elements)} elements"
    )
    return cfg, cmesh, viz, ep


@pytest.fixture(scope="module")
def production_labels(coupling):
    _, cmesh, _, _ = coupling
    span = cmesh.coords_array @ SPAN
    gap = RING_GAP_FRACTION * float(span.max() - span.min())
    return physical_ring_labels(cmesh, span, gap), gap


MAX_RESIDUAL_RINGS = 1  # the measured residual (z 92.4 m, ``projection_crossing``); a tolerance exceeded is a finding, not a band to widen


def test_every_group_of_the_production_coupling_mesh_is_a_closed_ring(coupling, production_labels):
    _, cmesh, _, _ = coupling
    labels, _ = production_labels
    edges = mesh_corner_edges(cmesh)
    sizes = np.bincount(labels)
    stubs = int((sizes < 3).sum())
    open_rings = []
    for lab in np.flatnonzero(sizes >= 3):
        nodes = np.flatnonzero(labels == lab)
        if _cycle_rank(edges, nodes) < 1 or _components(edges, nodes) != 1:
            open_rings.append(float(cmesh.coords_array[nodes, 2].mean()))
    failures = _ring_failures(cmesh, labels)
    causes = sorted(set(failures.values()))
    print(
        f"[S41] production coupling mesh {len(cmesh.nodes)} nodes / {len(cmesh.elements)} elements: {len(sizes)} groups, "
        f"{stubs} with < 3 nodes, {len(open_rings)} open or disconnected, {len(failures)} unrealisable {causes}"
    )
    assert stubs == 0, f"{stubs} groups of 1-2 nodes: ring nodes left outside their ring"
    assert not open_rings, (
        f"{len(open_rings)} open chains at z = {np.round(sorted(open_rings), 3).tolist()}"
    )
    assert set(causes) <= {"projection_crossing"}, f"rings that do not close, by cause: {causes}"
    assert len(failures) <= MAX_RESIDUAL_RINGS, (
        f"{len(failures)} rings with a crossing drawing, measured {MAX_RESIDUAL_RINGS}"
    )


def test_the_production_grouping_does_not_depend_on_the_edge_slope_constant(
    coupling, production_labels, monkeypatch
):
    _, cmesh, _, _ = coupling
    labels, gap = production_labels
    span = cmesh.coords_array @ SPAN
    reference = _groups(labels)
    for slope in (0.2, 0.5):
        monkeypatch.setattr(fp, "RING_EDGE_SLOPE", slope)
        assert _groups(fp.physical_ring_labels(cmesh, span, gap)) == reference, (
            f"the partition moved at RING_EDGE_SLOPE = {slope}"
        )


def test_wall_flow_projector_skips_no_ring_on_the_production_coupling_mesh(coupling):
    """The 26 skipped rings of L93/L100 -> at most the one named ``projection_crossing`` (and no strip falls back to minimum norm)."""
    import l7a_common as c

    cfg, cmesh, viz, ep = coupling
    assert ep, (
        "the generator returned no element property map: the wall-flow realisation cannot be built"
    )
    prod = c.make_participant(cfg, cmesh, viz, ep)
    proj = prod._projector
    causes = [f for per_strip in proj._strip_ring_failures for f in per_strip if f is not None]
    n_rings = sum(len(g) >= 3 for per_strip in proj._strip_ring_groups for g in per_strip)
    print(
        f"[S41] projector: {n_rings} rings of >= 3 nodes in {len(proj._strips)} strips, {len(causes)} unrealisable: {sorted(set(causes))}"
    )
    assert set(causes) <= {"projection_crossing"}, (
        f"unrealisable rings by cause: {sorted(set(causes))}"
    )
    assert len(causes) <= MAX_RESIDUAL_RINGS

    u = np.zeros((len(prod._ref_coords), 3))
    u[:, 0] = 1e-6
    prod._partner_theta = 0.0
    prod._compute_forces(u)
    diag = prod._projector.last_projection_diagnostics
    named = [(r.strip, round(r.z, 3), r.condition) for r in diag.skipped_ring_details]
    print(
        f"[S41] skipped_rings={diag.skipped_rings}, distribute_fallbacks={diag.distribute_fallbacks}: {named}"
    )
    assert diag.skipped_rings <= MAX_RESIDUAL_RINGS and all(
        c == "projection_crossing" for _, _, c in named
    ), named
    assert diag.distribute_fallbacks == 0


def test_grouping_labels_and_forces_are_invariant_under_a_coupling_node_permutation(
    coupling, production_labels
):
    import l7a_common as c

    cfg, cmesh, viz, ep = coupling
    labels, gap = production_labels
    ids = np.array([n.id for n in cmesh.nodes])
    pmesh, perm = _permuted(cmesh, 12345)
    plabels = physical_ring_labels(pmesh, pmesh.coords_array @ SPAN, gap)
    pids = ids[perm]
    assert {frozenset(ids[list(g)].tolist()) for g in _groups(labels)} == {
        frozenset(pids[list(g)].tolist()) for g in _groups(plabels)
    }, "the ring grouping changed with the node order"
    # every label of every ring (the cause named for each unrealisable ring), by ring identity
    assert _ring_failures(cmesh, labels) == _ring_failures(pmesh, plabels), (
        "a ring's label changed with the node order"
    )

    def load(mesh):
        prod = c.make_participant(cfg, mesh, viz, ep)
        u = np.zeros((len(prod._ref_coords), 3))
        u[:, 0] = 1e-6
        prod._partner_theta = 0.0
        f, _ = prod._compute_forces(u)
        diag = prod._projector.last_projection_diagnostics
        skipped = sorted((r.strip, round(r.z, 6), r.condition) for r in diag.skipped_ring_details)
        reads = [sorted(int(i) for i in np.asarray(r)) for r in prod._strip_ring_indices]
        return f, skipped, reads, [n.id for n in mesh.nodes]

    f0, skipped0, reads0, ids0 = load(cmesh)
    f1, skipped1, reads1, ids1 = load(pmesh)
    assert skipped0 == skipped1, "the skipped-ring names changed with the node order"
    pos0 = {nid: i for i, nid in enumerate(ids0)}
    back = np.array(
        [pos0[nid] for nid in ids1]
    )  # node i of the permuted mesh is node back[i] of the original
    err = float(np.max(np.abs(f1 - f0[back]))) / float(np.max(np.abs(f0)))
    print(f"[S41] nodal forces, permuted vs original order: max |df| / max |f| = {err:.2e}")
    assert err < FORCE_RTOL
    # the twist read ring of every strip is the same ring (compared by node id)
    read_ids0 = [sorted(ids0[i] for i in r) for r in reads0]
    read_ids1 = [sorted(ids1[i] for i in r) for r in reads1]
    assert read_ids0 == read_ids1, "the twist read ring changed with the node order"
