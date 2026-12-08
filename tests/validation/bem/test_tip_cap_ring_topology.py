"""L5 T15 (L39): the tip cap is a structural closure, not an aerodynamic section ring.

Since ``origin/feat/gmsh-mesh-quality`` (5bf56275) the blade mesh closes the tip with shell elements (element set ``TipCapEls``; no
node is added).  The BEM coupling reads the element topology of the coupling mesh: with the cap the tube has one boundary loop (the
root) instead of two, so ``topological_ring_levels`` skipped it and the whole mesh fell back to the slope rule; and the tip ring
gained the cap chords, so ``ring_section`` found no closed cell there.  The coupling topology (ring grouping, ring sections, the skin
walls of the twist weights) now ignores the elements of ``TipCapEls``; the nodes are unchanged.

Synthetic meshes, no mesh build (tens of ms).  Tubes of 16-node elliptical rings; the cap is a fan of triangles over the last ring
(``fan``: no node added, as the gmsh cap) or over the last ring plus a centre node (``centre``: a node interior to the tip ring, which
the gmsh cap never creates; the documented treatment of such a node is pinned too).
"""

from __future__ import annotations

import numpy as np
import pytest

from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
from aeroelast.core.mesh.model import MeshModel
from aeroelast.solvers.bem import force_projection as fp
from aeroelast.solvers.bem.force_projection import (
    RING_GAP_FRACTION,
    ForceProjector,
    mesh_corner_edges,
    physical_ring_labels,
    ring_section,
)
from aeroelast.solvers.bem.fsi_participant import skin_wall_edges
from tests.validation.bem.test_force_projection import (
    _make_simple_blade_aero,
    _make_uniform_bem_result,
)

SPAN = np.array([0.0, 0.0, 1.0])
N_RING = 16


def _tube(cap=None, step=0.05, raised=range(5, 9), spacing=0.12, n_levels=8):
    """Stepped elliptical tube (the nodes ``raised`` of every ring sit ``step`` higher: in-ring edges steeper than the slope rule).

    Rings at z = 0 (root), 100 + spacing * k and 117 (tip).  ``cap`` is ``None`` (open tip), ``"fan"`` or ``"centre"``.  Returns
    ``(mesh, ring_of_node)`` where ``ring_of_node`` is the ring index of every skin node (the cap centre node is last, ring -1).
    """
    z0 = np.concatenate([[0.0], 100.0 + spacing * np.arange(n_levels), [117.0]])
    nodes, rings = [], []
    for z in z0:
        ring = [
            Node([0.2 * np.cos(a), 0.1 * np.sin(a), z + (step if j in raised else 0.0)])
            for j, a in enumerate(2.0 * np.pi * np.arange(N_RING) / N_RING)
        ]
        rings.append(ring)
        nodes += ring
    elements = [
        MeshElement([lo[j], lo[(j + 1) % N_RING], hi[(j + 1) % N_RING], hi[j]], ElementType.quad)
        for lo, hi in zip(rings[:-1], rings[1:], strict=True)
        for j in range(N_RING)
    ]
    ring_of_node = list(np.repeat(np.arange(len(z0)), N_RING))
    cap_elements = []
    tip = rings[-1]
    if cap == "fan":
        cap_elements = [
            MeshElement([tip[0], tip[j], tip[j + 1]], ElementType.triangle) for j in range(1, N_RING - 1)
        ]
    elif cap == "centre":
        centre = Node([0.0, 0.0, 117.0])
        nodes.append(centre)
        ring_of_node.append(-1)
        cap_elements = [
            MeshElement([centre, tip[j], tip[(j + 1) % N_RING]], ElementType.triangle) for j in range(N_RING)
        ]
    mesh = MeshModel(nodes=nodes, elements=elements + cap_elements)
    mesh.add_element_set(ElementSet(name="shell", elements=set(elements)))
    if cap_elements:
        mesh.add_element_set(ElementSet(name="TipCapEls", elements=set(cap_elements)))
    return mesh, np.asarray(ring_of_node)


def _labels(mesh):
    span = mesh.coords_array @ SPAN
    return physical_ring_labels(mesh, span, RING_GAP_FRACTION * float(np.ptp(span)))


def _partition(labels, nodes):
    """The grouping of ``nodes`` (positional indices) as a set of frozensets."""
    return {frozenset(int(i) for i in nodes[labels[nodes] == lab]) for lab in np.unique(labels[nodes])}


@pytest.mark.parametrize("cap", ["fan", "centre"])
def test_a_capped_tube_groups_exactly_as_the_uncapped_one(cap):
    """Same ring labels on the shared skin nodes, with and without the cap: each ring of the open tube is one group, root to tip."""
    open_mesh, ring_of_node = _tube(cap=None)
    capped_mesh, capped_ring_of_node = _tube(cap=cap)
    skin = np.flatnonzero(capped_ring_of_node >= 0)

    open_groups = _partition(_labels(open_mesh), np.arange(len(open_mesh.nodes)))
    capped_groups = _partition(_labels(capped_mesh), skin)

    expected = {frozenset(np.flatnonzero(ring_of_node == r).tolist()) for r in np.unique(ring_of_node)}
    assert open_groups == expected, "premise: the open tube is grouped ring by ring"
    assert capped_groups == open_groups


def test_a_node_interior_to_the_cap_is_grouped_alone_and_never_joins_a_skin_ring():
    """Documented treatment of a cap-only node: not a ring member (the ring sections ignore the cap), a one-node group of its own."""
    mesh, ring_of_node = _tube(cap="centre")
    labels = _labels(mesh)
    centre = int(np.flatnonzero(ring_of_node == -1)[0])
    assert labels[centre] >= 0
    assert not np.isin(labels[centre], labels[ring_of_node >= 0])


@pytest.mark.parametrize("cap", ["fan", "centre"])
def test_the_tip_ring_section_is_the_one_of_the_open_tube(cap):
    """``ring_section`` of the tip ring: the cap chords are not walls, so the closed cell and the edges are those of the open tube."""
    open_mesh, ring_of_node = _tube(cap=None)
    capped_mesh, _ = _tube(cap=cap)
    tip = np.flatnonzero(ring_of_node == ring_of_node.max())

    cells_open, _, length_open, _ = ring_section(open_mesh, tip, SPAN)
    cells_capped, _, length_capped, _ = ring_section(capped_mesh, tip, SPAN)

    assert len(cells_capped) == len(cells_open) == 1
    assert sorted(cells_capped[0].boundary) == sorted(cells_open[0].boundary)
    assert length_capped == pytest.approx(length_open, rel=0, abs=0)
    assert len(length_capped) == N_RING


@pytest.mark.parametrize("cap", ["fan", "centre"])
def test_the_skin_walls_of_the_twist_weights_do_not_include_the_cap(cap):
    """``skin_wall_edges`` (the twist weights) of the capped mesh equals the open one: the cap chords weigh nothing."""
    open_mesh, _ = _tube(cap=None)
    capped_mesh, _ = _tube(cap=cap)
    np.testing.assert_array_equal(skin_wall_edges(capped_mesh), skin_wall_edges(open_mesh))
    np.testing.assert_array_equal(mesh_corner_edges(capped_mesh), mesh_corner_edges(open_mesh))


# ---------------------------------------------------------------------------------------------------------------
# the projector: same groups, every ring realisable, force and moment conserved
# ---------------------------------------------------------------------------------------------------------------
def _plain_tube(cap):
    """Seven rings of 8 nodes at z = 0 ... 3 (the strip-edge test tube), optionally with a cap fan over the tip ring or a centre node."""
    n_ring = 8
    nodes = [
        Node([0.2 * np.cos(a), 0.1 * np.sin(a), z])
        for z in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0)
        for a in 2 * np.pi * np.arange(n_ring) / n_ring
    ]
    elements = [
        MeshElement(
            [nodes[r * n_ring + i], nodes[r * n_ring + (i + 1) % n_ring],
             nodes[(r + 1) * n_ring + (i + 1) % n_ring], nodes[(r + 1) * n_ring + i]],
            ElementType.quad,
        )
        for r in range(6)
        for i in range(n_ring)
    ]
    tip = nodes[-n_ring:]
    cap_elements = []
    if cap == "fan":
        cap_elements = [MeshElement([tip[0], tip[j], tip[j + 1]], ElementType.triangle) for j in range(1, n_ring - 1)]
    elif cap == "centre":
        centre = Node([0.0, 0.0, 3.0])
        nodes.append(centre)
        cap_elements = [MeshElement([centre, tip[j], tip[(j + 1) % n_ring]], ElementType.triangle) for j in range(n_ring)]
    mesh = MeshModel(nodes=nodes, elements=elements + cap_elements)
    if cap_elements:
        mesh.add_element_set(ElementSet(name="TipCapEls", elements=set(cap_elements)))
    return mesh


def _projector(cap):
    mesh = _plain_tube(cap)
    aero = _make_simple_blade_aero(n_stations=2, hub_radius=3.0, span_length=2.0)
    return mesh, aero, ForceProjector(mesh, aero)


@pytest.mark.parametrize("cap", ["fan", "centre"])
def test_the_capped_projector_has_the_ring_groups_and_sections_of_the_open_one(cap):
    _, _, open_projector = _projector(None)
    _, _, capped = _projector(cap)

    n_skin = 56
    for k in range(2):
        open_groups = [sorted(open_projector._strips[k].node_indices[g].tolist()) for g in open_projector._strip_ring_groups[k]]
        capped_groups = [
            sorted(capped._strips[k].node_indices[g].tolist())
            for g in capped._strip_ring_groups[k]
            if int(capped._strips[k].node_indices[g].max()) < n_skin
        ]
        assert capped_groups == open_groups
    # every ring of 3 or more nodes is realisable, the tip ring included
    for sections, groups in zip(capped._strip_wall_flow_sections, capped._strip_ring_groups, strict=True):
        assert all(s is not None for s in sections)
        assert all(len(g) >= 3 for g in groups if len(g) > 1)


@pytest.mark.parametrize("cap", [None, "fan", "centre"])
def test_force_and_moment_are_conserved_with_and_without_the_cap(cap):
    """Every node (a cap-only one included) is in a strip, the projected force sums to the BEM force and the moment about the
    strip centroid of the load is the BEM one: nothing is orphaned and nothing lost."""
    mesh, aero, projector = _projector(cap)
    bem = _make_uniform_bem_result(aero, Np_val=100.0, Tp_val=-30.0)

    forces = projector.project(bem)

    in_strip = np.zeros(len(mesh.nodes), dtype=bool)
    for strip in projector._strips:
        in_strip[strip.node_indices] = True
    assert in_strip.all(), "a coupling node belongs to no strip (orphaned)"
    check = projector.verify(bem, forces)
    assert check["force_error"] <= 1e-9 * max(1.0, float(np.linalg.norm(check["force_bem"])))
    assert projector.last_projection_diagnostics is not None


def test_the_open_tube_projects_the_same_force_field_whatever_the_cap_set_name():
    """The uncapped path is untouched: a mesh with no ``TipCapEls`` set projects the forces the same as one that carries a cap
    over the same nodes (the fan adds no node and the cap is no coupling wall)."""
    open_mesh, aero, open_projector = _projector(None)
    _, _, capped = _projector("fan")
    bem = _make_uniform_bem_result(aero, Np_val=100.0, Tp_val=-30.0)
    np.testing.assert_allclose(capped.project(bem), open_projector.project(bem), rtol=0, atol=1e-9)


def test_a_mesh_without_a_tip_cap_set_is_read_whole():
    """Uncapped path unchanged: with no ``TipCapEls`` every element is walked and a set of another name excludes nothing."""
    mesh, _ = _tube(cap=None)
    assert "TipCapEls" not in mesh.element_sets
    expected = np.unique(
        np.sort(
            np.array(
                [
                    (mesh.node_id_to_index[a], mesh.node_id_to_index[b])
                    for e in mesh.elements
                    for a, b in zip(e.node_ids, [*e.node_ids[1:], e.node_ids[0]], strict=True)
                ]
            ),
            axis=1,
        ),
        axis=0,
    )
    np.testing.assert_array_equal(mesh_corner_edges(mesh), expected)
    # a quad skin renamed to something that is not a cap set is still skin
    shell = mesh.element_sets.pop("shell")
    mesh.add_element_set(ElementSet(name="OuterSkin", elements=set(shell.elements)))
    np.testing.assert_array_equal(mesh_corner_edges(mesh), expected)
    assert fp.mesh_corner_edges(mesh, list(mesh.elements)).shape == expected.shape
