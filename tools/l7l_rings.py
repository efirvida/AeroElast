"""T67 helpers frozen at HEAD 2c248d1: physical rings and skin wall edges of a shell mesh.

Copied from ``tests/support/production_rings.py`` at 2c248d1 (``git show 2c248d1:tests/support/production_rings.py``): the working-tree copy changes while the S46 / T69
production work lands (``skin_wall_edges`` moves into ``fsi_participant``, absent from the frozen snapshot), and a measurement tool must not move with it.  Only the frozen
``aeroelast.solvers.bem.force_projection`` functions are used.
"""
from __future__ import annotations

import numpy as np

SPAN_Z = np.array([0.0, 0.0, 1.0])


def mesh_rings(mesh, span_dir=SPAN_Z, min_nodes: int = 1) -> list[np.ndarray]:
    """The physical rings (global node indices), in increasing mean span (``physical_ring_labels`` with the production gap tolerance)."""
    from aeroelast.solvers.bem.force_projection import RING_GAP_FRACTION, physical_ring_labels

    span = np.asarray(mesh.coords_array, float) @ np.asarray(span_dir, float)
    labels = physical_ring_labels(mesh, span, RING_GAP_FRACTION * float(span.max() - span.min()))
    groups = [np.flatnonzero(labels == lab) for lab in np.unique(labels)]
    groups = [g for g in groups if len(g) >= min_nodes]
    groups.sort(key=lambda g: float(span[g].mean()))
    return groups


def skin_wall_edges(mesh) -> np.ndarray:
    """Corner edges of the skin: every element edge except the shear webs' (web elements = the sets ``allWebEls`` and ``*_SW``)."""
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges

    edges = mesh_corner_edges(mesh)
    web_elements = [
        e for name, members in mesh.element_sets.items() if name.endswith("_SW") or name == "allWebEls" for e in members.elements
    ]
    web = mesh_corner_edges(mesh, web_elements)
    if web.size == 0:
        return edges
    n = len(mesh.nodes)
    return edges[~np.isin(edges[:, 0] * n + edges[:, 1], web[:, 0] * n + web[:, 1])]
