"""Ring grouping of the coupling mesh a run builds (T17 item 4).  The run's fluid.log does not print it (``skipped_rings=0`` is the wall-flow-off diagnostic, identical in T15 and T17), so it is
recomputed with the SAME source the run used (PYTHONPATH = the run's snapshot) on the mesh the BEM participant builds from the run's generated fluid.yaml:

    PYTHONPATH=<snapshot>/src scripts/aeroenv.sh python logs/l5_twoway/t17/ring_groups.py <run>/case/fluid.yaml

Prints: source file used, coupling mesh size, number of physical-ring groups (``physical_ring_labels``, production gap tolerance), groups with no closed cell (``ring_section(...).cells`` empty,
geometry only, no element properties), groups with fewer than 3 nodes, and ``_ring_defects`` (open rings, extra cycles).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import yaml


def main(fluid_yaml: str) -> int:
    import aeroelast
    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.solvers.bem import force_projection as fp

    print("aeroelast from", aeroelast.__file__)
    fpath = Path(fluid_yaml).resolve()
    cfg = yaml.safe_load(fpath.read_text())
    mesh, _viz, _props = cli._build_mesh(cfg, fpath)
    print(f"coupling mesh nodes {mesh.node_count} elements {mesh.elements_count}; has coupling_elements: {hasattr(fp, 'coupling_elements')}; cap elements in mesh: {len(fp._cap_element_ids(mesh)) if hasattr(fp, '_cap_element_ids') else 'n/a'}")
    coords = np.asarray(mesh.coords_array, float)
    span_dir = np.array([0.0, 0.0, 1.0])
    span = coords @ span_dir
    labels = fp.physical_ring_labels(mesh, span, fp.RING_GAP_FRACTION * float(np.ptp(span)))
    uniq = np.unique(labels)
    groups = [np.flatnonzero(labels == lab) for lab in uniq]
    no_cells = 0
    for g in groups:
        try:
            cells = fp.ring_section(mesh, g, span_dir, None, coords)[0]
        except Exception:  # a ring that cannot be built has no closed cell
            cells = []
        no_cells += int(not cells)
    edges = fp.mesh_corner_edges(mesh)
    open_rings, extra = fp._ring_defects(labels, edges)
    small = sum(len(g) < 3 for g in groups)
    print(f"ring groups {len(groups)}; groups with no closed cell {no_cells}; groups < 3 nodes {small}; open rings {open_rings}; extra cycles {extra}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
