"""Edgewise bending stiffness of the IEA 3.4 MW blade near the root, read in four ways (validation report, chapter 3).

The stiffness of a section is read from the response: moment over curvature.  That supposes a section that keeps its shape.  To see how much of the reading is a change of
shape, the same load is applied to our shell, to CalculiX on the same mesh (stored fields) and to our shell with every ring of nodes held in shape; the last
column integrates the laminate over the cut section and uses no response at all.

Usage: edge_stiffness_34.py        needs the stored fields in $SCRATCH/tmp/l3xm/iea34/N20; writes docs/validation-report/data/edge_stiffness_34.csv
"""
import argparse
import csv
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]

import l3xm_blade  # noqa: E402
import l3xm_t3_common as common  # noqa: E402
import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from l3xm_t16_ei_diag import mesh_polys_weights, section_ei  # noqa: E402
from l3xm_t16_ei_fields import library_ei  # noqa: E402
from l5tw_t98_core import FactoredSolver  # noqa: E402
from tip_twist_shape_check import held_in_shape  # noqa: E402

from aeroelast.core.assembler import MeshAssembler  # noqa: E402
from aeroelast.elements import ElementFamily  # noqa: E402
from tests.support.v2_sectional import V2SectionalExtractor, bay_centres_v2, ring_ids_for_v2_mesh  # noqa: E402


def main():
    parser = argparse.ArgumentParser()
    l3xm_blade.add_blade_args(parser)
    run = l3xm_blade.Run.from_args(parser.parse_args(["--blade", "iea34", "--chord-divisions", "20"]))
    mesh, props, _ = common.build_mesh(run)
    points = np.asarray(mesh.coords_array, float)
    loads = run.blade.s2_load_specs()
    force = np.zeros((len(points), 6))
    force[:, :3] = common.nodal_forces(mesh, "LC3", loads)  # edgewise force at the tip

    stored = Path(os.environ["SCRATCH"]) / "tmp/l3xm/iea34/N20"
    fields = {"shell": np.load(stored / "shell_static_fields.npz")["LC3"], "calculix": np.load(stored / "ccx_static_LC1_LC2_LC3_LC4_fields.npz")["LC3"]}
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
    i, j, v = (np.asarray(t) for t in asm._rust.assemble_k())
    size = 6 * len(points)
    root = np.array(sorted(mesh.node_id_to_index[k] for k in mesh.get_node_set("RootNodes").node_ids))
    free = np.setdiff1d(np.arange(size), (6 * root[:, None] + np.arange(6)).ravel())
    r, c, w = held_in_shape(mesh, points, np.eye(3))
    for name, (a, b, d) in {"again": (i, j, v), "rigid_sections": (np.r_[i, r], np.r_[j, c], np.r_[v, w])}.items():
        solver = FactoredSolver(asm, sp.coo_matrix((d, (a, b)), shape=(size, size)).tocsr(), free)
        fields[name] = solver.solve(force.ravel()).reshape(-1, 6)[:, :3].copy()
    gap = np.abs(fields.pop("again") - fields["shell"]).max() / np.abs(fields["shell"]).max()
    print(f"our shell now against the stored field: {gap:.1e} of the largest displacement")

    sections = V2SectionalExtractor(mesh, props, ring_ids=ring_ids_for_v2_mesh(mesh))
    stations = bay_centres_v2(run.blade.yaml)
    out = {}
    for name, field in fields.items():
        z, _, out[name] = library_ei(sections, props, field, abs(force[:, 0].sum()), stations)
    out["cut_section"] = section_ei(*mesh_polys_weights(mesh), np.asarray(z))[:, 2]
    out["deck"] = json.loads((REPO / "logs/l3xm/iea34/N20/ei_sonata/result.json").read_text())["ei"]["deck_lc"]["edge"]
    with open(REPO / "docs/validation-report/data/edge_stiffness_34.csv", "w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(["span_fraction", *out])
        for k, x in enumerate(np.asarray(z) / run.blade.blade_length_m):
            if x <= 0.4:
                table.writerow([f"{x:.3f}", *(f"{values[k] / 1e9:.2f}" for values in out.values())])


if __name__ == "__main__":
    main()
