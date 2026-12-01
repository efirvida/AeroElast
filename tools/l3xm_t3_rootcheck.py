"""Side check of the cross-model runs: part of the applied S-2 resultants that falls on the clamped RootNodes (it never reaches the
structure, so a reaction sum at RootNodes is short by that amount in CCX and the shell alike).  LC4: nodal vector of
``l3xm_t3_common.nodal_forces``; LC1: row sums of the shell M on the x-translation DOFs of RootNodes times g.

    scripts/aeroenv.sh python tools/l3xm_t3_rootcheck.py [--blade iea15 --chord-divisions 20]

Writes ``logs/l3xm/<blade>/N<N>/rootcheck/result.json``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    run = B.Run.from_args(ap.parse_args(argv))

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily

    loads = run.blade.s2_load_specs()
    mesh, props, ident = C.build_mesh(run)
    root = np.array(sorted(mesh.node_id_to_index[nid] for nid in mesh.get_node_set("RootNodes").nodes))
    f4 = C.nodal_forces(mesh, "LC4", loads)
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
    r, c, v = (np.asarray(a) for a in asm._rust.assemble_m())
    dpn = asm.dofs_per_node
    m_all = float(v[(r % dpn == 0) & (c % dpn == 0)].sum())
    sel = np.isin(r // dpn, root) & (r % dpn == 0) & (c % dpn == 0)
    m_root_rows = float(v[sel].sum())  # rows of root nodes of the x-x block (consistent M: includes coupling to neighbours)
    g = -float(loads["LC1"]["value"][1])
    out = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "root_nodes": int(len(root)),
           "LC4_force_on_root_nodes_N": float(f4[root, 1].sum()), "LC4_total_N": float(f4[:, 1].sum()),
           "mass_total_kg": m_all, "mass_rows_of_root_nodes_kg": m_root_rows, "gravity_ms2": g, "gravity_on_root_rows_N": g * m_root_rows}
    d = run.make("rootcheck")
    (d / "result.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
