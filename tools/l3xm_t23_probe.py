"""T23 (S20) probe: what the IEA-3.4 mesh, its property objects and its rings expose (one-off API read, nothing measured).

    scripts/aeroenv.sh python tools/l3xm_t23_probe.py [--blade iea34 --chord-divisions 20]
"""

from __future__ import annotations

import argparse

import l3xm_blade as B
import numpy as np


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    run = B.Run.from_args(ap.parse_args(argv))
    import l3xm_t3_common as C
    from tests.support.production_rings import mesh_rings, production_stations

    mesh, props, ident = C.build_mesh(run)
    print(ident, flush=True)
    names = list(props)
    print("n property sets", len(names), "n element sets", len(mesh.element_sets), flush=True)
    for nm in names[:3]:
        p = props[nm]
        print(nm, type(p), [a for a in dir(p) if not a.startswith("_")][:40], flush=True)
    p = props[names[0]]
    for meth in ("a_matrix", "b_matrix", "d_matrix", "thickness", "total_thickness"):
        if hasattr(p, meth):
            v = getattr(p, meth)
            print(meth, v() if callable(v) else v, flush=True)
    e = mesh.elements[0]
    print("element", type(e), [a for a in dir(e) if not a.startswith("_")][:30], e.element_type, e.node_ids, flush=True)
    rings = mesh_rings(mesh, min_nodes=3)
    st, prod = production_stations(mesh)
    print("physical rings >=3 nodes", len(rings), "production rings", len(st), flush=True)
    z = np.asarray(mesh.coords_array)[:, 2]
    print("ring z / n", [(round(float(z[r].mean()), 2), len(r)) for r in rings][:80], flush=True)
    print("production z", sorted(round(float(s), 2) for s in st), flush=True)
    sets = sorted(mesh.element_sets)
    print("element sets (first 40)", sets[:40], len(sets), flush=True)


if __name__ == "__main__":
    main()
