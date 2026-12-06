"""L5 two-way T12 (S8.1): the L15/L16 channel-a load with the node coordinates of the mesh it belongs to.

    scripts/aeroenv.sh env PYTHONPATH=$PWD V2_BLADE_MESHER=gmsh python tools/l5tw_t12_refload.py <N> <t9_linfield_u.npz> <out.npz>

``logs/l5_twoway/t9/t9_N8_linfield_u.npz`` holds ``f = S.fa`` of the T9 run on OUR src (numbering of ``build_v2_blade(0.25, "mid", chord N)``, rcm).
This rebuilds that mesh from the default raw cache (no generation) and writes ``X`` (nodes) next to ``f``, so ``l5tw_t12_run.py --load ref`` can put the
same physical load on the 562b35a0 meshes through ``l5tw_t12_core.map_dof_field`` (the snapshot's own BEM participant builds a different load, see L18).
"""

import sys

import numpy as np


def main():
    n, src, out = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    from tests.support.v2_blade import build_v2_blade, load_raw  # noqa: PLC0415

    raw = load_raw(0.25, mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=float(n), generate=False)
    mesh, _ = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=float(n))
    f = np.load(src)["f"]
    X = np.asarray(mesh.coords_array, float)
    assert f.size == 6 * len(X), (f.size, len(X))
    nz = np.any(f.reshape(-1, 6) != 0.0, axis=1)
    from l5tw_t12_run import raw_digest  # noqa: PLC0415

    np.savez(out, X=X, f=f)
    print(f"written {out}: {len(X)} nodes, {int(nz.sum())} loaded nodes, |f| {np.linalg.norm(f):.6e}, raw sha256 {raw_digest(raw)}")


if __name__ == "__main__":
    sys.path.insert(0, __file__.rsplit("/", 1)[0])
    main()
