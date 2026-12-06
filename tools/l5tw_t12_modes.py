"""L5 two-way T12 (S8.1): where do the lowest eigenvectors saved by ``l5tw_t12_run.py`` live (all 8, not only modes 5-8)?

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD V2_BLADE_MESHER=gmsh V2_BLADE_CACHE_DIR=<cache> python tools/l5tw_t12_modes.py <N> <tip_cap 0|1> <..._vecs.npz> <label> [<label> ...]

Rebuilds the same mesh as the run (``l5tw_t12_run.install``: mesh only, no assembly of K) and prints, per mode of ``K phi = w2 M phi`` (``<label>_G_phi``), the support (90 % of nodal phi^2): z range, nodes, bending-rotation share.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))


def main():
    n, tc, vec_path, labels = sys.argv[1], bool(int(sys.argv[2])), sys.argv[3], sys.argv[4:]
    import l5tw_t12_run as RUN  # noqa: PLC0415

    RUN.install(n, tc, {})
    import l5tw_t9_eigreport as ER  # noqa: PLC0415

    M = ER.MeshInfo(n)
    V = np.load(vec_path)
    for lab in labels:
        for i, phi in enumerate(V[f"{lab}_G_phi"]):
            a = ER.analyse_vector(M, phi)
            s = a["support"]
            print(f"{lab} mode {i + 1}: z {s['z_min']:.1f}-{s['z_max']:.1f} median {s['z_median']:.1f}, {s['n_nodes']} nodes, bending {a['family_shares']['bending_rotation']:.2f}, translation {a['family_shares']['translation']:.2f}")


if __name__ == "__main__":
    main()
