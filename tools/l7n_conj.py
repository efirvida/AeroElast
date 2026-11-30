"""T71 / S48 (1): estimator-free twist read of the shell unit tip loads: the work-conjugate (Maxwell) twist at ring k.

``tools/l7n_unit.py`` reads twist with the ring's affine-fit rotation.  Here the read at ring k is f_k . u, with f_k the production minimum-norm distribution of a unit torque M_z at
the BeamDyn reference-axis point of the ring (K symmetric, so f_k . u(F_tip) = phi_conj(k) is the twist the tip load does against that torque; Maxwell reciprocity is exact, T67 /
``tools/l7l_comp.py`` ``conj``).  No section-rotation estimator, no weights.  Output per N: phi_conj(z_k) for the tip flap force, tip edge force and tip torque (K0), and the
D_F / GJ_eff / D_E of ``tools/l7n_report.py axis`` follow from the slopes.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7n_conj.py <N> <out.json>
"""
from __future__ import annotations

import json
import logging
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7k_shell as S  # noqa: E402
import l7n_unit as U  # noqa: E402
import twist_p1 as tp  # noqa: E402

bp = S.bp


def main():
    N, out_path = float(sys.argv[1]), Path(sys.argv[2])
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.ERROR)
    import aeroelast
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from l7l_rings import mesh_rings, skin_wall_edges
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    stamp(f"aeroelast.__file__ = {aeroelast.__file__}")
    mesh, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=N)
    stamp(f"shell mesh identity: {mesh_identity(mesh)}")
    span = np.array([0.0, 0.0, 1.0])
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(span), "properties": props}})
    X = np.asarray(mesh.coords_array, float)
    n = mesh.node_count
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    skin = np.unique(skin_wall_edges(mesh))
    rings = [r[np.isin(r, skin)] for r in mesh_rings(mesh)]
    rings = [r for r in rings if len(r) >= 8]
    zb = np.array([X[r, 2].mean() for r in rings])
    pick = [k for k in range(len(rings)) if 10.0 <= zb[k] <= 112.0][:: max(1, len(rings) // 60)]
    tipset = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    r0t = bp.ref_axis_mesh(kp_bd, float(X[tipset, 2].mean()))[0]

    def vec(f3):
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::6] = f3[:, d]
        return f

    tip_cols = []
    for load in U.LOADS:
        F, M = U.unit(load)
        f3 = np.zeros((n, 3))
        f3[tipset] = S.min_norm(X[tipset] - r0t, F, M)
        tip_cols.append(vec(f3))
    ring_f = []
    for k in pick:
        r = rings[k]
        r0 = bp.ref_axis_mesh(kp_bd, float(zb[k]))[0]
        f3 = np.zeros((n, 3))
        f3[r] = S.min_norm(X[r] - r0, np.zeros(3), np.array([0.0, 0.0, 1.0]))
        ring_f.append(vec(f3))
    K, Kg, Ksp, free = S.stiffness_pieces(asm, mesh, bp.OMEGA, float(bp.tp.HUB_RADIUS))
    st = S.Static(asm, K, free)
    doc = {"N": N, "z_ring": zb[pick].tolist(), "aeroelast_file": aeroelast.__file__, "loads": list(U.LOADS), "phi_conj": {}}
    for load, f in zip(U.LOADS, tip_cols):
        u = st.solve(f)
        doc["phi_conj"][load] = [float(fk @ u) for fk in ring_f]
        stamp(f"{load}: solved")
    doc["elapsed_s"] = time.time() - t0
    out_path.write_text(json.dumps(doc) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main()
