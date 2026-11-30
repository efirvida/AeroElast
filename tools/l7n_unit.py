"""T71 / S48 (1): shell unit TIP loads (flap force, edge force, torque) -> flap / edge / twist profile at EVERY physical ring, K0 (non-rotating) and K2 (rated K_eff).

The response-based elastic axis of a cantilever needs the twist RATE along the span (``tools/l7n_report.py``): the T67 compliance blocks read only 9 stations.  Same
construction as ``tools/l7l_comp.py`` (production minimum-norm distribution on the TipNodes set, force at the BeamDyn reference-axis point r0 with no couple about it;
gmsh chord-scaled mid-surface at chord division N; ``l7l_rings`` frozen ring helpers) but the read is the whole ring list:

  twist  ``eq``  / ``skin``  in-plane affine-fit rotation about +z of the ring's skin nodes (``ring_section_rotation``; equal / skin wall-length weights),
  flap / edge  mean nodal displacement of the ring.

By linearity a force F at offset d from r0 gives phi_F + d phi_M: the zero-twist (elastic-axis) point of every station follows from these three responses.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7n_unit.py <N> <out.json>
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
import twist_p1 as tp  # noqa: E402

bp = S.bp
REPO = S.REPO
LOADS = ("flap", "edge", "tors")


def unit(load):
    F, M = np.zeros(3), np.zeros(3)
    if load == "flap":
        F[1] = 1.0
    elif load == "edge":
        F[0] = 1.0
    else:
        M[2] = 1.0
    return F, M


def main():
    N = float(sys.argv[1])
    out_path = Path(sys.argv[2])
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.ERROR)
    import aeroelast
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths
    from l7l_rings import mesh_rings, skin_wall_edges
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    stamp(f"aeroelast.__file__ = {aeroelast.__file__}")
    mesh, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=N)
    key = (getattr(mesh, "v2_info", {}) or {}).get("cache_key", "?")
    stamp(f"shell mesh identity: {mesh_identity(mesh)}; nodes {mesh.node_count}; cache key {key}; chord_divisions {N:g}")
    span = np.array([0.0, 0.0, 1.0])
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(span), "properties": props}})
    X = np.asarray(mesh.coords_array, float)
    n_full = mesh.node_count
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    edges = skin_wall_edges(mesh)
    skin = np.unique(edges)
    rings = [r[np.isin(r, skin)] for r in mesh_rings(mesh)]
    rings = [r for r in rings if len(r) >= 8]
    zb = np.array([X[r, 2].mean() for r in rings])
    wsk = [ring_tributary_lengths(r, edges, X) for r in rings]
    tipset = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    z_tip = float(X[tipset, 2].mean())
    r0t = bp.ref_axis_mesh(kp_bd, z_tip)[0]
    stamp(f"{len(rings)} physical rings (>= 8 skin nodes), z {zb.min():.2f}..{zb.max():.2f}; ring node count min/max {min(map(len, rings))}/{max(map(len, rings))}; tip z {z_tip:.3f}")

    def vec(f3):
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::6] = f3[:, d]
        return f

    cols = []
    for load in LOADS:
        F, M = unit(load)
        f3 = np.zeros((n_full, 3))
        f3[tipset] = S.min_norm(X[tipset] - r0t, F, M)
        cols.append(vec(f3))
    K, Kg, Ksp, free = S.stiffness_pieces(asm, mesh, bp.OMEGA, float(bp.tp.HUB_RADIUS))
    stamp(f"stiffness pieces assembled; free dofs {len(free)}")
    doc = {"N": N, "cache_key": key, "n_nodes": int(n_full), "aeroelast_file": aeroelast.__file__, "jobid": os.environ.get("SLURM_JOB_ID"), "z_tip": z_tip,
           "z_ring": zb.tolist(), "ring_n_nodes": [len(r) for r in rings], "loads": list(LOADS),
           "units": "flap/edge m per N (N m for tors), twist rad per N (N m); profile[state][load][read] over the rings", "profile": {}}
    for kn, mat in (("K0", K), ("K2", (K + Kg + Ksp).tocsr())):
        st = S.Static(asm, mat, free)
        stamp(f"{kn} factorised")
        rec = {}
        for load, f in zip(LOADS, cols):
            u = st.solve(f)
            U = np.column_stack([u[d::6] for d in range(3)])
            eq, sk, fl, ed = [], [], [], []
            for r, w in zip(rings, wsk):
                a = ring_section_rotation(X[r], U[r], span)
                b = ring_section_rotation(X[r], U[r], span, weights=w)
                eq.append(np.nan if a is None else float(a))
                sk.append(np.nan if b is None else float(b))
                fl.append(float(U[r, 1].mean()))
                ed.append(float(U[r, 0].mean()))
            rec[load] = {"twist_eq": eq, "twist_skin": sk, "flap": fl, "edge": ed}
            stamp(f"{kn}/{load}: tip-nearest ring flap {fl[-1]:.4e} edge {ed[-1]:.4e} twist eq {eq[-1]:.4e} skin {sk[-1]:.4e}")
        doc["profile"][kn] = rec
        del st
    doc["elapsed_s"] = time.time() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main()
