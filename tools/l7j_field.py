"""S42 (T65): dump the rated shell displacement field and the production read rings, to evaluate section-rotation estimators offline.

    scripts/aeroenv.sh env PYTHONPATH=$PWD V2_BLADE_CHORD_DIVISIONS=20 python tools/l7j_field.py <out_dir>

Same configuration as ``tools/l7a_run.py base`` (L93/L105: gmsh N20 AR 1 skin=mid, rated K+K_G+K_SP 7.56 rpm, gravity off, no precone,
S40 load frame, 36-azimuth mean load).  Writes ``<out_dir>/field_{min_norm,wall_flow}.npz``: ``X`` (coupling-node reference coords),
``U`` (coupling-node displacement), ``ring_flat`` / ``ring_len`` (the production read ring of every strip, node indices), ``z`` (strip z).
The displacement does not depend on the section-rotation estimator (it is read after the solve).
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ["V2_BLADE_CHORD_DIVISIONS"] = "20"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402
import l7a_run as r  # noqa: E402
import numpy as np  # noqa: E402


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    mesh, props, asm = r.build_structure("base")
    cfg, cmesh, viz, ep_avail = c.load_coupling()
    ep_use = c.restrict_props(props, cmesh)
    hub = r.bp.tp.HUB_RADIUS
    K, free = r.bp.rotating_keff(asm, mesh, r.bp.OMEGA, hub)
    from run_s5_oneway import solve_static  # noqa: PLC0415

    for tag, ep in (("min_norm", None), ("wall_flow", ep_avail or ep_use)):
        prod = c.make_participant(cfg, cmesh, viz, ep)
        idx = c.coupling_index(prod, mesh)
        f_cpl, _ = c.mean_load(prod)
        f3 = c.to_full(f_cpl, idx, mesh.node_count)
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::asm.dofs_per_node] = f3[:, d]
        u_full = solve_static(asm, K, free, f)
        Uc = np.column_stack([u_full[d::6] for d in range(3)])[idx]
        rings = [np.asarray(x) for x in prod._strip_ring_indices]
        np.savez(out / f"field_{tag}.npz", X=np.asarray(prod._ref_coords), U=Uc, ring_flat=np.concatenate(rings),
                 ring_len=np.array([len(x) for x in rings]), z=c.ring_z(prod))
        print(tag, "saved", Uc.shape, len(rings), "rings", flush=True)


if __name__ == "__main__":
    main()
