"""T19 (odd/tasks/l3-cross-model-multiblade.md, S15, question 1): is the shell mesh of IEA-3.4 N20 a connected surface where its flap EI reads far below its own CLT?

    scripts/aeroenv.sh python tools/l3xm_t19_mesh_topology.py [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/t19/topology

The pure-moment FE EI (``l3xm_t19_puremoment``) is 0.48-0.66 of the CLT of the same mesh at z 2.7-7.1 m.  A tear (panels meeting at coincident but different nodes, or a missing seam) would remove
stiffness from the FE and not from the plane-cut CLT.  Two checks on the mesh the solvers use (``l3xm_t3_common.build_mesh``, identity printed):

* **edge use**: every element edge as a pair of corner node ids; counts 1 (free), 2 (shared), 3+ (T junction: skin-web), by z band.  A closed shell with webs has free edges only on the root and tip rings.
* **coincident nodes**: corner nodes closer than ``tol`` to another node but with a different id (a duplicated seam), by z band.

Writes ``<out-dir>/result.json`` and ``table.md``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from collections import Counter
from pathlib import Path

import l3xm_blade as B
import numpy as np


def edge_counts(corner_ids):
    """``Counter`` of the undirected corner-node-id edges of elements given as sequences of corner ids (a triangle has 3 edges, a quad 4)."""
    c = Counter()
    for ids in corner_ids:
        n = len(ids)
        for k in range(n):
            a, b = ids[k], ids[(k + 1) % n]
            c[(a, b) if a < b else (b, a)] += 1
    return c


def coincident_pairs(xyz, tol):
    """Index pairs (i < j) of points closer than ``tol`` (hash on a ``tol`` grid; the 27 neighbouring cells)."""
    cell = np.floor(xyz / tol).astype(np.int64)
    table = {}
    for i, c in enumerate(map(tuple, cell)):
        table.setdefault(c, []).append(i)
    out = []
    for i, c in enumerate(map(tuple, cell)):
        for d in np.ndindex(3, 3, 3):
            for j in table.get((c[0] + d[0] - 1, c[1] + d[1] - 1, c[2] + d[2] - 1), ()):
                if j > i and np.linalg.norm(xyz[i] - xyz[j]) < tol:
                    out.append((i, j))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--tol", type=float, default=1e-5, help="coincidence tolerance [m]")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    t0 = time.time()
    import l3xm_t3_common as C

    mesh, _props, ident = C.build_mesh(run)
    print(ident, flush=True)
    idx = mesh.node_id_to_index
    x = np.asarray(mesh.coords_array, float)
    length = run.blade.blade_length_m
    ec = edge_counts([[idx[n] for n in e.node_ids] for e in mesh.elements])
    hist = Counter(ec.values())
    free = [k for k, v in ec.items() if v == 1]
    over = [k for k, v in ec.items() if v >= 3]
    clip = lambda z: np.clip(z, 0.0, length)  # noqa: E731  (the root ring sits at z = -4e-4 m and the tip ring at 63.003 m)
    zfree = clip(np.array([0.5 * (x[a_, 2] + x[b_, 2]) for a_, b_ in free]))
    zover = clip(np.array([0.5 * (x[a_, 2] + x[b_, 2]) for a_, b_ in over])) if over else np.array([])
    bands = np.linspace(0.0, length, 22)
    bandrows = []
    for lo, hi in zip(bands[:-1], bands[1:], strict=True):
        bandrows.append({"z_lo": float(lo), "z_hi": float(hi), "free_edges": int(((zfree >= lo) & (zfree < hi)).sum() + (hi == bands[-1]) * (zfree == hi).sum()),
                         "t_junction_edges": int(((zover >= lo) & (zover < hi)).sum())})
    pairs = coincident_pairs(x, a.tol)
    zp = np.array([0.5 * (x[i, 2] + x[j, 2]) for i, j in pairs]) if pairs else np.array([])
    res = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "n_nodes": int(len(x)), "n_elements": len(mesh.elements),
           "edge_use_histogram": {str(k): v for k, v in sorted(hist.items())}, "n_free_edges": len(free), "free_edges_root_ring_z_lt_0.01": int((zfree < 0.01).sum()), "free_edges_tip_ring_z_gt_62.9": int((zfree > 62.9).sum()), "free_edge_z_min": float(zfree.min()) if len(free) else None,
           "free_edge_z_max": float(zfree.max()) if len(free) else None, "bands": bandrows, "tol_m": a.tol, "n_coincident_pairs": len(pairs),
           "coincident_z": sorted(np.round(zp, 3).tolist())[:200], "elapsed_s": time.time() - t0}
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    L = [f"# T19 mesh topology {run.blade.key} N{run.n}", "", f"mesh: {ident}", "", f"corner-edge use (count: edges): {res['edge_use_histogram']}; free edges {len(free)}, z of free edges {res['free_edge_z_min']} .. {res['free_edge_z_max']} m;",
         f"coincident corner-node pairs (< {a.tol} m): {len(pairs)}", "", "| z band m | free edges | T-junction edges (3+) |", "|---|---|---|"]
    L += [f"| {r['z_lo']:.2f}-{r['z_hi']:.2f} | {r['free_edges']} | {r['t_junction_edges']} |" for r in bandrows]
    (out / "table.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
