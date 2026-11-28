"""S41 (T63): the twist read ring of every strip, on the grouping of the tree on ``PYTHONPATH`` (HEAD or the working tree).

    scripts/aeroenv.sh env PYTHONPATH=$PWD V2_BLADE_CHORD_DIVISIONS=20 python tools/l7i_read_ring.py <out.json>

The production coupling mesh (``l7a_common.load_coupling``), the min-norm participant.  Per strip: the ring ``BEMFSIParticipant`` reads the
twist on (``_strip_ring_indices``: the group of the strip node nearest the strip centre), its node count and mean span, and the group whose mean
span is nearest the strip centre (what ``ForceProjector._station_ring_points`` picks for the chord frame); whether the two agree; whether the
read ring is a closed ring (cycle rank >= 1 of its element-edge graph); and a signature of its node ids (to compare a permuted order).
Also the group sizes of the strip (a ring that lost nodes to a neighbour shows as a size outlier) and ``projector._strip_ring_failures``.
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ["V2_BLADE_CHORD_DIVISIONS"] = "20"
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402
import numpy as np  # noqa: E402

from aeroelast.solvers.bem.force_projection import mesh_corner_edges  # noqa: E402


def cycle_rank(edges, nodes):
    nodes = np.asarray(sorted(int(i) for i in nodes))
    inside = np.isin(edges[:, 0], nodes) & np.isin(edges[:, 1], nodes)
    if not inside.any():
        return 0
    local = {int(g): i for i, g in enumerate(nodes)}
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    e = edges[inside]
    r = [local[int(a)] for a in e[:, 0]]
    cc = [local[int(b)] for b in e[:, 1]]
    g = coo_matrix((np.ones(len(r)), (r, cc)), shape=(len(nodes), len(nodes)))
    return int(len(r) - len(nodes) + connected_components(g, directed=False)[0])


def main(out_path):
    cfg, cmesh, viz, ep = c.load_coupling()
    prod = c.make_participant(cfg, cmesh, viz, None)
    proj = prod._projector
    X = np.asarray(prod._ref_coords)
    z = X[:, 2]
    ids = np.array([n.id for n in cmesh.nodes])
    edges = mesh_corner_edges(cmesh)
    rows = []
    for k, strip in enumerate(proj._strips):
        groups = proj._strip_ring_groups[k]
        read = np.asarray(prod._strip_ring_indices[k])
        if len(strip.node_indices) == 0:
            rows.append({"strip": k, "empty": True})
            continue
        mean_span = [float(z[strip.node_indices[g]].mean()) for g in groups]
        near = int(np.argmin([abs(m - proj._strips[k].r_center) for m in mean_span]))
        near_nodes = np.sort(strip.node_indices[groups[near]])
        rows.append(
            {
                "strip": k,
                "r_center": float(strip.r_center),
                "n_groups": len(groups),
                "group_sizes": [len(g) for g in groups],
                "read_n": int(len(read)),
                "read_z": float(z[read].mean()),
                "read_rank": cycle_rank(edges, read),
                "nearest_mean_n": int(len(near_nodes)),
                "nearest_mean_z": float(z[near_nodes].mean()),
                "agree": bool(np.array_equal(np.sort(read), near_nodes)),
                "read_sig": hashlib.sha1(np.sort(ids[read]).tobytes()).hexdigest()[:12],
            }
        )
    live = [r for r in rows if not r.get("empty")]
    doc = {
        "n_coupling_nodes": len(cmesh.nodes),
        "strips": rows,
        "n_agree": sum(r["agree"] for r in live),
        "n_strips": len(live),
        "n_read_open": sum(r["read_rank"] < 1 for r in live),
        "failures": sorted({f for per in proj._strip_ring_failures for f in per if f}),
    }
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    Path(out_path).write_text(json.dumps(doc, indent=1) + "\n")
    print(
        f"strips {doc['n_strips']}: read ring == nearest-mean ring in {doc['n_agree']}; read ring open {doc['n_read_open']}; failures {doc['failures']}"
    )
    odd = [r for r in live if not r["agree"] or r["read_rank"] < 1]
    for r in odd[:12]:
        print(
            f"  strip {r['strip']}: read n={r['read_n']} z={r['read_z']:.3f} rank={r['read_rank']} | nearest-mean n={r['nearest_mean_n']} z={r['nearest_mean_z']:.3f}"
        )


if __name__ == "__main__":
    main(sys.argv[1])
