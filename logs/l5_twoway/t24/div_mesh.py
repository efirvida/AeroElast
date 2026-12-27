"""L5 T24 divergence diagnostic, hypothesis 1: mesh realization of the four runs (read only).

usage: div_mesh.py [results_step]   (default 2)
Reads results/<step>/fields.vtu of A, B, C, D (the solid mesh with its point data; the points are the
reference nodes as saved by the post-processor), compares coordinates (node order as saved), connectivity,
cell types, and the node-sorted fingerprint (match by KD-tree nearest neighbour if the order differs).
Also: watchpoint tip coordinate at t=0 (fluid-mesh node), bem_sectional.csv geometry columns of the first window.
"""
import csv
import os
import sys

import meshio
import numpy as np
from scipy.spatial import cKDTree

R = os.path.join(os.environ["SCRATCH"], "l5_twoway")
RUNS = {
    "A": "t20/n20_sv_on-11778983",
    "B": "t24/n20_sv_kgu0-11779467",
    "C": "t24/n20_sv_kgu0_repeat-11779716",
    "D": "t24/n20_sv_kgu1_t22snap-11779762",
}


def load(k, step):
    m = meshio.read(os.path.join(R, RUNS[k], "results", str(step), "fields.vtu"))
    # the saved points are the deformed configuration (X0 + U): recover the reference nodes X0 = points - U
    m.points = m.points - m.point_data["U"]
    return m


def main():
    step = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    M = {k: load(k, step) for k in RUNS}
    ref = M["B"]
    print(f"== solid mesh from results/{step}/fields.vtu (reference B): {ref.points.shape[0]} nodes, "
          f"{sum(len(c.data) for c in ref.cells)} elements")
    for k in RUNS:
        m = M[k]
        same_n = m.points.shape == ref.points.shape
        dx = np.abs(m.points - ref.points).max() if same_n else float("nan")
        conn_eq = all(c1.type == c2.type and c1.data.shape == c2.data.shape and np.array_equal(c1.data, c2.data)
                      for c1, c2 in zip(m.cells, ref.cells)) and len(m.cells) == len(ref.cells)
        print(f"  {k}-B: nodes {m.points.shape[0]}, cells {[ (c.type, len(c.data)) for c in m.cells]}, "
              f"max|dX| (saved order) = {dx:.3e} m, connectivity identical = {conn_eq}")
        if same_n and dx > 0:
            d, idx = cKDTree(ref.points).query(m.points)
            print(f"      nearest-neighbour match: max distance {d.max():.3e} m, matching is a permutation = "
                  f"{len(set(idx.tolist())) == len(idx)}")
        # is the saved point set the reference or the deformed one: compare with the same run at another step
    for k in RUNS:
        m2 = load(k, 4)
        print(f"  {k}: X0 (points-U) at step {step} vs step 4 identical = {np.array_equal(M[k].points, m2.points)}"
              f" (max diff {np.abs(M[k].points - m2.points).max():.3e})")
    # total mass is not stored; per-element thickness / property arrays are not in the vtu (cell_data empty)
    print("  cell_data keys per run:", {k: list(M[k].cell_data.keys()) for k in RUNS})
    # sum of triangle/quad areas (reference geometry) as a thickness-independent fingerprint
    def area(m):
        P = m.points
        a = 0.0
        for c in m.cells:
            if c.type == "quad":
                q = P[c.data]
                a += 0.5 * np.linalg.norm(np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]), axis=1).sum()
            elif c.type == "triangle":
                q = P[c.data]
                a += 0.5 * np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1).sum()
        return a

    for k in RUNS:
        print(f"  {k}: total reference surface area = {area(M[k]):.10f} m^2")
    # watchpoint at t=0: coordinates of the fluid-mesh node
    print("\n== watchpoint (tip) coordinate at t=0 and first force sample")
    for k in RUNS:
        with open(os.path.join(R, RUNS[k], "precice-Solid-watchpoint-tip.log")) as f:
            next(f)
            l0 = next(f).split()
            l1 = next(f).split()
        print(f"  {k}: coord {l0[1:4]}  force(t=.01) {l1[4:7]}")
    # bem_sectional first window geometry
    print("\n== bem_fsi_results/0.01/bem_sectional.csv (first window) vs B: max |diff| per column")
    secs = {}
    for k in RUNS:
        with open(os.path.join(R, RUNS[k], "bem_fsi_results", "0.01", "bem_sectional.csv")) as f:
            rd = csv.reader(f)
            h = next(rd)
            a = np.array([[float(x) for x in r] for r in rd])
        secs[k] = (h, a)
    h0, aB = secs["B"]
    print("  columns:", h0[:14], "...", len(h0), "cols,", aB.shape[0], "strips")
    for k in "ACD":
        h, a = secs[k]
        d = np.abs(a - aB)
        print(f"  {k}-B: shape {a.shape} max abs diff overall {d.max():.3e}; per column (>0 only): "
              + ", ".join(f"{h[j]}={d[:, j].max():.2e}" for j in range(a.shape[1]) if d[:, j].max() > 0)[:600])


if __name__ == "__main__":
    main()
