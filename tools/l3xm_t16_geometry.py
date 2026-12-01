"""T16 (odd/tasks/l3-cross-model-multiblade.md, S13 a): section size of the shell mesh against the windIO yaml (outer shape), per ring near chosen span stations.

    scripts/aeroenv.sh python tools/l3xm_t16_geometry.py [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/iea34/t16/geometry

For the ring (``ring_ids_for_v2_mesh``) nearest to each eta: the principal-axis extents of its (x, y) node cloud (major = chord direction, minor = section depth; the mesh is the laminate
MID-surface, i.e. inset from the outer mould line by about the skin thickness, so the minor extent is expected slightly below the yaml's chord x rthick and the major one close to the chord)
against ``outer_shape.chord`` and ``chord * rthick`` of the yaml interpolated at that eta.  Writes ``<out-dir>/result.json`` and ``table.md``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import numpy as np

ETAS = (0.1, 0.2, 0.3, 0.5, 0.7, 0.85, 0.9, 0.93, 0.95, 0.96, 0.97, 0.98, 0.99, 0.995)


def principal_extents(xy):
    """(major, minor) extents of a 2D point cloud along its principal axes (max - min of the projections)."""
    xy = np.asarray(xy, float)
    d = xy - xy.mean(axis=0)
    w, v = np.linalg.eigh(np.cov(d.T))
    proj = d @ v
    return float(np.ptp(proj[:, 1])), float(np.ptp(proj[:, 0]))


def yaml_size(outer_shape, eta):
    """(chord, chord * rthick) of a windIO ``outer_shape`` at ``eta`` (linear interpolation of the grids)."""
    c = float(np.interp(eta, outer_shape["chord"]["grid"], outer_shape["chord"]["values"]))
    r = float(np.interp(eta, outer_shape["rthick"]["grid"], outer_shape["rthick"]["values"]))
    return c, c * r


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    t0 = time.time()
    import l3xm_t3_common as C
    import yaml
    from tests.support.v2_sectional import ring_ids_for_v2_mesh

    mesh, _props, ident = C.build_mesh(run)
    ring = ring_ids_for_v2_mesh(mesh)
    x = np.asarray(mesh.coords_array, float)
    zr = np.array([x[ring == r, 2].mean() for r in range(int(ring.max()) + 1)])
    outer = yaml.safe_load(Path(run.blade.yaml).read_text())["components"]["blade"]["outer_shape"]
    length = run.blade.blade_length_m
    rows = []
    for eta in ETAS:
        r = int(np.argmin(np.abs(zr - eta * length)))
        major, minor = principal_extents(x[ring == r, :2])
        chord, depth = yaml_size(outer, zr[r] / length)
        rows.append({"eta": eta, "ring": r, "z_m": float(zr[r]), "nodes": int((ring == r).sum()), "mesh_major_m": major, "mesh_minor_m": minor, "yaml_chord_m": chord, "yaml_depth_m": depth,
                     "major_over_chord": major / chord, "minor_over_depth": minor / depth})
    res = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "rows": rows, "elapsed_s": time.time() - t0}
    d = Path(a.out_dir)
    d.mkdir(parents=True, exist_ok=True)
    (d / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    lines = [f"# T16 section size, mesh against yaml, {run.blade.key} N{run.n}", "", f"mesh: {ident}", "", "| eta | z m | nodes | mesh chord m | yaml chord m | ratio | mesh depth m | yaml depth m | ratio |", "|---|---|---|---|---|---|---|---|---|"]
    lines += [f"| {r['eta']:g} | {r['z_m']:.2f} | {r['nodes']} | {r['mesh_major_m']:.3f} | {r['yaml_chord_m']:.3f} | {r['major_over_chord']:.3f} | {r['mesh_minor_m']:.3f} | {r['yaml_depth_m']:.3f} | "
              f"{r['minor_over_depth']:.3f} |" for r in rows]
    (d / "table.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
