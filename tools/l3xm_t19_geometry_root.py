"""T19 (odd/tasks/l3-cross-model-multiblade.md, S15, question 1): size of the shell mesh section against the windIO outer shape through the root transition (z 0-14 m) of IEA-3.4, ring by ring.

    scripts/aeroenv.sh python tools/l3xm_t19_geometry_root.py [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/t19/geometry_root

T16 (``l3xm_t16_geometry``) read 14 rings of the blade and found, at eta 0.1 (z 5.97 m), a mesh depth 1.053 and chord 1.034 of the yaml (the mesh is the laminate MID-surface, so a depth below the yaml's is expected, above is not).
This tool reads EVERY ring with z <= ``--z-max`` (``ring_ids_for_v2_mesh``): node count, the principal-axis extents of its (x, y) cloud, the yaml chord and ``chord x rthick`` at the ring's z, and the z
spread of the ring's nodes (a ring whose nodes sit at several z is not one section).  Functions of ``l3xm_t16_geometry`` are reused.  Writes ``result.json`` and ``table.md``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import numpy as np


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--z-max", type=float, default=14.0)
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    t0 = time.time()
    import l3xm_t3_common as C
    import yaml
    from l3xm_t16_geometry import principal_extents, yaml_size
    from tests.support.v2_sectional import ring_ids_for_v2_mesh

    mesh, _props, ident = C.build_mesh(run)
    print(ident, flush=True)
    ring = ring_ids_for_v2_mesh(mesh)
    x = np.asarray(mesh.coords_array, float)
    length = run.blade.blade_length_m
    outer = yaml.safe_load(Path(run.blade.yaml).read_text())["components"]["blade"]["outer_shape"]
    rows = []
    for r in range(int(ring.max()) + 1):
        m = ring == r
        zr = float(x[m, 2].mean())
        if zr > a.z_max or m.sum() < 3:
            continue
        major, minor = principal_extents(x[m, :2])
        chord, depth = yaml_size(outer, zr / length)
        rows.append({"ring": r, "z_m": zr, "z_spread_m": float(np.ptp(x[m, 2])), "nodes": int(m.sum()), "mesh_major_m": major, "mesh_minor_m": minor, "yaml_chord_m": chord, "yaml_depth_m": depth,
                     "major_over_chord": major / chord, "minor_over_depth": minor / depth})
    res = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "z_max_m": a.z_max, "rows": rows, "elapsed_s": time.time() - t0}
    d = Path(a.out_dir)
    d.mkdir(parents=True, exist_ok=True)
    (d / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    lines = [f"# T19 root transition: mesh section vs yaml, {run.blade.key} N{run.n}, z <= {a.z_max} m", "", f"mesh: {ident}", "",
             "| ring | z m | z spread m | nodes | mesh chord m | yaml chord m | ratio | mesh depth m | yaml depth m | ratio |", "|---|---|---|---|---|---|---|---|---|---|"]
    lines += [f"| {r['ring']} | {r['z_m']:.2f} | {r['z_spread_m']:.3f} | {r['nodes']} | {r['mesh_major_m']:.3f} | {r['yaml_chord_m']:.3f} | {r['major_over_chord']:.3f} | {r['mesh_minor_m']:.3f} | {r['yaml_depth_m']:.3f} | "
              f"{r['minor_over_depth']:.3f} |" for r in rows]
    (d / "table.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
