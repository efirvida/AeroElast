#!/usr/bin/env python
"""Quality report of a gmsh blade mesh (measurement only): leading-edge faceting, mid-surface steps, size jumps, t/h, triangles.

  python tools/gmsh_mesh_quality.py --yaml tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml --chord-divisions 20 \\
      [--span-aspect 1] [--cache FILE.npz] [--out FILE.json]

``--cache`` reads the mesh arrays from FILE.npz when it exists and writes them there otherwise (the mesher takes minutes).
Definitions: ``aeroelast.core.mesh.gmsh_quality``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from aeroelast.core.mesh.gmsh_quality import format_report, mesh_quality_report


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--yaml", type=Path)
    ap.add_argument("--chord-divisions", type=float, default=20)
    ap.add_argument("--span-aspect", type=float, default=1.0)
    ap.add_argument("--cache", type=Path)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args(argv)
    if args.cache and args.cache.exists():
        with np.load(args.cache, allow_pickle=False) as data:
            arrays = {k: data[k] for k in data.files}
    else:
        if args.yaml is None:
            ap.error("--yaml is required when there is no cache to read")
        from aeroelast.core.mesh.gmsh_blade import GmshBladeMesh

        arrays = GmshBladeMesh(str(args.yaml), chord_divisions=args.chord_divisions, span_aspect=args.span_aspect)._arrays()
        if args.cache:
            args.cache.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(args.cache, **arrays)
    report = mesh_quality_report(arrays)
    print(format_report(report))
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
