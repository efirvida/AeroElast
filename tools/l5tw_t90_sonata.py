"""L5 T90b (logs/l5_twoway/t90/README_b.md): read SONATA's OWN section outline and per-material cell areas, mesh only (no ANBA), exactly as the style-0 build meshes it.

Runs in the ``sonata`` conda env (SONATA c067e7a), like ``tools/l5tw_t84_sonata.py`` whose Blade flags, mesh resolution and ``cutoff_style`` keyword it reuses unchanged (``T84.blade_kwargs``), and the read-back of the style
of ``tools/l7n_sonata.py`` (``verify_cutoff_style``).  The stiffness tables of the same builds are written by ``tools/l7n_sonata.py`` itself (the adopted driver), not by this file.

    export E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig
    python tools/l5tw_t90_sonata.py outline <yaml> <out.json> <style> <eta,eta,...> [mesh_resolution]

Per station the json holds: ``outline`` (the section boundary SONATA was given, ``CBM.BoundaryBSplineLst``, 800 samples per curve, metres, CBM frame), ``seg0`` (the same read from ``SegmentLst[0].BSplineLst``), ``nodes`` (every distinct
mesh node, 6 decimals), the per-material cell areas, the layer table, and the summary of ``summarize`` (relative thickness of the outline and of the mesh, chord in metres).
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t84_gate as G  # noqa: E402
import l5tw_t84_sonata as T84  # noqa: E402
import l5tw_t90_blend as B  # noqa: E402
import l7n_sonata as L7  # noqa: E402


def summarize(outline, nodes) -> dict:
    """Relative thickness of the outline curve and of the mesh node cloud (unit-chord frame of the outline), and the chord length."""
    _, _, _, chord = B.frame_params(outline)
    return {"tc_outline": B.outline_tc(outline), "tc_mesh": B.mesh_tc(outline, nodes), "chord_m": chord, "n_outline": int(len(outline)), "n_nodes": int(len(nodes))}


def parse_args(argv) -> tuple:
    a = list(argv)
    if len(a) < 5 or a[0] != "outline":
        raise SystemExit(__doc__)
    try:
        style = L7.parse_cutoff_style(a[3])
    except ValueError as e:
        raise SystemExit(str(e)) from None
    return a[0], a[1], a[2], int(style), [float(v) for v in a[4].split(",")], int(a[5]) if len(a) > 5 else 400


def _sample(bsplines, per: int = 800) -> np.ndarray:
    pts = []
    for c in bsplines:
        u0, u1 = c.FirstParameter(), c.LastParameter()
        for u in np.linspace(u0, u1, per):
            p = c.Value(float(u))
            pts.append([p.X(), p.Y()])
    return np.asarray(pts, float)


def cmd_outline(yaml_path, out, style, etas, res):
    rows = {}
    for eta in etas:
        t0 = time.time()
        key = f"{eta:.6f}"
        try:
            job = T84._mesh(yaml_path, eta, style, res)
            L7.verify_cutoff_style(job, style, eta)
            sec = job.sections[0][1]
            errs = {}

            def attempt(label, fn):
                try:
                    return fn()
                except Exception as e:  # noqa: BLE001  (one failed extraction must not lose the others)
                    traceback.print_exc()
                    errs[label] = f"{type(e).__name__}: {str(e)[:120]}"
                    return None

            outline = attempt("outline", lambda: _sample(sec.BoundaryBSplineLst))
            seg0 = attempt("seg0", lambda: _sample(sec.SegmentLst[0].BSplineLst))
            nodes = {}
            for c in sec.mesh:
                for nd in c.nodes:
                    x, y = nd.coordinates
                    nodes[(round(x, 6), round(y, 6))] = 1
            nodes = np.asarray(list(nodes), float)
            ref = outline if outline is not None else (seg0 if seg0 is not None else nodes)  # the frame of the summary: the boundary if it could be read, else the mesh node cloud
            names = [f"{k}:{getattr(m, 'name', str(k))}" for k, m in job.materials.items()]
            mat = np.array([c.MatID for c in sec.mesh])
            area = np.array([c.area for c in sec.mesh])
            lay = [[si, int(L.ID), float(L.S1), float(L.S2), float(L.thickness), int(L.MatID), str(L.name)] for si, seg in enumerate(sec.SegmentLst) for L in seg.LayerLst]
            rec = {"status": f"ok {time.time() - t0:.0f}s", "cells": int(len(mat)), "areas": G.material_areas(mat, area, names), "total": float(area.sum()), "layers": lay,
                   "outline": None if outline is None else np.round(outline, 8).tolist(), "seg0": None if seg0 is None else np.round(seg0, 8).tolist(), "nodes": nodes.tolist(),
                   "summary": summarize(ref, nodes), "summary_seg0": None if seg0 is None else summarize(seg0, nodes), "frame_from": "outline" if outline is not None else ("seg0" if seg0 is not None else "nodes"), "errors": errs}
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            rec = {"status": f"FAILED {type(e).__name__}: {str(e)[:160]}"}
        rows[key] = rec
        s = rec.get("summary", {})
        print(f"eta {key} style {style}: {rec['status']} tc_outline {s.get('tc_outline', float('nan')):.5f} tc_mesh {s.get('tc_mesh', float('nan')):.5f} chord {s.get('chord_m', float('nan')):.4f}", flush=True)
    sha = hashlib.sha256(Path(yaml_path).read_bytes()).hexdigest()
    Path(out).write_text(json.dumps({"yaml": str(yaml_path), "sha256": sha, "cutoff_style": style, "mesh_resolution": res, "stations": rows}))
    print("done", flush=True)


def main(argv=None) -> int:
    cmd, yaml_path, out, style, etas, res = parse_args(sys.argv[1:] if argv is None else argv)
    cmd_outline(str(Path(yaml_path).resolve()), out, style, etas, res)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
