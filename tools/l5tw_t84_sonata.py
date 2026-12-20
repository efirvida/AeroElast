"""L5 T84 step 2: SONATA 2026 (c067e7a) + ANBA4 (9204862) on the repo yaml with an explicit ``cutoff_style`` (cutoff.py: 0 step, 1 linear, 2 round = SONATA's default, 3 Bezier).

Everything else is the pipeline of ``tools/l7n_sonata.py`` (same flags, mesh 400, SONATA's own TE adhesive, ``beam_struct_eval`` BeamDyn frame + twist rotation); the only change is the
keyword ``cutoff_style`` of the ``Blade(...)`` constructor, which SONATA documents and ``l7n_sonata.py`` never passes (so SONATA's default 2 rounded every layer end).  Runs in the ``sonata`` conda env.

    export E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig
    python tools/l5tw_t84_sonata.py areas  <yaml> <out.json> <style> <eta,eta,...> [mesh_resolution]   # mesh only: cell area per material, CarbonUD layer table
    python tools/l5tw_t84_sonata.py tables <yaml> <out_dir>  <style> <eta,eta,...> [mesh_resolution]   # + ANBA4: one BeamDyn station file per eta, as l7n_sonata.py
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
import time
import traceback
from pathlib import Path

STYLES = (0, 1, 2, 3)


def blade_flags(res: int = 400) -> dict:
    return {
        "flag_wt_ontology": True,
        "flag_ref_axes_wt": True,
        "attribute_str": "MatID",
        "flag_plotDisplacement": False,
        "flag_plotTheta11": False,
        "flag_wf": False,
        "flag_lft": False,
        "flag_topo": True,
        "mesh_resolution": res,
        "flag_recovery": False,
        "c2_axis": False,
    }


def blade_kwargs(yaml_path, eta: float, style: int, res: int = 400) -> dict:
    if int(style) not in STYLES:
        raise ValueError(f"cutoff_style {style} is not one of the styles of cutoff.py {STYLES}")
    return {"name": "IEA-15-240-RWT", "filename": str(yaml_path), "flags": blade_flags(res), "stations": [eta], "cutoff_style": int(style)}


def _mesh(yaml_path, eta, style, res):
    import matplotlib

    matplotlib.use("Agg")
    from SONATA.classBlade import Blade

    job = Blade(**blade_kwargs(yaml_path, eta, style, res))
    job.blade_gen_section(topo_flag=True, mesh_flag=True)
    return job


def cmd_areas(yaml_path, out, style, etas, res):
    import numpy as np

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import l5tw_t84_gate as G

    rows = {}
    for eta in etas:
        t0 = time.time()
        try:
            job = _mesh(yaml_path, eta, style, res)
            sec = job.sections[0][1]
            names = [f"{k}:{getattr(m, 'name', str(k))}" for k, m in job.materials.items()]
            mat = np.array([c.MatID for c in sec.mesh])
            area = np.array([c.area for c in sec.mesh])
            lay = [
                [si, int(L.ID), float(L.S1), float(L.S2), float(L.thickness), int(L.MatID), str(L.name)]
                for si, seg in enumerate(sec.SegmentLst)
                for L in seg.LayerLst
            ]
            rows[f"{eta:.6f}"] = {"status": f"ok {time.time() - t0:.0f}s", "cells": int(len(mat)), "areas": G.material_areas(mat, area, names), "total": float(area.sum()), "layers": lay}
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            rows[f"{eta:.6f}"] = {"status": f"FAILED {type(e).__name__}: {str(e)[:160]}"}
        print(f"eta {eta:.6f} style {style}: {rows[f'{eta:.6f}']['status']}", flush=True)
    sha = hashlib.sha256(Path(yaml_path).read_bytes()).hexdigest()
    Path(out).write_text(json.dumps({"yaml": str(yaml_path), "sha256": sha, "cutoff_style": style, "mesh_resolution": res, "stations": rows}, indent=1))


def cmd_tables(yaml_path, out_dir, style, etas, res):
    import numpy as np
    from SONATA.utl.beam_struct_eval import beam_struct_eval

    out_dir = os.path.abspath(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    mu = np.array([1e-3] * 6)
    status = {}
    for eta in etas:
        d = os.path.join(out_dir, f"eta_{eta:.6f}")
        os.makedirs(d, exist_ok=True)
        if os.path.exists(os.path.join(d, "IEA-15-240-RWT_BeamDyn_Blade.dat")):
            status[f"{eta:.6f}"] = "cached"
            continue
        t0 = time.time()
        try:
            job = _mesh(yaml_path, eta, style, res)
            fd = dict(blade_flags(res), flag_csv_export=False, flag_DeamDyn_def_transform=True, flag_write_BeamDyn=True, flag_write_BeamDyn_unit_convert="")
            beam_struct_eval("IEA-15-240-RWT", fd, {"Forces": [1.0, 1.0, 1.0], "Moments": [1.0, 1.0, 1.0]}, [eta], job, d, "IEA-15-240-RWT", mu)
            status[f"{eta:.6f}"] = f"ok {time.time() - t0:.0f}s"
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            status[f"{eta:.6f}"] = f"FAILED {type(e).__name__}: {str(e)[:120]}"
        print(f"eta {eta:.6f}: {status[f'{eta:.6f}']}", flush=True)
    sha = hashlib.sha256(Path(yaml_path).read_bytes()).hexdigest()
    Path(out_dir, "status.json").write_text(json.dumps({"yaml": str(yaml_path), "sha256": sha, "cutoff_style": style, "mesh_resolution": res, "status": status}, indent=1))
    print("done", flush=True)


def main(argv=None) -> int:
    a = list(sys.argv[1:] if argv is None else argv)
    if len(a) < 5 or a[0] not in ("areas", "tables"):
        print(__doc__)
        return 2
    cmd, yaml_path, out, style = a[0], os.path.abspath(a[1]), a[2], int(a[3])
    etas = [float(v) for v in a[4].split(",")]
    res = int(a[5]) if len(a) > 5 else 400
    (cmd_areas if cmd == "areas" else cmd_tables)(yaml_path, out, style, etas, res)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
