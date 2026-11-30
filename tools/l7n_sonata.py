"""T71 / S48 (1): SONATA 2026 + ANBA4 on OUR v2 yaml, full 6x6 (K and M) per deck station, in the BeamDyn frame of the deck.

Runs in the ``sonata`` conda env (no ``aeroelast`` import).  Same settings as SONATA's own ``tests/regression/1_iea15mw`` (mesh 400, windIO ontology, BeamDyn
transform + twist rotation of ``SONATA.utl.beam_struct_eval``, which is the pipeline that wrote the official deck), applied to
``tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml`` (the repo's only blade input; sha256 is printed and stored).  One station per call so that a failing station
is isolated; each writes ``<out>/eta_<eta>/IEA-15-240-RWT_BeamDyn_Blade.dat`` (BeamDyn file, one station) and the merged S14-style table is built by ``tools/l7n_tables.py``.

    export E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig
    python tools/l7n_sonata.py <yaml> <out_dir> <eta,eta,...> [mesh_resolution] [variant]

``variant`` = ``noadh``: the yaml as WRITTEN.  SONATA adds an ``adhesive`` material at the trailing edge that no blade layer of the yaml uses (``IEA-15-240-RWT.yaml:1087``, defined only
as a material; L31/L23 of odd/tasks/l3-outboard-section-stiffness.md); its cells are deleted after meshing (``tools/l3_w1_sonata_variants.py`` procedure: cell deletion only, no ply
data touched) and ANBA4 runs on the edited mesh through the same ``beam_struct_eval``.
"""
import hashlib
import json
import os
import sys
import time
import traceback

import matplotlib

matplotlib.use("Agg")
import numpy as np  # noqa: E402
from SONATA.classBlade import Blade  # noqa: E402
from SONATA.utl.beam_struct_eval import beam_struct_eval  # noqa: E402

yaml_path, out_dir = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
etas = [float(s) for s in sys.argv[3].split(",")]
res = int(sys.argv[4]) if len(sys.argv) > 4 else 400
variant = sys.argv[5] if len(sys.argv) > 5 else "base"
os.makedirs(out_dir, exist_ok=True)
sha = hashlib.sha256(open(yaml_path, "rb").read()).hexdigest()
print("yaml", yaml_path, "sha256", sha[:12], "mesh", res, flush=True)
mu = np.array([1e-3] * 6)  # BeamDyn damping line only (irrelevant here, the harness uses its own damping)
status = {}
for eta in etas:
    d = os.path.join(out_dir, f"eta_{eta:.6f}")
    os.makedirs(d, exist_ok=True)
    if os.path.exists(os.path.join(d, "IEA-15-240-RWT_BeamDyn_Blade.dat")):
        status[f"{eta:.6f}"] = "cached"
        continue
    t0 = time.time()
    try:
        flags = {"flag_wt_ontology": True, "flag_ref_axes_wt": True, "attribute_str": "MatID", "flag_plotDisplacement": False, "flag_plotTheta11": False,
                 "flag_wf": False, "flag_lft": False, "flag_topo": True, "mesh_resolution": res, "flag_recovery": False, "c2_axis": False}
        job = Blade(name="IEA-15-240-RWT", filename=yaml_path, flags=flags, stations=[eta])
        job.blade_gen_section(topo_flag=True, mesh_flag=True, **({"split_quads": True} if variant != "base" else {}))
        if variant == "noadh":
            cs = job.sections[0][1]
            adh = {getattr(m, "name", k): k for k, m in job.materials.items()}["adhesive"]
            n0 = len(cs.mesh)
            cs.mesh = [c for c in cs.mesh if c.MatID != adh]
            print(f"noadh: cells {n0} -> {len(cs.mesh)}", flush=True)
        fd = dict(flags, flag_csv_export=False, flag_DeamDyn_def_transform=True, flag_write_BeamDyn=True, flag_write_BeamDyn_unit_convert="")
        beam_struct_eval("IEA-15-240-RWT", fd, {"Forces": [1.0, 1.0, 1.0], "Moments": [1.0, 1.0, 1.0]}, [eta], job, d, "IEA-15-240-RWT", mu)
        status[f"{eta:.6f}"] = f"ok {time.time() - t0:.0f}s"
    except Exception as e:  # noqa: BLE001
        traceback.print_exc()
        status[f"{eta:.6f}"] = f"FAILED {type(e).__name__}: {str(e)[:120]}"
    print(f"eta {eta:.6f}: {status[f'{eta:.6f}']}", flush=True)
json.dump({"yaml": yaml_path, "sha256": sha, "mesh_resolution": res, "variant": variant, "status": status}, open(os.path.join(out_dir, "status.json"), "w"), indent=1)
print("done", flush=True)
