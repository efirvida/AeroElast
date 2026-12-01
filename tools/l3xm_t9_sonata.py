"""L3 cross-model T9: SONATA 2026 + ANBA4 on ONE blade yaml (IEA-22 windIO 2.0, IEA-3.4 windIO 2.1.1, IEA-15), full 6x6 per station.

Generalised copy of ``tools/l7n_sonata.py`` (which is hard-wired to IEA-15): the yaml and the blade name come from the arguments, the
output file is ``<name>_BeamDyn_Blade.dat`` per station, and a ``status.json`` with the sha256 of the yaml, the wall time per station,
the cell counts and the materials seen is written.  Same settings as SONATA's ``tests/regression/1_iea15mw`` (mesh 400, windIO ontology,
BeamDyn transform + twist rotation of ``SONATA.utl.beam_struct_eval``).  Runs in the ``sonata`` conda env (no ``aeroelast`` import).

    export E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig
    python tools/l3xm_t9_sonata.py <yaml> <out_dir> <eta,eta,...> [mesh_resolution] [variant]

``variant`` = ``base``: SONATA as it meshes the yaml (its own TE adhesive, when the yaml defines an ``adhesive`` material);
``noadh``: the yaml as WRITTEN, the adhesive cells deleted after meshing (``tools/l3_w1_sonata_variants.py`` procedure: cell deletion
only, no ply data touched) and ANBA4 runs on the edited mesh through the same ``beam_struct_eval``.  If the yaml defines no
``adhesive`` material (any capitalisation), ``noadh`` deletes nothing (``info.adhesive_material`` false) and the base result stands for both.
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
import windIO  # noqa: E402

# windIO.validate defaults to restrictive=True (no property outside the schema).  The official IEA-22 (windIO 2.0) and IEA-3.4
# (windIO 2.1.1) yamls carry keys outside the turbine schema of the installed windIO 2.1.1 (IEA-22: control.max_allowable_blade_tip_speed,
# control.peak_thrust_shaving; IEA-3.4: the same tip-speed key plus ~50 generator design keys under components.drivetrain.generator), none of
# them in the blade.  Validation stays on (required keys, types, enums) with restrictive=False; the yaml is read as is, nothing is edited.
_validate = windIO.validate
windIO.validate = lambda *a, **k: _validate(*a, **{**k, "restrictive": False})
from SONATA.classBlade import Blade  # noqa: E402
from SONATA.utl.beam_struct_eval import beam_struct_eval  # noqa: E402

yaml_path, out_dir = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
name = os.path.basename(yaml_path).rsplit(".", 1)[0]
etas = [float(s) for s in sys.argv[3].split(",")]
res = int(sys.argv[4]) if len(sys.argv) > 4 else 400
variant = sys.argv[5] if len(sys.argv) > 5 else "base"
os.makedirs(out_dir, exist_ok=True)
sha = hashlib.sha256(open(yaml_path, "rb").read()).hexdigest()
print("yaml", yaml_path, "sha256", sha[:12], "mesh", res, flush=True)
mu = np.array([1e-3] * 6)  # BeamDyn damping line only (irrelevant here, the harness uses its own damping)
status = {}
info = {}
seconds = {}
for eta in etas:
    d = os.path.join(out_dir, f"eta_{eta:.6f}")
    os.makedirs(d, exist_ok=True)
    if os.path.exists(os.path.join(d, f"{name}_BeamDyn_Blade.dat")):
        status[f"{eta:.6f}"] = "cached"
        continue
    t0 = time.time()
    try:
        flags = {"flag_wt_ontology": True, "flag_ref_axes_wt": True, "attribute_str": "MatID", "flag_plotDisplacement": False, "flag_plotTheta11": False,
                 "flag_wf": False, "flag_lft": False, "flag_topo": True, "mesh_resolution": res, "flag_recovery": False, "c2_axis": False}
        job = Blade(name=name, filename=yaml_path, flags=flags, stations=[eta])
        job.blade_gen_section(topo_flag=True, mesh_flag=True, **({"split_quads": True} if variant != "base" else {}))
        if variant == "noadh":
            cs = job.sections[0][1]
            ids = {getattr(m, "name", k): k for k, m in job.materials.items()}
            n0 = len(cs.mesh)
            adh = [k for n, k in ids.items() if str(n).lower() == "adhesive"]   # 'adhesive' (IEA-15, IEA-3.4) or 'Adhesive' (IEA-22)
            if adh:
                cs.mesh = [c for c in cs.mesh if c.MatID != adh[0]]
            print(f"noadh: materials {sorted(ids)}; cells {n0} -> {len(cs.mesh)}", flush=True)
            info[f"{eta:.6f}"] = {"cells": n0, "cells_after": len(cs.mesh), "adhesive_material": bool(adh)}
        fd = dict(flags, flag_csv_export=False, flag_DeamDyn_def_transform=True, flag_write_BeamDyn=True, flag_write_BeamDyn_unit_convert="")
        beam_struct_eval(name, fd, {"Forces": [1.0, 1.0, 1.0], "Moments": [1.0, 1.0, 1.0]}, [eta], job, d, name, mu)
        seconds[f"{eta:.6f}"] = round(time.time() - t0, 1)
        status[f"{eta:.6f}"] = f"ok {time.time() - t0:.0f}s"
    except Exception as e:  # noqa: BLE001
        traceback.print_exc()
        status[f"{eta:.6f}"] = f"FAILED {type(e).__name__}: {str(e)[:120]}"
    print(f"eta {eta:.6f}: {status[f'{eta:.6f}']}", flush=True)
json.dump({"yaml": yaml_path, "sha256": sha, "mesh_resolution": res, "variant": variant, "status": status, "seconds": seconds, "info": info, "name": name}, open(os.path.join(out_dir, "status.json"), "w"), indent=1)
print("done", flush=True)
