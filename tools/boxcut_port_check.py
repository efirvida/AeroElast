"""Twists of `box_cut` and `flat_cut` with the code of the closing coupled runs plus the ported read, against those of the reviewed version (logs/box_twist_read/reads_<mesh>.json).

Usage: PYTHONPATH=<folder with the ported aeroelast and the frozen _aeroelast> python tools/boxcut_port_check.py n20|n30
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy.spatial import cKDTree

import _aeroelast
import aeroelast
from aeroelast.cli.run_bem_fsi import _build_mesh
from aeroelast.solvers.bem import fsi_participant as fp

name, repo = sys.argv[1], Path(__file__).resolve().parents[1]
run = {"n20": "cut_n20-11800099", "n30": "cut_n30-11800097"}[name]
case = Path(os.environ["SCRATCH"]) / "l5_twoway/t126" / run / "case/fluid.yaml"
cfg = yaml.safe_load(case.read_text())
cfg["config_file"] = str(case.parent / cfg["config_file"])
cfg["output"]["folder"] = os.environ.get("TMPDIR", "/tmp") + "/unused"
print("aeroelast", aeroelast.__file__, "| extension", _aeroelast.__file__, "| key in the case:", cfg["bem"].get("twist_estimator"), flush=True)
mesh, full, *_ = _build_mesh(cfg, case)
print("mesh built", len(mesh.nodes), flush=True)
means = np.load(repo / f"logs/l5_twoway/t128/cut_{name}/long/means.npz")
want = json.loads((repo / f"logs/box_twist_read/reads_{name}.json").read_text())["elastic_deg"]
worst = 0.0
for estimator in ("flat_cut", "box_cut"):
    cfg["bem"]["twist_estimator"] = estimator
    p = fp.build_from_config(mesh, cfg, viz_mesh=full)
    dist, index = cKDTree(means["X"]).query(p._ref_coords)
    assert dist.max() < 1e-6, dist.max()
    _, twist = p._compute_deformed_geometry(means["U"][index])
    d = np.abs(np.degrees(twist - p._ref_twist) - np.array(want[estimator])).max()
    worst = max(worst, d)
    print(f"{name} {estimator}: largest difference over {len(twist)} strips {d:.2e} deg", flush=True)
cfg["bem"]["twist_estimator"] = "box_cut_held"
h = fp.build_from_config(mesh, cfg, viz_mesh=full)
held = np.degrees(h._compute_deformed_geometry(means["U"][index])[1] - h._ref_twist)
box = np.degrees(twist - p._ref_twist)
z = np.asarray(h._strip_centres)
same = np.abs(held - box) < 1e-12
print(f"{name} box_cut_held: equal to box_cut on {same.sum()} strips up to z {z[same].max():.1f} m; beyond it {held[~same].round(3)} deg against {box[~same].round(3)}")
print("EQUAL" if worst < 1e-9 else "DIFFERENT")
