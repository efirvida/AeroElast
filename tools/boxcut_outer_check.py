"""How much the outer part of `box_cut` matters: production BEM on the stored mean field of the closing coupled runs, with the twist beyond the last box section changed.

`anchored`: straight line from the last box section to the tip-cap section (the reviewed read). `held`: the rotation of the last box section kept to the tip. `far`: the line with twice the rise.
Uncoupled: the displacement is the same for all. Mean over 12 azimuths. Threshold (0.5 pp) and use: odd/tasks/dynamic-and-nonlinear-validation.md, L93.

Usage: PYTHONPATH=<folder with the ported aeroelast and the frozen _aeroelast> python tools/boxcut_outer_check.py n20|n30
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy.spatial import cKDTree

from aeroelast.cli.run_bem_fsi import _build_mesh
from aeroelast.solvers.bem import fsi_participant as fp

name, repo = sys.argv[1], Path(__file__).resolve().parents[1]
run = {"n20": "cut_n20-11800099", "n30": "cut_n30-11800097"}[name]
case = Path(os.environ["SCRATCH"]) / "l5_twoway/t126" / run / "case/fluid.yaml"
cfg = yaml.safe_load(case.read_text())
cfg["config_file"] = str(case.parent / cfg["config_file"])
cfg["output"]["folder"] = os.environ.get("TMPDIR", "/tmp") + "/unused"
mesh, full, *_ = _build_mesh(cfg, case)
means = np.load(repo / f"logs/l5_twoway/t128/cut_{name}/long/means.npz")
boxes = []


class Recorded(fp.BoxCut):
    def __init__(self, *args):
        super().__init__(*args)
        boxes.append(self)


fp.BoxCut = Recorded
bem = cfg["bem"]
print({k: v for k, v in bem.items() if isinstance(v, (int, float, str, bool))}, flush=True)


def loads(p, U, twist):
    """Mean over the azimuth of the nodal thrust, torque and flap moments of one blade at X + U, and of the integral of the BEM."""
    shape = type(p)._compute_deformed_geometry(p, U)
    p._compute_deformed_geometry = lambda _u: (shape[0], twist)
    rows = []
    for psi in np.arange(12) * 30.0:
        p._azimuth_deg = lambda psi=psi: float(psi)
        forces, res = p._compute_forces(U)
        x, n, s = p._ref_coords + U, p._normal_dir, p._span_dir
        chord = np.cross(s, n)
        z = x @ s
        fn, ft = forces @ n, forces @ chord
        rows.append([fn.sum(), np.cross(x, forces).sum(0) @ n, (fn * z).sum(), (fn * np.clip(z - 60.0, 0, None)).sum(), res.thrust, res.torque])
    del p._compute_deformed_geometry
    return np.mean(rows, 0)


out = {}
for estimator in ("flat_cut", "box_cut"):
    bem["twist_estimator"] = estimator
    p = fp.build_from_config(mesh, cfg, viz_mesh=full)
    omega = 2 * np.pi * 7.56 / 60
    print("omega of the participant", p._current_omega, "rad/s; set to", omega, flush=True)
    p._current_omega = omega
    dist, index = cKDTree(means["X"]).query(p._ref_coords)
    assert dist.max() < 1e-6
    U = means["U"][index]
    if not out:
        out["rigid"] = loads(p, np.zeros_like(U), p._ref_twist)
        out["flat_cut"] = loads(p, U, p._compute_deformed_geometry(U)[1])
        continue
    twist, box = p._compute_deformed_geometry(U)[1], boxes[-1]
    nodes, gains = box.operator(box.box_end)
    end = float(np.sum(gains * U[nodes]))
    outer = np.asarray(p._strip_centres) > box.box_end
    elastic = twist - p._ref_twist
    sign = np.sign(elastic[~outer][-1] * end)
    end *= sign
    print(f"box end {box.box_end:.2f} m: {np.degrees(end):+.3f} deg; last strip inside {np.degrees(elastic[~outer][-1]):+.3f}; strips beyond: {np.asarray(p._strip_centres)[outer].round(1)} read {np.degrees(elastic[outer]).round(3)} deg", flush=True)
    for label, factor in (("anchored", 1.0), ("held", 0.0), ("far", 2.0)):
        t = twist.copy()
        t[outer] = p._ref_twist[outer] + end + factor * (elastic[outer] - end)
        out[label] = loads(p, U, t)
R = out["rigid"]
print("percent of the rigid blade: nodal thrust, nodal torque, root flap moment, flap moment at 60 m, BEM thrust, BEM torque")
for k, v in out.items():
    print(f"{name} {k:9s} delta {(100 * (v / R - 1)).round(3)}")
for k in ("held", "far", "flat_cut"):
    print(f"{name} {k:9s} minus anchored {(100 * (out[k] - out['anchored']) / R).round(3)} pp")
(repo / f"logs/box_twist_read/outer_{name}.json").write_text(json.dumps({k: v.tolist() for k, v in out.items()}) + "\n")
