"""T4 C10 attribution check (RESULT section 9): the AeroDyn-load path of `tools/l5tw_t5f_cross.py:97-136` ALONE (no shell, no BeamDyn): `f_ad` resultant = sum of `prod._projector.project(...)`.
usage: [PYTHONPATH=<snapshot>/src:$PWD] scripts/aeroenv.sh python logs/sonata_style0/t4/c10/ad_path_check.py <label> <out.json>"""
import dataclasses, json, logging, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, "tools")
label, out = sys.argv[1], Path(sys.argv[2])
REVERT_C1 = len(sys.argv) > 3 and sys.argv[3] == "revert-strip-length"
t0 = time.time()
logging.getLogger().setLevel(logging.WARNING)
import l5_oneway_bd_parity as bp
import l5tw_t5d_core as C
import l5tw_t5d_defs as D
import l7a_common as c
import aeroelast
from aeroelast.cli.run_bem_fsi import _build_mesh

import os
of = D.of_means(Path(os.environ.get("RUNOUT", "/scratch/leahk/eduardo.donestevez/l5_twoway/t5d/of_flex/run.out")))  # RUNOUT overrides the AeroDyn run (the adopted C04 run for the pair check)
cfg = bp.production_cfg()
cfg["bem"]["cone_structure"] = True
HUB = float(cfg["bem"]["hub_radius"])
cmesh, viz, _ep = _build_mesh(cfg, bp.FLUID_YAML)
prod = c.make_participant(cfg, cmesh, viz, None)
if REVERT_C1:  # in memory only: the pre-T64 rule, per-strip radial widths instead of CCBlade path lengths (repository code is not edited)
    type(prod._projector).integration_lengths = lambda self, bem_result, strip_lengths=None: self.strip_widths(bem_result)
res0 = prod._bem_solver.compute(float(prod._bem_cfg["wind_speed"]), 7.56, float(prod._bem_cfg.get("pitch", 0.0)), azimuth=0.0)
z_ad = np.array(of["ad"]["BlSpn"])
zq = np.clip(np.asarray(res0.r, float) - HUB, z_ad.min(), z_ad.max())
fx, fy, mm = C.ad_to_strips(zq, z_ad, of["ad"]["Fx"], of["ad"]["Fy"], of["ad"]["Mm"])
f = np.asarray(prod._projector.project(dataclasses.replace(res0, Np=fx, Tp=fy, Mp=mm)))
rep = {"label": label, "revert_c1": REVERT_C1, "aeroelast": aeroelast.__file__, "n_strips": int(len(res0.r)), "r_first": float(res0.r[0]), "r_last": float(res0.r[-1]),
       "resultant_N": f.sum(0).tolist(), "stored_N": [98353.69645461187, 723191.462930751, 86267.6421106492], "control_N": [98514.36845393607, 724059.7336343215, 86399.75827317042],
       "fx_sum_per_length_strip": float(np.sum(fx)), "wall_s": time.time() - t0}
rep["ratio_to_stored"] = [a / b for a, b in zip(rep["resultant_N"], rep["stored_N"])]
rep["ratio_to_control"] = [a / b for a, b in zip(rep["resultant_N"], rep["control_N"])]
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(rep, indent=1) + "\n")
print(json.dumps(rep, indent=1))
