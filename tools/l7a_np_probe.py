"""S35 (c) attribution probe: do the participant's production-path Np equal the reference solver's, azimuth by azimuth?

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7a_np_probe.py logs/l3v2/p7a/np_probe.json
"""

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402


def main(out):
    from aeroelast.solvers.bem.force_projection import strip_edges
    from ccblade import _bem

    cfg, cmesh, viz, _ = c.load_coupling()
    prod = c.make_participant(cfg, cmesh, viz, None)
    f_cpl, results = c.mean_load(prod)
    rot = prod._bem_solver.rotor
    rpm = prod._current_omega * 60.0 / (2.0 * np.pi)
    v, pitch = float(cfg["bem"]["wind_speed"]), float(cfg["bem"]["pitch"])
    args = (rot.r, rot.precurve, rot.presweep, rot.precone, rot.Rhub, rot.Rtip, rot.precurveTip, rot.presweepTip)
    lo, hi = strip_edges(np.asarray(prod._bem_solver.blade_aero.r, float))
    dr = hi - lo
    rows = []
    for k, a in enumerate(np.arange(c.N_AZ) * 360.0 / c.N_AZ):
        prod._partner_theta = float(np.radians(a))
        az = prod._azimuth_deg()
        ref = prod._bem_solver.compute(v, rpm, pitch, azimuth=az)
        got = results[k]
        T_cc, _, _, Q_cc, _ = _bem.thrusttorque(np.asarray(ref.Np, float), np.asarray(ref.Tp, float), *args)
        rows.append({"az": az, "sumNp_dr_ref": float(np.sum(ref.Np * dr)), "sumNp_dr_participant": float(np.sum(got.Np * dr)),
                     "max_rel_dNp": float(np.max(np.abs(got.Np - ref.Np) / np.maximum(np.abs(ref.Np), 1e-9))),
                     "T_ccblade_rule": float(T_cc), "r_equal": bool(np.array_equal(got.r, ref.r))})
    m = {k: float(np.mean([r[k] for r in rows])) for k in ("sumNp_dr_ref", "sumNp_dr_participant", "T_ccblade_rule")}
    doc = {"mean_over_36": m, "nodal_axial_sum_y": float(f_cpl[:, 1].sum()),
           "max_rel_dNp_any": max(r["max_rel_dNp"] for r in rows), "rows": rows[:3]}
    Path(out).write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps(doc, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
