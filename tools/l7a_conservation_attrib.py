"""S35 (c) attribution: which part of the 0.87 % between sum(Np dr) and CCBlade's T is the integration rule?

Needs no mesh: the production BEM solver (config of ``cases/l5_oneway_rated``) at the rated point.  Per azimuth it evaluates
CCBlade's own ``thrusttorque`` (trapezoid on [Rhub, r, Rtip], arc length, cone, ``bem.f90``) and the projector's rule
(``sum Np dr``, ``sum Tp dr r``) on the same ``Np``/``Tp``, averaged over the ``nSector`` azimuths of ``evaluate()`` and
over the 36 azimuths of the production load, so the gap splits into azimuth sampling and integration rule + cone.
"""

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402

bp = c.bp


def main(out):
    from aeroelast.solvers.bem.engine import BEMSolver
    from aeroelast.solvers.bem.force_projection import strip_edges
    from aeroelast.solvers.bem.fsi_participant import load_blade_aero  # noqa: PLC0415
    from ccblade import _bem

    cfg = bp.production_cfg()
    b = cfg["bem"]
    ba = load_blade_aero(cfg["blade_file"], default_re=float(b["default_re"]), neuralfoil_model=b["neuralfoil_model"],
                         hub_radius=float(b["hub_radius"]), n_blades=int(b["n_blades"]), viterna_ar=float(b["viterna_ar"]),
                         viterna_confidence_threshold=float(b["viterna_confidence_threshold"]))
    solver = BEMSolver(ba, rho=b["air_density"], mu=b["dynamic_viscosity"], precone=b["precone"], tilt=b["tilt"],
                       yaw=b["yaw"], hub_height=b["hub_height"], shear_exp=b["shear_exp"])
    B = int(b["n_blades"])
    rot = solver.rotor  # the CCBlade object the production solver evaluates
    args = (rot.r, rot.precurve, rot.presweep, rot.precone, rot.Rhub, rot.Rtip, rot.precurveTip, rot.presweepTip)
    rpm, v, pitch = 7.56, float(b["wind_speed"]), float(b["pitch"])
    res0 = solver.compute(v, rpm, pitch, azimuth=0.0)  # res0.thrust/torque: CCBlade's own evaluate() (nSector azimuths)

    def per_azimuth(n_az):
        rows = []
        for a in np.arange(n_az) * 360.0 / n_az:
            ld, _ = rot.distributedAeroLoads(v, rpm * 2.0 * np.pi / 60.0 * 60.0 / (2.0 * np.pi), pitch, a)
            Np, Tp = np.asarray(ld["Np"], float), np.asarray(ld["Tp"], float)
            T, _, _, Q, _ = _bem.thrusttorque(Np, Tp, *args)
            lo, hi = strip_edges(np.asarray(ba.r, float))  # the projector's own stations: BladeAero.r, not CCBlade's copy
            dr = hi - lo
            rows.append([T, Q, float(np.sum(Np * dr)), float(np.sum(Tp * dr * np.asarray(ba.r))), float(Np[0] * dr[0]), float(Tp[0] * dr[0] * ba.r[0])])
        return np.mean(rows, axis=0)

    m8 = per_azimuth(int(rot.nSector))
    m36 = per_azimuth(36)
    lo, hi = strip_edges(np.asarray(ba.r, float))
    w_cc = 0.5 * (np.asarray(rot.r, float)[1] - float(rot.Rhub)) + 0.5 * (np.asarray(rot.r, float)[0] - float(rot.Rhub))
    out_d = {
        "first_strip": {"BladeAero_r0": float(ba.r[0]), "CCBlade_r0": float(rot.r[0]), "Rhub": float(rot.Rhub),
                       "projector_width_dr0": float(hi[0] - lo[0]), "ccblade_trapezoid_weight_station0": float(w_cc),
                       "36az_mean_Np0_dr0_N": float(m36[4]), "36az_mean_Tp0_dr0_r0_Nm": float(m36[5])},
        "nSector": int(rot.nSector),
        # deck sign (negative = upwind) as before T45; CCBlade's own precone / cone are positive upwind, the opposite (reporting only)
        "precone_rad": -float(rot.precone),
        "T_evaluate_per_blade": res0.thrust / B, "Q_evaluate_per_blade": res0.torque / B,
        "ccblade_rule_nSector_mean": {"T": m8[0], "Q": m8[1]}, "ccblade_rule_36az_mean": {"T": m36[0], "Q": m36[1]},
        "projector_rule_nSector_mean": {"T": m8[2], "Q": m8[3]}, "projector_rule_36az_mean": {"T": m36[2], "Q": m36[3]},
    }
    # decomposition at azimuth 0 of the ratio of the projector rule to the CCBlade rule (ratios are azimuth-insensitive)
    ld, _ = rot.distributedAeroLoads(v, rpm, pitch, 0.0)
    Np0 = np.asarray(ld["Np"], float)
    rfull = np.concatenate([[rot.Rhub], np.asarray(rot.r, float), [rot.Rtip]])
    curve = np.concatenate([[0.0], np.asarray(rot.precurve, float), [rot.precurveTip]])
    sweep = np.concatenate([[0.0], np.asarray(rot.presweep, float), [rot.presweepTip]])
    x_az, y_az, z_az, cone, sarc = _bem.definecurvature(rfull, curve, sweep, rot.precone)
    Npf = np.concatenate([[0.0], Np0, [0.0]])
    trap = lambda f, x: float(np.sum(0.5 * (f[:-1] + f[1:]) * np.diff(x)))  # noqa: E731
    lo, hi = strip_edges(np.asarray(ba.r, float))
    T_proj = float(np.sum(Np0 * (hi - lo)))
    out_d["decomposition_azimuth0"] = {
        "sum_Np_dr (projector)": T_proj,
        "trapezoid Np dr (CCBlade stations)": trap(Npf, rfull),
        "trapezoid Np ds": trap(Npf, sarc),
        "trapezoid Np cos(cone) ds (= CCBlade T)": trap(Npf * np.cos(cone), sarc),
        "cone_deg precone / load-weighted mean": [-float(np.degrees(rot.precone)),
                                                    -float(np.degrees(np.sum(Npf * cone) / np.sum(Npf)))],
        "cone_deg min..max over stations": [-float(np.degrees(cone[1:-1].max())), -float(np.degrees(cone[1:-1].min()))],
        "ds/dr min..max": [float((np.diff(sarc) / np.diff(rfull)).min()), float((np.diff(sarc) / np.diff(rfull)).max())],
        "load-weighted cos(cone)": float(np.sum(Npf * np.cos(cone)) / np.sum(Npf)),
    }
    T0, Q0 = out_d["T_evaluate_per_blade"], out_d["Q_evaluate_per_blade"]
    out_d["ratios"] = {
        "ccblade_rule_36az / evaluate (azimuth sampling)": [m36[0] / T0 - 1.0, m36[1] / Q0 - 1.0],
        "projector_rule_36az / ccblade_rule_36az (rule + cone, same azimuths)": [m36[2] / m36[0] - 1.0, m36[3] / m36[1] - 1.0],
        "projector_rule_36az / evaluate (the test's comparison)": [m36[2] / T0 - 1.0, m36[3] / Q0 - 1.0],
        "projector_rule_nSector / ccblade_rule_nSector": [m8[2] / m8[0] - 1.0, m8[3] / m8[1] - 1.0],
    }
    Path(out).write_text(json.dumps(out_d, indent=1) + "\n")
    print(json.dumps(out_d, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
