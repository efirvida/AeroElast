"""Gate G1 of the shear study: thrust and torque of ONE rigid blade against azimuth, our BEM (CCBlade), no structure.

    python tools/dynshear_rigid.py <out.json>

The strip integrals are CCBlade's own (``ccblade_strip_lengths``, ``ccblade_prebend_cone``); their azimuth mean is checked
against CCBlade's integrated thrust and torque before anything is returned.
"""

import json
import sys
from pathlib import Path

import numpy as np
import yaml

REPO = Path(__file__).resolve().parents[1]


def sweep(shear: float, n_az: int = 72):
    from aeroelast.models.blade.aerodynamics import load_blade_aero
    from aeroelast.solvers.bem.engine import BEMSolver
    from aeroelast.solvers.bem.force_projection import ccblade_prebend_cone, ccblade_strip_lengths

    cfg = yaml.safe_load((REPO / "cases/dyn_shear/n20/fluid.yaml").read_text())
    b = cfg["bem"]
    aero = load_blade_aero(cfg["blade_file"], default_re=b["default_re"], neuralfoil_model=b["neuralfoil_model"], hub_radius=b["hub_radius"],
                           n_blades=b["n_blades"], viterna_ar=b["viterna_ar"], viterna_confidence_threshold=b["viterna_confidence_threshold"])
    bem = BEMSolver(aero, rho=b["air_density"], mu=b["dynamic_viscosity"], precone=b["precone"], tilt=b["tilt"], yaw=b["yaw"],
                    hub_height=b["hub_height"], shear_exp=shear, use_presweep=True)
    rtip = aero.tip_radius
    length = ccblade_strip_lengths(aero.r, aero.prebend, aero.sweep, aero.hub_radius, rtip)
    cone = np.deg2rad(b["precone"])
    slope = ccblade_prebend_cone(aero.r, aero.prebend, aero.hub_radius, rtip)
    arm = aero.r * np.cos(cone) - aero.prebend * np.sin(cone)
    rpm = b["omega"]["initial"] * 30 / np.pi
    psi = np.arange(n_az) * 360.0 / n_az
    rows = [bem.compute(b["wind_speed"], rpm, b["pitch"], azimuth=float(p)) for p in psi]
    thrust = np.array([np.sum(r.Np * length * np.cos(cone + slope)) for r in rows])
    arm_alt = aero.r * np.cos(cone) + aero.prebend * np.sin(cone)
    torque = {k: np.array([np.sum(r.Tp * length * a) for r in rows]) for k, a in (("minus", arm), ("plus", arm_alt))}
    return np.deg2rad(psi), thrust, torque, rows[0].thrust / 3, rows[0].torque / 3


if __name__ == "__main__":
    sys.path.insert(0, str(REPO))
    from tools.dynshear_read import harmonics

    out = {}
    for name, shear in (("uniform", 0.0), ("shear", 0.2)):
        psi, thrust, torque, t_ref, q_ref = sweep(shear)
        err = {k: abs(q.mean() / q_ref - 1) for k, q in torque.items()}
        best = min(err, key=err.get)
        print(name, f"thrust mean {thrust.mean():.6g} against CCBlade {t_ref:.6g} ({thrust.mean() / t_ref - 1:+.2e}); torque {q_ref:.6g}, arm errors {err}")
        if abs(thrust.mean() / t_ref - 1) > 5e-4 or err[best] > 5e-4:
            sys.exit("the strip integrals do not reproduce CCBlade's own mean")
        for q, x in (("thrust", thrust), ("torque", torque[best])):
            mean, h = harmonics(psi, x)
            out.setdefault(name, {})[q] = {"mean": mean, "re": h.real.tolist(), "im": h.imag.tolist()}
            print(f"  {q}: mean {mean:.6g}, 1P {abs(h[0]):.5g} at {np.rad2deg(np.angle(h[0])):.2f} deg, 2P {abs(h[1]):.4g}, 3P {abs(h[2]):.4g}")
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
