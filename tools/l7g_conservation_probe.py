"""T62 probe (S40): which strip rule closes the axial BEM integral, no mesh needed.

Builds the production BladeAero/BEMSolver and compares, per azimuth, CCBlade's thrust with the strip sums the projector
could use: ``sum Np dr``, ``sum Np dr cos(cone)`` (cone = precone + CCBlade's secant-mean prebend angle) and the same
with ``ds`` (arc length) instead of ``dr``.  Read-only diagnostic; prints, asserts nothing.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5_oneway_bd_parity as bp  # noqa: E402

from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402
from aeroelast.solvers.bem.force_projection import ccblade_prebend_cone, strip_edges  # noqa: E402
from aeroelast.solvers.bem.fsi_participant import load_blade_aero  # noqa: E402


def main():
    cfg = bp.production_cfg()
    b = cfg["bem"]
    ba = load_blade_aero(cfg["blade_file"], hub_radius=float(b["hub_radius"]), n_blades=int(b["n_blades"]))
    sol = BEMSolver(ba, precone=b["precone"], tilt=b["tilt"], yaw=b.get("yaw", 0.0), hub_height=b["hub_height"],
                    shear_exp=b.get("shear_exp", 0.2))
    r = ba.r
    pb = ba.prebend
    a = ccblade_prebend_cone(r, pb, ba.hub_radius, ba.tip_radius)  # the projector's own helper (CCBlade end-point adjustment included)
    pre = np.radians(float(b["precone"]))
    dr_lo, dr_hi = strip_edges(r)
    dr = dr_hi - dr_lo
    print(f"stations {len(r)}  hub {ba.hub_radius}  tip {ba.tip_radius}  precone {b['precone']}  prebend tip {pb[-1]:.3f}")
    print(f"prebend angle at stations: min {np.degrees(a).min():.2f} max {np.degrees(a).max():.2f} deg")
    n_az = bp.N_AZ
    om = float(b["omega"]["initial"] if isinstance(b["omega"], dict) else b["omega"]) * 60 / (2 * np.pi)
    res = [sol.compute(float(b["wind_speed"]), om, float(b["pitch"]), 360.0 * i / n_az) for i in range(n_az)]
    T = float(res[0].thrust) / int(b["n_blades"])  # azimuth-averaged by the solver (same on every call)
    for label, take in (("4 sectors (CCBlade's own T/Q sampling)", range(0, n_az, n_az // 4)), (f"{n_az} azimuths (production mean load)", range(n_az))):
        Np = np.mean([np.asarray(res[i].Np) for i in take], axis=0)
        plain = np.sum(Np * dr)
        cone = np.sum(Np * dr * np.cos(pre + a))
        arc = np.sum(Np * dr * np.cos(pre + a) / np.cos(a))
        # CCBlade's own rule (bem.f90::thrustTorque): trapezoid over arc length of [Rhub, r_1..r_n, Rtip], zero end loads
        rot = sol.rotor  # CCBlade's own (end-point adjusted) arrays
        rfull = np.concatenate(([rot.Rhub], rot.r, [rot.Rtip]))
        # CCBlade's own precurve (= +prebend since T45, its x is downwind; it was -prebend before): only the arc length is read, and
        # hypot is even in it, so the sign does not matter here.
        pfull = np.concatenate(([0.0], rot.precurve, [rot.precurveTip]))
        s_arc = np.concatenate(([0.0], np.cumsum(np.hypot(np.diff(rfull), np.diff(pfull)))))
        g = np.concatenate(([0.0], Np * np.cos(pre + a), [0.0]))
        trap_ds = np.sum(0.5 * (g[:-1] + g[1:]) * np.diff(s_arc))
        trap_dr = np.sum(0.5 * (g[:-1] + g[1:]) * np.diff(rfull))
        print(f"T/3 {T:.1f} N, Np mean over {label}")
        print(f"  sum Np dr                   {plain / T - 1:+.4%}")
        print(f"  sum Np dr cos(cone)         {cone / T - 1:+.4%}   <- the projector rule (cone = precone + CCBlade secant-mean prebend angle)")
        print(f"  sum Np ds cos(cone)         {arc / T - 1:+.4%}   (midpoint, ds = dr / cos(prebend angle))")
        print(f"  trapezoid ds, zero ends     {trap_ds / T - 1:+.4%}   (CCBlade's rule)")
        print(f"  trapezoid dr, zero ends     {trap_dr / T - 1:+.4%}")


if __name__ == "__main__":
    main()
