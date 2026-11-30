"""T76 / S52: rated tip-twist effect of a D_F / D_E residual of the window z 71-81.

Definitions (L120 / ``l7q_report``): D_F = -(theta_F(rb) - theta_F(ra)) / (theta_M(rb) - theta_M(ra)), D_E = (theta_E(rb) - theta_E(ra)) / (theta_M(rb) - theta_M(ra)), theta_M(rb) - theta_M(ra) = L / GJ_eff
(L = 10 m), i.e. a flap force F_y acting at z_s gives a window twist (mesh sense, about +z) of  -D_F(z_s) F_y L / GJ  and an edge force F_x of  +D_E(z_s) F_x L / GJ.  A residual
Delta D(lever) = D_shell - D_solid = (a_sh - a_so) + (b_sh - b_so) * lever (the linear fits over levers 10-41 m, evaluated at lever = z_s - 76 for every load of the rated distribution
outboard of z 81, the window itself excluded) therefore changes the twist that everything outboard of z 81 sees by

    d_theta = - L / GJ * sum_s Delta D_F(z_s) F_y(z_s)  +  L / GJ * sum_s Delta D_E(z_s) F_x(z_s)           (mesh sense; the BEM sense is the opposite, ``twist_sense_mesh_to_bem = -1``)

and the tip twist of the rated run (L121) is the sum of the twist of every window along the span, so this is the contribution of the window z 71-81 ONLY.  Loads at levers 5-10 m (z 81-86)
lie outside the fitted lever range 10-41 m (the line is evaluated there); the share of the force in that gap is reported.

Rated flap / edge forces: the binned BEM station resultants of the L121 run (N20, base, both realisations), the BeamDyn driver inputs written next to ``s50_N20_base.json``
(``logs/l3v2/p7r74/N20/bd_base_{wall_flow,min_norm}/load_x1/bd_driver.inp``): BD frame x = mesh flap (+y) force, BD frame y = -(mesh edge (+x) force); position z = eta * 117 m (the BeamDyn
reference-curve arc is 117 m to 0.1 %); the sums reproduce ``load_resultant_N`` of the json (835 293 N flap, 99 160 N edge).

    scripts/aeroenv.sh python tools/l7t_twist.py            (prints the L125 per-MN figure and the force distribution summary)
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
BLADE_LEN = 117.0
MID, RA, RB = 76.0, 71.0, 81.0
LW = RB - RA
REAL = ("wall_flow", "min_norm")
RATED_JSON = REPO / "logs/l3v2/p7r74/N20/s50_N20_base.json"


def load_forces(realisation, root=REPO):
    """(z (n,), F_flap_mesh (n,), F_edge_mesh (n,)) from the BeamDyn driver input of the L121 N20 base run."""
    f = root / f"logs/l3v2/p7r74/N20/bd_base_{realisation}/load_x1/bd_driver.inp"
    rows, on = [], False
    for ln in open(f):
        if ln.startswith("eta Fx"):
            on = True
            continue
        if on:
            p = ln.split()
            try:
                rows.append([float(x) for x in p[:7]])
            except ValueError:
                if rows:
                    break
    A = np.array(rows)
    return A[:, 0] * BLADE_LEN, A[:, 1], -A[:, 2]


def tip_twist_mesh_deg(realisation):
    import json

    return float(json.load(open(RATED_JSON))["realisations"][realisation]["tip_twist_mesh_deg"])


def window_effect(realisation, dF, dE, gj, z_min=RB):
    """Twist change (deg, mesh sense) of the rated flap / edge distribution outboard of ``z_min`` for residuals ``dF = (a, b)``, ``dE = (a, b)`` (D = a + b * lever) and ``gj`` (N m^2)."""
    z, fy, fx = load_forces(realisation)
    m = z >= z_min
    lev = z[m] - MID
    sF = float(np.sum((dF[0] + dF[1] * lev) * fy[m]))
    sE = float(np.sum((dE[0] + dE[1] * lev) * fx[m]))
    tF, tE = -LW / gj * sF, LW / gj * sE
    return {"flap_deg": float(np.rad2deg(tF)), "edge_deg": float(np.rad2deg(tE)), "total_deg": float(np.rad2deg(tF + tE)),
            "F_flap_outboard_N": float(fy[m].sum()), "F_edge_outboard_N": float(fx[m].sum()), "F_flap_81_86_N": float(fy[m & (z < 86.0)].sum())}


def per_mn(dD, gj):
    """deg per MN of flap force outboard of z 81 for a constant D_F residual ``dD`` (m): the L125 figure."""
    return float(np.rad2deg(dD * LW / gj * 1.0e6))


if __name__ == "__main__":
    print(f"L125 figure: dD 0.04 m, GJ 8.4e7 N m^2 -> {per_mn(0.04, 8.4e7):.3f} deg per MN of flap force outboard of z 81")
    for r in REAL:
        z, fy, fx = load_forces(r)
        print(f"{r}: points {len(z)}, sum flap {fy.sum():.0f} N, edge {fx.sum():.0f} N; outboard of z 81: flap {fy[z >= RB].sum():.0f} N, edge {fx[z >= RB].sum():.0f} N; "
              f"z 81-86: flap {fy[(z >= RB) & (z < 86)].sum():.0f} N; tip twist (mesh) {tip_twist_mesh_deg(r):+.3f} deg")
