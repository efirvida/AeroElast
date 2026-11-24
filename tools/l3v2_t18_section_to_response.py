"""L3 v2 closure T18: does the shell's own sectional stiffness explain every red global response?

For each measured S-2 / S-7 case this computes the beam-theory response twice -- once with the **shell's own** S-1
sectional properties and once with the **BeamDyn deck's** -- on the same stations, and reports the ratio.  If the ratio
reproduces the measured residual, the global red is the sectional red seen through that load case and needs no further
cause; if it does not, the global red has a cause of its own and that is a finding to report, not to absorb.

Cantilever, root at z=0, span L, properties A(z):

  tip force (LC2 flap, LC3 edge)   delta = int (L-z)^2 / EI dz
  uniform load (LC4 flap)          delta = int (L-z)^3 / (2 EI) dz
  gravity (LC1 flap/edge)          M(z) = int_z^L m(s) g (s-z) ds,  delta = int M(z) (L-z) / EI dz
  tip torque (S-7)                 theta(z) = M_t int_0^z dz'/GJ

Each integral is evaluated on the S-1 station grid with the shell EI/GJ/m and with the deck's, interpolated onto the
same grid, so the ratio isolates the stiffness difference from everything else (mesh, estimator, load realisation).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l3v2_t18_section_to_response.py logs/l3v2/t18.json
"""

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))

from tests.validation.blade.v2.test_v2_iea15mw_s1_sectional import compute_s1_v2, mid_errors  # noqa: E402

#: measured on the same N20 mesh (logs/l3v2/t16_*_n20.out, Log L19): signed error of the shell vs BeamDyn p60.
MEASURED = {
    "LC1_gravity_flap": -0.047539,
    "LC2_tip_flap": +0.034193,
    "LC3_tip_edge": +0.119294,
    "LC4_uniform_flap": -0.052287,
    "S7_tip_torque": +0.151334,
}


def tip_force(z, ei, length):
    return float(np.trapezoid((length - z) ** 2 / ei, z))


def uniform_load(z, ei, length):
    return float(np.trapezoid((length - z) ** 3 / (2.0 * ei), z))


def gravity(z, ei, mass, length):
    m_of_z = np.array([np.trapezoid(mass[k:] * 9.81 * (z[k:] - z[k]), z[k:]) for k in range(len(z))])
    return float(np.trapezoid(m_of_z * (length - z) / ei, z))


def tip_torque(z, gj):
    return float(np.trapezoid(1.0 / gj, z))


def main():
    out = Path(sys.argv[1])
    r = compute_s1_v2()
    z = np.asarray(r["z"], float)
    length = float(z.max())
    keep = np.isfinite(z)
    # one common grid: the S-1 stations, both sides interpolated onto it where needed
    ei_f, ei_f_bd = np.asarray(r["ei_flap"], float), np.asarray(r["ei_flap_bd"], float)
    ei_e, ei_e_bd = np.asarray(r["ei_edge"], float), np.asarray(r["ei_edge_bd"], float)
    gj = np.interp(z, np.asarray(r["z"], float), np.asarray(r["gj"], float))
    gj_bd = np.interp(z, np.asarray(r["z"], float), np.asarray(r["gj_bd"], float))
    m_z, m_shell, m_bd = (np.asarray(r[k], float) for k in ("z_mass", "mass", "mass_bd"))
    mass = np.interp(z, m_z, m_shell)
    mass_bd = np.interp(z, m_z, m_bd)
    for name, a in (("ei_flap", ei_f), ("ei_edge", ei_e), ("gj", gj)):
        bad = ~np.isfinite(a) | (a <= 0)
        if bad.any():
            print(f"{name}: {int(bad.sum())} invalid station(s) at z = {np.round(z[bad], 3).tolist()} dropped from "
                  "every integral, on both sides alike", flush=True)
        keep &= ~bad
    z, ei_f, ei_f_bd, ei_e, ei_e_bd, gj, gj_bd, mass, mass_bd = (
        v[keep] for v in (z, ei_f, ei_f_bd, ei_e, ei_e_bd, gj, gj_bd, mass, mass_bd))

    pred = {
        "LC1_gravity_flap": gravity(z, ei_f, mass, length) / gravity(z, ei_f_bd, mass_bd, length) - 1,
        "LC2_tip_flap": tip_force(z, ei_f, length) / tip_force(z, ei_f_bd, length) - 1,
        "LC3_tip_edge": tip_force(z, ei_e, length) / tip_force(z, ei_e_bd, length) - 1,
        "LC4_uniform_flap": uniform_load(z, ei_f, length) / uniform_load(z, ei_f_bd, length) - 1,
        "S7_tip_torque": tip_torque(z, gj) / tip_torque(z, gj_bd) - 1,
    }
    # gravity with the deck's own mass is not the same load as the shell's weight; report the fixed-load variant too
    pred["LC1_gravity_flap_same_mass"] = gravity(z, ei_f, mass, length) / gravity(z, ei_f_bd, mass, length) - 1
    rows = []
    for key, p in pred.items():
        meas = MEASURED.get(key.replace("_same_mass", ""))
        rows.append({"case": key, "predicted_pct": 100 * p, "measured_pct": 100 * meas,
                     "explained_pp": 100 * (meas - p)})
        print(f"{key:28s} predicted {100 * p:+8.3f} %  measured {100 * meas:+8.3f} %  "
              f"unexplained {100 * (meas - p):+7.3f} pp", flush=True)
    res = {"length_m": length, "n_stations": int(len(z)), "mid_errors": mid_errors(r), "rows": rows}
    out.write_text(json.dumps(res, indent=1))
    print("S-1 mid errors (mean |rel|, signed):", json.dumps(res["mid_errors"]), flush=True)


if __name__ == "__main__":
    main()
