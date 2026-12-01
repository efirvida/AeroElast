"""Does the shell's sectional stiffness explain its S-2 tip deflections vs the BeamDyn deck?  (odd/tasks/l3-cross-model-multiblade.md, T7, S2/S4 diagnostic.)

    scripts/aeroenv.sh python tools/l3xm_t7_s2_attrib.py [--blade iea22 --chord-divisions 20]

Runs the S-1 extraction of ``l3xm_shell_s1.compute_s1`` (EI flap / edge and mass per length of the shell at the yaml bay stations, the deck interpolated to the
same stations), then integrates a clamped Euler-Bernoulli beam under the four S-2 load cases (``Blade.s2_load_specs`` loads, linear) twice: with the shell's
EI(z) and mass(z) and with the deck's.  The ratio shell / deck of those two integrals is the tip-deflection ratio that the sectional stiffness alone predicts; it
is printed next to the ratio measured by the FE runs (``s2_shell/result.json`` vs the deck response times the load factor).  A prediction near the measurement
says the difference lives in EI(z); a prediction near 1 with a large measured difference says it does not (shear, bend-twist coupling, tip / root detail, or a
unit / sign / frame problem).  Stations outside the extractor's span (root, tip) take the nearest station's value; the coverage is printed.

  w_tip = int_0^L (L - z) M(z) / EI(z) dz,  M = F (L - z) (tip force), q (L - z)^2 / 2 (distributed), g int_z^L m(s) (s - z) ds (gravity).

Writes ``logs/l3xm/<blade>/N<N>/s2_attribution/result.json``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import time

import l3xm_blade as B
import l3xm_shell_s1 as S1
import numpy as np


def _trapz(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def eb_tip(z, ei, mass, length, lc, load):
    """Tip deflection [m] of the clamped EB beam, EI(z) [N m^2] and mass(z) [kg/m] given at ``z`` (held constant outside), under load case ``lc`` of magnitude
    ``load`` (m/s^2, N, N, N/m for LC1-LC4)."""
    s = np.linspace(0.0, length, 4001)
    e = np.interp(s, z, ei)
    if lc in ("LC2", "LC3"):
        m = load * (length - s)
    elif lc == "LC4":
        m = load * (length - s) ** 2 / 2.0
    else:  # gravity: M(z) = g int_z^L m(s') (s' - z) ds'
        mu = np.interp(s, z, mass)
        m = np.array([load * _trapz(mu[i:] * (s[i:] - s[i]), s[i:]) for i in range(len(s))])
    return _trapz((length - s) * m / e, s)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    run = B.Run.from_args(ap.parse_args(argv))
    blade = run.blade
    t0 = time.time()
    ident, r = S1.compute_s1(run)
    length = blade.blade_length_m
    loads = blade.s2_load_specs()
    mags = {"LC1": -loads["LC1"]["value"][1], "LC2": loads["LC2"]["value"][1], "LC3": loads["LC3"]["value"][0], "LC4": loads["LC4"]["value"][1]}
    z = np.asarray(r["z"], float)
    zm = np.asarray(r["z_mass"], float)
    out = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "stations_z_m": [float(z.min()), float(z.max())], "blade_length_m": length,
           "ei_ratio_shell_over_deck": {"flap_by_z": [[float(a), float(b)] for a, b in zip(z, np.asarray(r["ei_flap"]) / np.asarray(r["ei_flap_bd"]), strict=True)],
                                        "edge_by_z": [[float(a), float(b)] for a, b in zip(z, np.asarray(r["ei_edge"]) / np.asarray(r["ei_edge_bd"]), strict=True)]},
           "cases": {}}
    fe = json.loads((run.dir("s2_shell") / "result.json").read_text())
    for lc in B.LCS:
        key = "ei_edge" if lc == "LC3" else "ei_flap"
        zz = z
        sh = eb_tip(zz, np.asarray(r[key], float), np.interp(zz, zm, np.asarray(r["mass"], float)), length, lc, mags[lc])
        bd = eb_tip(zz, np.asarray(r[key + "_bd"], float), np.interp(zz, zm, np.asarray(r["mass_bd"], float)), length, lc, mags[lc])
        rec = fe["cases"][lc]
        fe_shell = rec["test"]["ring"][rec["comp"]]
        fe_bd = blade.require("bd_static_nominal")[lc] * blade.require("s2_factors")[lc]
        out["cases"][lc] = {"eb_shell_m": sh, "eb_deck_m": bd, "eb_ratio_pct": 100.0 * (sh / bd - 1.0), "fe_shell_m": fe_shell, "fe_deck_m": fe_bd,
                            "fe_ratio_pct": 100.0 * (fe_shell / fe_bd - 1.0), "eb_deck_vs_bd_driver_pct": 100.0 * (abs(bd) / abs(fe_bd) - 1.0)}
        print(lc, {k: round(v, 4) for k, v in out["cases"][lc].items()}, flush=True)
    print("EI flap shell/deck by z:", [(round(a, 1), round(b, 3)) for a, b in out["ei_ratio_shell_over_deck"]["flap_by_z"]][::3])
    print("EI edge shell/deck by z:", [(round(a, 1), round(b, 3)) for a, b in out["ei_ratio_shell_over_deck"]["edge_by_z"]][::3])
    out["elapsed_s"] = time.time() - t0
    d = run.make("s2_attribution")
    (d / "result.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
