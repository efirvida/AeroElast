"""L5 two-way T106 B: the 0R blade table with the tilt correction of README section 2 built from the table's own shear-centre locus (or the variants of README section 4).

``locus_slopes(K, eta, variant)`` returns the locus ``(x_sc, y_sc)`` of every station (BeamDyn axes: x = -h, y = c, T97's ``shear_centre_from_6x6``) and its slopes ``(x', y')`` [m / m]:
``B2a`` central differences of the stations, ``B2b`` the least-squares line over +-0.15 eta (default), ``B2c`` the derivative of a smoothing cubic spline, ``B2h`` = B2b plus the helical
term (the locus rotates with the pre-twisted section; frame angle = -twist of the deck's key points), ``B3`` T99's solid locus (eta 0.25 .. 0.60, piecewise slopes) inside its range and B2b
outside, ``Btau`` the equivalent slopes of T105's wall-network torques (``x' = -tau_c``, ``y' = -tau_h``, constant outside eta 0.25 .. 0.65).  ``variant_table(text, variant)`` applies
``l5tw_t106_core.tilt_correction`` station by station (``B1`` = unchanged) through ``l5tw_t14_core.modify_blade``.

    scripts/aeroenv.sh python tools/l5tw_t106_blade.py table --variant B2b --in <0R table> --out <table>
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t14_core as K14  # noqa: E402
import l5tw_t106_core as C  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
L_BLADE = 117.0
DECK_PRIMARY = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT/IEA-15-240-RWT_BeamDyn.dat"
BLADE_TABLE = REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
T99_ETA = np.array([0.25, 0.40, 0.50, 0.60])
T99_C = np.array([-0.1403, -0.0803, -0.0709, -0.0816])
T99_H = np.array([-0.0591, -0.0424, -0.0365, -0.0413])  # T99's h axis = T97's: x = -h
VARIANTS = ("B1", "B2a", "B2b", "B2c", "B2h", "B3", "Btau")


def locus_slopes(K, eta, variant: str):
    """``(x_sc, y_sc, x_slope, y_slope)`` at the stations of the table ``K`` (n, 6, 6) at ``eta`` for the variant."""
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}")
    eta = np.asarray(eta, float)
    z = eta * L_BLADE
    loc = np.array([C.locus_from_K(k) for k in K])
    xs, ys = loc[:, 0], loc[:, 1]
    if variant == "B1":
        return xs, ys, np.zeros_like(xs), np.zeros_like(ys)
    half = 0.15 * L_BLADE
    if variant == "B2a":
        return xs, ys, C.locus_slope(z, xs, "central"), C.locus_slope(z, ys, "central")
    if variant == "B2c":
        return xs, ys, C.locus_slope(z, xs, "spline"), C.locus_slope(z, ys, "spline")
    xb, yb = C.locus_slope(z, xs, "local_linear", half_window=half), C.locus_slope(z, ys, "local_linear", half_window=half)
    if variant == "B2b":
        return xs, ys, xb, yb
    if variant == "B2h":
        import twist_p1 as tp

        kp = tp.read_keypoints(DECK_PRIMARY.read_text())
        phi_p = -np.gradient(np.interp(z, kp[:, 2], kp[:, 3]), z) * np.pi / 180.0
        he = [C.helical_slopes(xs[i], ys[i], xb[i], yb[i], phi_p[i]) for i in range(len(z))]
        return xs, ys, np.array([h[0] for h in he]), np.array([h[1] for h in he])
    if variant == "B3":
        sx, sy = xb.copy(), yb.copy()
        for i, e in enumerate(eta):
            if 0.25 <= e <= 0.60:
                k = min(int(np.searchsorted(T99_ETA, e, side="right")) - 1, 2)
                d = (T99_ETA[k + 1] - T99_ETA[k]) * L_BLADE
                sy[i] = (T99_C[k + 1] - T99_C[k]) / d
                sx[i] = -(T99_H[k + 1] - T99_H[k]) / d
        return xs, ys, sx, sy
    blade = json.loads((REPO / "logs/l5_twoway/t105/blade.json").read_text())
    st = blade["variants"]["d0.01"]["stations"]
    ez = np.array([t["eta"] * L_BLADE for t in st])
    return xs, ys, np.interp(z, ez, [-t["tau_c"] for t in st]), np.interp(z, ez, [-t["tau_h"] for t in st])


def variant_table(text: str, variant: str) -> str:
    _h, eta, K, _M = K14.parse_blade(text)
    _xs, _ys, xp, yp = locus_slopes(K, eta, variant)

    def fn(_eta, Kk, Mm):
        if variant != "B1":
            for i in range(len(Kk)):
                Kk[i] = Kk[i] + C.tilt_correction(Kk[i], float(xp[i]), float(yp[i]))
        return Kk, Mm

    return K14.modify_blade(text, fn)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("table")
    t.add_argument("--variant", choices=VARIANTS, required=True)
    t.add_argument("--in", dest="inp", type=Path, default=BLADE_TABLE)
    t.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    a.out.write_text(variant_table(a.inp.read_text(), a.variant))
    print(f"{a.variant}: wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
