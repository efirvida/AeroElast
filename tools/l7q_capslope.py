"""T73 / S49: inclination of the spar-cap centroid lines of the TRUE yaml loft against the affine loft of T72 (cause test of the x1.4-2.2 taper slope).

For the cap cells (the cells whose layer list holds the carbon UD) of the suction and pressure side the centre of the carbon layer at the cell middle is followed along z (central difference over +-1.5 m):
  true:   y_c(z) = y_OML(s_mid(z)) + (depth centre of the carbon layer(z)) n_y(s_mid(z))   (x and y of the layer centre; s_mid = middle of the cell, the cell moves with z)
  affine: the T72 loft scales every node about the section centroid by S_y = 1 + a_y (z - z0), a_y = d ln H / dz of the yaml (H = extent of the OML normal to the chord): y_c' = a_y (y_c - c_y(z)).
Printed: cap-centroid slope dy_c/dz (true), the affine value, cap thickness law d ln t/dz, height at the cap d ln h_cap/dz (OML-to-OML height through the cap centre) and the section H law.
    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7q_capslope.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7q_geom as G  # noqa: E402
import l7q_loft as LF  # noqa: E402

pv = G.Prov()


def caps(lv):
    out = []
    for i, mats in enumerate(lv.cell_mats):
        if "CarbonUD" in mats:
            li = mats.index("CarbonUD")
            s0, s1 = lv.bounds[i], lv.bounds[i + 1]
            sm = 0.5 * (s0 + s1)
            cum = lv.cell_cum[i]
            dmid = 0.5 * (cum[li] + cum[li + 1])
            p = lv.P(sm) + dmid * lv.normal_in(sm)
            # OML-to-OML height through the cap centre: the opposite OML point along the normal
            r = lv.ray_partner(np.array([sm]))[0]
            out.append({"cell": i, "p": p, "t": float(cum[li + 1] - cum[li]), "h": r[1], "sm": sm, "chord_x": float(p[0])})
    return out


def cen_y(lv):
    """y of the OML centroid line of the section (area centroid of the OML polygon)."""
    xy = lv.xy_dense
    x, y = xy[:-1, 0], xy[:-1, 1]
    x1, y1 = xy[1:, 0], xy[1:, 1]
    cr = x * y1 - x1 * y
    A = 0.5 * cr.sum()
    return float(((y + y1) * cr).sum() / (6 * A))


def height(lv):
    xy = lv.P(np.linspace(0, 1, 4001))
    u = lv.le - lv.te
    c = float(np.linalg.norm(u))
    v = np.array([-u[1], u[0]]) / c
    t = (xy - lv.te) @ v
    return float(t.max() - t.min()), c


for z0 in (71.0, 76.0, 81.0):
    a, b, d = pv.lev(z0 - 1.5), pv.lev(z0), pv.lev(z0 + 1.5)
    ca, cb, cd = caps(a), caps(b), caps(d)
    Ha, ca_ = height(a)
    Hb, cb_ = height(b)
    Hd, cd_ = height(d)
    ay = (Hd - Ha) / (3.0 * Hb) if False else (np.log(Hd) - np.log(Ha)) / 3.0
    ax = (np.log(cd_) - np.log(ca_)) / 3.0
    # section centroid y (area-weighted from the OML polygon)
    xy = b.P(np.linspace(0, 1, 4001))
    cy = cen_y(b)
    dcy = (cen_y(d) - cen_y(a)) / 3.0
    print(f"z {z0}: section centroid y {cy:+.3f} slope {dcy:+.4f}; H {Hb:.3f} m, d ln H/dz {ay:+.5f}/m, chord {cb_:.3f} d ln c/dz {ax:+.5f}/m")
    for k in range(len(cb)):
        s_true = (cd[k]["p"][1] - ca[k]["p"][1]) / 3.0 - dcy  # slope of the cap centroid line RELATIVE to the section centroid line (the prebend drift removed)
        s_aff = ay * (cb[k]["p"][1] - cy)
        dlt = (np.log(cd[k]["t"]) - np.log(ca[k]["t"])) / 3.0
        dlh = (np.log(cd[k]["h"]) - np.log(ca[k]["h"])) / 3.0
        print(f"   cap cell {cb[k]['cell']:2d}: centroid y {cb[k]['p'][1]:+.3f} (x {cb[k]['p'][0]:+.2f}), thickness {cb[k]['t'] * 1e3:.1f} mm d ln t/dz {dlt:+.4f}, OML height through the cap {cb[k]['h']:.3f} m d ln h/dz {dlh:+.4f}; "
              f"cap-centroid slope relative to the section centroid, true {s_true:+.5f} vs affine (a_y (y_c - c_y(z))) {s_aff:+.5f}  ratio affine/true {s_aff / s_true:.2f}")
