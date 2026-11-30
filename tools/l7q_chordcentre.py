"""T73 / S49: where the yaml loft scales its chord and where its webs sit (cause test of the affine loft of T72).

For each z the chord rate d ln c / dz (central difference +-1.5 m) and, for the TE and LE points, the x of the chord scaling centre x_c = x - (dx/dz) / (d ln c/dz) (the centre about which a pure chord scaling
would have produced the observed motion), and the x of the web chart-line midpoints with dx/dz: the yaml webs sit at constant x (+-0.35 m: dx/dz ~ 0), the OML scales about x_c ~ 0.17-0.29, whereas the T72
affine loft scales every node about the section centroid (x = -0.17), so its webs (x = +0.35 / -0.35 m, 0.52 / -0.18 m from the centroid) are inclined in x-z by (x - x_centroid) d ln c / dz = -0.0058 / +0.0020 per m (printed).
    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7q_chordcentre.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7q_geom as G  # noqa: E402

pv = G.Prov()
for z0 in (71.0, 76.0, 81.0):
    a, b, d = pv.lev(z0 - 1.5), pv.lev(z0), pv.lev(z0 + 1.5)
    dl = (np.log(d.chord) - np.log(a.chord)) / 3
    out = []
    for nm in ("te", "le"):
        xa, xb, xd = getattr(a, nm)[0], getattr(b, nm)[0], getattr(d, nm)[0]
        dx = (xd - xa) / 3
        out.append((nm, round(float(xb), 3), round(float(dx), 4), round(float(xb - dx / dl), 3)))
    wl = []
    for wi in range(2):
        xa, xb, xd = (0.5 * (lv.webs[wi]["A"][0] + lv.webs[wi]["B"][0]) for lv in (a, b, d))
        dx = (xd - xa) / 3
        wl.append((round(float(xb), 3), round(float(dx), 4), "affine-about-centroid would give dx/dz = %+.4f" % ((xb - (-0.172)) * dl)))
    print(f"z {z0}: d ln c/dz {dl:+.4f}; (point, x, dx/dz, x_c): {out}; webs (x, dx/dz): {wl}")
