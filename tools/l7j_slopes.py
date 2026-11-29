"""S42 (T65): the bending rotations the span regressor reads per strip (plain 4-regressor fit) vs the beam slope of the centroid line.

    scripts/aeroenv.sh python tools/l7j_slopes.py logs/l3v2/p7j/field [min_norm|wall_flow]

Columns: strip z, span non-planarity ratio rho (rms of the part of z that x,y,1 cannot explain / rms in-plane radius), a_z read as
theta_y (u_x) and -theta_x (u_y) by the plain fit, and the centroid-line slopes theta_y = d(ux)/dz, theta_x = -d(uy)/dz (np.gradient over strips).
"""

from __future__ import annotations

import sys

import numpy as np

fdir, tag = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "min_norm")
f = np.load(f"{fdir}/field_{tag}.npz")
X, U, flat, lens, z = f["X"], f["U"], f["ring_flat"], f["ring_len"], f["z"]
rings = np.split(flat, np.cumsum(lens)[:-1])
rows = []
for r in rings:
    p, u = X[r], U[r]
    n = len(p)
    xc, yc, zc = p[:, 0] - p[:, 0].mean(), p[:, 1] - p[:, 1].mean(), p[:, 2] - p[:, 2].mean()
    d3 = np.column_stack([xc, yc, np.ones(n)])
    res = zc - d3 @ np.linalg.lstsq(d3, zc, rcond=None)[0]
    rho = np.linalg.norm(res) / np.sqrt(n) / np.sqrt(np.mean(xc**2 + yc**2))
    d4 = np.column_stack([xc, yc, zc, np.ones(n)])
    sc = np.linalg.norm(d4, axis=0)
    cu = np.linalg.lstsq(d4 / sc, u[:, 0], rcond=None)[0] / sc
    cv = np.linalg.lstsq(d4 / sc, u[:, 1], rcond=None)[0] / sc
    rows.append([rho, cu[2], -cv[2], u[:, 0].mean(), u[:, 1].mean()])
a = np.array(rows)
th_y, th_x = np.gradient(a[:, 3], z), -np.gradient(a[:, 4], z)
print("strip    z     rho   a_z->th_y   slope th_y |  a_z->th_x   slope th_x   [rad]")
for k in range(0, len(z), 2):
    if z[k] >= 60:
        print(f"{k:4d} {z[k]:7.2f} {a[k,0]:.4f} {a[k,1]:+10.4f} {th_y[k]:+11.4f} | {a[k,2]:+10.4f} {th_x[k]:+11.4f}")
