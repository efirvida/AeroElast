"""S42 (T65): section-rotation estimators on the dumped rated field (``tools/l7j_field.py``), offline.

    scripts/aeroenv.sh python tools/l7j_variants.py logs/l3v2/p7j/field logs/l3v2/p7j/before/s35_before_base.json [--z0 90]

Per realisation and per estimator variant (old 3-regressor fit; the 4-regressor fit with the span column, no regularisation;
the same with an empirical-Bayes ridge on the span coefficient, prior sigma_theta in rad): rms second difference of the strip twist
over z >= z0 (roughness), rms against BeamDyn's twist at its stations (nearest strip), tip twist.  The ridge weight is
``lambda = s2 / sigma_theta^2`` with ``s2`` the unpenalised fit's residual variance: a rigid or affine field has zero residual and is
recovered exactly, a noisy ring is shrunk toward the old 3-regressor reading.
"""

from __future__ import annotations

import json
import sys

import numpy as np

from aeroelast.solvers.bem.section_contour import section_plane_axes

SPAN = np.array([0.0, 0.0, 1.0])


def fit(points, disp, sigma_theta=None, spread_min=1e-6):
    """Rotation about +z; ``sigma_theta`` None -> old 3-regressor, np.inf -> plain 4-regressor, finite -> ridge on a_z."""
    u_ax, v_ax = section_plane_axes(SPAN)
    n = len(points)
    x, y = points @ u_ax, points @ v_ax
    xc, yc, zc = x - x.mean(), y - y.mean(), points[:, 2] - points[:, 2].mean()
    ux, uy = disp @ u_ax, disp @ v_ax
    if sigma_theta is None:
        d3 = np.column_stack([x, y, np.ones(n)])
        return 0.5 * (np.linalg.lstsq(d3, uy, rcond=None)[0][0] - np.linalg.lstsq(d3, ux, rcond=None)[0][1])
    d3 = np.column_stack([xc, yc, np.ones(n)])
    r = zc - d3 @ np.linalg.lstsq(d3, zc, rcond=None)[0]
    radius = np.sqrt(np.mean(xc**2 + yc**2))
    if np.linalg.norm(r) <= spread_min * radius * np.sqrt(n):
        return fit(points, disp, None)
    d4 = np.column_stack([xc, yc, zc, np.ones(n)])
    sc = np.linalg.norm(d4, axis=0)
    dn = d4 / sc
    sol = [np.linalg.lstsq(dn, rhs, rcond=None)[0] for rhs in (ux, uy)]
    rss = sum(float(np.sum((dn @ s - rhs) ** 2)) for s, rhs in zip(sol, (ux, uy), strict=True))
    s2 = rss / max(2 * (n - 4), 1)
    if np.isfinite(sigma_theta):
        lam = s2 / sigma_theta**2
        pen = np.zeros((1, 4))
        pen[0, 2] = np.sqrt(lam) / sc[2]  # penalty on the unscaled a_z
        aug = np.vstack([dn, pen])
        sol = [np.linalg.lstsq(aug, np.concatenate([rhs, [0.0]]), rcond=None)[0] for rhs in (ux, uy)]
    a_u, a_v = sol[0] / sc, sol[1] / sc
    return 0.5 * (a_v[0] - a_u[1])


def beam_slopes(X, U, rings, z, window=5):
    """(theta_x, theta_y) per strip: slope of the ring-centroid displacement line over ``window`` strips (rigid section: u = theta x X)."""
    cx = np.array([U[r, 0].mean() for r in rings])
    cy = np.array([U[r, 1].mean() for r in rings])
    out = np.zeros((len(rings), 2))
    half = window // 2
    for k in range(len(rings)):
        lo, hi = max(0, k - half), min(len(rings), k + half + 1)
        out[k] = (-np.polyfit(z[lo:hi], cy[lo:hi], 1)[0], np.polyfit(z[lo:hi], cx[lo:hi], 1)[0])
    return out


def tilt_correction(points, theta_x, theta_y):
    """``+0.5 (a theta_x + b theta_y)``: removes the planar-ring leak ``-(a theta_x + b theta_y)/2`` (a, b the ring's least-squares plane slopes)."""
    d3 = np.column_stack([points[:, 0], points[:, 1], np.ones(len(points))])
    a, b = np.linalg.lstsq(d3, points[:, 2], rcond=None)[0][:2]
    return 0.5 * (a * theta_x + b * theta_y)


def main():
    fdir, bdjson = sys.argv[1], sys.argv[2]
    z0 = float(sys.argv[sys.argv.index("--z0") + 1]) if "--z0" in sys.argv else 90.0
    bd = json.load(open(bdjson))
    for tag in ("min_norm", "wall_flow"):
        f = np.load(f"{fdir}/field_{tag}.npz")
        X, U, flat, lens, z = f["X"], f["U"], f["ring_flat"], f["ring_len"], f["z"]
        rings = np.split(flat, np.cumsum(lens)[:-1])
        b = bd["realisations"][tag]["beamdyn_compare"]
        zb, tb = np.array(b["z"]), np.array(b["bd_twist_deg"])
        sel = z >= z0
        print(f"\n== {tag}: {len(rings)} strips")
        print(f"{'variant':>22} | rough[deg] | rms vs BD[deg] | tip[deg] | max|d vs old|[deg] z>=z0")
        old = np.rad2deg([fit(X[r], U[r], None) for r in rings])
        th = beam_slopes(X, U, rings, z)
        corr = np.rad2deg([tilt_correction(X[r], *th[k]) for k, r in enumerate(rings)])
        print(f"  slope-corrected: max |correction| z>=z0 {np.max(np.abs(corr[sel])):.3f} deg, median {np.median(np.abs(corr[sel])):.3f}")
        for name, sg in (("slope-corrected (w=5)", "corr"), ("old (3 regressors)", None), ("4-regressor plain", np.inf), ("ridge 0.3", 0.3), ("ridge 0.1", 0.1), ("ridge 0.03", 0.03)):
            t = old if sg is None else (old + corr if sg == "corr" else np.rad2deg([fit(X[r], U[r], sg) for r in rings]))
            rough = np.sqrt(np.mean(np.diff(t[sel], 2) ** 2))
            at = np.array([t[int(np.argmin(np.abs(z - zz)))] for zz in zb])
            m = zb >= z0
            rms = np.sqrt(np.mean((at[m] - tb[m]) ** 2))
            print(f"{name:>22} | {rough:10.3f} | {rms:14.3f} | {t[-1]:+8.3f} | {np.max(np.abs(t[sel] - old[sel])):8.3f}")


if __name__ == "__main__":
    main()
