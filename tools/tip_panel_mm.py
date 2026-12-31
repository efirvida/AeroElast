"""Deflection of the trailing panel of the outer blade, linear against nonlinear at the same load, from the states saved by `tools/tip_nonlinear.py`.

Section of nodes nearest to each height; the best rigid motion of the box (skin between the web lines, by chord fraction) is removed; what the trailing edge keeps moving, normal to the chord, is the panel deflection.
Usage: python tools/tip_panel_mm.py <state .npz> ...
"""
import sys

import numpy as np

BOX = (0.15, 0.50)  # chord fractions taken as box, clear of the trailing panel


def section(X, U, h):
    k = np.abs(X[:, 2] - h) < 0.12
    P, D = X[k], U[k]
    c = P[:, :2] - P[:, :2].mean(0)
    ax = np.linalg.eigh(c.T @ c)[1][:, -1]
    s = c @ ax
    first, last = s < np.quantile(s, 0.1), s > np.quantile(s, 0.9)
    thick = lambda m: np.ptp((c @ np.array([-ax[1], ax[0]]))[m])  # noqa: E731
    if thick(first) < thick(last):  # the thin end is the trailing edge
        ax = -ax
    s = c @ ax
    f = (s - s.min()) / np.ptp(s)
    box = (f > BOX[0]) & (f < BOX[1])
    A, B = P[box] - P[box].mean(0), (P + D)[box] - (P + D)[box].mean(0)
    W, _, Vt = np.linalg.svd(B.T @ A)
    R = W @ np.diag([1, 1, np.linalg.det(W @ Vt)]) @ Vt
    local = ((P + D) - (P + D)[box].mean(0)) @ R - (P - P[box].mean(0))
    n = np.array([-ax[1], ax[0], 0.0])
    d = local @ n * 1e3
    return np.ptp(s), d[f > 0.97].mean(), np.abs(d[f > 0.5]).max(), np.abs(d[box]).max()


for path in sys.argv[1:]:
    q = np.load(path)
    z = q["X"][:, 2] + (117.0 - q["X"][:, 2].max())
    X, lam = np.column_stack([q["X"][:, :2], z]), float(q["load"])
    print(f"{path.split('/')[-1]}: {lam:.0%} of the load; mm relative to the box: trailing edge | largest behind mid-chord | largest inside the box")
    for h in (102.0, 104.0, 105.0, 106.0, 108.0, 110.0):
        a, b = section(X, lam * q["linear"], h), section(X, q["x"] - q["X"], h)
        print(f"   z {h:.0f} chord {a[0]:.2f} m  linear {a[1]:+7.1f} | {a[2]:6.1f} | {a[3]:5.1f}    nonlinear {b[1]:+7.1f} | {b[2]:6.1f} | {b[3]:5.1f}")
