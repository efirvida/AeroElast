"""Offline mode descriptors from a modes npz written by diag_variant.py --save-modes (numpy only).

For each positive mode: kinetic-energy fractions (consistent-mass weights replaced by the nodal lumped translational mass) of
 - flap / edge translation of the whole blade (axis, axis x span),
 - rigid section rotation about the span axis ("torsion"), in bins of ``--bin`` m of span: fraction of the total translational energy sum m|u|^2,
 - the same rotation fraction computed on the section-averaged (smoothed) field, which separates a global torsion from shell-local motion.
and the number of sign changes of the section rotation profile theta(z) (0 for a first torsion mode).
usage: python classify_modes.py <modes.npz> [--bin 1.0]
"""
import argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("npz")
ap.add_argument("--bin", type=float, default=1.0)
a = ap.parse_args()
z = np.load(a.npz)
lam, vec, free, Xc, m, dpn, axis = z["lam"], z["vec"], z["free"], z["Xc"], z["m_node"], int(z["dpn"]), z["axis"]
n_full = len(Xc) * dpn
span = np.array([0.0, 0.0, 1.0])
e_f, e_e = axis, np.cross(axis, span) / np.linalg.norm(np.cross(axis, span))
bins = np.floor((Xc[:, 2] - Xc[:, 2].min()) / a.bin).astype(int)
ub = np.unique(bins)
print(f"{a.npz}: {len(lam)} eigenpairs; bin {a.bin} m, {len(ub)} bins")
print(" idx   f[Hz]  flap  edge | torsion_frac(global) | theta sign changes | theta_rms(rad/unit)")
for i in np.argsort(lam):
    if lam[i] <= 0:
        continue
    full = np.zeros(n_full)
    full[free] = vec[i]
    U = full.reshape(-1, dpn)[:, :3]
    tot = float((m * (U**2).sum(1)).sum())
    ef, ee = float((m * (U @ e_f) ** 2).sum()) / tot, float((m * (U @ e_e) ** 2).sum()) / tot
    th_z, th, et = [], [], 0.0
    for b in ub:
        idx = np.nonzero(bins == b)[0]
        if len(idx) < 4:
            continue
        mm = m[idx]
        cm = (mm[:, None] * Xc[idx]).sum(0) / mm.sum()
        r = Xc[idx] - cm
        r[:, 2] = 0.0
        ucm = (mm[:, None] * U[idx]).sum(0) / mm.sum()
        du = U[idx] - ucm
        I = float((mm * (r**2).sum(1)).sum())
        t = float((mm * (r[:, 0] * du[:, 1] - r[:, 1] * du[:, 0])).sum() / max(I, 1e-300))
        et += I * t * t
        th_z.append(Xc[idx, 2].mean())
        th.append(t)
    th = np.array(th)
    big = np.abs(th) > 0.1 * np.abs(th).max()
    ts = th[big]
    sc = int((np.sign(ts[1:]) * np.sign(ts[:-1]) < 0).sum())  # sign changes of theta(z) among the bins carrying > 10 % of the peak rotation
    print(f"{i:4d} {np.sqrt(lam[i]) / (2 * np.pi):7.4f} {ef:5.3f} {ee:5.3f} | {et / tot:8.4f} | {sc:3d} | {np.sqrt((th**2).mean()):.3e}")
