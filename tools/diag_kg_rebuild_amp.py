"""T21: per-step Newmark (beta 1/4, gamma 1/2, dt) amplification of one eigenmode m u'' + c u' + k u = 0 of the production stepper with the
tangent-consistent Rayleigh damping of dynamic_newmark.rs (refresh_damping_values: C = eta_k (K + K_G + K_SP) + eta_m M, rebuilt from the CURRENT operator).
For a mode of A x = lambda M x (M lumped, unit modal mass): k = lambda, c = eta_k lambda + eta_m.  For lambda < 0 the stiffness-proportional term is NEGATIVE damping.
usage: python tools/diag_kg_rebuild_amp.py [--eta-k 7.9457e-3 --eta-m 0.11109 --dt 0.01] lambda1 lambda2 ...   (numpy only, no extension)
"""
import argparse

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--eta-k", type=float, default=7.9457e-3)
ap.add_argument("--eta-m", type=float, default=0.11109)
ap.add_argument("--dt", type=float, default=0.01)
ap.add_argument("lam", type=float, nargs="+")
a = ap.parse_args()
b, g, dt = 0.25, 0.5, a.dt
a0, a1, a2, a3, a4, a5 = 1 / (b * dt**2), g / (b * dt), 1 / (b * dt), 1 / (2 * b) - 1, g / b - 1, dt * (g / (2 * b) - 1)
a6, a7 = dt * (1 - g), g * dt
print(f"eta_k {a.eta_k} eta_m {a.eta_m} dt {dt}")
print(f"{'lambda':>12} {'c=eta_k*lam+eta_m':>20} {'|z|max per step':>16} {'rate 1/s':>12} {'continuous rate 1/s':>20}")
for lam in a.lam:
    k, c = lam, a.eta_k * lam + a.eta_m
    # state (u, v, a) -> next; solve (k + a0 + a1 c) u1 = a0 u + a2 v + a3 a + c (a1 u + a4 v + a5 a)
    keff = k + a0 + a1 * c
    Tm = np.zeros((3, 3))
    for j, e in enumerate(np.eye(3)):
        u, v, ac = e
        u1 = (a0 * u + a2 * v + a3 * ac + c * (a1 * u + a4 * v + a5 * ac)) / keff
        a1n = a0 * (u1 - u) - a2 * v - a3 * ac
        v1 = v + a6 * ac + a7 * a1n
        Tm[:, j] = (u1, v1, a1n)
    z = np.abs(np.linalg.eigvals(Tm)).max()
    disc = c * c - 4 * k
    s = (-c + np.sqrt(disc)) / 2 if disc >= 0 else -c / 2
    print(f"{lam:12.4g} {c:20.4g} {z:16.4g} {np.log(z) / dt:12.4g} {s:20.4g}")
