# Nonlinear static of the real blade shell under the rated mean load (pre-set, written before any run of this study)

Question: how large are, ON OUR OWN MODEL, the two declared limits of the linear shell (docs/validation_l5_two_way.md 3.3): C1 (no geometric
nonlinearity of the section twist) and C2 (trailing-panel deflection outboard of 0.7 R computed outside linear validity)? L5 stays closed.

Why again: T56 stopped at 66 % of the centrifugal load and T123 at 4 % of the total, both at z = 95.2 m. That is a node of the defective 1.02 mm strip that
f7f18809 (T124) repaired the day after. No nonlinear run exists on the corrected mesh.

## Problem
Solid mesh and laminate of run t126 cut_n20-11800099 (corrected mesher, frozen code 137b3dff), clamped root, coned. Total-Lagrangian f_int of the Rust assembler:
f_int(u) - mu (f_cf0 - K_SP u) - lam f_aero = 0, f_aero = the stored revolution-mean nodal load of T133 (`loads.npz`, total), DEAD load, as in production.
Path: mu 0 -> 1 at lam = 0, then lam 0 -> 1. Newton; if a step fails after 3 halvings, backward-Euler pseudo-time (nodal mass / tau) at that load until the TRUE
static residual converges. The pseudo-time term vanishes at convergence: no artificial stiffness is left in a reported state.
Reported state: true residual <= 1e-6 of the applied load norm. A state that does not reach it is not reported as a result.

## Rows (NL = this state at mu = lam = 1; LIN = production linear K + K_G + K_SP, T133 `u_fields.npz`; same mesh, same load, same reads)
| row | quantity | reference | class |
|---|---|---|---|
| N1 | NL - LIN twist at 0.6 R and 0.8 R, box read | BeamDyn NL - linear under our loads (T130): +0.211, +0.361 deg | agree if within 5 % of BeamDyn's twist there: 0.05 / 0.13 deg |
| N2 | trailing-edge deflection relative to the rigid box at 0.8 / 0.9 R, NL and LIN | LIN 56-68 / 213-249 mm (T134); frame estimate of the NL 12-18 mm (L309) | reported; C2 confirmed if NL < half of LIN |
| N3 | twist by the production read (flat_cut) minus box read at 0.95 R, NL and LIN | LIN about +1.0 deg (T135b) | reported |
| N4 | tip flap NL / LIN | BeamDyn NL / linear under the same load | 5 % |
| N5 | axial tip displacement sign | inward in BeamDyn NL | sign |
Mesh: N20 first; a number is evidence only with N30 (or, if N30 is not affordable, stated as single-mesh).
A failure to reach lam = 1 is a result: load reached, place, and the smallest eigenvalue of the tangent.
## What it cannot show
The coupled effect on D1 - D3 (the load is frozen), follower loads, dynamics.
