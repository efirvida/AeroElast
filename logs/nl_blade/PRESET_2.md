# Nonlinear static of the real blade, both loads together (pre-set 2, 2026-12-29, written before any run of this path)

User's go-ahead: 2026-12-29. PRESET.md stays as it is; its path (centrifugal first) ended at a snap of the trailing panel at 86.2 % and is not retried.
Known when this was written: that result, and the strip-wise budget of the shear gap (`logs/dyn_shear/strip_gap_n20.txt`): the elastic twist of our sections carries the thrust gap.

## Path
f_int(u) - s (f_cf0 - K_SP u) - s f_aero = 0, s from 0 to 1. Same mesh (N20), laminate, clamp, dead aerodynamic load, residual limit (1e-6 of |f_cf0 + f_aero|) and solver as before.
At s < 1 this is not a state of the rotor at lower speed; only s = 1 is read as a result. s = 1 is the same equilibrium problem as mu = lam = 1 of PRESET.md, so rows N1 - N5 with their classes apply unchanged.

## New row
| row | quantity | reference | class |
|---|---|---|---|
| N6 | static twist increment at 0.6 / 0.8 R (box read) under the oscillating part of the load (11.5 % flapwise, 24.5 % edgewise, 2.3 % pitching moment of the mean load), from the tangent at s = 1 | linear shell 0.16 / 0.21 deg nose-up; OpenFAST, quasi-steady, -0.006 / -0.047 deg (1P, in phase with thrust) | geometric nonlinearity is the main cause if the tangent gives at most 0.077 / 0.082 deg (half of the way) at BOTH stations; it is not if at neither; mixed otherwise |

## If s = 1 is not reached
Reported: the last s, the place, the smallest eigenvalue. N1 - N6 are then not measured. N6 at the last state may be shown as a trend, labelled as such, never as the verdict.
One attempt of at most 26000 s after the short jobs. N30 only if N20 reaches s = 1.
