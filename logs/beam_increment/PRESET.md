# Does geometric nonlinearity alone change the section twist under an oscillating load? (written 2026-12-29 before the run)

One beam model (BeamDyn standalone, blade style 0R, rotating base, up 4 deg, tools of T133), two states:
* linear: load increment applied at 1 % scale on the unloaded rotating blade (as in `logs/l5_twoway/t133`);
* nonlinear: the same increment applied around the full mean load, as a central difference (mean + d, mean - d) / 2.
Increment d = 0.115 F + 0.245 E + 0.023 M of the mean loads of run cut_n20 (flapwise, edgewise, pitching moment), the shares of `docs/validation-report/07-wind-shear.md`.
Known before: linear beam +0.11 / +0.13 deg at 0.6 / 0.8 R (chapter 7 table); coupled quasi-steady OpenFAST -0.006 / -0.047 deg.

Class: geometric nonlinearity explains the larger part of the difference between the linear beam and OpenFAST if the nonlinear increment is at most
half of the way back at BOTH stations: <= 0.052 / <= 0.042 deg. It does not if neither holds. Otherwise mixed.
Gate: the linear increment must repeat 0.11 / 0.13 within 0.02 deg.
