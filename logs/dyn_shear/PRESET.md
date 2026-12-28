# Dynamic coupled case: vertical wind shear, rated (pre-set, written before any run of this study)

Question: does the coupled model give the right OSCILLATION (amplitude and phase), not only the right mean? User, 2026-12-28: "haz eso"
(the two studies proposed: a dynamic coupled case against OpenFAST, then the nonlinear static of the real blade). L5 stays closed whatever comes out.

## Case
The L5 production case (`cases/l5_twoway_rated/t126_cut_n20`, `_n30`; frozen code 137b3dff; flat_cut, dead load, gravity 0, tower off, 10.59 m/s at
150 m, 7.56 rpm, tilt -6, precone -4, 60 s) with ONE change: power-law shear exponent 0.2 (IEC 61400-1 normal wind profile) instead of 0.
OpenFAST: the 0R decks of T92 with PLexp 0.2 in a copy of the InflowWind file, and more outputs. Uniform twins (exponent 0) of every run.

## Quantity
X_n = complex amplitude of harmonic n of the rotor frequency (0.126 Hz) against blade azimuth (0 = blade up), least squares over the last 2 revolutions.
THE COMPARED QUANTITY IS THE INCREMENT dX_1 = X_1(shear) - X_1(uniform), each code minus itself. Reason, stated before measuring: tilt gives a 1P in both
codes, but AeroDyn has a skewed-wake correction (Skew_Mod 1) and CCBlade is not known to; the increment removes that difference to first order.
| row | quantity | class |
|---|---|---|
| S1 | dX_1 of one blade's aerodynamic torque about the shaft | verdict |
| S2 | dX_1 of one blade's aerodynamic thrust | verdict |
| S3 | dX_1 of the tip flap displacement (z 117 m axis; OpenFAST the same station) | verdict |
| S4 | dX_1 of tip edge; dX_1 of twist at 0.6 / 0.8 / 0.95 R | diagnostic (L5 already declares the twist distribution) |
| S5 | X_1 itself (tilt + shear) of S1 - S3 | diagnostic |
| S6 | rotor torque: change of the mean by shear, and 3P amplitude | diagnostic: no tolerance until its size is known |

## Tolerance
Amplitude: |ratio - 1| <= 5 % (repository ceiling, S3 of the thesis plan). Phase: <= 2.9 deg, the angle whose sine is 0.05, i.e. the same 5 % on the
quadrature part. A row passes only if BOTH hold on N20 and N30. No band is widened after reading.

## Gates (before any verdict)
G1 rigid aerodynamics: our BEM (azimuth sweep, no structure) against rigid OpenFAST, rows S1 and S2. A failure here is an aerodynamic difference and is
   reported as such; the coupled rows are still run but attributed.
G2 periodic: |X_1| of the last revolution within 1 % of the previous one, in every run.
G3 OpenFAST time step: dX_1 at DT 0.0025 and 0.005 within 1 %.
G4 our mesh: N20 and N30 within 1 % in amplitude and 0.6 deg in phase for each verdict row.
## Sensitivities of the reference (measured, not used to choose a reference)
UA_Mod 3 (reference) against UA_Mod 0, rigid: our BEM is quasi-steady, so this is the part of the gap that is unsteady aerodynamics.
BeamDyn damping mu x 6: our Rayleigh damping is 3 %, BeamDyn's is estimated near 0.5 % (zeta ~ pi f mu). Expected small: 1P is at 0.23 of the first flap frequency.
## What it cannot show
Tower passage (a short impulse, higher harmonics), gusts, turbulence, other operating points, gravity.
