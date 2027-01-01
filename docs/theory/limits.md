# Known limits

Every model is wrong somewhere. This page says where this one is, by how much, and how we know. Unless stated otherwise,
the numbers are for the IEA 15 MW blade at its rated point: 10.59 m/s, 7.56 rpm, steady uniform wind, tip deflection
about 14 m. They were obtained on two meshes, with 20 and 30 elements along the chord, and are given as "20 / 30" where
both are quoted.

The reference is OpenFAST 5.0.0 with the nonlinear beam model BeamDyn and the aerodynamic model AeroDyn. The complete
record is in [the two-way validation](../records/validation_l5_two_way.md).

| Limit | Affects | Size |
|---|---|---|
| [1. No geometric nonlinearity](#1-no-geometric-nonlinearity) | section twist, thrust | 0.21 deg at 0.6 R, 0.36 deg at 0.8 R |
| [2. Thin trailing panel outboard](#2-the-thin-trailing-panel-outboard) | shape of the skin beyond 0.7 R; the twist only if read from the whole skin | about 1 deg at 0.9 R to 0.95 R |
| [3. What this does to the rotor](#3-what-this-does-to-the-rotor) | thrust, torque, flap | tip flap 9.7 % too large, thrust 4.9 % |
| [4. Quasi-steady aerodynamics](#4-quasi-steady-aerodynamics) | phase of periodic loads | 5.6 deg at once per revolution |
| [5. Periodic loads on the flexible blade](#5-periodic-loads-on-the-flexible-blade) | oscillating thrust and flap in wind shear | +14 % and +25 %, on both meshes |
| [6. What has been validated](#6-what-has-been-validated-and-what-has-not) | transients, gusts, turbulence, whole turbine | not modelled or not validated |

## 1. No geometric nonlinearity

The shell is linear: equilibrium is written on the undeformed blade. When a blade is bent far out of its plane, though, the
flap and edge loads act with lever arms about its bent axis and twist it further, nose-down. A linear model misses that part
of the twist.

We measured the effect with BeamDyn, by applying the same loads to its linear and its nonlinear version:

| Station | Nose-down twist missing from the linear model |
|---|---|
| 0.6 R | 0.21 deg |
| 0.8 R | 0.36 deg |

(Elastic twist is counted positive nose-up in our output, so the linear model reads +0.21 and +0.36 deg relative to the
nonlinear one.)

These numbers come from the *beam* model. The shell of the full blade shows the same effect. We applied the mean loads of the rated point to it without rotation, in a nonlinear calculation that follows the
blade past the buckling of its thin panels (20 elements along the chord; elastic twist in deg):

| Radius over tip radius | Shell, linear | Shell, nonlinear | Beam, linear | Beam, nonlinear |
|---|---:|---:|---:|---:|
| 0.6 | -0.47 | -0.66 | -0.71 | -0.96 |
| 0.8 | -1.82 | -2.67 | -2.20 | -2.64 |
| 0.9 | -2.88 | -4.43 | -3.15 | -3.63 |

At 0.8 R the nonlinear shell ends where the nonlinear beam does, but by compensation: the twist missing in the linear shell is made up by the buckling of its skin. At 0.9 R it twists 0.8 deg more, because its thin skin has buckled. The finer mesh gives the same change within 8 % up to 75 % of the load. This calculation is a separate
tool: the coupled solver is still linear.

**In practice:** expect the error to grow with deflection, and more than proportionally. At low wind it is small. Do not
use the model for deflections well beyond those of normal operation.

The shortening of the projected span is also a nonlinear effect. For the aerodynamics it is restored explicitly (see
[Aerodynamics](aerodynamics.md#radius-and-span-shortening)). In the structural output it is absent, so the axial tip
displacement of the shell is not comparable with that of a nonlinear beam: it has the opposite sign, as [published](../validation-report/09-other-studies.md#opposite-signs) for another
linear model of this blade. Do not use it.

## 2. The thin trailing panel outboard

Outboard of about 0.7 R the skin near the trailing edge of this blade is only 2 to 3 mm thick, and beyond 0.82 R it has no
sandwich core. Linear theory predicts that this panel bends, relative to the structural box, by

| Station | Deflection of the trailing edge relative to the box (20 / 30) |
|---|---|
| 0.8 R | 56 / 68 mm |
| 0.9 R | 213 / 249 mm |

That is up to roughly a hundred times the wall thickness. Linear plate theory holds for deflections well below *one*
thickness, so the computed deflection cannot be trusted. It is not simply too large: in a nonlinear calculation of the outer
blade, at 20 % of the load, the panel 105 m from the root moved about three times as far as in linear theory (171 / 165 mm
against 55 / 57 mm) and the trailing edge went to the other side, while the box between the webs kept its shape within about
1 mm. At 30 % and 50 % of the load no stable state was found, so the deflection at full load is not known.

The BEM needs one twist angle for each section, so it matters what is read. `flat_cut` reads the whole skin and counts the movement of the panel as about 1 deg of additional nose-down twist at 0.9 R to
0.95 R. The default, `box_cut`, reads only the box between the shear webs, the part that keeps its shape. The reason is that the lift and drag tables
belong to the undeformed airfoil. What the deformed panel does to the air is neglected; we have not shown that it is small.

The webs end before the tip. From one chord inboard of their end, `box_cut` is a straight line between the last box section and the closed tip. Holding the last box value to the tip instead changes the tip flap deflection
by 0.8 % and the change of thrust by 0.24 points.

**In practice:** do not use skin deflections near the trailing edge outboard of about 0.7 R. Do not use the section twist outboard of 0.94 R as a result: it is an interpolation.

## 3. What this does to the rotor

The nose-down twist that the first limit leaves out makes the blade carry too much load. With the default reading nothing hides it. With the whole-skin reading, the movement of the panel unloads the tip
and compensates in part (coarser mesh, 20 elements along the chord):

| Quantity | OpenFAST | Default (`box_cut`) | With `flat_cut` |
|---|---|---|---|
| Rotor thrust | 2.175 MN | 2.281 MN (+4.9 %) | 2.232 MN (+2.6 %) |
| Rotor torque | 19.29 MN m | 19.50 MN m (+1.1 %) | 19.28 MN m (0.0 %) |
| Tip flap deflection | 13.61 m | 14.92 m (+9.7 %) | 14.20 m (+4.4 %) |
| Change of thrust due to flexibility | -12.4 % | -8.8 % | -10.8 % |
| Change of torque due to flexibility | -3.8 % | -3.1 % | -4.1 % |

The last two rows compare the flexible rotor with the rigid one, in percent of the rigid value. For our model they use the sum
of the nodal forces on the deformed blade.

**`flat_cut` is closer to OpenFAST, and that is not a reason to prefer it.** The agreement comes from two errors of opposite sign, which need not cancel for another blade, another wind
speed or another laminate. It was the default until 31 December 2026, and the results in wind shear below and the comparison with Zhou et al. in the report were made with it. We recommend running both
readings: the difference between them indicates how much the trailing panel matters in your case.

The reference has a small numerical error as well: near the tip, BeamDyn with the released settings twists too much, by 0.1 deg at 0.9 R and 0.2 deg at 0.95 R under the full mean load ([measured here](../validation-report/08-nonlinear-blade.md#how-exact-is-the-beam)).

It also has a limit of its own. Its beam sections contain no coupling between bending and twist, while the taper of the
blade produces some. At 0.6 R this accounts for about 0.36 deg of the difference: the shell twists less nose-down than
even the linear beam. Two separate tests show it, and a solid
model of part of the blade gives the same effect ([validation report, chapter 6](../validation-report/06-coupled-rotor.md#why-our-blade-twists-less)).

## 4. Quasi-steady aerodynamics

In a sheared wind each blade meets faster air at the top of its path than at the bottom, and its load oscillates once per
revolution. We compared this oscillation for a **rigid** rotor in a power-law wind profile with exponent 0.2. The quantity is
the once-per-revolution component of one blade's load, sheared minus uniform wind, so that the effect of tilt drops out to
first order:

| Reference | Torque amplitude | Torque phase | Thrust amplitude | Thrust phase |
|---|---|---|---|---|
| AeroDyn, quasi-steady airfoils | +0.7 % | 0.1 deg | +1.6 % | 0.1 deg |
| AeroDyn, unsteady airfoils | +1.5 % | leads by 5.6 deg | +2.3 % | leads by 4.3 deg |

With the same physics the two codes agree. The remaining phase difference is the delay with which lift builds up in attached
flow, which our model leaves out: 5.6 deg of rotation, or 0.12 s at this speed.

**In practice:** this holds for a *rigid* blade only: once-per-revolution amplitudes in attached flow are usable, and phases are
early by a few degrees. For the flexible blade the errors are much larger, as the next section shows. The error of the quasi-steady
model grows with frequency. In stall, or for fast pitch action, the model lacks the relevant physics altogether.

## 5. Periodic loads on the flexible blade

We repeated the shear comparison with the *flexible* blade, coupled in both directions: rated speed, exponent 0.2, against OpenFAST
with BeamDyn and unsteady airfoils. The quantity is again the once-per-revolution change caused by the shear. A negative phase
means that our response comes later. The meshes with 20 and 30 elements along the chord give the same result, within 0.24 % and 0.02 deg.

| Quantity, one blade | Amplitude | Phase | Within 5 % and 2.9 deg |
|---|---|---|---|
| Torque | -2.6 % | +0.7 deg | yes, but see below |
| Thrust | **+14 %** | -2.3 deg | **no** |
| Flap deflection near the tip | **+25 %** | -5.8 deg | **no** |

**The oscillating thrust and flap deflection are not validated: they are too large.** The torque must not be quoted alone. Its
agreement is partly a cancellation: our model leaves out the delay of the unsteady airfoils, and it has an extra lag of its own.
Against OpenFAST with quasi-steady airfoils, where the first difference is absent, the torque is 4.5 % low and 4.6 deg late.

Unsteady airfoil aerodynamics does not explain the gap, because thrust and flap differ about as much from the quasi-steady
OpenFAST (+12 % and +22 %). **The cause is the linear structure.** When the load rises, the section of the linear shell turns nose-up by 0.20 deg at 0.6 R and
0.26 deg at 0.8 R, which raises the load further. The nonlinear beam hardly turns: 0.01 and 0.05 deg, in the other direction. The same change of load on
one beam model shows it directly: +0.11 and +0.13 deg if the beam is linear, +0.01 and -0.03 deg if it is nonlinear. This is
[limit 1](#1-no-geometric-nonlinearity), and our shell with large rotations [shows it too](../validation-report/08-nonlinear-blade.md#twist-under-a-change-of-the-edgewise-load); a third to a half of the difference in twist is the bend-twist difference of [chapter 6 of the report](../validation-report/06-coupled-rotor.md#why-our-blade-twists-less).
The aerodynamics is not the cause: given the blade motion of OpenFAST, our BEM returns its oscillating thrust and torque within 3.5 % and 0.5 deg.

**In practice:** do not use the coupled model for fatigue loads or for the amplitude of flapwise motion. Good agreement of the mean
values says nothing about the oscillation around them. Faster changes of load, such as the passage of the tower, have not been tested; expect them
to suffer from this limit and from the [missing airfoil delay](#4-quasi-steady-aerodynamics).

The complete comparison, with curves and checks, is in the [validation report](../validation-report/07-wind-shear.md).

## 6. What has been validated, and what has not

**Supported by comparison with OpenFAST:** the *mean* response of the coupled blade at rated wind. Power, torque, thrust and
tip deflections agree within 5 %, on both meshes.

**Not covered by the two-way validation:**

- the section twist distribution, for the reasons above: the difference is about 0.6 deg at 0.6 R and 0.8 R;
- periodic loads of the coupled, flexible blade: **compared, not validated**. Thrust and flap in wind shear are outside the 5 %
  criterion on both meshes ([section 5](#5-periodic-loads-on-the-flexible-blade));
- any other time-dependent response of the coupled blade;
- gusts, turbulence, start-up, shut-down, control;
- operating points other than rated;
- tower, drivetrain and whole-turbine modes, which are not in the model;
- coupling with a CFD solver;
- other blades.

Two meshes give a difference, not a proof of convergence. If your conclusion depends on a small change, repeat it on a finer
mesh.

## Checklist before you trust a result

1. Did every time step in the interval you analyse converge? Look at the preCICE iterations log.
2. Has the transient decayed? Compare the last two revolutions.
3. Is `bem_root_failures.csv` free of entries in that interval?
4. Which twist estimator was used? It is recorded in `bem_twist_estimator.json`. Does the other one change your conclusion?
5. Does a finer mesh change it?
6. Are you comparing one blade or the whole rotor? See [Coupling](coupling.md#three-blades-from-one).
