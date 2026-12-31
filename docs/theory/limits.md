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
| [2. Thin trailing panel outboard](#2-the-thin-trailing-panel-outboard) | section twist beyond 0.7 R, thrust | about 1 deg at 0.9 R to 0.95 R |
| [3. Limits 1 and 2 partly cancel](#3-the-two-limits-partly-cancel) | thrust, torque, flap | tip flap error 4.4 % with both, 9.7 % without the second |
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

These numbers come from the *beam* model. We tried the same calculation with the shell of the full blade, and it stopped before the
rated load. The thin trailing panel 95 m from the root (the one of [limit 2](#2-the-thin-trailing-panel-outboard)) snaps first: at 86 % of the centrifugal load
when it acts alone, and at 4.9 % of the loads when the centrifugal and the aerodynamic load grow together. No state beyond the snap was found. This was seen on one mesh. The effect has therefore not been shown on the shell itself. See
[the validation report](../validation-report/08-nonlinear-blade.md).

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

It matters because the default section twist is read from the whole skin and so includes the panel's movement: about 1 deg of
additional nose-down twist at 0.9 R to 0.95 R. Reading only the box between the webs (`box_skin`) avoids the panel, but the
webs end before the tip, and what the correct aerodynamic twist of such a deformed section would be is a separate question.

**In practice:** do not use the section twist outboard of about 0.7 R as a result. At 0.95 R, no reading of the section twist
converged with mesh refinement.

## 3. The two limits partly cancel

The first limit leaves out nose-down twist, which makes the blade carry too much load. The second adds nose-down twist near the tip,
which unloads it. In integrated quantities they compensate in part. The comparison below replaces the default twist reading
with `box_skin`, which removes the second effect and leaves the first (coarser mesh, 20 elements along the chord):

| Quantity | OpenFAST | Default (`flat_cut`) | With `box_skin` |
|---|---|---|---|
| Rotor thrust | 2.175 MN | 2.232 MN (+2.6 %) | 2.281 MN (+4.9 %) |
| Tip flap deflection | 13.61 m | 14.20 m (+4.4 %) | 14.93 m (+9.7 %) |
| Change of thrust due to flexibility | -12.4 % | -10.8 % | -8.8 % |
| Change of torque due to flexibility | -3.8 % | -4.1 % | -3.1 % |

The last two rows compare the flexible rotor with the rigid one, in percent of the rigid value. For our model they use the sum
of the nodal forces on the deformed blade.

**About half of the agreement in the thrust change, and the fact that the tip flap error stays below 5 %, depend on this
compensation.** The default configuration reproduces the integrated response of this blade at this operating point. It does
not follow that its twist distribution is right, or that the errors will cancel equally well for another blade, another wind
speed or another laminate. We recommend running both estimators: the difference between them indicates how much the
trailing panel matters in your case.

The reference has a limit of its own. Its beam sections contain no coupling between bending and twist, while the taper of the
blade produces some. At 0.6 R this accounts for about 0.36 deg of the difference: the shell twists less nose-down than
even the linear beam. A separate calculation supports this at 0.6 R, where taper gives 0.20 of the
0.23 deg found without centrifugal stiffening; no independent model of the whole blade has confirmed it.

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
[limit 1](#1-no-geometric-nonlinearity); a third to a half of the difference in twist is the bend-twist difference of [section 3](#3-the-two-limits-partly-cancel).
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
