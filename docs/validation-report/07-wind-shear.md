# 7. The coupled rotor in wind shear

**Question.** When the wind is stronger at the top of the rotor than at the bottom, the load on each blade rises and falls once per
revolution. Does the coupled model give the right size and timing of this oscillation?

**Answer in short.** No. The oscillation of the thrust of a blade is 14 % too large and that of its flapwise deflection 25 % too large, against a
tolerance of 5 %. The torque is within the tolerance, but only because two differences cancel. A finer mesh gives the same result. With a *rigid*
blade the same comparison succeeds. The difference starts in the structure: the sections of a *linear* shell twist nose-up when the load rises, and those of a
nonlinear blade hardly twist. Given the blade motion of OpenFAST, our aerodynamics returns the loads of OpenFAST within the tolerance.
**Periodic loads computed with this version are not validated.**

## Why wind shear

[Chapter 6](06-coupled-rotor.md) compared mean values in steady, uniform wind. Agreement of a mean says little about how a model reacts when the
load changes, and fatigue depends on those changes. Wind shear is the simplest realistic test: it is always present, it is strictly periodic, and
one number describes it.

## Configuration

Everything is as in [chapter 6](06-coupled-rotor.md#configuration), including the two meshes N20 and N30, except the wind and the twist reading. **These runs were made with
`twist_estimator: flat_cut`, the default at the time, and have not been repeated with the present default.**

| | |
|---|---|
| Wind | power law with exponent 0.2, 10.59 m/s at the hub height of 150 m |
| Rotor | IEA 15 MW, 7.56 rpm fixed, tilt -6 deg, precone -4 deg; no tower, no weight |
| Simulated time | 60 s, 7.6 revolutions; the last two are analysed |
| Reference | OpenFAST 5.0.0, BeamDyn and AeroDyn, time step 0.0025 s, with the blade sections of chapter 6 |

OpenFAST is used in two versions:

- **with unsteady airfoils.** The lift follows a change of the angle of attack with a delay. This is the more complete model and is
  *the* reference. The results are judged against it.
- **with quasi-steady airfoils.** The lift follows at once, as in our model. This version helps to find the cause of a difference. Its structural damping is six
  times larger, because with the original damping this blade starts to vibrate by itself at 3.6 Hz.

## What is compared

For each load and deflection of **one blade** we take the part that repeats once per revolution, as an amplitude and a phase. From the result in
sheared wind we subtract the result of the *same code* in uniform wind. What remains is the change caused by the shear.

The subtraction is needed because the tilt of the rotor alone also causes an oscillation once per revolution, and the two codes treat it differently. The
rigid blade [below](#first-the-rigid-blade) shows how much.

**Tolerance.** 5 % in amplitude and 2.9 deg in phase, a mark of closeness that we chose ourselves. An error of 2.9 deg in phase is as large as one of 5 % in amplitude. A quantity passes
only if both hold, on both meshes. Torque, thrust and flapwise deflection were chosen as the quantities to judge; the edgewise deflection was declared
supplementary. All this, and the choice of the reference, was written down before the runs. **Neither the tolerance nor the reference was changed
afterwards.** The quasi-steady version of the flexible reference was added after the rigid blade had been read, and before any coupled result was known.

A positive phase difference means that our response comes earlier, a negative one that it comes later. One degree is 0.022 s. Deflections are read 115.4 m from the
root (0.986 R), because our runs record the motion of a point of the skin there.

## First, the rigid blade

Without deformation only the aerodynamics is tested.

<!-- table: shear_rigid -->

| AeroDyn with | Quantity | Unit | Amplitude, AeroDyn | Amplitude, this code | Difference, % | Phase, AeroDyn, deg | Phase, this code, deg | Difference, deg | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| quasi-steady airfoils | Torque | MN m | 2.205 | 2.219 | +0.66 | 0.09 | -0.03 | -0.12 | pass |
| quasi-steady airfoils | Thrust | kN | 99.05 | 100.6 | +1.61 | 0.20 | 0.09 | -0.11 | pass |
| unsteady airfoils | Torque | MN m | 2.186 | 2.219 | +1.49 | -5.63 | -0.03 | +5.60 | **fail** |
| unsteady airfoils | Thrust | kN | 98.43 | 100.6 | +2.25 | -4.26 | 0.09 | +4.35 | **fail** |

<!-- end table -->

**Against AeroDyn with the same kind of airfoil model the agreement is close.** Against unsteady airfoils the amplitudes pass, but our loads come 5.6 deg and 4.3 deg too
early. That is the delay of the lift, which our model does not have, and by the tolerance it is a **failure**.

![Loads of one rigid blade against azimuth](figures/shear_rigid.png)

*Middle and right.* The change caused by shear is largest when the blade points down (180 deg). There our thrust drops by 4.5 kN more than that of quasi-steady
AeroDyn. The two agree better over the rest of the turn, so this remaining difference is not a pure once-per-revolution error.

*Left.* In uniform wind the curves do not agree at all: our torque oscillates almost twice as much, with another phase. The cause is a correction in AeroDyn for
the skewed wake of a tilted rotor, which makes the induced velocity uneven across the disc. Our BEM has no such correction. With the correction
switched off in AeroDyn the two agree:

<!-- table: shear_skew -->

| Model | Torque, MN m | Phase, deg | Thrust, kN | Phase, deg |
|---|---:|---:|---:|---:|
| this code | 0.292 | 27.6 | 18.2 | -51.0 |
| OpenFAST, quasi-steady, skewed-wake correction off | 0.291 | 27.8 | 17.9 | -50.4 |
| OpenFAST, quasi-steady, skewed-wake correction on | 0.163 | 123.4 | 14.3 | -105.2 |

<!-- end table -->

It is a missing part of the model, not an error in the equations it solves. In the sum over three blades it cancels; in the load of a single blade it does not. This is
why each code is compared with its own uniform run.

## The flexible rotor

<!-- table: shear_flexible -->

| OpenFAST with | Quantity | Unit | OpenFAST | N20 | N30 | Amplitude N20, % | Amplitude N30, % | Phase N20, deg | Phase N30, deg | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| unsteady airfoils | Torque | MN m | 1.606 | 1.565 | 1.566 | -2.58 | -2.51 | +0.69 | +0.69 | pass |
| unsteady airfoils | Thrust | kN | 74.43 | 85 | 85.08 | +14.21 | +14.31 | -2.25 | -2.25 | **fail** |
| unsteady airfoils | Flap deflection near the tip | m | 1.504 | 1.873 | 1.878 | +24.56 | +24.85 | -5.84 | -5.83 | **fail** |
| unsteady airfoils | Edge deflection near the tip | m | 0.2921 | 0.3057 | 0.3067 | +4.63 | +4.99 | -6.06 | -6.07 | **fail**, supplementary |
| quasi-steady airfoils | Torque | MN m | 1.638 | 1.565 | 1.566 | -4.45 | -4.37 | -4.63 | -4.63 | **fail** |
| quasi-steady airfoils | Thrust | kN | 75.84 | 85 | 85.08 | +12.07 | +12.17 | -6.71 | -6.71 | **fail** |
| quasi-steady airfoils | Flap deflection near the tip | m | 1.542 | 1.873 | 1.878 | +21.50 | +21.78 | -7.98 | -7.96 | **fail** |
| quasi-steady airfoils | Edge deflection near the tip | m | 0.2992 | 0.3057 | 0.3067 | +2.17 | +2.52 | -8.91 | -8.91 | **fail**, supplementary |

<!-- end table -->

![Differences in amplitude and phase with the accepted region](figures/shear_errors.png)

The green area is the tolerance; the flexible results are those of N30. Of the flexible blade only one point lies inside.

![Change caused by shear against azimuth](figures/shear_increment.png)

- **Thrust fails.** The swing is 14 % too large, at the highest and at the lowest load alike.
- **Flapwise deflection fails**, by 25 % and nearly 6 deg. The excess is larger than that of the thrust.
- **Torque passes, but do not quote it alone.** Our model lacks the delay of the airfoils, which makes its response early, and the flexible blade adds a delay of its own,
  which makes it late. The two nearly cancel. Against quasi-steady OpenFAST, which lacks the first delay too, the torque comes 4.6 deg late and
  **fails**.
- **Edgewise deflection**, supplementary: the amplitude is just inside the tolerance, the phase is 6 deg late.

The small step near 200 deg in the black edgewise curves is not physical. The plotted revolution starts and ends there, and the edgewise motion of the
lightly damped reference had not fully died out ([checks](#checks)).

**We had expected something else.** With rigid blades our model agrees with quasi-steady AeroDyn. If the structure and the coupling were right, the flexible
model should therefore agree with quasi-steady OpenFAST, and differ from the unsteady version by a few degrees of phase only. That expectation was written down before the
coupled run was read, and it was wrong: against the quasi-steady version all three judged quantities fail. **The missing airfoil delay is not the main cause of the gap.**

### The mesh is not the cause

Change from N20 to N30, in the part caused by shear:

<!-- table: shear_meshes -->

| Quantity | Amplitude, N30 against N20, % | Phase, deg |
|---|---:|---:|
| Torque | +0.08 | +0.000 |
| Thrust | +0.09 | +0.002 |
| Flap deflection near the tip | +0.23 | +0.011 |
| Edge deflection near the tip | +0.34 | -0.003 |

<!-- end table -->

The judged quantities change by at most 0.24 %, a hundredth of the gap in flap. As in chapter 6, two meshes that agree can still share an error.

### Mean values and faster components

Shear also lowers the mean load a little and adds components at two and three times per revolution. There is no tolerance for these numbers; they are given for
completeness.

<!-- table: shear_mean_and_harmonics -->

| Quantity, one blade | Unit | Change of mean, OpenFAST | N20 | N30 | Twice per revolution, OpenFAST | N20 | N30 | Three times, OpenFAST | N20 | N30 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Torque | MN m | -0.212 | -0.218 | -0.218 | 0.121 | 0.111 | 0.112 | 0.0078 | 0.0078 | 0.0078 |
| Thrust | kN | -11.1 | -13.9 | -13.9 | 6.15 | 6.78 | 6.79 | 0.59 | 0.71 | 0.71 |
| Flap deflection near the tip | m | -0.28 | -0.362 | -0.363 | 0.194 | 0.228 | 0.229 | 0.034 | 0.037 | 0.037 |
| Edge deflection near the tip | m | +0.0458 | +0.0506 | +0.0507 | 0.0327 | 0.0328 | 0.0329 | 0.0055 | 0.0048 | 0.0048 |

<!-- end table -->

The change of the mean thrust and flap is overestimated by 25 % to 30 %. The faster components are at least ten times smaller than the
once-per-revolution part in torque and thrust, and eight to nine times in the deflections.

## Why: the sections twist when they should not

When the load rises, the sections of our blade turn nose-up. This increases the angle of attack, and the load rises further. In OpenFAST the sections hardly turn, and
outboard they turn the other way.

![Change of the section twist along the span](figures/shear_twist.png)

The phase in the table and the figure is relative to the thrust of the same model. Near 0, the section turns nose-up while the load rises; near 180 or -180, nose-down.

<!-- table: shear_twist_stations -->

| Radius over tip radius | N20, deg | phase, deg | N30, deg | phase, deg | OpenFAST unsteady, deg | phase, deg | OpenFAST quasi-steady, deg | phase, deg |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.4 | 0.067 | -14 | 0.067 | -14 | 0.009 | -25 | 0.008 | -12 |
| 0.6 | 0.195 | -14 | 0.195 | -14 | 0.010 | -126 | 0.006 | -168 |
| 0.8 | 0.264 | -17 | 0.266 | -17 | 0.048 | -166 | 0.047 | 176 |
| 0.9 | 0.238 | -19 | 0.246 | -19 | 0.048 | -157 | 0.044 | -179 |
| 0.95 | 0.221 | -18 | 0.221 | -18 | 0.045 | -148 | 0.038 | -172 |

<!-- end table -->

At 0.6 R and 0.8 R our sections turn by 0.20 and 0.26 deg, a little after the thrust. The quasi-steady OpenFAST gives 0.006 and 0.047 deg in the opposite sense. The phase of the
OpenFAST curves near 0.55 R has little meaning, because the amplitude is almost zero there; the same holds for ours inboard of 0.3 R.

**It is a static property of the linear shell, not an effect of the time integration.** In chapter 6 the twist under each mean load was computed separately with the linear shell
and with BeamDyn in linear form. Scaled by the share of each load that oscillates here, 11.5 % for the flapwise load, 24.5 % for the edgewise load and
2.3 % for the pitching moment, they give:

<!-- table: shear_twist_static -->

| Radius over tip radius | Coupled run, N20, deg | Linear shell, flap and edge loads, deg | with pitching moment, deg | Linear beam, flap and edge loads, deg | with pitching moment, deg |
|---|---:|---:|---:|---:|---:|
| 0.4 | 0.067 | +0.07 | +0.06 | +0.05 | +0.04 |
| 0.6 | 0.195 | +0.20 | +0.16 | +0.14 | +0.11 |
| 0.8 | 0.264 | +0.30 | +0.21 | +0.20 | +0.13 |
| 0.9 | 0.238 | +0.32 | +0.19 | +0.24 | +0.14 |
| 0.95 | 0.221 | +0.32 | +0.18 | +0.27 | +0.15 |

<!-- end table -->

The shell estimate is about the size of what the coupled run shows. It ignores timing, and assumes that the oscillating load has the same distribution
along the blade as the mean load, so agreement within some hundredths of a degree is all that can be expected.

**A beam also twists nose-up if it is linear.** To test this directly we applied the same change of load to one beam model, BeamDyn, in two ways: in linear
form, and in nonlinear form around the full mean load. The criterion was fixed before the run: nonlinearity is the main cause if it removes at least half of the
difference between the linear beam and OpenFAST at both 0.6 R and 0.8 R.

<!-- table: shear_beam_increment -->

| Radius over tip radius | Beam, linear, deg | Beam, nonlinear, deg | Coupled OpenFAST, quasi-steady, deg |
|---|---:|---:|---:|
| 0.4 | +0.043 | +0.012 | +0.008 |
| 0.6 | +0.109 | +0.007 | -0.006 |
| 0.8 | +0.133 | -0.028 | -0.047 |
| 0.9 | +0.141 | -0.032 | -0.044 |
| 0.95 | +0.154 | -0.031 | -0.037 |

<!-- end table -->

It removes nearly 90 % of it at both. The last column is the part of the coupled result that moves with the thrust.

**The reason is the shape of the blade.** An edgewise load twists the inner sections because the outer part of the blade does not lie on their axis. This blade is built curved
upwind, with the tip 4 m in front of the root axis; there the oscillating edgewise load turns the sections nose-up. Under the mean load the tip lies 10 m behind that axis. The lever arm has changed
side, and the same load turns the sections nose-down. A linear model always computes with the shape as built.

To test this, we moved only the axis of an unloaded blade from one shape towards the other, and applied the same oscillating edgewise load each time. This is a separate short calculation from
statics, with the section stiffness of the reference, and uses neither BeamDyn nor the shell:

<!-- table: shear_twist_offset -->

| Tip offset from the root axis, m (positive: downwind) | Twist at 0.4 R, deg | 0.6 R | 0.8 R | 0.9 R |
|---|---:|---:|---:|---:|
| -4.0 | +0.040 | +0.096 | +0.127 | +0.136 |
| -0.4 | +0.017 | +0.039 | +0.043 | +0.045 |
| +3.1 | -0.006 | -0.018 | -0.042 | -0.045 |
| +6.6 | -0.029 | -0.074 | -0.124 | -0.135 |
| +10.1 | -0.051 | -0.129 | -0.205 | -0.221 |

<!-- end table -->

![Twist under the edgewise load against the offset of the tip](figures/shear_twist_offset.png)

The sign changes when the tip lies one to two metres downwind of the root axis. The shape alone goes too far: with the forces of the mean load also present, the same calculation gives -0.03 deg at 0.6 R and
-0.05 deg at 0.8 R, close to the -0.03 and -0.07 deg of BeamDyn for the edgewise load. The difference at 0.8 R is a [numerical error of BeamDyn](08-nonlinear-blade.md#how-exact-is-the-beam) with the order used in the released model.

Gözcü, Barlas and Dou (2023) describe the same mechanism: in a blade curved upwind, the coupling between edgewise load and torsion first falls and then changes sign as the blade bends downwind, and a geometrically linear model
cannot follow it. One of their examples is the blade of this turbine.

**The shell itself confirms it.** With large rotations, and around the deflected blade, the twist of our shell under this edgewise load changes sign as well, on both meshes at 75 % of the mean load and on the coarser one at its full value
([chapter 8](08-nonlinear-blade.md#twist-under-a-change-of-the-edgewise-load)).

So the difference in twist between our blade and OpenFAST has two parts. The larger one, a half to two thirds, is **the missing geometric nonlinearity**: 0.10 deg at 0.6 R and 0.16 deg at
0.8 R. The rest, 0.05 to 0.12 deg depending on whether the static or the coupled twist of the shell is used, is the difference between the shell and a linear beam: the shell also twists when it is bent flapwise. That comes from the taper of the blade, which the
beam sections do not represent ([chapter 6](06-coupled-rotor.md#why-our-blade-twists-less) shows it between 0.4 R and 0.7 R).

The compensation that the whole-skin reading gives in chapter 6 does not help here. There, the bending of the thin trailing panel, as linear theory gives it, turned the outer sections nose-down and offset part of the missing
nonlinear twist. That panel is bent mainly by the load that makes the pitching moment, and this load hardly oscillates: 2.3 %, against 11.5 % for the flapwise load.

**Beyond 0.8 R our curve is not smooth.** The same dips appear on both meshes at the same stations, so they are not numerical noise. The one at 0.88 R is also present in the static twist of
the shell under the flapwise load. The dip at 0.96 R is where the shear webs end. The narrow peak at 0.98 R to 0.99 R lies beyond the webs.

**These dips and the peak are changes of shape, not rotations.** We applied the oscillating load of the coupled run to the same blade, with its inertia and centrifugal stiffening, once as it is and once with sections that keep their shape:

<!-- table: section_shape_tip -->

| Mesh | Radius over tip radius | Coupled run, deg | Steady oscillation, blade as it is, deg | Same, sections keep their shape, deg |
|---|---:|---:|---:|---:|
| N20 | 0.605 | 0.202 | 0.204 | 0.184 |
| N20 | 0.802 | 0.268 | 0.273 | 0.268 |
| N20 | 0.959 | 0.184 | 0.192 | 0.317 |
| N20 | 0.989 | 0.333 | 0.340 | 0.268 |
| N20 | 0.998 | 0.256 | 0.264 | 0.266 |
| N30 | 0.605 | 0.202 | 0.204 | 0.188 |
| N30 | 0.802 | 0.269 | 0.274 | 0.266 |
| N30 | 0.959 | 0.179 | 0.187 | 0.309 |
| N30 | 0.989 | 0.317 | 0.324 | 0.262 |
| N30 | 0.998 | 0.252 | 0.259 | 0.261 |

<!-- end table -->

![Oscillating twist near the tip, with and without deformation of the sections](figures/section_shape_tip.png)

The blade as it is gives the coupled result within 0.01 deg, with every dip and the peak. With the sections held in shape the dips and the peak disappear; only a gentle fall beyond the webs is left. So nothing is wrong in the coupling or in the loads: beyond the webs nothing keeps the thin skin in shape, and the whole-skin
reading turns this into an angle. Values in this region should not be used as rotations of the blade. Up to 0.8 R the deformation of the sections changes the curve by a tenth at most, so the error of this chapter does not come from it.

### From the twist to the loads

Is the twist enough to explain the loads, or is there also an error in the aerodynamics or in the coupling? To separate them we gave our BEM a *recorded* motion of the
blade: twist, flapwise and edgewise position and their velocity, at 24 azimuths of one revolution. The wake was free to react. The table gives the difference
from the loads of quasi-steady OpenFAST.

<!-- table: shear_replay -->

| Motion of the blade taken from | Thrust, amplitude, % | phase, deg | Torque, amplitude, % | phase, deg |
|---|---:|---:|---:|---:|
| none, rigid blade | +32.7 | +20.3 | +35.5 | +22.5 |
| OpenFAST | +3.5 | -0.5 | +0.4 | -0.2 |
| OpenFAST, twist from this code | +20.7 | -3.1 | +5.0 | -0.7 |
| OpenFAST, flapwise motion from this code | -6.0 | -5.2 | -8.3 | -5.4 |
| OpenFAST, edgewise motion from this code | +3.5 | -0.4 | +0.4 | -0.2 |
| this code | +11.8 | -7.4 | -3.8 | -5.6 |

<!-- end table -->

- **With the motion of OpenFAST our BEM gives the loads of OpenFAST**, within 3.5 % and 0.5 deg. Both quantities pass. The aerodynamics and the way the deformation enters it are
  therefore not the cause. Of the 3.5 % in thrust, 1.6 % is already there on the rigid blade; we did not divide the other two points, because the comparison is inside its tolerance.
- **With our own motion it gives our coupled result** (+12 % and -6.7 deg in thrust, -4.5 % and -4.6 deg in torque) within 1 % and about 1 deg. So nothing is lost between the BEM and the coupled run.
- **Our twist alone raises the thrust by 17 points.** The larger flapwise motion then takes part of it back, because a blade that moves with the wind feels less of it, and delays
  both loads. That is why the torque ends up slightly low and late although the twist hardly changes it.

The flapwise motion is itself a consequence. Our load along the blade, applied to a cantilever, gives a tip oscillation 16 % to 18 % larger and 8 deg later than the load of OpenFAST does. The linear
beam is another 4.5 % more flexible than the nonlinear one for the same change of load. Together this gives 22 % to 24 %; the observed difference is 21.5 % and 8 deg.

The chain from the twist to the loads is complete: **the linear shell turns nose-up where the reference hardly turns, the load rises more, and the blade then moves more.** What remains in the loads is inside the tolerance.
The part of the twist that comes from taper is shown for the mean load in [chapter 6](06-coupled-rotor.md#why-our-blade-twists-less).

Three simplifications: our runs record the flapwise and edgewise motion at one point near the tip, so its shape along the blade was taken from OpenFAST; the test was made
on N20 only, which gives the same loads as N30 within 0.1 %; and motion above three oscillations per revolution was left out. An earlier version of this chapter left 45 % of the
gap in thrust and 79 % of that in torque unexplained. That estimate was linear, about the undeformed blade in uniform wind. The table replaces it.

### Is this known?

Yes, in kind. Gözcü and Verelst compared linear and nonlinear blade models in HAWC2 for two 10 MW turbines. For the more flexible one, their linear model overestimated the fatigue load in
flap by up to 24 % and the edgewise one by up to 26 %. That is another turbine, in turbulent wind and with a linear *beam*, so it supports the direction of our
result, not its size. A later study with the blade of *this* turbine finds a related reversal of the torsion, under oscillating weight instead of shear; see [chapter 9](09-other-studies.md#opposite-signs).

## Checks

**Reference.** The time step and the damping of OpenFAST do not matter at this level. Change of the part caused by shear:

<!-- table: shear_reference_checks -->

| Change in OpenFAST | Quantity | Amplitude, % | Phase, deg |
|---|---:|---:|---:|
| time step 0.005 s instead of 0.0025 s | Torque | +0.13 | +0.11 |
| time step 0.005 s instead of 0.0025 s | Thrust | +0.07 | +0.12 |
| time step 0.005 s instead of 0.0025 s | Flap deflection near the tip | +0.09 | +0.12 |
| time step 0.005 s instead of 0.0025 s | Edge deflection near the tip | +0.14 | +0.11 |
| structural damping six times larger | Torque | -0.29 | +0.14 |
| structural damping six times larger | Thrust | -0.26 | +0.17 |
| structural damping six times larger | Flap deflection near the tip | -0.41 | -0.41 |
| structural damping six times larger | Edge deflection near the tip | -0.33 | -0.43 |

<!-- end table -->

**Periodicity.** Change of the once-per-revolution amplitude between the last two revolutions. We had asked for less than 1 %.

<!-- table: shear_periodicity -->

| Run | Wind | Torque, % | Thrust, % | Flap, % | Edge, % |
|---|---:|---:|---:|---:|---:|
| N20 | uniform | 0.017 | 0.021 | 0.013 | 0.029 |
| N20 | shear | 0.00014 | 0.00012 | 0.00041 | 0.00051 |
| N30 | uniform | 0.0029 | 0.00058 | 0.012 | 0.0052 |
| N30 | shear | 0.001 | 0.0017 | 0.0094 | 0.0059 |
| OpenFAST, unsteady | uniform | 0.063 | 0.34 | 0.12 | 8.1 |
| OpenFAST, unsteady | shear | 0.0058 | 0.058 | 0.0014 | 1.8 |
| OpenFAST, quasi-steady | uniform | 0.015 | 0.017 | 0.00034 | 0.0082 |
| OpenFAST, quasi-steady | shear | 0.0025 | 0.0015 | 7.7e-05 | 0.0034 |

<!-- end table -->

All judged quantities meet this. The *edgewise* motion of the reference with unsteady airfoils does not: it is lightly damped and still
vibrates slightly at its own frequency. The run with six times the damping has no such vibration, and changes the edgewise result by only 0.3 % and 0.4 deg, so
the conclusion stands.

**Convergence of the coupling.**

<!-- table: shear_runs -->

| Run | Wind | Time steps | Steps not converged | of these in the last two revolutions | Mean iterations, last two revolutions | Last accepted step with a section without BEM solution, s |
|---|---:|---:|---:|---:|---:|---:|
| N20 | uniform | 6000 | 0 | 0 | 5.58 | 0.49 |
| N20 | shear | 6000 | 1 | 0 | 5.87 | 0.71 |
| N30 | uniform | 6000 | 1 | 0 | 5.77 | 0.49 |
| N30 | shear | 6000 | 1 | 0 | 5.38 | 0.49 |

<!-- end table -->

The steps that did not converge are in the first half second. Later, the BEM had no solution for a section in a few intermediate iterations, once within the last two revolutions
of N20. It had one when the step was accepted.

## Conclusion

**Supported.** On a rigid blade, the once-per-revolution change of torque and thrust caused by shear agrees with quasi-steady AeroDyn within 2 % and 0.2 deg. Against
unsteady airfoils the amplitudes agree within 3 %, and our loads come 4 to 6 deg early.

**Also supported.** Given the motion of the flexible blade in OpenFAST, our BEM returns its oscillating thrust and torque within 3.5 % and 0.5 deg.

**Not supported.** The oscillation of the flexible, coupled blade. Thrust and flapwise deflection fail clearly, on both meshes and against both versions of the
reference. The torque passes against one of them by cancellation. The cause is a limit of the model, the linear structure, not a fault found in the code.

**What this means for you:**

- **Do not use this version for fatigue loads**, or for any result that depends on the amplitude of an oscillating load or motion.
- For this blade at this wind speed the thrust and flap amplitudes are too large. Do not count on that as a safety margin: the error need not have the same sign elsewhere.
- **Expect faster changes of load to be affected as well.** The passage of a blade in front of the tower, gusts and turbulence have not been tested. The twist
  error acts on any change of the load, and the missing delay of the airfoils matters more the faster the change is.
- Without a tested case at your operating point, treat oscillating results as qualitative.

The comparison covers one blade, one wind speed and one shear exponent, against a single reference code. No measurement is involved.

[Known limits](../theory/limits.md#5-periodic-loads-on-the-flexible-blade) summarises the consequences.

## Reproduce

Start from [`examples/rotor_bem_coupled`](../../examples/rotor_bem_coupled/README.md) with the settings of the validated run, as in
[chapter 6](06-coupled-rotor.md#reproduce): `chord_divisions: 20` in **both** files and `max-time` 60. Then change one line of `fluid.yaml`:

```yaml
bem:
  shear_exp: 0.2      # 0.0 for the uniform run
```

Run the case twice, once with each value, in separate folders. A run took 4.8 hours for N20 and 7.0 hours for N30 on 8 processor cores. Torque and thrust of the single blade are in
`results/rotor_performance.csv`; note that `bem_report.csv` gives three times one blade. To get the amplitude and phase, fit a mean, a sine and a
cosine of the azimuth, and of its multiples, to the last two revolutions, and subtract the uniform run.

The runs were made with the same earlier version of the code as those of chapter 6. The harmonics, curves and twist profiles are in [`data/`](data/) (files `shear_*.csv`).
`extract_data.py --from-shear-runs` rebuilds them where the output of the runs is available.

## References

- O. Gözcü, D. R. Verelst, *The effects of blade structural model fidelity on wind turbine load analysis and computation time*, Wind Energy Science 5, 503-517, 2020.
  [doi:10.5194/wes-5-503-2020](https://doi.org/10.5194/wes-5-503-2020)
- O. Gözcü, E. Barlas, S. Dou, *A correction method for large deflections of cantilever beams with a modal approach*, Wind Energy Science 8, 109-124, 2023.
  [article](https://wes.copernicus.org/articles/8/109/2023/)
- J. G. Leishman, T. S. Beddoes, *A semi-empirical model for dynamic stall*, Journal of the American Helicopter Society 34(3), 3-17, 1989. The unsteady airfoil models of AeroDyn
  descend from this work.
- OpenFAST, <https://github.com/OpenFAST/openfast>, with the documentation of AeroDyn.
- E. Gaertner et al., *Definition of the IEA 15-megawatt offshore reference wind turbine*, NREL/TP-5000-75698, 2020. [doi:10.2172/1603478](https://doi.org/10.2172/1603478)
