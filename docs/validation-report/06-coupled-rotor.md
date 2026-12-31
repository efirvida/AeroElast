# 6. The coupled rotor at rated wind

**Question.** When the blades bend and twist under the load, and the load changes in response, does the model find the same steady state
as independent aeroelastic codes?

The levels below this one tested the structure and the aerodynamics separately. Here they are coupled in both directions, on the
IEA 15 MW rotor at its rated point, where the tip moves about 14 m downwind.

**Answer in short.** Mean power, torque, thrust and tip deflections agree with OpenFAST within 5 %. The twist of the sections does not,
and part of the agreement in thrust and flap comes from two errors that cancel. Read the
[section on that cancellation](#why-the-agreement-is-partly-luck) before quoting any number of this chapter.

## Configuration

| | |
|---|---|
| Rotor | IEA 15 MW, tip radius 120.97 m, hub radius 3.97 m, tilt -6 deg, precone -4 deg, prebend included |
| Operating point | uniform wind of 10.59 m/s, 7.56 rpm fixed, pitch and yaw zero, air density 1.225 kg/m3 |
| Left out | tower, controller, weight; gravity is on only in the comparison with Zhou et al. |
| Structure | one blade of linear shell elements, clamped at the root, in the rotating frame, with centrifugal stiffening, spin softening and Coriolis terms |
| Aerodynamics | quasi-steady BEM, airfoil tables of the windIO blade file |
| Fed back to the BEM | elastic twist, radius, flapwise and edgewise position of the axis, structural velocity |
| Twist reading | `flat_cut`: rotation of the whole skin at the section |
| Load direction | "dead": the load keeps the direction it has on the undeformed blade |
| Meshes | N20 with 33 138 and N30 with 70 756 elements on the skin |
| Time | Newmark (0.25, 0.5), step 0.01 s, 60 s simulated |
| Structural damping | Rayleigh, 0.03 of critical at the first two modes |
| Coupling | both sides repeated within each step until displacement and force change by less than 1e-6, at most 30 times |

**Which of these are defaults?** The default twist reading, load direction, feedback, rotation terms and Newmark constants are those of the table.
The rest must be set, because it describes the case or because the default differs: tilt and precone (0), wind shear exponent (0.2), gravity (on), damping
(off without its block; 0.02 with it) and the mesh, which has no default. The files of
[`examples/rotor_bem_coupled`](../../examples/rotor_bem_coupled/README.md) contain all of them.

Unless stated otherwise, results are means over the last revolution (7.94 s) of the 60 s. Tip deflections are means of four stored
fields at 54, 56, 58 and 60 s, taken at the blade's reference axis.

## The reference

The reference is OpenFAST 5.0.0: BeamDyn, a geometrically nonlinear beam, coupled to AeroDyn, a separate BEM code. AeroDyn runs with tip
and hub losses, unsteady airfoil aerodynamics, and no dynamic inflow. On rigid blades its unsteady airfoil model
changes mean thrust and power by less than 0.05 %, so it does not disturb a comparison of means. The *rigid* reference is the same model with the blade
stiffness multiplied by 1000. Its results still depend on the time step at 0.01 s, so the values in the tables are extrapolated from four steps down to
0.00125 s; the curves in the figures are from the smallest step.

**The stiffness of the reference blade is itself uncertain.** BeamDyn needs a stiffness matrix at each station. We computed them with
SONATA, a finite-element tool for cross-sections, from the same windIO file as the shell. SONATA adds an adhesive at the trailing edge that the file does not place and the shell does not
have ([chapter 3](03-blade-structure.md#torsion)). The result also depends on how it is used:

<!-- table: coupled_reference_builds -->

| Blade sections of the reference | Tip flap, m | Our error, % | Tip edge, m | Our error, % | Thrust, MN | Our error, % | Torque, MN m | Our error, % | Change of thrust, % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| sections cut at the ply ends (default of the section tool) | 15.0 | -5.32 | -1.56 | -8.21 | 2.181 | 2.33 | 19.27 | 0.08 | -12.17 |
| full plies | 14.15 | 0.36 | -1.476 | -2.97 | 2.177 | 2.55 | 19.28 | 0.03 | -12.36 |
| full plies, resampled airfoils (used here) | 13.61 | 4.37 | -1.434 | -0.15 | 2.175 | 2.63 | 19.29 | -0.05 | -12.43 |

<!-- end table -->

- The default setting of SONATA trims the plies at their ends and loses 8 % to 9 % of the spar-cap area over much of the span.
- The second build keeps the full plies. But SONATA blends neighbouring airfoils point by point, and those of the file have
  different numbers of points, which makes some sections 4 % to 5 % too thin.
- The third build uses airfoils resampled to equal numbers of points, on the same curves. It is the reference of this chapter.

We consider the third the most faithful to the blade file. The choice rests on that, but it was made after the results against the
other two were known. It matters: between the second and the third the tip flap moves by 4 %, and **against the first build our tip deflections would
fail**, by 5.3 % in flap and 8.2 % in edge. Thrust and torque hardly depend on the choice.

## Against OpenFAST

### Loads and tip deflections

<!-- table: coupled_openfast -->

| Rotor | Quantity | Unit | OpenFAST | N20 | N30 | Error N20, % | Error N30, % | Tolerance, % | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| rigid | Power | MW | 15.884 | 15.831 | 15.831 | -0.34 | -0.34 | 5 | pass |
| rigid | Torque | MN m | 20.064 | 19.996 | 19.996 | -0.34 | -0.34 | 5 | pass |
| rigid | Thrust | MN | 2.484 | 2.489 | 2.489 | 0.21 | 0.21 | 5 | pass |
| flexible | Power | MW | 15.274 | 15.267 | 15.27 | -0.05 | -0.03 | 5 | pass |
| flexible | Torque | MN m | 19.293 | 19.284 | 19.288 | -0.05 | -0.03 | 5 | pass |
| flexible | Thrust | MN | 2.175 | 2.232 | 2.233 | 2.63 | 2.68 | 5 | pass |
| flexible | Tip deflection, flapwise | m | 13.608 | 14.202 | 14.197 | 4.37 | 4.33 | 5 | pass |
| flexible | Tip deflection, edgewise | m | -1.434 | -1.432 | -1.434 | -0.15 | -0.04 | 5 | pass |

<!-- end table -->

All pass on both meshes. (The rigid thrust is 0.2 % high here and 0.5 % low in [chapter 4](04-rigid-rotor-aerodynamics.md), because the airfoil tables
differ, as explained below.) Two agreements are better than they deserve. The flapwise one is discussed [below](#why-the-agreement-is-partly-luck). The edgewise
error of -0.15 % is a crossing point: along the blade the error is 4 % to 5 % between 0.5 R and 0.7 R, and it happens to pass through zero at the tip.

![Deflection along the span](figures/coupled_deflection.png)

<!-- table: coupled_deflection_errors -->

| Radius over tip radius | Flap, OpenFAST, m | Flap, N20, m | Error, % | Edge, OpenFAST, m | Edge, N20, m | Error, % |
|---|---:|---:|---:|---:|---:|---:|
| 0.5 | 2.056 | 2.104 | 2.35 | -0.357 | -0.373 | 4.51 |
| 0.6 | 3.397 | 3.493 | 2.81 | -0.532 | -0.558 | 4.92 |
| 0.7 | 5.193 | 5.353 | 3.07 | -0.729 | -0.762 | 4.52 |
| 0.8 | 7.495 | 7.748 | 3.38 | -0.947 | -0.982 | 3.71 |
| 0.9 | 10.34 | 10.749 | 3.95 | -1.185 | -1.203 | 1.52 |

<!-- end table -->

The flapwise difference, in contrast, grows steadily towards the tip, as it does for a blade that is loaded a little more.

### The effect of flexibility

A stricter test is the *change* of the loads when the blade is allowed to deform, in percent of the rigid value. Errors common to the
rigid and the flexible rotor drop out. We treat differences below 0.2 percentage points as too small to interpret.

<!-- table: coupled_flexibility -->

| Change of | Our value from | OpenFAST, % | N20, % | N30, % | N20 minus OpenFAST, points | N30 minus OpenFAST, points | Larger than 0.2 points |
|---|---:|---:|---:|---:|---:|---:|---:|
| power | nodal forces | -3.84 | -4.14 | -4.12 | -0.30 | -0.28 | yes |
| power | BEM integral | -3.84 | -3.56 | -3.54 | +0.28 | +0.30 | yes |
| torque | nodal forces | -3.84 | -4.14 | -4.12 | -0.30 | -0.28 | yes |
| torque | BEM integral | -3.84 | -3.56 | -3.54 | +0.28 | +0.30 | yes |
| thrust | nodal forces | -12.43 | -10.79 | -10.76 | +1.64 | +1.67 | yes |
| thrust | BEM integral | -12.43 | -10.31 | -10.27 | +2.12 | +2.15 | yes |

<!-- end table -->

**All six differences are larger than 0.2 points.** Flexibility removes 12.4 % of the thrust in OpenFAST and 10.8 % in our model.
For power and torque the changes are 3.8 % and 4.1 %.

Our value depends on how the load is summed. "Nodal forces" adds the forces on the deformed shell and is the definition we use for these
changes. "BEM integral" is the total reported by the BEM and is used in the previous table. They agree for the rigid blade. For the flexible one the nodal
torque is 0.6 % lower, because the BEM accounts for the shortening of the bent blade while the
positions of a linear shell do not. For torque and power this choice decides the *sign* of the difference from OpenFAST. The safe
statement is that they agree within 0.3 points, not that our model is above or below.

### Section twist

<!-- table: coupled_twist_stations -->

| Radius over tip radius | OpenFAST, deg | N20, deg | N30, deg | N20 minus OpenFAST, deg | N30 minus OpenFAST, deg | Error N20, % | Error N30, % | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 0.6 | -0.97 | -0.39 | -0.39 | +0.58 | +0.59 | -60.10 | -60.20 | **fail** |
| 0.8 | -2.55 | -1.96 | -1.94 | +0.59 | +0.61 | -23.20 | -24.00 | **fail** |
| 0.95 | -3.85 | -4.23 | -4.21 | -0.38 | -0.36 | 9.80 | 9.50 | not judged |

<!-- end table -->

![Elastic twist along the span, and its difference from OpenFAST](figures/coupled_twist.png)

**The twist does not agree.** Our blade twists about 0.6 deg less nose-down at 0.6 R and 0.8 R, and up to 0.8 deg less in between. Then, between 0.8 R and
0.9 R, our curve drops steeply through the reference and ends below it. The reading that ignores the trailing part of the
skin (green and purple) has no such drop: it comes from the thin trailing-edge panel, described below. N20 and N30 lie on top of each other, so this
refinement does not remove it.

Beyond 0.95 R the curve jumps from section to section. The lowest point, at 0.96 R, is where the shear webs end. The value at 0.95 R in the table is an
interpolation on that jagged part, and is not judged.

### Loads along the span

![Angle of attack and loads along the span, rigid and flexible](figures/coupled_loads.png)

Loads are normal and tangential to the rotor plane. The angle axes are cut: near the root the angle exceeds 20 deg, at our very
first station it jumps when the blade deforms, and at the very last one AeroDyn's becomes negative. These places carry almost no load.

*Upper row.* With rigid blades the codes agree from 0.23 R to the last few stations. Inboard, the tangential load differs, and even has
the opposite sign near 0.1 R. The cause is the input: our runs use the airfoil tables of the windIO file, the reference those of the AeroDyn files, and the two treat the
transition from the round root differently. With AeroDyn's tables our BEM follows AeroDyn there too (red crosses).

*Lower row.* This is what flexibility does to the load, and it shows how the total comes about. OpenFAST loses load from 0.4 R outwards. Our blade
starts later, near 0.6 R, but beyond 0.86 R it loses *more*. Integrated over parts of the blade, in percent of the load on the rigid blade:

<!-- table: coupled_load_split -->

| Part of the blade | OpenFAST | N20 | N30 | Box reading, N20 |
|---|---:|---:|---:|---:|
| 0 to 0.4 R | -0.03 | -0.02 | -0.02 | 0.03 |
| 0.4 to 0.7 R | -1.83 | -0.59 | -0.59 | -0.66 |
| 0.7 to 0.85 R | -4.08 | -2.89 | -2.87 | -2.54 |
| 0.85 to 1 R | -7.0 | -7.37 | -7.36 | -5.7 |
| whole blade | -12.93 | -10.88 | -10.84 | -8.87 |

<!-- end table -->

Our model misses 2.4 points of the reduction inboard of 0.85 R and overshoots by 0.4 points outboard. The totals differ by about half a
point from the table of flexibility because this simple integral ignores the direction of the load.

## Why the agreement is partly luck

Three known limits, two of our model and one of the reference, account for most of the difference in twist at 0.6 R and act on the thrust in
opposite directions. None is a programming error, as far as we could find: the loads,
their arms, signs and axes were checked, the mean of the coupled run equals the static response to its mean load, and CalculiX reproduces the
shell's twist under a flapwise force on the same mesh.

1. **Our shell is linear.** When a blade bends far, the loads act about its bent axis and twist it further nose-down. The linear model
   leaves this out. Measured by running BeamDyn in linear and nonlinear form under our loads, it is worth 0.21 deg at 0.6 R and
   0.36 deg at 0.8 R, or about 1.9 points of the change of thrust. It has not been shown on the shell itself.
2. **The trailing panel is outside the range of linear theory.** Outboard of 0.7 R the skin near the trailing edge is only 2 to 3 mm thick. The linear
   shell bends it by 56 / 68 mm at 0.8 R and 213 / 249 mm at 0.9 R (N20 / N30), many times its thickness. A nonlinear calculation of the outer blade does not make this movement smaller.
   At 20 % of the load, the highest at which it found a stable state, the panel 105 m from the root moves 171 / 165 mm, against 55 / 57 mm in linear theory, and the trailing edge
   goes to the other side; the box between the webs keeps its shape within about 1 mm. So the linear movement is wrong in size and direction, and its value at full load is not known.
   The default twist reading includes this movement, about 1 deg nose-down near 0.9 R. It unloads the tip by an estimated 1.9 / 1.7 points
   of the change of thrust.
3. **The reference beam has no bend-twist coupling.** In the real, tapered blade a flapwise load also twists the sections. The shell contains
   this, the beam sections do not. It accounts for about 0.36 deg at 0.6 R. The size of this effect was calculated separately at 0.6 R, by comparing the shell with a
   beam made of untapered slices of the same shell: 0.20 deg of the 0.23 deg between shell and linear beam under the same loads, without the centrifugal stiffening. No independent
   three-dimensional model of the whole blade has confirmed it, and outboard of 0.6 R the calculation did not converge.

The first and the third make our blade carry more load than the reference, the second less. **The first two have nearly the same size and
opposite signs.** To see the result without the second, we repeated the runs with the twist read only from the box between the shear webs (`twist_estimator: box_skin`):

<!-- table: coupled_twist_reading -->

| Quantity | OpenFAST | Default, N20 | Box, N20 | Default, N30 | Box, N30 |
|---|---:|---:|---:|---:|---:|
| Thrust, MN | 2.175 | 2.232 (+2.6 %) | 2.281 (+4.9 %) | 2.233 (+2.7 %) | 2.276 (+4.7 %) |
| Torque, MN m | 19.29 | 19.28 (0.0 %) | 19.50 (+1.1 %) | 19.29 (0.0 %) | 19.48 (+1.0 %) |
| Tip deflection, flapwise, m | 13.61 | 14.20 (+4.4 %) | 14.93 (+9.7 %) | 14.20 (+4.3 %) | 14.83 (+9.0 %) |
| Change of thrust due to flexibility, % of rigid | -12.43 | -10.79 (+1.64) | -8.78 (+3.65) | -10.76 (+1.67) | -8.98 (+3.45) |
| Change of torque due to flexibility, % of rigid | -3.84 | -4.14 (-0.30) | -3.11 (+0.73) | -4.12 (-0.28) | -3.17 (+0.67) |
| Twist at 0.6 R, deg | -0.97 | -0.39 (+0.58) | -0.44 (+0.53) | -0.39 (+0.59) | -0.44 (+0.53) |
| Twist at 0.8 R, deg | -2.55 | -1.96 (+0.59) | -1.76 (+0.79) | -1.94 (+0.61) | -1.78 (+0.77) |
| Twist at 0.95 R, deg | -3.85 | -4.23 (-0.38) | -3.15 (+0.70) | -4.21 (-0.36) | -3.21 (+0.64) |

<!-- end table -->

Differences from OpenFAST are in parentheses, in percent for loads and deflections and in points or degrees for the others.

With the box reading the tip flap error doubles to 9 % or 10 % and **fails**, the thrust error rises to nearly 5 %, and the change of
thrust is about 3.5 points off instead of 1.6. **The flapwise agreement, and about half of the agreement in the change of thrust, depend on the
cancellation.** The torque stays within about 1 %, but the change of
torque due to flexibility moves from 0.3 points on one side of OpenFAST to 0.7 on the other.

The box reading is not the "true" model either. The webs end at 0.96 R, so the tip sections fall back to a reading of the whole skin, which causes
the jumps of the green and purple curves there, and near 0.2 R it shows a nose-up twist of 0.2 deg that neither other curve has. Its N30 run also had two
time steps that did not converge, both in the first half second. We keep the whole-skin reading as the default, and recommend running both: their
difference tells how much the trailing panel matters.

## Against Zhou et al.

Zhou et al. (2025) analysed the same turbine with a free-vortex lifting line and a geometrically exact beam. Their paper also lists results of a second code, an
actuator-line model. To match their case, these runs have no tilt or precone, and gravity is on. They are separate runs and must not be mixed with those above.

<!-- table: coupled_zhou -->

| Rotor | Quantity | Zhou et al. | Second code in the paper | N20 | N30 | Error N20, % | Error N30, % | Tolerance, % | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| rigid | Thrust, MN | 2.53 | - | 2.544 | 2.544 | 0.57 | 0.57 | 5 | pass |
| rigid | Power, MW | 16.11 | - | 16.396 | 16.396 | 1.77 | 1.77 | 5 | pass |
| flexible | Thrust, MN | 2.2 | - | 2.258 | 2.26 | 2.62 | 2.72 | 5 | pass |
| flexible | Power, MW | 14.76 | - | 15.292 | 15.299 | 3.60 | 3.65 | 5 | pass |
| flexible | Tip deflection, flapwise, m | 13.86 | 14.1 | 13.844 | 13.858 | -0.12 | -0.01 | 5 | pass |
| flexible | Tip deflection, edgewise, m | -1.22 | -1.27 | -1.397 | -1.4 | 14.48 | 14.71 | 5 | **fail** |
| flexible | Tip twist, deg | -3.6 | -3.77 | -3.626 | -3.605 | 0.72 | 0.14 | 5 | pass |

<!-- end table -->

Twelve of fourteen comparisons pass. **The edgewise tip deflection fails**: ours is 14.5 % to 14.7 % larger, well outside the 4 % spread between
the paper's two codes. The tip twist agrees within 1 %, but in view of the previous section this is no evidence that the twist is right.

<!-- table: coupled_zhou_flexibility -->

| Change of | Zhou et al., % | N20, % | N30, % | N20 minus Zhou, points | N30 minus Zhou, points |
|---|---:|---:|---:|---:|---:|
| thrust | -13.04 | -11.28 | -11.18 | +1.77 | +1.86 |
| power | -8.38 | -6.73 | -6.69 | +1.65 | +1.69 |

<!-- end table -->

**The changes due to flexibility differ by 1.6 to 1.9 points**, for power much more than against OpenFAST.

To find where these differences come from we ran OpenFAST in the configuration of the paper, without tilt and precone and with gravity, for four sets of blade sections:

<!-- table: coupled_zhou_openfast -->

| Source | Tip flap, m | Tip edge, m | Tip twist, deg | Change of thrust, % | Change of power, % |
|---|---:|---:|---:|---:|---:|
| OpenFAST, sections released with the turbine | 14.10 | -1.28 | -3.39 | -13.18 | -6.63 |
| OpenFAST, sections of this chapter | 13.16 | -1.39 | -3.87 | -13.46 | -6.60 |
| OpenFAST, full plies | 13.69 | -1.43 | -3.82 | -13.45 | -6.80 |
| OpenFAST, sections cut at the ply ends | 14.51 | -1.51 | -3.70 | -13.44 | -7.09 |
| this code, N20 | 13.84 | -1.40 | -3.63 | -11.28 | -6.73 |
| Zhou et al. | 13.86 | -1.22 | -3.60 | -13.04 | -8.38 |
| second code in the paper | 14.10 | -1.27 | -3.77 | - | - |

<!-- end table -->

- **Edgewise deflection: blade data, loads or both.** OpenFAST gives anything from -1.28 m to -1.51 m, a spread of 17 %, only by changing how the sections were computed. With the
  sections built from the same blade file as our shell it gives -1.39 m; we get -1.40 m. With the sections released with the turbine it gives -1.28 m, close to
  the two codes of the paper. One reading is that the paper used the released sections, and that much of our 14.5 % is a difference between blades. It cannot be settled, because the
  paper does not say which data it used, and the natural frequencies it lists fit three of the four sets equally well.
  The loads are a second candidate. In a static test made before the present mesh generator, on the coarser mesh only and without weight, we applied the loads read from the figures of the paper to our shell. The deflection went from
  -1.44 m (the present coupled runs give -1.40 m) to -1.31 m, 60 % of the gap in that test. This is probably too high, because the loads read from the figures give 4.5 % less power than the paper states. It also depends on the pitching
  moment, which the paper does not publish: we used our own, and with none the deflection is -1.41 m. Why their loads are lower, the wake model, the inputs or the deformation of their blade, we do not know.
- **Change of thrust: a limit of our model.** OpenFAST gives -13.2 % to -13.5 % with every set, close to the paper. Ours is about 2 points smaller, as in the comparison
  with OpenFAST above and for the same reason, the missing nonlinear twist.
- **Change of power: not our structure.** OpenFAST gives -6.6 % to -7.1 %, and so do we, -6.7 %. The paper stands alone with -8.4 %. **The cause is not
  established.** The obvious candidate is its free-vortex wake, but replacing the BEM of OpenFAST by its own free-vortex wake does not support it: with the smoothing of the vortices
  recommended for OpenFAST the change moves 0.6 points towards the paper, a third of the difference, and with the smoothing given in the paper it moves 2.1 points *away* from
  it. What remains are the unsteady airfoils of the paper and the inputs it does not state, such as the blade pitch and the averaging interval.

## Mesh, time and convergence

**Mesh.** The criterion between the two meshes is 1 %, or 0.2 points for changes.

<!-- table: coupled_meshes -->

| Quantity | Unit | N20 | N30 | N30 minus N20 | Relative, % | Criterion | Result |
|---|---:|---:|---:|---:|---:|---:|---|
| Power | MW | 15.27 | 15.27 | +0.0028 | 0.02 | 1 % | pass |
| Torque | MN m | 19.28 | 19.29 | +0.0036 | 0.02 | 1 % | pass |
| Thrust | MN | 2.232 | 2.233 | +0.00097 | 0.04 | 1 % | pass |
| Tip deflection, flapwise | m | 14.2 | 14.2 | -0.0049 | -0.03 | 1 % | pass |
| Tip deflection, edgewise | m | -1.432 | -1.434 | -0.0016 | -0.11 | 1 % | pass |
| Change of torque due to flexibility | % of rigid | -4.14 | -4.122 | +0.018 | - | 0.2 points | pass |
| Change of thrust due to flexibility | % of rigid | -10.79 | -10.76 | +0.037 | - | 0.2 points | pass |
| Twist at 0.6 R | deg | -0.387 | -0.386 | +0.001 | 0.27 | 1 % | pass |
| Twist at 0.8 R | deg | -1.96 | -1.941 | +0.02 | 1.02 | 1 % | **fail** |
| Twist at 0.95 R | deg | -4.229 | -4.214 | +0.014 | 0.34 | 1 % | pass |

<!-- end table -->

Nothing but the twist at 0.8 R exceeds it, and that only just. Two meshes give a difference, not a proof of convergence, and agreement between them says
nothing about errors both share, such as the trailing panel.

**Steady state.** The run starts abruptly, with the full load on a blade at rest. The mean settles within about ten seconds.

![Start of the run and the last two revolutions](figures/coupled_history.png)

What remains is an oscillation once per revolution, caused by the tilt of the shaft. The table gives its size from peak to peak ("swing"), and
how much the mean moved between the last two revolutions ("drift").

<!-- table: coupled_last_turn -->

| Quantity | Swing, N20 | Swing, N30 | Swing, OpenFAST | Drift N20, % | Drift N30, % | Drift OpenFAST, % |
|---|---:|---:|---:|---:|---:|---:|
| Rotor thrust, MN | 2.74e-05 | 2.92e-05 | 0.00139 | 0.0001 | 3e-05 | 0.003 |
| Rotor torque, MN m | 0.000739 | 0.000739 | 0.0355 | 0.0003 | 7e-05 | 0.0006 |
| Tip deflection, flapwise, m | 0.265 | 0.264 | 0.481 | 0.0002 | 0.0002 | 0.001 |
| Tip deflection, edgewise, m | 0.0612 | 0.0613 | 0.135 | 0.0004 | 0.0003 | 0.1 |

<!-- end table -->

The means are steady to 0.001 % or better in our runs, but **the oscillation itself does not agree**: the swing of our tip is about half that of
OpenFAST. The likely cause is that AeroDyn corrects the induction for the skewed wake of a tilted rotor and our BEM does not. On rigid blades this was
tested, and switching the correction off in AeroDyn makes the oscillating loads agree within 2 %
([Aerodynamics](../theory/aerodynamics.md)). On flexible blades it was not. The means above are not affected. [Chapter 7](07-wind-shear.md) compares oscillating loads
in a way that removes this difference.

The plotted thrust oscillates more than that of OpenFAST for another reason: `bem_report.csv` gives three times the load of the *one* blade that is
modelled. In a rotor the three blades are a third of a turn apart, and the oscillation cancels. The table uses that sum.

**Coupling iterations.**

<!-- table: coupled_convergence -->

| Run | Time steps | Mean iterations | Mean, last revolution | Most, last revolution | Steps not converged | at, s | Last accepted step with a section without BEM solution, s |
|---|---:|---:|---:|---:|---:|---:|---:|
| N20 | 6000 | 5.74 | 5.64 | 9 | 0 | - | 0.49 |
| N30 | 6000 | 5.86 | 5.8 | 10 | 1 | 0.43 | 0.49 |
| N20 box | 6000 | 5.86 | 5.79 | 10 | 1 | 0.43 | 0.51 |
| N30 box | 6000 | 5.48 | 4.25 | 9 | 2 | 0.43 and 0.45 | 0.51 |

<!-- end table -->

Every step after 0.5 s converged, in 4 to 6 iterations on average. During the violent start the BEM equations had no solution for some
sections; this never happened in a converged step after 0.51 s. We did not vary our time step or the coupling tolerance.

## Conclusion

**Supported.** At rated, steady, uniform wind, the coupled model reproduces the *mean* power, torque, thrust and tip deflections of this
rotor within 5 % of OpenFAST, and the effect of flexibility on power and torque within 0.3 points, on two meshes.

**Not supported.**

- *The section twist.* It is off by about 0.6 deg over the middle of the blade, and outboard of 0.7 R it is dominated by an unrealistic panel deflection.
- *The same accuracy elsewhere.* The cancellation belongs to this blade at this load. Another blade, laminate or wind speed may not have it.
- *The effect of flexibility on thrust.* It is 1.6 points too small, and would be 3.5 points too small without the cancellation.
- *Oscillating loads*, gusts, start-up and any other time-dependent response. [Chapter 7](07-wind-shear.md) tests one such case, wind shear, and the model fails it.
- *The edgewise deflection* beyond one reference: it agrees with OpenFAST and disagrees with Zhou et al.

[Known limits](../theory/limits.md) turns this into practical advice.

## Reproduce

The case is [`examples/rotor_bem_coupled`](../../examples/rotor_bem_coupled/README.md) with two settings changed: `chord_divisions: 20` in **both** `solid.yaml`
and `fluid.yaml`, and `max-time` 60 in `precice-config.xml`. Its README lists three more that keep the output small.

```bash
cd examples/rotor_bem_coupled
./run.sh
```

On 8 processor cores the stored runs took 4.3 hours for N20 and 7.0 hours for N30. Results are in `bem_fsi_results/bem_report.csv` for the rotor and
`bem_fsi_results/<time>/bem_sectional.csv` for the sections. For the box reading add `twist_estimator: box_skin` to the `bem` block of `fluid.yaml`. For the
case of Zhou et al. set `tilt` to 0, `precone` to 0 in both files, and `gravity: [0.0, 0.0, -9.81]`.

The runs of this chapter were made with an earlier version of the code. Later changes were checked to leave the matrices and the aerodynamic loads of
this case unchanged, but the long runs were not repeated. The complete technical record, with every setting of the reference, is in
[the two-way validation](../records/validation_l5_two_way.md). The curves come from the output of the runs, which is too large for the
repository; `extract_data.py --from-runs` rebuilds them where it is available.

## References

- Zhou, Shen, Ma, Ouyang, Du, *Unsteady aeroelastic performance of the 15 MW floating offshore wind turbine under surge condition*,
  Energy 336, 138488, 2025. [doi:10.1016/j.energy.2025.138488](https://doi.org/10.1016/j.energy.2025.138488)
- E. Gaertner et al., NREL/TP-5000-75698, 2020. [doi:10.2172/1603478](https://doi.org/10.2172/1603478)
- Q. Wang, M. A. Sprague, J. Jonkman, N. Johnson, B. Jonkman, *BeamDyn: a high-fidelity wind turbine blade solver in the FAST modular framework*,
  Wind Energy 20, 1439-1462, 2017. [doi:10.1002/we.2101](https://doi.org/10.1002/we.2101)
- OpenFAST, <https://github.com/OpenFAST/openfast>; SONATA, <https://github.com/NLRWindSystems/SONATA>
