# 6. The coupled rotor at rated wind

**Question.** When the blades bend and twist under the load, and the load changes in response, does the model find the same steady state
as independent aeroelastic codes?

The levels below this one tested the structure and the aerodynamics separately. Here they are coupled in both directions, on the
IEA 15 MW rotor at its rated point, where the tip moves about 14 m downwind.

**Answer in short.** Mean power, torque and thrust and the edgewise tip deflection agree with OpenFAST within 5 %. The flapwise tip deflection does
not: it is 9 % to 10 % larger. The sections twist 0.5 to 0.9 deg less nose-down than in OpenFAST over most of the blade, so the blade keeps more load. We trace this
to effects that a linear shell leaves out and one that the reference beam leaves out ([why our blade twists less](#why-our-blade-twists-less)).

> **The default changed on 31 December 2026.** Until then the section twist was read from the whole skin, and flap was 4.4 % off instead of 9.7 %. That
> agreement came partly from two errors that cancelled. The present default removes one of them; the result is further from OpenFAST and
> easier to defend. Both sets of results are [in this chapter](#two-ways-to-read-the-twist).

## Configuration

| | |
|---|---|
| Rotor | IEA 15 MW, tip radius 120.97 m, hub radius 3.97 m, tilt -6 deg, precone -4 deg, prebend included |
| Operating point | uniform wind of 10.59 m/s, 7.56 rpm fixed, pitch and yaw zero, air density 1.225 kg/m3 |
| Left out | tower, controller, weight; gravity is on only in the comparison with Zhou et al. |
| Structure | one blade of linear shell elements, clamped at the root, in the rotating frame, with centrifugal stiffening, spin softening and Coriolis terms |
| Aerodynamics | quasi-steady BEM, airfoil tables of the windIO blade file |
| Fed back to the BEM | elastic twist, radius, flapwise and edgewise position of the axis, structural velocity |
| Twist reading | `box_cut`: rotation of the box between the shear webs |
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
| sections cut at the ply ends (default of the section tool) | 15.0 | -0.52 | -1.56 | -5.36 | 2.181 | 4.57 | 19.27 | 1.20 | -12.17 |
| full plies | 14.15 | 5.45 | -1.476 | 0.03 | 2.177 | 4.79 | 19.28 | 1.15 | -12.36 |
| full plies, resampled airfoils (used here) | 13.61 | 9.66 | -1.434 | 2.94 | 2.175 | 4.88 | 19.29 | 1.08 | -12.43 |

<!-- end table -->

- The default setting of SONATA trims the plies at their ends and loses 8 % to 9 % of the spar-cap area over much of the span.
- The second build keeps the full plies. But SONATA blends neighbouring airfoils point by point, and those of the file have
  different numbers of points, which makes some sections 4 % to 5 % too thin.
- The third build uses airfoils resampled to equal numbers of points, on the same curves. It is the reference of this chapter.

We consider the third the most faithful to the blade file. The choice rests on that, but it was made after the results against the
other two were known. It matters: between the second and the third the tip flap moves by 4 %, and **against the first build our tip deflections would
fail**, by 5.3 % in flap and 8.2 % in edge. Thrust and torque hardly depend on the choice.

**The reference has a small numerical error near the tip.** BeamDyn describes the blade with one polynomial of order 10, the setting of the released model, and the blade softens too quickly near the tip for it. Under our mean loads, without rotation, this makes the nonlinear twist too
large by 0.1 deg at 0.9 R and by 0.2 deg at 0.95 R. Up to 0.8 R the error is at most 0.03 deg. It also makes the tip flap 0.9 % too small, so about one of the 9 to 10 points by which ours is larger belongs to the reference; the result would still fail. [Chapter 8](08-nonlinear-blade.md#how-exact-is-the-beam) shows how it was measured. The tables use the released setting.

## Against OpenFAST

### Loads and tip deflections

<!-- table: coupled_openfast -->

| Rotor | Quantity | Unit | OpenFAST | N20 | N30 | Error N20, % | Error N30, % | Tolerance, % | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| rigid | Power | MW | 15.884 | 15.831 | 15.831 | -0.34 | -0.34 | 5 | pass |
| rigid | Torque | MN m | 20.064 | 19.996 | 19.996 | -0.34 | -0.34 | 5 | pass |
| rigid | Thrust | MN | 2.484 | 2.489 | 2.489 | 0.21 | 0.21 | 5 | pass |
| flexible | Power | MW | 15.274 | 15.438 | 15.434 | 1.08 | 1.05 | 5 | pass |
| flexible | Torque | MN m | 19.293 | 19.501 | 19.495 | 1.08 | 1.05 | 5 | pass |
| flexible | Thrust | MN | 2.175 | 2.281 | 2.279 | 4.88 | 4.77 | 5 | pass |
| flexible | Tip deflection, flapwise | m | 13.608 | 14.922 | 14.882 | 9.66 | 9.36 | 5 | **fail** |
| flexible | Tip deflection, edgewise | m | -1.434 | -1.477 | -1.476 | 2.94 | 2.90 | 5 | pass |

<!-- end table -->

All but the flapwise deflection pass, on both meshes. The thrust is only just inside. (The rigid thrust is 0.2 % high here and 0.5 % low in [chapter 4](04-rigid-rotor-aerodynamics.md), because the airfoil tables
differ, as explained below.) The edgewise deflection looks better at the tip than along the blade: its error is 7 % to 8 % between 0.5 R and 0.7 R and falls to 3 % at the tip.

![Deflection along the span](figures/coupled_deflection.png)

<!-- table: coupled_deflection_errors -->

| Radius over tip radius | Flap, OpenFAST, m | Flap, N20, m | Error, % | Edge, OpenFAST, m | Edge, N20, m | Error, % |
|---|---:|---:|---:|---:|---:|---:|
| 0.5 | 2.056 | 2.174 | 5.77 | -0.357 | -0.383 | 7.23 |
| 0.6 | 3.397 | 3.617 | 6.46 | -0.532 | -0.573 | 7.75 |
| 0.7 | 5.193 | 5.558 | 7.03 | -0.729 | -0.784 | 7.48 |
| 0.8 | 7.495 | 8.075 | 7.74 | -0.947 | -1.011 | 6.76 |
| 0.9 | 10.34 | 11.254 | 8.84 | -1.185 | -1.24 | 4.59 |

<!-- end table -->

The flapwise difference grows steadily towards the tip, as it does for a blade that is loaded a little more.

### The effect of flexibility

A stricter test is the *change* of the loads when the blade is allowed to deform, in percent of the rigid value. Errors common to the
rigid and the flexible rotor drop out. We treat differences below 0.2 percentage points as too small to interpret.

<!-- table: coupled_flexibility -->

| Change of | Our value from | OpenFAST, % | N20, % | N30, % | N20 minus OpenFAST, points | N30 minus OpenFAST, points | Larger than 0.2 points |
|---|---:|---:|---:|---:|---:|---:|---:|
| power | nodal forces | -3.84 | -3.09 | -3.12 | +0.75 | +0.73 | yes |
| power | BEM integral | -3.84 | -2.48 | -2.51 | +1.36 | +1.33 | yes |
| torque | nodal forces | -3.84 | -3.09 | -3.11 | +0.76 | +0.73 | yes |
| torque | BEM integral | -3.84 | -2.48 | -2.51 | +1.36 | +1.33 | yes |
| thrust | nodal forces | -12.43 | -8.77 | -8.87 | +3.65 | +3.56 | yes |
| thrust | BEM integral | -12.43 | -8.35 | -8.44 | +4.08 | +3.99 | yes |

<!-- end table -->

**All six differences are larger than 0.2 points.** Flexibility removes 12.4 % of the thrust in OpenFAST and 8.8 % or 8.9 % in our model.
For power and torque the changes are 3.8 % and 3.1 %. In every row our blade loses less than the reference.

Our value depends on how the load is summed. "Nodal forces" adds the forces on the deformed shell and is the definition we use for these
changes. "BEM integral" is the total reported by the BEM and is used in the previous table. They agree for the rigid blade. For the flexible one the nodal
torque is 0.6 % lower, because the BEM accounts for the shortening of the bent blade while the
positions of a linear shell do not. The choice moves the difference from OpenFAST between 0.7 and 1.4 points for torque and power, and between 3.6 and 4.1 points for thrust.

### Section twist

<!-- table: coupled_twist_stations -->

| Radius over tip radius | OpenFAST, deg | N20, deg | N30, deg | N20 minus OpenFAST, deg | N30 minus OpenFAST, deg | Error N20, % | Error N30, % | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 0.6 | -0.97 | -0.44 | -0.44 | +0.53 | +0.53 | -54.90 | -54.90 | **fail** |
| 0.8 | -2.55 | -1.75 | -1.77 | +0.81 | +0.78 | -31.60 | -30.80 | **fail** |
| 0.95 | -3.85 | -3.07 | -3.09 | +0.78 | +0.76 | -20.30 | -19.70 | not judged |

<!-- end table -->

![Elastic twist along the span, and its difference from OpenFAST](figures/coupled_twist.png)

**The twist does not agree.** Both codes turn the sections nose-down, ours by less: the difference grows from zero at 0.35 R to 0.9 deg near 0.75 R and stays
between 0.5 and 0.9 deg from there to the tip. N20 and N30 lie nearly on top of each other, so this refinement does not remove it.

Read from the whole skin (green and purple), the curve drops steeply between 0.8 R and 0.9 R, crosses the reference and jumps from section to section near the tip.
That drop is the movement of the thin trailing-edge panel, not a rotation of the blade.

**Near 0.2 R the box shows 0.17 deg nose-up, which is a change of shape and not a rotation.** Neither the reference nor the whole-skin reading has it. To find out what it is, we applied the mean loads of the coupled run to the same blade in a static calculation,
once as it is and once with every section kept from changing its shape in its own plane:

<!-- table: section_shape_root -->

| Mesh | Radius over tip radius | Coupled run, box, deg | Static, blade as it is, box, deg | Static, sections keep their shape, box, deg | Coupled run, whole skin, deg | Static, sections keep their shape, whole skin, deg |
|---|---:|---:|---:|---:|---:|---:|
| N20 | 0.151 | +0.122 | +0.122 | +0.005 | +0.015 | +0.006 |
| N20 | 0.191 | +0.167 | +0.167 | +0.002 | -0.012 | +0.002 |
| N20 | 0.230 | +0.140 | +0.140 | +0.002 | -0.061 | +0.002 |
| N20 | 0.605 | -0.465 | -0.464 | -0.381 | -0.368 | -0.381 |
| N20 | 0.802 | -1.793 | -1.791 | -1.598 | -1.927 | -1.599 |
| N30 | 0.151 | +0.123 | +0.123 | +0.004 | +0.015 | +0.004 |
| N30 | 0.191 | +0.167 | +0.167 | +0.003 | -0.011 | +0.003 |
| N30 | 0.230 | +0.139 | +0.138 | +0.004 | -0.060 | +0.004 |
| N30 | 0.605 | -0.463 | -0.462 | -0.371 | -0.367 | -0.371 |
| N30 | 0.802 | -1.811 | -1.809 | -1.631 | -1.908 | -1.632 |

<!-- end table -->

![Mean twist of the inner blade, with and without deformation of the sections](figures/section_shape_root.png)

The static calculation gives the twist of the coupled run. With the sections held in shape the value near 0.2 R vanishes, and both readings give the same number. So this is where the round root becomes an airfoil: the box is sheared, and the two readings
see it differently. A beam has no such effect. Gebauer et al. (2025) also find a maximum of section deformation near 20 % of the span of this blade. It has little effect on the loads, because there is little load there. Further out, the change of shape is a smaller part
of the twist: the box turns a fifth more at 0.6 R, and a tenth more at 0.8 R, than it would with rigid sections.

Near the tip the box reading has a limit. From one chord inboard of the end of the shear webs, at 0.96 R, to the tip there is no box, and the reading is a straight line between the last box section and
the closed tip. The value at 0.95 R is on that part, and is not judged.

### Loads along the span

![Angle of attack and loads along the span, rigid and flexible](figures/coupled_loads.png)

Loads are normal and tangential to the rotor plane. The angle axes are cut: near the root the angle exceeds 20 deg, at our very
first station it jumps when the blade deforms, and at the very last one AeroDyn's becomes negative. These places carry almost no load.

*Upper row.* With rigid blades the codes agree from 0.23 R to the last few stations. Inboard, the tangential load differs, and even has
the opposite sign near 0.1 R. The cause is the input: our runs use the airfoil tables of the windIO file, the reference those of the AeroDyn files, and the two treat the
transition from the round root differently. With AeroDyn's tables our BEM follows AeroDyn there too (red crosses).

*Lower row.* This is what flexibility does to the load, and it shows how the total comes about. OpenFAST loses load from 0.4 R outwards. Our blade
starts later, near 0.55 R, and loses less at every section but the last ones. Integrated over parts of the blade, in percent of the load on the rigid blade:

<!-- table: coupled_load_split -->

| Part of the blade | OpenFAST | N20 | N30 | Whole skin, N20 |
|---|---:|---:|---:|---:|
| 0 to 0.4 R | -0.03 | 0.03 | 0.03 | -0.02 |
| 0.4 to 0.7 R | -1.83 | -0.66 | -0.66 | -0.59 |
| 0.7 to 0.85 R | -4.08 | -2.51 | -2.55 | -2.89 |
| 0.85 to 1 R | -7.0 | -5.72 | -5.77 | -7.37 |
| whole blade | -12.93 | -8.86 | -8.95 | -10.88 |

<!-- end table -->

Our model misses 2.7 points of the reduction inboard of 0.85 R and 1.3 points outboard. With the whole-skin reading the inner part is the same but the outer part loses 0.4 points *more* than the
reference, which hides part of what is missing inboard. The totals differ slightly
from the table of flexibility because this simple integral ignores the direction of the load.

## Why our blade twists less

Two known limits, one of our model and one of the reference, account for most of the difference in twist at 0.6 R and act in the same direction. Neither is a programming
error, as far as we could find: the loads,
their arms, signs and axes were checked, the mean of the coupled run equals the static response to its mean load, and CalculiX reproduces the
shell's twist under a flapwise force on the same mesh.

1. **Our shell is linear.** When a blade bends far, the loads act about its bent axis and twist it further nose-down. The linear model
   leaves this out. Measured by running BeamDyn in linear and nonlinear form under our loads, it is worth 0.21 deg at 0.6 R and
   0.36 deg at 0.8 R, or about 1.9 points of the change of thrust. A separate nonlinear calculation
   with our own shell shows it too. It has the mean loads of the rated point, but no rotation, and the loads act on the spar caps (mesh N20; elastic twist in deg):

   | Radius over tip radius | Shell, linear | Shell, nonlinear | Beam, linear | Beam, nonlinear |
   |---|---:|---:|---:|---:|
   | 0.6 | -0.47 | -0.66 | -0.71 | -0.96 |
   | 0.8 | -1.82 | -2.67 | -2.20 | -2.64 |
   | 0.9 | -2.88 | -4.43 | -3.15 | -3.63 |

   Nonlinearity turns both models further nose-down. At 0.8 R the nonlinear shell ends where the nonlinear beam does, but by compensation: the twist missing in the linear shell is made up by the buckling of the skin. At 0.6 R it adds three quarters of what it adds in the beam. At 0.9 R it adds three times as much,
   because the skin has buckled there: with a skin that cannot buckle the excess disappears ([chapter 8](08-nonlinear-blade.md#why-shell-and-beam-differ-in-size)). The mesh N30 confirms the change within 8 % up to 75 % of the load; at full load no stable state was found on it. The coupled rotor has not been run with this nonlinear shell.
2. **The reference beam has no bend-twist coupling.** In the real, tapered blade a flapwise load also twists the sections. The shell contains
   this, the beam sections do not. It accounts for about 0.36 deg at 0.6 R. Two tests show it. The first was made at 0.6 R, by comparing the shell with a
   beam made of untapered slices of the same shell: 0.20 deg of the 0.23 deg between shell and linear beam under the same loads, without the centrifugal stiffening.
   Outboard of 0.6 R that calculation did not converge. A second test does not need it. It uses the flapwise load alone, gives the beam the torsional stiffness of the shell, and counts the twist from 0.3 R:

<!-- table: taper_twist -->

| Mesh | Radius over tip radius | Torsional flexibility, shell over beam | Shell minus beam, blade as it is, deg | Same, sections keep their shape, deg | Estimate from the inclination of the walls, deg |
|---|---:|---:|---:|---:|---:|
| N20 | 0.4 | 0.99 | +0.18 | +0.11 | +0.19 |
| N20 | 0.5 | 0.98 | +0.29 | +0.23 | +0.34 |
| N20 | 0.6 | 1.05 | +0.42 | +0.39 | +0.51 |
| N20 | 0.7 | 1.07 | +0.60 | +0.57 | +0.66 |
| N30 | 0.4 | 1.03 | +0.18 | +0.13 | +0.19 |
| N30 | 0.5 | 0.98 | +0.29 | +0.24 | +0.34 |
| N30 | 0.6 | 1.05 | +0.41 | +0.40 | +0.51 |
| N30 | 0.7 | 1.05 | +0.58 | +0.57 | +0.66 |

<!-- end table -->

   With sections that keep their shape, shell and beam have the same twist at 0.3 R within 0.002 deg under the whole mean load, and the same torsional flexibility within 7 %. What is left grows steadily outwards. It has the sign and, from 0.5 R, about 70 % to 85 % of the size of
   an estimate that uses only the inclination of the walls. So the difference is not the torsional stiffness and not a change of shape: it is twist caused by flapwise bending, which sections without taper cannot have. CalculiX gives the same twist as our shell on the same mesh.
   A solid model of the piece of this blade between 62 m and 90 m gives the same effect within 5 % for a load at the tip. For loads closer to the section it is weaker than in the shell, whose dependence on the distance is a third steeper, so the shell may overstate it somewhat.

Both make our blade carry more load than the reference, and more load bends it further.

## Two ways to read the twist

The BEM needs one angle per section, and a section of a shell also changes its shape. Outboard of 0.7 R the skin near the trailing edge is only 2 to 3 mm thick, and the linear
shell bends it, relative to the box between the webs, by 56 / 68 mm at 0.8 R and 213 / 249 mm at 0.9 R (N20 / N30), many times its thickness. That is outside the range of linear theory. In a nonlinear calculation of the outer blade
at 20 % of the load, the highest at which it found a stable state, the panel 105 m from the root moves 171 / 165 mm, against 55 / 57 mm in linear theory, and the trailing edge
goes to the other side; the box keeps its shape within about 1 mm. So the linear movement of the panel is wrong in size and direction, and its value at full load is not known.

- `flat_cut` reads the whole skin and counts that movement as about 1 deg of nose-down twist near 0.9 R.
- `box_cut`, the default, reads the box only.

**Why the box.** The lift and drag tables belong to the undeformed airfoil. The angle that goes with them is that of a section that has kept its shape, and the box is the part that does. What the deformed panel does to the air is
neglected: it is not shown to be zero, only that its linear estimate cannot be used. The choice was not made by comparing with OpenFAST. Four conditions were written down before the runs, among them that every section
but the innermost reads a box, that the runs are as steady and converged as before, and that both meshes agree on the effect. All four hold.

<!-- table: coupled_twist_reading -->

| Quantity | OpenFAST | Box (default), N20 | Whole skin, N20 | Box (default), N30 | Whole skin, N30 |
|---|---:|---:|---:|---:|---:|
| Thrust, MN | 2.175 | 2.281 (+4.9 %) | 2.232 (+2.6 %) | 2.279 (+4.8 %) | 2.233 (+2.7 %) |
| Torque, MN m | 19.29 | 19.50 (+1.1 %) | 19.28 (0.0 %) | 19.49 (+1.0 %) | 19.29 (0.0 %) |
| Tip deflection, flapwise, m | 13.61 | 14.92 (+9.7 %) | 14.20 (+4.4 %) | 14.88 (+9.4 %) | 14.20 (+4.3 %) |
| Change of thrust due to flexibility, % of rigid | -12.43 | -8.77 (+3.65) | -10.79 (+1.64) | -8.87 (+3.56) | -10.76 (+1.67) |
| Change of torque due to flexibility, % of rigid | -3.84 | -3.09 (+0.76) | -4.14 (-0.30) | -3.11 (+0.73) | -4.12 (-0.28) |
| Twist at 0.6 R, deg | -0.97 | -0.44 (+0.53) | -0.39 (+0.58) | -0.44 (+0.53) | -0.39 (+0.59) |
| Twist at 0.8 R, deg | -2.55 | -1.75 (+0.81) | -1.96 (+0.59) | -1.77 (+0.78) | -1.94 (+0.61) |
| Twist at 0.95 R, deg | -3.85 | -3.07 (+0.78) | -4.23 (-0.38) | -3.09 (+0.76) | -4.21 (-0.36) |

<!-- end table -->

Differences from OpenFAST are in parentheses, in percent for loads and deflections and in points or degrees for the others.

**With the whole skin, flap passes; with the box, it fails.** The whole-skin reading unloads the tip and so makes up for part of the nose-down twist missing inboard. That agreement depended on two errors of nearly the same size and
opposite signs, and there is no reason for them to cancel in another blade or at another wind speed.

Between the last box section and the tip the reading is an assumption. To see how much it matters, one run (N20) held the last box value out to the tip instead: flap changed by 0.8 %, the change of thrust by 0.24
points and the change of torque by 0.04 points. This is a sensitivity to one alternative, not a bound.

We recommend running both readings: their difference tells how much the trailing panel matters in your case.

## Against Zhou et al.

Zhou et al. (2025) analysed the same turbine with a free-vortex lifting line and a geometrically exact beam. Their paper also lists results of a second code, an
actuator-line model. To match their case, these runs have no tilt or precone, and gravity is on. They are separate runs and must not be mixed with those above. **They were made with the whole-skin reading** (`twist_estimator: flat_cut`) and have not been
repeated. With the present default, thrust, power and flap would be larger; the effect in the case above was about 2 % in thrust, 1 % in power and 5 % in flap.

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
the paper's two codes. The tip twist agrees within 1 %, but it is a value of the whole-skin reading at the tip, where that reading jumps from section to section: it is no evidence that the twist is right.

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
  moment, which the paper does not publish: we used our own, and with none the deflection is -1.41 m. The paper does not publish the inputs that would show why its loads are lower.
- **Change of thrust: a limit of our model.** OpenFAST gives -13.2 % to -13.5 % with every set, close to the paper. Ours is about 2 points smaller, as in the comparison
  with OpenFAST above and for the same reason, the missing nonlinear twist.
- **Change of power: not our structure.** OpenFAST gives -6.6 % to -7.1 %, and so do we, -6.7 %. The paper stands alone with -8.4 %. **The cause is not
  in our model**: a linear shell and a nonlinear beam, in two independent codes, give the same change. What makes the paper differ cannot be decided from what it publishes. The obvious candidate is its free-vortex wake, but replacing the BEM of OpenFAST by its own free-vortex wake does not support it: with the smoothing of the vortices
  recommended for OpenFAST the change moves 0.6 points towards the paper, a third of the difference, and with the smoothing given in the paper it moves 2.1 points *away* from
  it. What remains are the unsteady airfoils of the paper and the inputs it does not state, such as the blade pitch and the averaging interval.

## Against IEA Wind Task 47

The final report of Task 47 compares many codes on this turbine. We ran its case V2.2: a uniform wind of 7.5 m/s, 5.33 rpm, no tilt, cone or yaw. The load is lower than at rated wind and the tip moves 8 m instead of 14 m.
The conditions for reading the result were written down before the runs. First, our OpenFAST model had to lie within 0.3 deg of one of the two published BeamDyn curves, and it does (0.12 deg).

<!-- table: task47_global -->

| Quantity | OpenFAST | N20 | N30 |
|---|---:|---:|---:|
| Tip deflection, flapwise, m | 7.98 | 8.27 | 8.27 |
| Tip deflection, edgewise, size, m | 0.776 | 0.808 | 0.808 |
| Change of thrust due to flexibility, % | -5.80 | -4.58 | -4.53 |
| Change of power due to flexibility, % | -1.52 | -1.23 | -1.20 |

<!-- end table -->

The runs used the whole-skin reading. The box values come from the same runs, read afterwards, so the BEM did not use them. The published values were read from a figure, within 0.01 deg; codes without torsion are left out. Twist in deg:

<!-- table: task47_twist -->

| Radius, m | Published codes, deg | Number of codes | OpenFAST, our run | Shell N20, whole skin | N30, whole skin | N20, box | N30, box | Beam, linear, loads of N30 | Beam, nonlinear, same loads |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 60 | -0.21 to -0.50 | 7 | -0.20 | -0.05 | -0.05 | -0.08 | -0.08 | -0.28 | -0.26 |
| 70 | -0.44 to -0.77 | 8 | -0.35 | -0.08 | -0.08 | -0.13 | -0.13 | -0.43 | -0.42 |
| 80 | -0.67 to -1.28 | 7 | -0.59 | -0.21 | -0.20 | -0.25 | -0.25 | -0.66 | -0.67 |
| 90 | -0.91 to -1.70 | 9 | -0.93 | -0.50 | -0.49 | -0.49 | -0.49 | -1.00 | -1.05 |
| 100 | -1.28 to -2.10 | 8 | -1.33 | -1.07 | -1.06 | -0.96 | -0.98 | -1.43 | -1.49 |
| 110 | -1.64 to -2.61 | 6 | -1.69 | -1.71 | -1.69 | -1.35 | -1.37 | -1.81 | -1.90 |

<!-- end table -->

- **The sign is the same as in all codes, and our twist is too small.** From 60 m to 100 m it lies outside the published range, by 0.1 to 0.5 deg. Our own OpenFAST run is at the edge of that range too, and up to 0.1 deg outside it from 60 m to 80 m. At 110 m the whole-skin reading lies inside, but only because it counts the movement of the
  trailing panel; the box does not.
- **Here the missing nonlinearity is not the reason.** At this wind speed BeamDyn in linear and in nonlinear form differ by less than 0.1 deg. Under the same loads the linear beam already twists more than our shell, by 0.2 to 0.5 deg between 60 m and 90 m.
- **The taper of the blade explains most of it.** The separate estimate of its bend-twist term, [limit 2 above](#why-our-blade-twists-less), gives 0.38 deg at 0.7 R, and the gap between the box and the linear beam grows by 0.40 to 0.41 deg
  from 0.3 R to there. Closer to the root the estimate is too large: by a third at 60 m. We combined the two after seeing the gap, so this is an explanation, not a prediction.

If this is right, the other codes share the limit, because most of them describe the blade as a beam made of sections without taper. No test of this blade exists that could decide.

## Mesh, time and convergence

**Mesh.** The criterion between the two meshes is 1 %, or 0.2 points for changes.

<!-- table: coupled_meshes -->

| Quantity | Unit | N20 | N30 | N30 minus N20 | Relative, % | Criterion | Result |
|---|---:|---:|---:|---:|---:|---:|---|
| Power | MW | 15.44 | 15.43 | -0.0047 | -0.03 | 1 % | pass |
| Torque | MN m | 19.5 | 19.49 | -0.0059 | -0.03 | 1 % | pass |
| Thrust | MN | 2.281 | 2.279 | -0.0022 | -0.1 | 1 % | pass |
| Tip deflection, flapwise | m | 14.92 | 14.88 | -0.04 | -0.27 | 1 % | pass |
| Tip deflection, edgewise | m | -1.477 | -1.476 | +0.0006 | 0.04 | 1 % | pass |
| Change of torque due to flexibility | % of rigid | -3.087 | -3.114 | -0.027 | - | 0.2 points | pass |
| Change of thrust due to flexibility | % of rigid | -8.774 | -8.869 | -0.094 | - | 0.2 points | pass |
| Twist at 0.6 R | deg | -0.4378 | -0.4378 | -5.2e-05 | -0.01 | 1 % | pass |
| Twist at 0.8 R | deg | -1.745 | -1.768 | -0.022 | -1.25 | 1 % | **fail** |
| Twist at 0.95 R | deg | -3.067 | -3.093 | -0.026 | -0.84 | 1 % | pass |

<!-- end table -->

Nothing but the twist at 0.8 R exceeds it, and that only just. Two meshes give a difference, not a proof of convergence, and agreement between them says
nothing about errors both share, such as the missing nonlinear twist.

**Steady state.** The run starts abruptly, with the full load on a blade at rest. The mean settles within about ten seconds.

![Start of the run and the last two revolutions](figures/coupled_history.png)

What remains is an oscillation once per revolution, caused by the tilt of the shaft. The table gives its size from peak to peak ("swing"), and
how much the mean moved between the last two revolutions ("drift").

<!-- table: coupled_last_turn -->

| Quantity | Swing, N20 | Swing, N30 | Swing, OpenFAST | Drift N20, % | Drift N30, % | Drift OpenFAST, % |
|---|---:|---:|---:|---:|---:|---:|
| Rotor thrust, MN | 4.2e-05 | 3.66e-05 | 0.00139 | 0.0007 | 4e-05 | 0.003 |
| Rotor torque, MN m | 0.00095 | 0.000937 | 0.0355 | 0.002 | 9e-05 | 0.0006 |
| Tip deflection, flapwise, m | 0.317 | 0.314 | 0.481 | 0.002 | 0.0001 | 0.001 |
| Tip deflection, edgewise, m | 0.0704 | 0.0699 | 0.135 | 0.002 | 0.0002 | 0.1 |

<!-- end table -->

The means are steady to 0.001 % or better in our runs, but **the oscillation itself does not agree**: the swing of our tip is two thirds of that of
OpenFAST in flap and half edgewise. The likely cause is that AeroDyn corrects the induction for the skewed wake of a tilted rotor and our BEM does not. On rigid blades this was
tested, and switching the correction off in AeroDyn makes the oscillating loads agree within 2 %
([Aerodynamics](../theory/aerodynamics.md)). On flexible blades it was not. The means above are not affected. [Chapter 7](07-wind-shear.md) compares oscillating loads
in a way that removes this difference.

The plotted thrust oscillates more than that of OpenFAST for another reason: `bem_report.csv` gives three times the load of the *one* blade that is
modelled. In a rotor the three blades are a third of a turn apart, and the oscillation cancels. The table uses that sum.

**Coupling iterations.**

<!-- table: coupled_convergence -->

| Run | Time steps | Mean iterations | Mean, last revolution | Most, last revolution | Steps not converged | at, s | Last accepted step with a section without BEM solution, s |
|---|---:|---:|---:|---:|---:|---:|---:|
| N20 | 6000 | 5.27 | 5.66 | 9 | 1 | 0.44 | 0.51 |
| N30 | 6000 | 5.73 | 5.71 | 10 | 0 | - | 0.51 |
| N20 skin | 6000 | 5.74 | 5.64 | 9 | 0 | - | 0.49 |
| N30 skin | 6000 | 5.86 | 5.8 | 10 | 1 | 0.43 | 0.49 |

<!-- end table -->

Rows named "skin" are the runs with the whole-skin reading. Every step after 0.5 s converged, in 5 to 6 iterations on average. During the violent start the BEM equations had no solution for some
sections; this never happened in a converged step after 0.51 s. We did not vary our time step or the coupling tolerance.

## Conclusion

**Supported.** At rated, steady, uniform wind, the coupled model reproduces the *mean* power, torque, thrust and edgewise tip deflection of this
rotor within 5 % of OpenFAST, on two meshes. Both codes agree on the direction of every effect of flexibility.

**Not supported.**

- *The flapwise tip deflection.* It is 9 % to 10 % larger than in the reference.
- *The section twist.* The blade turns 0.5 to 0.9 deg less nose-down from 0.6 R outwards.
- *The effect of flexibility on thrust.* It is 3.6 points too small, and on power and torque 0.7 points.
- *The same accuracy elsewhere.* The missing twist grows with the deflection of the blade.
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

On 8 processor cores the stored runs took 3.6 hours for N20 and 7.0 hours for N30. Results are in `bem_fsi_results/bem_report.csv` for the rotor and
`bem_fsi_results/<time>/bem_sectional.csv` for the sections. For the whole-skin reading add `twist_estimator: flat_cut` to the `bem` block of `fluid.yaml`. For the
case of Zhou et al. set `tilt` to 0, `precone` to 0 in both files, and `gravity: [0.0, 0.0, -9.81]`.

The cases of IEA Wind Task 47 are in [`cases/task47`](../../cases/task47/). The rules fixed before those runs, their results and the values read from the published figure are in [`logs/task47`](../../logs/task47/).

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
- Schepers et al., *IEA Wind TCP Task 47, TURBINIA: final technical report, phase I*, 2025. [doi:10.5281/zenodo.17897185](https://doi.org/10.5281/zenodo.17897185)
- OpenFAST, <https://github.com/OpenFAST/openfast>; SONATA, <https://github.com/NLRWindSystems/SONATA>
