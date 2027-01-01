# 3. Blade structure

**Question.** Does the shell model of a full blade have the same mass, stiffness, frequencies and deflections as other codes give it?

This is the chapter with failures. In short:

- Against **a second shell code** on the same mesh, the model agrees within 1 % on three blades, with one exception at 1.22 %.
- Against **beam models** of the same blades, mass and the low frequencies of the 15 MW blade agree within 5 %. Several section
  stiffnesses, torsion, and some tip loads do not.
- On the 15 MW rotor, the stiffness differences change torque and thrust by less than 1 %, where that was measured.

## Configuration

| | |
|---|---|
| Main blade | IEA 15 MW reference turbine, 117 m, official windIO version 2 file |
| Other blades | IEA 22 MW, 137.8 m; IEA 3.4 MW, 63 m |
| Mesh | N20: 20 elements along the local chord, square elements; 38 485, 50 075 and 29 426 nodes for 15, 22 and 3.4 MW |
| Elements | MITC4 quadrilaterals, a few MITC3 triangles; skin on the mid-surface of the laminate |
| Material | the composite layup of the windIO file, ply by ply |
| Boundary condition | root ring clamped |
| Loads | weight; 1 MN at the tip, flapwise and edgewise; 5 kN/m along the span; a moment at the tip. Forces are scaled to the size of the other two blades |
| Rotation | parked, and at rated speed (7.56 rpm for the 15 MW blade) with centrifugal stiffening and spin softening |

**Mesh convergence.** From N15 to N30, mass, low frequencies and deflections change by less than 1 % on all three blades. The
exception is torsion of the 3.4 MW blade, discussed below.

**Input correction.** The trailing-edge reinforcement of the 3.4 MW file carries a width together with placeholder positions that
span the whole section. It was read as 0.4 m wide; read literally, the blade would be 43 % too heavy.

**The loads are for comparison only.** A force of 1 MN deflects the tip by about 80 m in a linear model. No blade does that; the
load serves to compare linear stiffness.

## References

- **CalculiX**, quadratic S8R shells on the same mesh and layup. It tests this code, not the model.
- **BeamDyn**, the beam solver of OpenFAST 5.0.0, with the section data released with each turbine (the *deck*).
- **BeamDyn with sections computed by SONATA** from the same windIO file as the shell. This removes differences between the
  released section data and the blade file.

## Against a second shell code

<!-- table: blades_vs_calculix_summary -->

| Blade | Comparisons | Within 1 % | Worst error, % | Worst case | Result |
|---|---:|---:|---:|---:|---|
| IEA-15 | 12 | 12 | -0.76 | tip force, flapwise | pass |
| IEA-22 | 12 | 11 | -1.22 | rated, 2nd edge | **fail** |
| IEA-3.4 | 12 | 12 | -0.87 | tip force, flapwise | pass |

<!-- end table -->

![This code against CalculiX for three blades](figures/blades_calculix.png)

The tolerance here is 1 %, because both codes solve the same problem. The one failure is the second edgewise mode of the 22 MW
blade at rated speed. The same mode agrees within 0.06 % when parked, so the difference comes from the rotation.

**The cause is the deformation by the centrifugal load.** CalculiX first solves the static response to this load. The modes that follow include both the stress and the deformation of that state
([manual](https://www.dhondt.de/ccx_2.22.pdf), `*FREQUENCY` with `PERTURBATION`). Our modal solver is linear: it includes the stress but keeps the blade in its original shape. The centrifugal load pulls the curved blade of the 22 MW turbine straight, by 1.1 m at the tip. When we
add this deformation to our stiffness, and change nothing else, the four frequencies of that blade agree with CalculiX within 0.1 %:

<!-- table: preload_modes -->

| Blade | Mode at rated speed | This code, Hz | With the centrifugal deformation, Hz | CalculiX, Hz | Error, % | Error with the deformation, % |
|---|---:|---:|---:|---:|---:|---:|
| IEA-15 | 1st flap | 0.5411 | 0.5410 | 0.5411 | 0 | -0.02 |
| IEA-15 | 1st edge | 0.6897 | 0.6904 | 0.6900 | -0.04 | +0.06 |
| IEA-15 | 2nd flap | 1.5063 | 1.5060 | 1.5048 | 0.10 | +0.08 |
| IEA-15 | 2nd edge | 2.0772 | 2.0859 | 2.0815 | -0.21 | +0.21 |
| IEA-22 | 1st flap | 0.4075 | 0.4074 | 0.4073 | 0.04 | +0.03 |
| IEA-22 | 1st edge | 0.5123 | 0.5137 | 0.5135 | -0.24 | +0.02 |
| IEA-22 | 2nd flap | 1.0831 | 1.0842 | 1.0834 | -0.03 | +0.07 |
| IEA-22 | 2nd edge | 1.4664 | 1.4857 | 1.4845 | -1.22 | +0.08 |
| IEA-3.4 | 1st flap | 0.7524 | 0.7533 | 0.7518 | 0.07 | +0.20 |
| IEA-3.4 | 1st edge | 0.9502 | 0.9511 | 0.9477 | 0.26 | +0.36 |
| IEA-3.4 | 2nd flap | 2.2350 | 2.2358 | 2.2315 | 0.15 | +0.19 |
| IEA-3.4 | 2nd edge | 2.9351 | 2.9382 | 2.9205 | 0.50 | +0.61 |

<!-- end table -->

So this is a limit of a linear modal analysis, and CalculiX is the more complete of the two here. On the other two blades, which move 0.4 m and 0.2 m, the effect is small: it changes the frequencies by 0.4 % at most and does not bring them closer. All their differences are below 0.7 % either way.

Higher modes need a finer mesh. On uniform meshes of the 15 MW blade, the worst of the first eight modes, up to about 4.5 Hz, was
(right-hand plot under *Frequencies*; the error is that of the eighth mode):

<!-- table: blade_high_mode_mesh -->

| Element size, m | Worst of modes 1 to 7, % | Error, % | Tolerance, % | Result |
|---|---:|---:|---:|---|
| 0.25 | 0.45 | 2.44 | 5.0 | pass |
| 0.177 | 0.17 | 0.94 | 5.0 | pass |
| 0.125 | 0.05 | 0.98 | 5.0 | pass |

<!-- end table -->

The first seven modes are within 0.5 % on every mesh. The eighth stays near 1 % on the two finer ones
and no longer improves: this code uses linear elements and CalculiX quadratic ones, so the two need not meet exactly. An earlier
version of this table gave 5.23 % at 0.25 m; it had been measured with a mesh generator that no longer exists.

## The 15 MW blade against BeamDyn

### Mass and section properties

<!-- table: blade_mass -->

| Quantity | Shell, kg | BeamDyn deck, kg | Error, % | Tolerance, % | Result |
|---|---:|---:|---:|---:|---|
| total mass | 67103.9 | 66996.9 | 0.16 | 5.0 | pass |

<!-- end table -->

The section properties are first given as averages of the absolute error between 20 % and 84 % of the span.

<!-- table: blade_sections -->

| Section property | Mean absolute error, % | Tolerance, % | Result |
|---|---:|---:|---|
| torsional stiffness | 8.41 | 5.0 | **fail** |
| edgewise bending stiffness | 7.19 | 5.0 | **fail** |
| axial stiffness | 7.01 | 5.0 | **fail** |
| flapwise bending stiffness | 5.23 | 5.0 | **fail** |
| mass per length | 3.43 | 5.0 | pass |

<!-- end table -->

Four of five fail. Flapwise bending stiffness misses the tolerance by 0.23 points; an earlier version of this report gave 4.97 % and a
pass, measured before the trailing edge of the mesh was corrected in December 2026. The averages hide more than they show, so here
are the curves. The curves, the table of layup against shell, and the frequencies and CalculiX values of the comparison of three
blades still come from the mesh before that correction. The correction moved the averages above by at most 0.6 points.

![Bending and torsional stiffness along the span](figures/blade_stiffness.png)

![Mass and axial stiffness along the span](figures/blade_mass_axial.png)

The shaded range is the one averaged. The curves change the reading of the table:

- **Flapwise stiffness** is 6 % to 8 % high from 30 % to 65 % of the span and close to the reference elsewhere.
- **Edgewise stiffness** is not uniformly wrong. It is about 12 % low near 12 % and 25 % of the span, 10 % *high* at 56 %, and then falls
  steadily to 37 % low at 95 %. The outer part lies outside the averaged range, and so does not appear in the average.
- **Torsional stiffness** agrees within a few per cent from 35 % to 60 % of the span. It is up to 19 % low near 75 % and far too low
  near the root.
- **Axial stiffness** is smoothly high, by up to 9 %.
- **Mass** jumps between neighbouring stations near 25 % and 32 % of the span. They differ in opposite directions and the
  total mass is right. The mesh is not at fault: between 20 m and 50 m from the root the skin mass of every half-metre slice agrees with the blade file within 0.31 %. The jumps
  come from the way the curve is read, which counts whole rows of elements on one side of a station or the other.
- At the **last station**, near 99 %, every curve jumps. The blade closes there and the reference drops to almost nothing, so
  the ratio means little.

Two features of the blue torsion curve are *not* properties of the blade: the values below 0.3 in the first 10 % and the peak of 8
near 93 %, where the shear webs end. The red curve, computed directly from how the twist grows along the span, has neither. The method
that extracts torsional stiffness from sections is unreliable in those two places. Both curves agree on the soft region around 10 % to
20 % of the span and on the outer blade.

To find where the bending and axial differences come from, the stiffness was also computed directly from the layup, without finite
elements. The table compares averages over the span, so differences of opposite sign cancel.

<!-- table: blade_section_origin -->

| Section property | Shell over deck, band averages, % | Layup alone, no finite elements, % |
|---|---:|---:|
| flapwise bending stiffness | 5.30 | 4.20 |
| edgewise bending stiffness | -4.70 | -2.80 |
| axial stiffness | 6.50 | 6.10 |

<!-- end table -->

Most of the difference is there before any finite element is used: the layup in the windIO file and the released beam data do not
describe quite the same blade. The shell adds at most 1.9 percentage points. For torsion no such split exists.

### Deflections

<!-- table: blade_static -->

| Load | Station | Shell, m | BeamDyn, m | Error, % | Tolerance, % | Result | Asserted by the test |
|---|---:|---:|---:|---:|---:|---|---:|
| weight | tip | -2.125 | -2.231 | -4.79 | 5.0 | pass | yes |
| tip force, flapwise | tip | 83.572 | 82.273 | 1.58 | 5.0 | pass | no |
| tip force, edgewise | tip | 38.076 | 34.469 | 10.46 | 5.0 | **fail** | no |
| distributed, flapwise | tip | 8.599 | 9.063 | -5.12 | 5.0 | **fail** | yes |
| weight | z = 114.8 m | -2.058 | -2.158 | -4.64 | 5.0 | pass | yes |
| tip force, flapwise | z = 114.8 m | 72.37 | 73.612 | -1.69 | 5.0 | pass | yes |
| distributed, flapwise | z = 114.8 m | 8.229 | 8.632 | -4.67 | 5.0 | pass | yes |

<!-- end table -->

![Error of the deflection over the last five metres](figures/blade_tip_region.png)

- **Weight and distributed load**: the shell deflects 4.5 % to 5.4 % less, almost constantly over the last five metres. The error sits on
  the tolerance, so whether a station passes depends on where it is read: the distributed load passes at 114.8 m and fails at the tip. It is better described as a 5 % difference than as a pass or a fail.
- **Flapwise tip force**: the error moves from -3.9 % to about zero within five metres. The shell bends locally at the loaded end, which
  offsets its higher stiffness. The good value at the tip is a cancellation.
- **Edgewise tip force**: a clear failure, 7 % at 111.7 m and 11 % at the tip, so it is not only a local effect of the load. It fits the low
  edgewise stiffness of the outer blade. The test prints this value but does not assert it. CalculiX, on the mesh before the correction of the trailing edge, gave 12.47 %.

The values in the table average the tip ring or a slice of the blade, and the figure uses slices of 0.5 m, so they differ slightly.

### Frequencies

<!-- table: blade_modes -->

| State | Mode | Shell, Hz | BeamDyn, Hz | Error, % | Tolerance, % | Result | Mesh |
|---|---:|---:|---:|---:|---:|---|---:|
| parked | 1st flap | 0.5184 | 0.5071 | 2.23 | 5.0 | pass | N20 |
| parked | 1st edge | 0.6846 | 0.6934 | -1.26 | 5.0 | pass | N20 |
| parked | 2nd flap | 1.4817 | 1.4809 | 0.06 | 5.0 | pass | N20 |
| rated | 1st flap | 0.5413 | 0.532 | 1.75 | 5.0 | pass | N20 |
| rated | 2nd flap | 1.5073 | 1.5081 | -0.05 | 5.0 | pass | N20 |
| parked | 2nd edge | 2.07 | 2.1366 | -3.11 | 5.0 | pass | uniform 0.25 m |
| parked | 3rd flap | 2.8642 | 2.9355 | -2.43 | 5.0 | pass | uniform 0.25 m |
| parked | 1st torsion | 3.8687 | 4.0937 | -5.49 | 5.0 | **fail** | uniform 0.25 m |
| parked | 3rd edge | 4.1366 | 4.3798 | -5.55 | 5.0 | **fail** | uniform 0.25 m |
| parked | 4th flap | 4.4974 | 4.8448 | -7.17 | 5.0 | **fail** | uniform 0.25 m |

<!-- end table -->

![Frequency error against frequency, and against mesh size](figures/blade_errors.png)

The errors are not scattered. They fall steadily with frequency, for flap and edge alike, from +2 % to -7 %. A likely reason is that
higher modes bend the outer blade more, and there the shell is softer than the beam. The higher modes were computed on a coarser mesh,
which makes them too stiff, so a finer mesh would move them further down, not back into the band.

The modes that matter most for the rotor, the first two flapwise and the first two edgewise, are within 3.2 %. Three higher modes
fail: the first torsion mode at 5.49 %, consistent with the lower torsional stiffness, the third edgewise at 5.55 % and the fourth
flapwise at 7.17 %. Each was paired with the beam mode of the same shape, not of the nearest frequency.

An earlier version of this report gave 7.07 %, 5.05 % and "not identified" for these three. Those values had been measured in October
2026 on an older blade file and with a mesh generator that no longer exists.

The first edgewise mode at rated speed is not judged, because the BeamDyn driver produces an artefact in the rotor plane when it
rotates. The shell is 1.38 % below that value.

The frequencies printed in the definition report of the turbine are a separate matter. They describe an earlier version of the
blade, and the comparison fails:

<!-- table: blade_modes_vs_report -->

| Mode | Shell, Hz | Report, Hz | Error, % | Tolerance, % | Result |
|---|---:|---:|---:|---:|---|
| 1st flap | 0.51844 | 0.5585 | -7.17 | 5.0 | **fail** |
| 1st edge | 0.68469 | 0.6406 | 6.88 | 5.0 | **fail** |

<!-- end table -->

### Torsion

Under a moment at the tip, the shell twists 17.64 % more than the beam. That figure is an average, between 20 % and 85 % of the span,
of a ratio that changes a great deal along the blade.

![Twist along the span, and its ratio to the beam](figures/blade_torsion.png)

The shell twists 2.3 times as much as the beam near 17 m, where the round root turns into an airfoil. The excess then fades to about 7 % at
60 to 75 m, and grows again to 15 % to 25 % on the outer blade. Refinement does not change it:

<!-- table: blade_torsion_mesh -->

| Mesh | Twist, shell over beam | Error, % | Tolerance, % | Result |
|---|---:|---:|---:|---|
| N15 | 1.17833 | 17.83 | 5.0 | **fail** |
| N20 | 1.176426 | 17.64 | 5.0 | **fail** |
| N30 | 1.175126 | 17.51 | 5.0 | **fail** |

<!-- end table -->

The integral that serves as reference stops at 111 m, because the last station of the released data is degenerate. Up to the tip, the
comparison is with BeamDyn itself: there the shell twists 8 % more. The BeamDyn curve wobbles around the integral, most of all
near the root, where the twist is about a millionth of a degree; ratios to it are not meaningful there.

Three findings narrow it down.

1. **It is not this code.** CalculiX gives the same twist within 0.06 %.
2. **It is the section stiffness again.** Adding up the section differences from the root reproduces the total to about one
   percentage point. Most of it comes from the inner 20 % of the span, where the twist itself is tiny. The average of 17.64 % gives
   that region more weight than its share of the total twist.
3. **The reference is uncertain by a similar amount.** Beam sections computed from the blade file twist about 21 % more without the
   trailing-edge adhesive than with it. The blade file lists an adhesive among its materials but no
   layer uses it, and the definition report does not mention one. The section tool SONATA adds it by itself, in about the last 8 cm of the contour on each side, outboard of 20 % of the span. The shell follows the file, so it has no
   adhesive, and falls close to the beam without it.

<!-- table: blade_torsion_inputs -->

| Model | Twist over the reference | Same, full cap setting |
|---|---:|---:|
| beam, released section data | 0.9568 | - |
| beam, SONATA sections with trailing-edge adhesive | 1.0066 | 0.9949 |
| beam, SONATA sections without adhesive | 1.2203 | 1.2028 |
| shell (no adhesive) | 1.1764 | - |

<!-- end table -->

The third point suggests an explanation but does not prove it: along the span the shell and the beam without adhesive differ in
both directions, and part of the agreement is cancellation. Which description matches a manufactured blade cannot be decided from
the public data. *Full cap* is a setting of the section tool, explained below.

### Effect on the rotor

What matters for the user is the effect on the loads. The stiffness of the shell was corrected to the reference, one property at a
time, and the rotor loads at the rated point were computed again on the deformed blade.

<!-- table: blade_effect_on_rotor -->

| Difference removed | Change of torque and power, % | Change of thrust, % |
|---|---:|---:|
| torsional stiffness (8.16 %) | 0.599 | 0.891 |
| torsional stiffness, as the coupled solver applies the loads | 0.29 | 0.68 |
| edgewise bending stiffness (7.58 %) | -0.025 | -0.084 |
| flapwise bending stiffness (4.97 %) and distributed load (5.23 %) | -0.32 | -0.29 |

<!-- end table -->

The differences in brackets, and this calculation, belong to the mesh before the correction of the trailing edge; on the present mesh
they are 8.41, 7.19, 5.23 and 5.12 %. The calculation was not repeated.

All changes are below 1 %. For torsion the correction was applied outboard of 60 % of the span, where twist affects the loads. The
effect of the axial stiffness was not isolated: it acts only through the change in rotor radius, which is very small. These numbers
hold for a one-way calculation; the coupled rotor has [its own chapter](06-coupled-rotor.md).

## Three blades

Where a circle and a square coincide in the next figure, two independent shell codes agree with each other and differ from the beam
together. That is the case everywhere.

![This code and CalculiX against the beam of each blade](figures/blades_vs_deck.png)

One blade could agree by luck. The same method was therefore applied to two more, each against its own reference.

**Against the released beam data.** Errors above 5 % are in bold. The 15 MW column and its CalculiX values share the mesh before the
correction of the trailing edge, so they differ slightly from the tables above: by 1.8 points for the flapwise tip force, 1.5 for the
edgewise one and at most 0.3 for the rest.

<!-- table: blades_vs_deck_wide -->

| Quantity | IEA-15, % | IEA-22, % | IEA-3.4, % |
|---|---:|---:|---:|
| mass | 0.16 | -0.88 | -1.2 |
| parked, 1st flap | 2.19 | -1.98 | **-5.57** |
| parked, 1st edge | -1.29 | -2.54 | -4.98 |
| parked, 2nd flap | -0.02 | -1.62 | -3.57 |
| parked, 2nd edge | -3.34 | -2.59 | **-5.5** |
| weight | -4.75 | 3.45 | **9.92** |
| tip force, flapwise | 3.42 | **17.24** | **31.33** |
| tip force, edgewise | **11.93** | 4.52 | **9.34** |
| distributed, flapwise | **-5.23** | 2.42 | **6.72** |

<!-- end table -->

The section stiffness shows where the other two blades differ:

![Bending stiffness of three blades over their decks](figures/blades_stiffness.png)

On the 22 MW blade the shell follows the reference from 20 % to 90 % of the span, but has about half its flapwise stiffness at one place near
4 %. The 3.4 MW blade has a similar, wider dip near 10 %. Both lie where the round root becomes an airfoil, the same region where the 15 MW
blade is soft in torsion. Beam theory assumes that sections keep their shape; in this region the shell sections deform. The
3.4 MW curve has two more features. Its edgewise ratio jumps from 0.73 at 16 % of the span to 1.23 at 20 %. This is the same effect, as four readings of the stiffness show:

<!-- table: edge_stiffness_34 -->

| Span fraction | Shell, 10⁹ N m² | CalculiX | Shell, sections keep their shape | From the cut section, no deformation | Released beam data | Shell over released data | Cut section over released data |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.113 | 4.39 | 4.37 | 6.08 | 5.82 | 5.38 | 0.82 | 1.08 |
| 0.136 | 4.58 | 4.58 | 6.25 | 5.89 | 5.44 | 0.84 | 1.08 |
| 0.157 | 3.83 | 3.85 | 6.05 | 5.58 | 5.28 | 0.73 | 1.06 |
| 0.180 | 4.07 | 4.05 | 5.24 | 4.82 | 4.58 | 0.89 | 1.05 |
| 0.201 | 4.92 | 4.89 | 4.65 | 4.28 | 3.99 | 1.23 | 1.07 |
| 0.224 | 3.90 | 3.88 | 4.31 | 4.00 | 3.77 | 1.03 | 1.06 |
| 0.248 | 3.51 | 3.50 | 4.00 | 3.72 | 3.53 | 0.99 | 1.05 |
| 0.267 | 3.67 | 3.67 | 3.70 | 3.49 | 3.30 | 1.11 | 1.06 |
| 0.291 | 3.32 | 3.30 | 3.33 | 3.20 | 3.02 | 1.10 | 1.06 |

<!-- end table -->

CalculiX gives the same jump, so it is not an error of our element. The stiffness computed from the cut section, which uses the laminate and the geometry but no deformation, follows the released data smoothly, 5 % to 10 % above them. And when the sections of the
shell are kept in shape, the jump disappears. So the blade file and the layup are right. The stiffness in the figure is moment divided by curvature, and where the sections deform this is no longer a property of the section.

Outboard of 85 % its flapwise ratio falls to between 0.55 and 0.95, partly because the reference has few stations there. On all three
blades the ratio is unreliable in the last few per cent, where the reference drops to almost nothing.

**Against beams built from the same blade file.** SONATA has a setting for how a ply ends. By default it cuts 4 % to 9 % of the
spar-cap area on the 15 MW blade; the other setting, *full cap*, keeps it. Both are shown because neither has been established as
the better reference for every stiffness. Each was run with and without trailing-edge adhesive, and a load passes if the shell is
within 5 % of either.

<!-- table: blades_vs_sonata -->

| Blade | Load | SONATA setting | Error, with adhesive, % | Error, without adhesive, % | Tolerance, % | Result |
|---|---:|---:|---:|---:|---:|---|
| IEA-15 | weight | default | -5.97 | -5.66 | 5.0 | **fail** |
| IEA-15 | weight | full cap | -4.04 | -3.76 | 5.0 | pass |
| IEA-15 | tip force, flapwise | default | -1.62 | -1.91 | 5.0 | pass |
| IEA-15 | tip force, flapwise | full cap | 3.0 | 2.69 | 5.0 | pass |
| IEA-15 | tip force, edgewise | default | -6.07 | -7.48 | 5.0 | **fail** |
| IEA-15 | tip force, edgewise | full cap | -1.7 | -3.15 | 5.0 | pass |
| IEA-15 | distributed, flapwise | default | -9.01 | -9.21 | 5.0 | **fail** |
| IEA-15 | distributed, flapwise | full cap | -3.57 | -3.79 | 5.0 | pass |
| IEA-22 | weight | default | -0.96 | -0.5 | 5.0 | pass |
| IEA-22 | weight | full cap | 1.22 | 1.64 | 5.0 | pass |
| IEA-22 | tip force, flapwise | default | 7.49 | 7.49 | 5.0 | **fail** |
| IEA-22 | tip force, flapwise | full cap | 10.68 | 10.67 | 5.0 | **fail** |
| IEA-22 | tip force, edgewise | default | -3.5 | -4.05 | 5.0 | pass |
| IEA-22 | tip force, edgewise | full cap | -1.76 | -2.25 | 5.0 | pass |
| IEA-22 | distributed, flapwise | default | -4.56 | -4.57 | 5.0 | pass |
| IEA-22 | distributed, flapwise | full cap | -0.84 | -0.85 | 5.0 | pass |
| IEA-3.4 | weight | default | 7.33 | 8.65 | 5.0 | **fail** |
| IEA-3.4 | weight | full cap | 7.22 | 8.5 | 5.0 | **fail** |
| IEA-3.4 | tip force, flapwise | default | 29.79 | 29.74 | 5.0 | **fail** |
| IEA-3.4 | tip force, flapwise | full cap | 31.82 | 31.78 | 5.0 | **fail** |
| IEA-3.4 | tip force, edgewise | default | 5.94 | 2.23 | 5.0 | pass |
| IEA-3.4 | tip force, edgewise | full cap | 9.46 | 5.78 | 5.0 | **fail** |
| IEA-3.4 | distributed, flapwise | default | 4.35 | 4.32 | 5.0 | pass |
| IEA-3.4 | distributed, flapwise | full cap | 7.26 | 7.23 | 5.0 | **fail** |

<!-- end table -->

![Tip deflections of three blades against BeamDyn](figures/blades_loads.png)

- **15 MW**: with the full cap, all four loads pass. With the default, only the flapwise tip force passes, and that small error is a
  cancellation of larger differences and not a sign of accuracy.
- **22 MW**: only the flapwise tip force fails, at 7.49 % and 10.68 %.
- **3.4 MW**: the flapwise tip force fails by about 30 %, the weight by 7 %, and with the full cap all four loads fail.

**Why the flapwise tip force fails.** A force on the last section of a tapered shell deforms that section locally; a beam cannot
represent this. CalculiX shows the same deformation. Stations of the beam model near the tip are also too coarse. With more
stations, and the load and reading placed on the beam axis, the difference becomes:

<!-- table: blades_tip_force_refined -->

| Blade | Error, % | Tolerance, % | Result |
|---|---:|---:|---|
| IEA-22 | -1.40 | 5.0 | pass |
| IEA-3.4 | 8.79 | 5.0 | **fail** |

<!-- end table -->

That settles the 22 MW blade and leaves the 3.4 MW blade outside the tolerance. The refined beam of the 3.4 MW blade is itself not
converged, with a range of about 7 % to 9 %. These runs exist for the default setting only.

**Torsion.**

<!-- table: blades_torsion -->

| Blade | Mesh | Error, % | Tolerance, % | Result |
|---|---:|---:|---:|---|
| IEA-15 | N20 | 17.64 | 5.0 | **fail** |
| IEA-22 | N20 | 18.51 | 5.0 | **fail** |
| IEA-3.4 | N15 | 68.80 | 5.0 | **fail** |
| IEA-3.4 | N20 | 71.20 | 5.0 | **fail** |
| IEA-3.4 | N30 | 77.80 | 5.0 | **fail** |
| IEA-3.4 | N40 | 76.60 | 5.0 | **fail** |

<!-- end table -->

The 22 MW blade behaves like the 15 MW blade. The 3.4 MW blade twists over 70 % more than its beam, because its sections distort near
the root; with rigid diaphragms added, the ratio drops to 1.03-1.04. Its torsion converges only at N40.

## What this means for a user

- Mass, flapwise and edgewise frequencies and distributed bending of the 15 MW and 22 MW blades are reliable to about 5 %.
- Torsional response is softer than the released beam models on those two blades: 18 % on average, about 7 % at mid-span of the
  15 MW blade and up to 25 % near its tip. Expect it in any comparison of twist.
- Edgewise stiffness of the outer 15 % of the 15 MW blade is 20 % to 37 % below the reference.
- **The 3.4 MW blade is not validated for bending or torsion.** The code agrees with CalculiX there, but shell and beam disagree by
  far more than 5 %.
- Do not read a deflection at a point load on the tip as a beam deflection.

## Reproduce

The blade tests need the mesh size to be set; without it they build a different mesh. `SCRATCH` is the folder for cached meshes.
They take minutes to tens of minutes each.

```bash
export V2_BLADE_CHORD_DIVISIONS=20 SCRATCH=/path/to/scratch
python -m pytest tests/validation/blade/v2/test_v2_iea15mw_s1_sectional.py -s            # section properties
python -m pytest tests/validation/blade/v2/test_v2_iea15mw_s2_static_prescribed.py -s    # deflections
python -m pytest tests/validation/blade/v2/test_v2_iea15mw_s4_rotating_modal.py -s       # frequencies, parked and rated
python -m pytest tests/validation/blade/v2/test_v2_iea15mw_s7_torsion.py -s              # torsion
python -m pytest tests/validation/blade/v2/test_v2_iea15mw_v03_static_gravity.py -s      # mass
python -m pytest tests/validation/blade/test_blade_iea15mw_validation.py -s              # higher modes, CalculiX
python -m pytest tests/validation/parity/test_blade_iea15mw_mesh_convergence.py -s       # modes under refinement
```

The tests of the failing quantities fail when run; that is intended. The comparison of the three blades was a separate study, and
its values are in [`data/`](data/) (files `blades_*.csv`).

## References

- E. Gaertner et al., *Definition of the IEA Wind 15-Megawatt Offshore Reference Wind Turbine*, NREL/TP-5000-75698, 2020.
  [doi:10.2172/1603478](https://doi.org/10.2172/1603478)
- IEA Wind reference turbines: [15 MW](https://github.com/IEAWindSystems/IEA-15-240-RWT),
  [22 MW](https://github.com/IEAWindSystems/IEA-22-280-RWT), [3.4 MW](https://github.com/IEAWindSystems/IEA-3.4-130-RWT)
- OpenFAST and BeamDyn, <https://github.com/OpenFAST/openfast>
- SONATA, <https://github.com/NLRWindSystems/SONATA>; CalculiX, <https://www.calculix.de>
