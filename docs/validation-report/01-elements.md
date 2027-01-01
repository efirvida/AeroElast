# 1. Shell elements

**Question.** Do the shell elements give the published answers for thin, curved, warped and distorted shells, for large rotations,
and for the stiffness that stress adds to a structure?

The blade is meshed with four-node MITC4+ quadrilaterals and a few three-node MITC3+ triangles. Low-order shell elements can
*lock*: they become far too stiff when the shell is thin or the mesh is distorted. The benchmarks here are the ones the shell
literature uses to expose that.

## Configuration

| | |
|---|---|
| Elements | MITC4+ and MITC3+; strain-smoothed MITC3+ and laminated variants where stated |
| Published benchmarks | 16 elements per side, regular and distorted; thickness from 1/40 to 1/10000 of the length |
| Material | isotropic, with the values of each paper; glass and carbon plies for the laminated strips |
| Boundary conditions | those of each paper, with symmetry where the paper uses it |
| Large deflection | total-Lagrangian Newton iterations for tip forces; incremental updated-Lagrangian steps for the end moment |
| Second code | CalculiX, eight-node S8R shells, geometrically nonlinear where stated |

## Published benchmarks

The main reference is the study of Ko et al. (2017), which tabulates the same elements on the same meshes. The comparison is
therefore with the *published element at the same mesh*, not only with the exact answer. This is stricter: a coarse mesh has an
error of its own, and a correct implementation has to reproduce that error too.

![Displacement of each benchmark, this code and published](figures/elements_published.png)

35 of the 37 comparisons are within the 5 % tolerance, and **two fail**: the hemisphere with a cut-out (34 % too stiff) and the hyperbolic
paraboloid (52 % too stiff), both at the smallest thickness, 1/2500 of the radius and 1/10000 of the length, and both on distorted meshes. The cause is known and is
[explained below](#why-the-quadrilateral-starts-so-stiff). The same shells pass on regular meshes, and at ten times the thickness on distorted
ones. Apart from these two, the largest difference is 2.73 %, on the Scordelis-Lo roof. The thin square plates agree to four digits on regular meshes, as they
should: on a flat, regular mesh there is only one way to build this element.

These failures were hidden until January 2027. The distorted meshes of the paper are defined by a drawing: straight lines that join graded points on opposite
edges, so that the lines are oblique. Our tests used a graded mesh of rectangles instead, which is much easier for the element. The meshes now follow the
drawings; the references and tolerances are the same as before.

### Coarse meshes on curved shells

One mesh cannot tell slow convergence from a wrong answer, so the two cylindrical benchmarks were run on five meshes.

![Refinement of the two cylindrical benchmarks](figures/elements_convergence.png)

All series converge to the reference. But the quadrilateral of this code gets there **more slowly than the published MITC4+ element**.
On the roof with 4 elements per side it is 26 % below the published value, and with 8 it is 10 % below; from 32 on, the difference
is under 1 %. It is also slower than the older MITC4 element.

The triangle follows the published MITC3+ within 0.7 % on every mesh but the coarsest of the pinched cylinder, where it is 2.6 % below. The loads, the supports and the
distorted meshes are therefore right, and the difference is in the quadrilateral.

<!-- table: elements_convergence -->

| Problem | Mesh | Elements per side | This code | Published | Difference, % |
|---|---:|---:|---:|---:|---:|
| Scordelis-Lo roof | regular | 4 | 0.7724 | 1.048 | -26.30 |
| Scordelis-Lo roof | regular | 8 | 0.9077 | 1.005 | -9.68 |
| Scordelis-Lo roof | regular | 16 | 0.9701 | 0.9973 | -2.73 |
| Scordelis-Lo roof | regular | 32 | 0.9888 | 0.9958 | -0.70 |
| Scordelis-Lo roof | regular | 64 | 0.9942 | 0.996 | -0.18 |
| Scordelis-Lo roof | distorted | 4 | 0.8334 | 1.04 | -19.87 |
| Scordelis-Lo roof | distorted | 8 | 0.9332 | 0.9973 | -6.43 |
| Scordelis-Lo roof | distorted | 16 | 0.977 | 0.9942 | -1.73 |
| Scordelis-Lo roof | distorted | 32 | 0.9905 | 0.9948 | -0.43 |
| Scordelis-Lo roof | distorted | 64 | 0.9945 | 0.9957 | -0.12 |
| Pinched cylinder | regular | 4 | 0.3314 | 0.3904 | -15.11 |
| Pinched cylinder | regular | 8 | 0.7143 | 0.7548 | -5.37 |
| Pinched cylinder | regular | 16 | 0.9182 | 0.9313 | -1.41 |
| Pinched cylinder | regular | 32 | 0.985 | 0.9878 | -0.28 |
| Pinched cylinder | regular | 64 | 1.0046 | 1.005 | -0.04 |
| Pinched cylinder | distorted | 4 | 0.345 | 0.3793 | -9.04 |
| Pinched cylinder | distorted | 8 | 0.7373 | 0.7535 | -2.15 |
| Pinched cylinder | distorted | 16 | 0.9281 | 0.9321 | -0.43 |
| Pinched cylinder | distorted | 32 | 0.9882 | 0.9886 | -0.04 |
| Pinched cylinder | distorted | 64 | 1.0058 | 1.005 | 0.08 |

<!-- end table -->

For a user this means: on a curved shell, judge the mesh by refinement and do not rely on the coarse-mesh accuracy that the paper
reports. Be most careful with shells that are very thin, curved in two directions and meshed with distorted quadrilaterals. The blade meshes of
[chapter 3](03-blade-structure.md) are far from that case: they agree with CalculiX within about 1 %.

#### Why the quadrilateral starts so stiff

The element combines two published ingredients. Its membrane strain field is that of Ko, Lee and Bathe (2017). Its drilling strain, which gives stiffness to the
rotation about the normal, is that of Ko, Bathe and Zhang ([2025](https://doi.org/10.1016/j.compstruc.2024.107622)). To find out which one is responsible, and whether our program
contains a mistake, we wrote both elements a second time in Python from the papers alone
([`tools/independent_shell_elements.py`](../../tools/independent_shell_elements.py)) and changed one ingredient at a time.

![This code, the published element and the independent elements](figures/elements_cause.png)

- **The program does what the equations say.** The independent element with the same two ingredients (crosses) falls on our results (blue) in all four problems, also where they are wrong.
- **The drilling strain is the cause.** Without it the independent element gives the published value of the cylinder, the hemisphere and the paraboloid within 1 % at 16 elements per side.
- **What matters is the normal about which the drilling rotation is measured.** The 2025 paper uses one normal for each element, at its centre, and so does our code. On a curved surface that normal is
  tilted against the normal of the surface at the nodes. A part of the bending rotation then counts as drilling and is charged with the membrane stiffness, which is larger than the
  bending stiffness by a factor of order (size / thickness)². This is why the error grows as the shell gets thinner and disappears as the elements get smaller. Measured about the normal
  that neighbouring elements share at each node (green), the same strain does no harm.

The roof keeps one more difference. On a regular mesh of rectangles the membrane field printed in 2017 is identical to that of the older MITC4 element. It cannot give 1.048 with four elements, the
published MITC4+ value; it gives 0.947, next to the published MITC4 value of 0.943. The revised field of the 2025 paper does give 1.049.

**Why the code keeps this element.** The remedy needs one normal per node shared by the elements around it. A blade has edges where three walls meet, and there such a normal does
not exist without extra rules. The revised membrane field is not a remedy either: we implemented it in a separate branch, and on flat distorted meshes it departs from the published element by up to 4 %, while the present one reproduces
the published element with the same ingredients, MITC4/D, within 0.06 %:

![Effect of the revised membrane field on curved and on flat distorted meshes](figures/elements_membrane_variant.png)

**What it does to the blade.** Very little. Reducing the drilling stiffness ten times on the 15 MW blade, with 20 elements along the chord, changes deflections by at most 0.21 %, twist by 0.30 % and the first eight frequencies by 0.10 %. The
revised membrane field changes them by at most 0.21 %, 0.02 % and 0.08 %.

**The triangle had a smaller error of the same kind**, and it is corrected. Its drilling penalty was proportional to the square of the thickness, so its size depended on the unit of length, and
it made the coarse cylinder 7 % too stiff. It is now 1 % of the in-plane shear stiffness of the wall. On the blade, where triangles cover 0.1 % of the surface, the correction changes the tip deflection and the frequencies
by less than 0.001 % and the twist by less than 0.001 degrees.

<details>
<summary>All 37 comparisons with Ko et al. (2017)</summary>

<!-- table: elements_published -->

| Problem | Case | This code | Published | Error, % | Tolerance, % | Result |
|---|---:|---:|---:|---:|---:|---|
| square plate | t/L = 0.01, clamped, regular | 0.9996 | 0.9984 | 0.12 | 5.0 | pass |
| square plate | t/L = 0.01, supported, regular | 1.0026 | 1.0000 | 0.26 | 5.0 | pass |
| square plate | t/L = 0.001, clamped, regular | 0.9980 | 0.9980 | 0 | 5.0 | pass |
| square plate | t/L = 0.001, supported, regular | 0.9998 | 0.9998 | 0 | 5.0 | pass |
| square plate | t/L = 0.0001, clamped, regular | 0.9979 | 0.9979 | 0 | 5.0 | pass |
| square plate | t/L = 0.0001, supported, regular | 0.9998 | 0.9998 | 0 | 5.0 | pass |
| square plate | t/L = 0.01, clamped, distorted | 1.0045 | 1.0020 | 0.25 | 5.0 | pass |
| square plate | t/L = 0.01, supported, distorted | 1.0068 | 1.0030 | 0.38 | 5.0 | pass |
| square plate | t/L = 0.001, clamped, distorted | 1.0028 | 1.0010 | 0.18 | 5.0 | pass |
| square plate | t/L = 0.001, supported, distorted | 1.0027 | 1.0030 | -0.03 | 5.0 | pass |
| square plate | t/L = 0.0001, clamped, distorted | 1.0028 | 1.0010 | 0.18 | 5.0 | pass |
| square plate | t/L = 0.0001, supported, distorted | 1.0026 | 1.0030 | -0.04 | 5.0 | pass |
| circular plate | t/L = 0.01, clamped | 0.9971 | 1.0010 | -0.39 | 5.0 | pass |
| circular plate | t/L = 0.001, clamped | 0.9967 | 0.9997 | -0.30 | 5.0 | pass |
| circular plate | t/L = 0.0001, clamped | 0.9967 | 0.9997 | -0.30 | 5.0 | pass |
| circular plate | t/L = 0.01, supported | 0.9975 | 0.9991 | -0.16 | 5.0 | pass |
| circular plate | t/L = 0.001, supported | 0.9974 | 0.9988 | -0.14 | 5.0 | pass |
| circular plate | t/L = 0.0001, supported | 0.9974 | 0.9988 | -0.14 | 5.0 | pass |
| pinched cylinder | regular | 0.9182 | 0.9313 | -1.41 | 5.0 | pass |
| pinched cylinder | distorted | 0.9281 | 0.9321 | -0.43 | 5.0 | pass |
| scordelis lo | regular | 0.9701 | 0.9973 | -2.73 | 5.0 | pass |
| scordelis lo | distorted | 0.9770 | 0.9942 | -1.73 | 5.0 | pass |
| twisted beam | t/L = 0.02667, in-plane | 0.9981 | 0.9971 | 0.10 | 1.0 | pass |
| twisted beam | t/L = 0.02667, out-of-plane | 0.9998 | 0.9973 | 0.25 | 1.0 | pass |
| twisted beam | t/L = 0.0002667, in-plane | 0.9972 | 0.9978 | -0.06 | 1.0 | pass |
| twisted beam | t/L = 0.0002667, out-of-plane | 0.9981 | 0.9982 | -0.01 | 1.0 | pass |
| hook | - | 0.9814 | 0.9782 | 0.33 | 3.0 | pass |
| hemisphere cutout | t/L = 0.004, regular | 0.9963 | 1.0030 | -0.67 | 5.0 | pass |
| hemisphere cutout | t/L = 0.004, distorted | 0.9836 | 0.9958 | -1.23 | 5.0 | pass |
| hemisphere cutout | t/L = 0.0004, regular | 0.9816 | 0.9834 | -0.18 | 5.0 | pass |
| hemisphere cutout | t/L = 0.0004, distorted | 0.6388 | 0.9736 | -34.39 | 5.0 | **fail** |
| full hemisphere | t/L = 0.004 | 0.9912 | 0.9960 | -0.48 | 5.0 | pass |
| full hemisphere | t/L = 0.0004 | 0.9772 | 0.9798 | -0.27 | 5.0 | pass |
| hyperbolic paraboloid | t/L = 0.001, regular | 0.9681 | 0.9762 | -0.83 | 5.0 | pass |
| hyperbolic paraboloid | t/L = 0.001, distorted | 0.9729 | 0.9904 | -1.77 | 5.0 | pass |
| hyperbolic paraboloid | t/L = 0.0001, regular | 0.9681 | 0.9777 | -0.98 | 5.0 | pass |
| hyperbolic paraboloid | t/L = 0.0001, distorted | 0.4806 | 0.9936 | -51.63 | 5.0 | **fail** |

<!-- end table -->

</details>

**The twisted beam.** This beam, twisted by 90 degrees, warps every element and is the hardest case for a flat four-node shell. All
four cases pass a tolerance of 1 %, the worst at 0.25 %. Earlier project notes list the two thin cases as failing by 8.5 % and
8.7 %. Those figures came from expected values copied from the wrong table of the paper. With the published values the errors are
0.06 % and 0.01 %, confirmed by a new run for this report.

## Beams tested in a laboratory

This is the only comparison with measurements in the report. Maes built and tested glass beams, 1.5 m long, whose fibres are laid at 20 degrees so that bending also twists them. Four of them are modelled here from the printed dimensions and the
measured properties of the plies. The table gives the compliance of the section, the inverse of its stiffness. The acceptance limit, fixed before the runs, is 5 % against thin-walled beam theory and against the solid model of
the thesis. For the tests no limit was set.

<!-- table: tested_beams -->

| Beam | Compliance | Shell, 1e-6 / (N m2) | From theory, % | From the solid model, % | Test, average | Test, range | From the test average, % |
|---|---:|---:|---:|---:|---:|---:|---:|
| D1, box | bending | 322.8 | -0.1 | +0.6 | 317.2 | 308.0 to 331.6 | +1.8 |
| D1, box | torsion | 490.4 | -2.4 | -1.7 | 499.3 | 482.9 to 515.8 | -1.8 |
| D1, box | bend-twist | 92.1 | -0.3 | +1.4 | 92.9 | 86.1 to 98.6 | -0.9 |
| D2, ellipse | bending | 446.7 | -0.2 | -0.5 | 409.1 | 403.7 to 418.5 | +9.2 |
| D2, ellipse | torsion | 643.9 | -0.4 | -0.9 | 632.8 | 593.4 to 677.8 | +1.7 |
| D2, ellipse | bend-twist | 207.1 | -0.3 | +1.5 | 218.2 | 201.2 to 232.5 | -5.1 |
| D3, box with a central web | bending | 309.3 | -0.2 | -2.1 | 291.6 | 258.3 to 313.4 | +6.1 |
| D3, box with a central web | torsion | 451.2 | -0.9 | -0.8 | 468.5 | 459.8 to 477.2 | -3.7 |
| D3, box with a central web | bend-twist | 95.2 | -0.4 | -1.2 | 103.3 | 99.4 to 110.2 | -7.8 |
| D5, airfoil-like | bending | 576.1 | -0.3 | +0.9 | 515.2 | 345.0 to 626.6 | +11.8 |
| D5, airfoil-like | torsion | 762.1 | -1.0 | +0.4 | 876.9 | 870.8 to 881.6 | -13.1 |
| D5, airfoil-like | bend-twist | 204.0 | -0.4 | +2.0 | 235.5 | 194.4 to 296.9 | -13.4 |

<!-- end table -->

- **Against theory and the solid model** every value is within 5 %. Halving the elements from 2.5 mm to 1.25 mm changes the torsion values by less than 0.3 %.
- **Against the tests** the torsion of the first three beams is within 4 %. Bending and bend-twist are up to 9 % away in these three, and the solid model is off by as much. For the ellipse the author suspects that the built shape
  differs from the drawing.
- **The airfoil-like beam** is 13 % more flexible in torsion in the test than in our shell, and than in every model of the thesis. The author explains that its section warps, so that the twist measured at one point of the surface is not that of
  the section. Its bending values differ widely between load positions.

These are small beams of constant section. They support the element, the laminate and the coupling between bending and twist. They say nothing about a blade with thin panels, webs of sandwich and a tapered shape.

## All element tests

<!-- table: elements_summary -->

| Benchmark | Reference | Comparisons | Worst error, % | Its tolerance, % | Closest approach to a tolerance, % of it | Result |
|---|---|---:|---:|---:|---:|---|
| Square plate, clamped and supported | Ko et al. 2017 | 12 | 0.38 | 5.0 | 8 | pass |
| Circular plate, clamped and supported | Ko et al. 2017 | 6 | 0.39 | 5.0 | 8 | pass |
| Pinched cylinder | Ko et al. 2017; MacNeal and Harder 1985 | 3 | 1.50 | 5.0 | 30 | pass |
| Scordelis-Lo roof | Ko et al. 2017 | 6 | 2.73 | 5.0 | 55 | pass |
| Scordelis-Lo roof, smoothed triangle | Lee and Lee 2019 | 3 | 3.86 | 5.0 | 77 | pass |
| Twisted beam, thick and thin | Ko et al. 2017; Simo et al. 1989 | 6 | 0.25 | 1.0 | 25 | pass |
| Hook | Ko et al. 2017 | 1 | 0.33 | 3.0 | 11 | pass |
| Hemisphere, with and without cut-out | Ko et al. 2017 | 6 | 34.39 | 5.0 | 688 | **fail** |
| Hyperbolic paraboloid | Ko et al. 2017 | 4 | 51.63 | 5.0 | 1033 | **fail** |
| Cantilever strips, static | beam theory | 20 | 3.70 | 5.0 | 74 | pass |
| Cantilever strips, first frequency | beam theory | 4 | 4.34 | 5.0 | 87 | pass |
| Laminated strips | classical lamination theory; CalculiX | 26 | 3.85 | 5.0 | 84 | pass |
| D-shaped tube, bending and torsion | beam theory; Bredt-Batho | 2 | 0.91 | 2.0 | 45 | pass |
| Large rotation, end moment (up to 270 deg) | exact elastica | 14 | 3.90 | 5.0 | 78 | pass |
| Large deflection, tip force | exact elastica | 10 | 3.42 | 5.0 | 71 | pass |
| Large deflection, strip and twisted beam | CalculiX, nonlinear | 15 | 0.81 | 1.5 | 54 | pass |
| Plate buckling | Kirchhoff and first-order shear closed forms | 9 | 0.12 | 1.0 | 15 | pass |
| Stress of a rotating strip | equilibrium | 4 | 0.01 | 0.0104 | 100 | pass |
| Mass matrix | exact integrals | 8 | < 0.0001 | 1e-10 | 0 | pass |

<!-- end table -->

![Every element comparison, as a fraction of its tolerance](figures/elements_errors.png)

Two rows need a comment.

- *First frequency of a strip*: the 4.34 % is the coarsest mesh of a refinement series, which falls to 2.1 % and then 1.1 %.
- *Stress of a rotating strip*: its tolerance is the discretisation error predicted for 40 elements, about 0.01 %. The result
  matches that prediction, so it sits at the limit by design.

## Large rotations

A strip bent by an end moment rolls into a circle, and the exact shape is known at every load. The strip is 10 long, 1 wide and 0.1
thick.

![Error of the tip displacement while the strip rolls up](figures/large_rotation.png)

The error is shown as a distance, because a relative error grows by itself where the exact displacement approaches zero. The
quadrilateral has 3.9 % on the transverse displacement at 270 degrees, close to the tolerance and far above its other values. As a
distance it is 0.8 % of the length, and at 360 degrees the same error appears in the axial direction as 1.0 %. It is one error in the
angle of the tip that grows steadily with rotation.

The triangle does not have that error. What remains is the error of replacing an arc by ten straight segments, which can be calculated:
0.10, 0.41 and 0.93 % on the transverse displacement at 90, 180 and 270 degrees, against 0.10, 0.41 and 0.91 % obtained. At the full
circle the ten segments close into a polygon and the error vanishes.

At the full circle the exact transverse displacement is zero, so a relative error has no meaning and the error is given as a length.

<!-- table: full_circle -->

| Element | Run | Quantity | Error | Unit | Tolerance | Result |
|---|---:|---:|---:|---:|---:|---|
| MITC3+ | load path | axial displacement | 0.0038 | % | 5.0 | pass |
| MITC3+ | load path | transverse displacement | 5.4e-08 | m | 0.5 | pass |
| MITC3+ | ten elements | axial displacement | 0.0038 | % | 5.0 | pass |
| MITC3+ | ten elements | transverse displacement | 5.4e-08 | m | 0.5 | pass |
| MITC4+ | load path | axial displacement | 0.99 | % | 5.0 | pass |
| MITC4+ | load path | transverse displacement | 0.0029 | m | 0.5 | pass |
| MITC4+ | ten elements | axial displacement | 0.59 | % | 5.0 | pass |
| MITC4+ | ten elements | transverse displacement | 0.001 | m | 0.5 | pass |

<!-- end table -->

A rigid rotation of up to 90 degrees about any axis, on a flat or a curved patch, produces no internal force beyond round-off, for both
elements. An earlier version of the triangle failed this test; see the changelog.

No large-rotation case exceeds 5 %.

For a strip under a dead tip force, the worst error is 3.42 %. An earlier version of this test failed at 5.29 %, on a mesh of only
eight elements along the span and with a solution scheme that is no longer the default. The remaining 3.42 % is mostly the
reference: a wide strip is stiffer than the beam the closed form describes, and CalculiX shows the same gap. On a narrow strip,
where that effect vanishes, the error is at most 0.71 %.

## Conclusion and limits

Every series converges to the right answer, and every test passes except two published comparisons on very thin, doubly curved shells with distorted meshes. The cause of both is the
drilling strain of the quadrilateral, which also makes coarse curved meshes too stiff. It changes the blade by 0.3 % at most.

- Two of the published comparisons, the hyperbolic paraboloid at thickness 1/10000, rest on the paper alone. CalculiX did not
  converge well enough at that thickness to confirm the reference.
- For a pure end moment the updated-Lagrangian steps are accurate. Under dead tip forces the same scheme drifts from equilibrium,
  which is why the Newton scheme is the default there.

## Reproduce

```bash
python -m pytest tests/validation/benchmarks/test_ko2017_performance.py -s          # published benchmarks; two fail
python tools/independent_shell_elements.py                                          # the elements written from the papers
python -m pytest tests/validation/benchmarks/test_large_rotation_benchmarks.py -s   # MITC4+ roll-up
python -m pytest tests/validation/benchmarks/test_mitc3_benchmarks.py -s            # MITC3+ roll-up
python -m pytest tests/validation/benchmarks/test_maes_beams.py -s                 # tested glass beams
python -m pytest tests/validation/element -s                                        # laminates, mass, buckling, prestress
```

The file and test name of every comparison are in [`data/elements_all.csv`](data/elements_all.csv).

## References

- Y. Ko, Y. Lee, P.-S. Lee, K.-J. Bathe, *Performance of the MITC3+ and MITC4+ shell elements in widely-used benchmark problems*,
  Computers and Structures 193, 187-206, 2017. [doi:10.1016/j.compstruc.2017.08.003](https://doi.org/10.1016/j.compstruc.2017.08.003)
- Y. Ko, P.-S. Lee, K.-J. Bathe, *A new MITC4+ shell element*, Computers and Structures 182, 404-418, 2017.
  [doi:10.1016/j.compstruc.2016.11.004](https://doi.org/10.1016/j.compstruc.2016.11.004)
- Y. Lee, P.-S. Lee, K.-J. Bathe, *The MITC3+ shell element and its performance*, Computers and Structures 138, 12-23, 2014.
  [doi:10.1016/j.compstruc.2014.02.005](https://doi.org/10.1016/j.compstruc.2014.02.005)
- C. Lee, P.-S. Lee, *The strain-smoothed MITC3+ shell finite element*, Computers and Structures 223, 106096, 2019.
  [doi:10.1016/j.compstruc.2019.07.005](https://doi.org/10.1016/j.compstruc.2019.07.005)
- J. C. Simo, D. D. Fox, M. S. Rifai, *On a stress resultant geometrically exact shell model. Part II*, Computer Methods in Applied
  Mechanics and Engineering 73, 53-92, 1989. [doi:10.1016/0045-7825(89)90098-4](https://doi.org/10.1016/0045-7825%2889%2990098-4)
- J. C. Simo, L. Vu-Quoc, Computer Methods in Applied Mechanics and Engineering 58, 79-116, 1986 (roll-up of a cantilever).
- K. E. Bisshopp, D. C. Drucker, *Large deflection of cantilever beams*, Quarterly of Applied Mathematics 3, 272-275, 1945.
- R. H. MacNeal, R. L. Harder, *A proposed standard set of problems to test finite element accuracy*, Finite Elements in Analysis
  and Design 1, 3-20, 1985.
- V. K. Maes, *On the sensitivity and validation of bending, twisting, and bend-twist coupling behaviour of wind turbine blade cross-sections*, PhD thesis, University of Bristol, 2021.
