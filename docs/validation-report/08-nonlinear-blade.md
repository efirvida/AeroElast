# 8. The blade at large deflection

**Question.** The coupled solver treats the blade as linear. What does the same shell model give when the equilibrium is written on the
deformed blade, under the mean load of the rated point?

**Answer in short.** We do not know: **the calculation did not reach that load.** A small, thin panel near the trailing edge, 95 m from the root,
snaps first. With the centrifugal load alone it does so at 86 % of that load. With the centrifugal and the aerodynamic load growing together it does so at only
4.9 % of both. We did not find a state beyond the snap on either path. The two errors of the linear blade
described in [chapter 6](06-coupled-rotor.md#why-our-blade-twists-less) were therefore not measured by the runs described here.

This chapter is short, and has no pass or fail. It is here because a calculation that stops is a result too, and because it shows where the linear
model of this blade is weakest.

> **Warning: the numbers of this chapter are being replaced.** After these runs we found an error in the triangular element of the nonlinear formulation used here: it produced a false force when it
> rotated. The mesh has about 160 triangles among 39,648 elements. On a simplified blade with the same mesh, that was enough to make the loss of tip deflection by nonlinearity 22 % larger than in CalculiX;
> with the corrected element the difference is 5 %. We do not know how much it moved the loads of 86 % and 4.9 % given below. The linear and the coupled runs of the other chapters do not use this formulation.
> A new calculation, with a method free of this error, passes the buckling of the panels and reaches the full load on the mesh N20 and 75 % of it on N30. Its first results are in
> [chapter 6](06-coupled-rotor.md#why-our-blade-twists-less); this chapter will be rewritten around it.

## Why it matters

Chapters 6 and 7 trace the errors of the coupled rotor to two limits of a linear shell. It leaves out the twist that comes from bending the blade far out
of its plane, and it bends the thin trailing panel by many times its thickness, where linear theory no longer holds. The size of the first was measured with a *beam* model. For the second, a
separate nonlinear calculation of the outer blade reached 20 % of the load ([chapter 6](06-coupled-rotor.md#two-ways-to-read-the-twist)). A calculation of the whole blade at full load would have measured both.

## Configuration

| | |
|---|---|
| Blade | IEA 15 MW, clamped at the root, precone -4 deg |
| Mesh | N20, 38,485 nodes, the mesh of chapter 6; no second mesh |
| Formulation | total Lagrangian, large rotations; checked in [chapter 1](01-elements.md) |
| Centrifugal load | at 7.56 rpm, following the deflection |
| Aerodynamic load | mean load of the coupled run of chapter 6, with fixed direction |
| First path | centrifugal load from zero to its full value, then the aerodynamic load |
| Second path | both loads growing together from zero to their full values |
| Accepted state | force imbalance below one millionth of the applied load |

Both paths end at the same problem, the blade under its full loads. Each path was fixed before its first run, together with the comparisons to be made at full
load: twist, panel deflection, tip deflection and axial displacement against the linear shell and BeamDyn, and the change of twist under a small change of load. **None of them could be made.**

A path is a route for the calculation, not a condition of the turbine. The first one was expected to stiffen the blade before the aerodynamic load arrives. The second was tried
after the first had failed. A rotor at 7.56 rpm carries its whole centrifugal load, so "4.9 % of both loads" does not describe a turbine in light wind.

## First path: the centrifugal load

<!-- table: nonlinear_path -->

| Centrifugal load, % of its value at 7.56 rpm | Motion of the panel, mm | Speed since the previous state, mm per % of load | Smallest stiffness, % of the unloaded blade |
|---|---:|---:|---:|
| 25.00 | 0.78 | - | 3.08 |
| 50.00 | 2.09 | 0.05 | 0.748 |
| 65.00 | 3.16 | 0.07 | 0.43 |
| 80.00 | 4.71 | 0.10 | 0.276 |
| 85.00 | 5.74 | 0.21 | 0.125 |
| 85.62 | 5.99 | 0.40 | 0.0842 |
| 85.94 | 6.17 | 0.58 | 0.0559 |
| 86.09 | 6.31 | 0.88 | 0.0351 |

<!-- end table -->

The second column is the motion of the skin at one point of the panel, 94.85 m from the root, relative to the skin half a metre to a metre away. The skin is 2 to 3 mm thick
there and has no sandwich core. The last column is explained [below](#two-signs-of-a-snap).

![Motion and stiffness of the trailing panel along the converged states](figures/nonlinear_panel.png)

Up to 80 % of the load the panel moves steadily, at a slowly growing speed. From there the panel moves faster and faster, while the rest of the blade behaves normally: the tip moves 0.94 m, nearly in
proportion to the load. This is how a shallow curved panel behaves shortly before it snaps through, like the lid of a jar.

### Two signs of a snap

Near such a *limit point* theory predicts two things. The deflection follows a square root of the distance to the limit load, so its speed grows without bound. And
one deformation pattern of the structure loses its stiffness, whose square falls to zero along a straight line.

We looked at both. The stiffness is that of the softest deformation pattern, divided by the stiffness of the unloaded blade against the same pattern.

**Only the approach to zero has a meaning here, not the percentage itself.** The value is already 3 % at a quarter of the load, and that is not a loss of 97 % of the stiffness.
A thin skin bends easily, but only in directions that do not stretch it, and these directions turn with the blade. The same pattern would stretch the unloaded skin, so the
comparison makes it look soft. Zero is different: there the structure offers no resistance, whatever it is compared with.

<!-- table: nonlinear_limit -->

| Estimated from | Limit load, % of the centrifugal load |
|---|---:|
| speed of the panel at 94.85 m from the root | 86.20 |
| speed of the panel at 95.03 m from the root | 86.20 |
| speed of the panel at 94.21 m from the root | 86.24 |
| stiffness of the softest pattern at the panel | 86.20 |

<!-- end table -->

The estimates come from different quantities, and they agree within 0.04 % of the load. They are extrapolations from the last three states for the speed and the last two for the stiffness.

Near the limit the softest pattern is the panel itself: its largest motion is at 94.85 m from the root, and 61 % of the motion (as a sum of squares) lies within one metre of that point. The load
also pushes along this pattern, which is what distinguishes a snap from buckling. Up to 80 % of the load a different place is the softest, 102.8 m from the root. It keeps its
stiffness near the limit.

### Beyond the snap

Above the limit load there is no equilibrium close to the last one, and an ordinary load step cannot converge. We searched for a more distant state in two ways:
by minimising the energy, at four loads between 86.6 % and 90 %, and by letting the blade move as if in a very viscous fluid until it rests, at 86.6 %, for about six hours on 8 cores. The first
diverged. In the second the imbalance stopped falling at a little more than one ten-thousandth of the load,
a hundred times above our limit. **This does not show that there is no such state**, only that we did not find it with this effort.

## Second path: both loads together

<!-- table: nonlinear_path_together -->

| Both loads, % of their rated values | Motion of the panel, mm | Speed since the previous state, mm per % of load | Tip deflection per % of load, m | Smallest stiffness of the blade, % of the unloaded blade | Stiffness at the panel, same unit |
|---|---:|---:|---:|---:|---:|
| 2.00 | 1.06 | - | 0.1550 | 0.871 | - |
| 3.50 | 2.66 | 1.07 | 0.1548 | - | - |
| 4.25 | 3.83 | 1.56 | 0.1547 | - | - |
| 4.62 | 4.72 | 2.37 | 0.1547 | 0.115 | - |
| 4.81 | 5.49 | 4.13 | 0.1547 | 0.105 | 0.128 |
| 4.86 | 5.86 | 7.97 | 0.1546 | 0.0684 | 0.0684 |
| 4.87 | 6.02 | 13.68 | 0.1546 | 0.044 | 0.044 |

<!-- end table -->

![Panel, blade tip and stiffness with both loads growing together](figures/nonlinear_together.png)

The same panel runs away, and much earlier. The rest of the blade does not notice: the tip deflection stays proportional to the load within 0.3 % (middle). The speed of the panel, in contrast,
grows thirteenfold over the same range (table).

<!-- table: nonlinear_limit_together -->

| Estimated from | Limit load, % of both rated loads |
|---|---:|
| speed of the panel at 94.85 m from the root | 4.88 |
| speed of the panel at 95.03 m from the root | 4.88 |
| speed of the panel at 94.21 m from the root | 4.88 |
| stiffness of the softest pattern at the panel | 4.88 |

<!-- end table -->

The stiffness tells the same story, with one complication: two places compete. At 4.6 % and 4.8 % of the loads the softest pattern sits 104 m from the root. The pattern of the panel at 95 m is
stiffer at 4.8 %, but it falls faster, and at 4.86 % it is the softest of all. Its square, followed on its own, reaches zero at 4.88 %, the same load as the
speed of the panel gives (right). The last state was a test: from the two before it we expected 0.042 % there,
and the calculation gave 0.044 %, at the same place.

**The aerodynamic load is what drives the panel here.** At 4.9 % of the loads, the centrifugal part alone would be far from its own limit of 86 %. This agrees with chapter 6, where the
aerodynamic load bends this part of the skin far beyond the range of linear theory.

Beyond the limit we searched once more by letting the blade creep towards rest, at 5 % of both loads, for about seven hours on 8 cores. The imbalance fell to
six hundred-thousandths of the load, sixty times above our limit, and then grew again.

## Could it be a mistake?

- **Tangent stiffness.** It agrees with numerical differentiation of the internal forces within 4 parts in 10^9 in a random direction, and is symmetric to round-off. An error there would
  slow the iterations down, but could not move the converged states, nor the limit found from the motion of the panel.
- **Mesh defect.** Earlier attempts stopped at the same place on a mesh with a strip of elements only 1 mm wide. That strip has been removed and the panel still snaps.
- **Mesh size.** Not excluded, on either path. The elements of the panel are about 0.1 m wide, few for a pattern this small, and [chapter 1](01-elements.md) shows that our quadrilateral is
  too stiff on coarse curved meshes. **The values of 86 % and 4.9 % belong to this mesh. We have not shown that they are converged.**
- **Material and thickness.** They follow the blade file. The panel really has no core there.
- **Distribution of the aerodynamic load around the section.** A BEM gives one force and one moment per section, not a pressure on the skin. The code spreads them over the skin nodes so that force and moment are right,
  and that distribution is not the pressure of a real airfoil. For the blade as a whole this hardly matters. For the bending of one thin panel it does, so **the value of 4.9 % also depends on it.**

## Conclusion

**Supported.** On this mesh the thin trailing panel 95 m from the root is the first part of the blade to lose its stiffness: at 86 % of the centrifugal load when it acts alone, and at 4.9 %
of both loads when they grow together. The event is local; the deflection of the blade as a whole stays regular up to it. Linear theory
cannot describe this panel, in agreement with what chapter 6 found by another way.

**Not supported.**

- *Any number for the nonlinear blade at the rated point.* The missing twist of 0.21 deg at 0.6 R and 0.36 deg at 0.8 R is still a result of the beam model, and the
  deflection of the panel at full load is not known.
- *That such a panel would snap on a built blade in operation, or at 5 % of its load.* The mesh was not refined, the load is not a real surface pressure, its direction was fixed, the partial loads of the second path do not occur on a
  rotor, the blade is a design on paper, and we have no second code or test to compare the snap with.
- *That the jump is as sharp on a blade with a glued trailing edge.* In [published tests](09-other-studies.md) trailing edges deform in waves from low load, but models made only of shells exaggerate them, and ours has no adhesive.
- *Anything new about chapter 7.* The cause given there for the errors in wind shear rests on a beam computed with and without geometric nonlinearity, not on this calculation.

**What this means for you:**

- The coupled solver is linear and does not notice any of this. It gives a result where the nonlinear model finds a panel at the end of its stability.
- Do not use skin deflections, or the section twist read from the whole skin, near the trailing edge outboard of about 0.7 R.
- If you run your own nonlinear static analysis of a blade with thin panels, expect it to stop at a local snap. That says little about the strength of the blade as
  a whole.

A next attempt would need a method that can follow a path through a limit point (arc length), and a realistic pressure on the skin. Neither has been done.

## Reproduce

The states of this chapter come from a research script that is not part of the user interface, and need the output of the run of chapter 6:

```bash
python tools/nlblade_march.py --tag n20 --work <folder>             # first path; restartable, many hours
python tools/nlblade_march.py --tag n20 --work <folder> --together  # second path
python docs/validation-report/extract_data.py --from-nonlinear-states
```

The conditions fixed before the run, and the check of the tangent, are in [`logs/nl_blade`](../../logs/nl_blade/). The data are in [`data/`](data/) (files `nonlinear_*.csv`).

## References

- M. A. Crisfield, *A fast incremental/iterative solution procedure that handles "snap-through"*, Computers & Structures 13(1-3), 55-62, 1981.
  [doi:10.1016/0045-7949(81)90108-5](https://doi.org/10.1016/0045-7949(81)90108-5)
- E. Riks, *An incremental approach to the solution of snapping and buckling problems*, International Journal of Solids and Structures 15(7), 529-551, 1979.
  [doi:10.1016/0020-7683(79)90081-7](https://doi.org/10.1016/0020-7683(79)90081-7)
