# 8. The blade at large deflection

**Question.** The coupled solver treats the blade as linear. What does the same shell model give when the equilibrium is written on the
deformed blade, under the mean load of the rated point?

**Answer in short.** We do not know: **the calculation did not reach that load.** A small, thin panel near the trailing edge, 95 m from the root,
snaps at 86 % of the centrifugal load, before any aerodynamic load is applied. We did not find the state beyond the snap. The two errors of the linear blade
described in [chapter 6](06-coupled-rotor.md#why-the-agreement-is-partly-luck) therefore remain without a measurement on the shell itself.

This chapter is short, and has no pass or fail. It is here because a calculation that stops is a result too, and because it shows where the linear
model of this blade is weakest.

## Why it matters

Chapters 6 and 7 trace the errors of the coupled rotor to two limits of a linear shell. It leaves out the twist that comes from bending the blade far out
of its plane, and it lets the thin trailing panel bend much too far. The size of the first was measured with a *beam* model, and that of the second comes from a
simple estimate. A nonlinear calculation with the shell would have measured both.

## Configuration

| | |
|---|---|
| Blade | IEA 15 MW, clamped at the root, precone -4 deg |
| Mesh | N20, 38,485 nodes, the mesh of chapter 6; no second mesh |
| Formulation | total Lagrangian, large rotations; checked in [chapter 1](01-elements.md) |
| Load, first part | centrifugal force at 7.56 rpm, from zero to its full value, following the deflection |
| Load, second part | mean aerodynamic load of the coupled run of chapter 6, with fixed direction |
| Accepted state | force imbalance below one millionth of the applied load |

The order of the loads, first centrifugal and then aerodynamic, was fixed before the first run, together with five comparisons with the linear shell and with
BeamDyn. They concern twist, panel deflection, tip deflection and axial displacement at full load. **None of them could be made.**

The centrifugal load was put first because it was expected to stiffen the blade and make the second part easier. It is a path for the calculation, not a
condition of the turbine: a rotor at this speed always carries both loads.

## What happened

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
| smallest stiffness of the blade | 86.20 |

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

## Could it be a mistake?

- **Tangent stiffness.** It agrees with numerical differentiation of the internal forces within 4 parts in 10^9 in a random direction, and is symmetric to round-off. An error there would
  slow the iterations down, but could not move the converged states, nor the limit found from the motion of the panel.
- **Mesh defect.** Earlier attempts stopped at the same place on a mesh with a strip of elements only 1 mm wide. That strip has been removed and the panel still snaps.
- **Mesh size.** Not excluded. The elements of the panel are about 0.1 m wide, few for a pattern this small, and [chapter 1](01-elements.md) shows that our quadrilateral is
  too stiff on coarse curved meshes. **The value of 86 % belongs to this mesh. We have not shown that it is converged.**
- **Material and thickness.** They follow the blade file. The panel really has no core there.

## Conclusion

**Supported.** On this mesh, under centrifugal load alone, the thin trailing panel 95 m from the root loses its stiffness at 86 % of the load at 7.56 rpm. Linear theory
cannot describe this panel, in agreement with what chapter 6 found by another way.

**Not supported.**

- *Any number for the nonlinear blade at the rated point.* The missing twist of 0.21 deg at 0.6 R and 0.36 deg at 0.8 R is still a result of the beam model, and the 12 to 18 mm of
  panel deflection still an estimate.
- *That the panel of the real blade snaps in operation.* The aerodynamic load was absent, the mesh was not refined, and the reference blade is a design on paper.

**What this means for you:**

- The coupled solver is linear and does not notice any of this. It gives a result where the nonlinear model finds a panel at the end of its stability.
- Do not use skin deflections, or the section twist read from the whole skin, near the trailing edge outboard of about 0.7 R.
- If you run your own nonlinear static analysis of a blade with thin panels, expect it to stop at a local snap. That says little about the strength of the blade as
  a whole.

A next attempt could apply both loads together, which is closer to the running rotor, or use a method that can follow a path through a limit point (arc length). Neither has been
done.

## Reproduce

The states of this chapter come from a research script that is not part of the user interface, and need the output of the run of chapter 6:

```bash
python tools/nlblade_march.py --tag n20 --work <folder>            # restartable; many hours
python docs/validation-report/extract_data.py --from-nonlinear-states
```

The conditions fixed before the run, and the check of the tangent, are in [`logs/nl_blade`](../../logs/nl_blade/). The data are in [`data/`](data/) (files `nonlinear_*.csv`).

## References

- M. A. Crisfield, *A fast incremental/iterative solution procedure that handles "snap-through"*, Computers & Structures 13(1-3), 55-62, 1981.
  [doi:10.1016/0045-7949(81)90108-5](https://doi.org/10.1016/0045-7949(81)90108-5)
- E. Riks, *An incremental approach to the solution of snapping and buckling problems*, International Journal of Solids and Structures 15(7), 529-551, 1979.
  [doi:10.1016/0020-7683(79)90081-7](https://doi.org/10.1016/0020-7683(79)90081-7)
