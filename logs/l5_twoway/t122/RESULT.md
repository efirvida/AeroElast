# L5 T122 RESULT (2026-12-24): why the outboard twist does not converge with the mesh

Static, linear, clamped root, T119's strip loads. Meshes N20_S20 and N30_S30 (T119's `base` build: web taper not floored, no tip cap; the coupled runs have a 1 mm floor and a cap). K = aero load; K_eff = K + K_G + K_SP, aero + centrifugal load. Twist = increment from eta 0.25. `mb` = `min_band_elements`.
Pre-set `README.md` (cb705ae2..., 15:27:23, before any number). Addenda 1 - 3 came after data had been seen; what each had seen is written in it. **The flat-cut evidence is post hoc.** Worker result, not independently verified.

## 1. Conclusion

**At 0.8 R the non-convergence is a real numerical defect, but not of the structure. It is in two steps around the solve:**

1. **The twist read (largest part).** The production read uses the ring of mesh nodes nearest the strip. At z 92.4 - 93.7 m, right at 0.8 R, the mesh rows are crooked: on N20_S20 the ring at z 93.15 m wanders 0.32 m along the span and its perimeter is 8.5 % too long.
2. **The load pattern (smaller part between N20 and N30; all of the `mb` effect at 0.6 R).** The projector gives every node equal weight, so where the mesh has more nodes, more load goes on the skin. The strip force and moment stay the same; the pattern on the skin follows the mesh.

N30_S30 minus N20_S20 at 0.8 R, `mb` 2 [deg]:

| read / load | K | K_eff |
|---|---|---|
| production ring, production load | +0.134 | +0.122 |
| production ring, load per unit area | +0.105 | +0.102 |
| flat section cut, production load | +0.039 | +0.024 |
| **flat section cut, load per unit area** | **-0.003** | **-0.009** |

With both removed, the six meshes (N20 / N30 with `mb` 2, 3, 4) give -1.959 ... -1.965 deg (K) and -1.990 ... -2.007 deg (K_eff) at 0.8 R. The production form gives -1.910 ... -2.193 and -1.934 ... -2.197.

**At 0.95 R there is a second, local cause.** The read lies between z 109.8 and 112.2 m, and the webs end at 112.24 m. The 3 mm skin just beyond has lost its support and is near buckling under the centrifugal pre-stress. Under K the clean values agree to 0.023 deg; under K_eff N20 and N30 still differ by 0.07 deg.

**How sure.** 0.8 R: high for the static problem (controlled change of each step; the flat cut also holds on T119's five other meshes). 0.95 R: medium (the modes and their size are measured; that they cause the N15 - N40 drift was not tested, no eigen run on N15 or N40). Coupled runs: inferred. Their N20 -> N30 change at 0.8 R (0.117 deg, L253) has the same size.

## 2. Check 1, rotations: real bending of thin panels, not drilling

| | N20_S20 K | N20_S20 K_eff | N30_S30 K | N30_S30 K_eff |
|---|---|---|---|---|
| nodes above 0.5 rad | 1 346 (3.5 %) | 1 786 (4.6 %) | 2 635 (3.1 %) | 3 633 (4.3 %) |
| of which drilling | 0 | 0 | 0 | 0 |
| of which web nodes at the free end | 3 | 4 | 8 | 14 |
| largest TE panel deflection against the box, z 93 - 112 m strips | 299 mm | 447 mm | 304 mm | 472 mm |
| same, in local thicknesses | 35 - 96 | 41 - 208 | 32 - 94 | 39 - 155 |

* **Where:** all outboard of z 92 m; about 80 - 86 % in the trailing panel, the rest in the skin beyond the webs. Skin 2 - 3.5 mm thick, unsupported over about half the chord. Element shape is ordinary (median aspect 1.1 - 1.2).
* **Coupled to the displacement:** in the trailing panel the slope of the translations matches the nodal rotation (regression 0.94 - 0.97, median mismatch 3 - 6 %). K_eff adds nodes and size, not a new kind.
* **Exception:** the web nodes at the free end, z 112.1 - 112.24 m, web 0.32 - 0.48 mm thick. They hold the maxima that do not settle (7.3 and 32.3 rad, K_eff) and are decoupled from the translations. By the pre-set word this makes N30_S30 K_eff "PARTLY" as a whole.
* **Meaning:** a plate is linear up to about one thickness. At 30 - 200 thicknesses the panel deflection is a linear extrapolation: a real panel would stiffen by stretching. This is a limit of the linear shell, not a mesh error, and the panel deflection itself changes little from N20 to N30 (K: 5 % or less on most strips, 7 - 9 % at z 93.1 and 112.2 m).

## 3. Check 2, local instability: present, but not the cause at 0.8 R

`K_eff x = mu K x`; mu = stiffness left in that shape. K_G is built from the **centrifugal static state only** (`assemble_geometric_stiffness`: `K u = f_cf`, membrane stress from `u`). The aero load, which also stresses the panels, is not in it. In the trailing panel that state is tension plus shear, so one principal stress is compressive (z 92 - 96 m, medians -0.3 / +0.9 MPa on N20_S20).

| mode | mu N20 -> N30 | buckling factor | share of the ring twist (K_eff) N20 / N30 |
|---|---|---|---|
| web free end, z 112.2 m, web 0.3 - 0.5 mm | -0.25 -> -0.96, and a second at 0.013 | 0.80 -> 0.51 | below 0.003 deg |
| skin just beyond the webs, z 112.5 - 113.1 m (two modes) | 0.242, 0.263 -> 0.202, 0.221 | 1.32, 1.36 -> 1.25, 1.28 | **-0.335 / -0.321 deg at 0.95 R** |
| trailing panel, z 95.3 m (foam core ends) | 0.348 -> 0.325 | 1.54 -> 1.48 | -0.046 / -0.047 deg at 0.8 R |

* **K_eff is INDEFINITE on both meshes** (one negative pivot each; K has none). Only the unfloored web tip does it. It barely touches the ring twist, but T119's K_eff solves were made with such an operator. Prior evidence: the 1 mm floor of the production meshes removes the negative at N20 and N30 (`l5-two-way.md`, T16 floor sweep) and changes T119's ring twist at 0.95 R by at most 0.004 deg.
* **0.8 R: NOT THE CAUSE.** Removing every mode below mu 0.5 leaves the difference at 0.124 deg (0.122 before), and K alone has it too (0.134).
* **0.95 R: an amplifier.** These modes add more negative twist than the whole change from K to K_eff there (-0.23 / -0.27 deg), and mu falls with refinement. Between these two meshes the production difference is only 0.017 deg, so there is little to explain with this pair.

## 4. Check 3, more elements across the bands: does not help

* The gate accepts all four new meshes (40 166 / 44 451 nodes at N20, 86 495 / 90 183 at N30, `mb` 3 / 4).
* N30_S30 minus N20_S20 at 0.8 R, `mb` 2 / 3 / 4: +0.134 / +0.131 / +0.139 deg (K), +0.122 / +0.115 / +0.111 (K_eff). **NOT THE CAUSE.** The trailing panel already has about 13 (N20) and 19 (N30) elements across each side; the floor only touches narrow material strips. Its largest deflection (K) goes 299 -> 312 mm (N20) and 304 -> 277 mm (N30) from `mb` 2 to 4: opposite directions, no settling.
* It makes the scatter worse: `mb` 2 -> 4 moves the ring read at 0.8 R by -0.149 (N20) and -0.144 deg (N30), K, and even 0.6 R by -0.042 (N20). This is the load rule: at z 89.5 - 94.5 m on N20 the force share of the cap zone falls from 0.215 to 0.159. With the load per unit area and the flat cut the `mb` range is 0.006 / 0.003 deg at 0.8 R and 0.002 / 0.001 at 0.6 R (N20 / N30, K).
* Do not use the box read of N20_S20 `mb` 4 at 0.8 R (-2.35 deg): two of its strips fall back to the ring read.

## 5. Check 4, projector warning: expected default, badly worded

* "Full wall-flow path" = the strip's torsion applied as a shear flow around the section walls. `distribute` = smallest nodal forces with the right strip force and moment.
* Production has the wall flow switched off (`bem.wall_flow_realisation: false`), so all 53 strips take `distribute` by design. The code keeps it off because on a gate case it moved the tip rotation from +2.6 to -27.4 deg without an explanation (`run_bem_fsi.py:193`).
* The same line, 53 of 53, is in the logs of the coupled runs 11790528, 11791945, 11792251, 11797715 and 11797716.
* `known-red-full.txt:38` lists `test_without_the_property_map_every_strip_falls_back`: the one wall-flow test documented red. Not investigated.
* Force and moment are conserved, so it is not a degraded run. But this same rule is what lets the mesh shape the load pattern (section 1, point 2).

## 6. The added controls

* **Load on the spar caps only (check 5):** the difference at 0.8 R falls to +0.027 (K) / +0.022 deg (K_eff), at 0.95 R to -0.001 / +0.003. The scatter needs load on the thin panels.
* **How much of the twist is panel:** at 0.95 R the ring reads -3.96 deg (N20_S20, K) and -3.05 with the load on the caps; the box reads -3.46 and -3.41. The section as a whole turns about -3.4 deg; the rest of the ring value is local panel deflection.
* **T119's seven meshes, spread over all of them, ring -> flat cut (`family.md`):** 0.8 R 0.134 -> 0.046 deg (K), 0.122 -> 0.035 (K_eff). 0.95 R 0.097 -> 0.085 (K), 0.333 -> 0.336 (K_eff): **no gain at 0.95 R**. The spanwise family is within T119's band at every radius, but mostly non-monotone or not contracting, so T119's label is still not CONVERGED there. These meshes keep the per-node load.
* This narrows T120: smoothing over neighbouring rings does not help when the neighbours are crooked too.

## 7. Can the twist be trusted to tenths of a degree?

| radius | mesh uncertainty of the production number (static) | trust |
|---|---|---|
| 0.6 R | 0.002 deg from N20 on, at `mb` 2 | yes |
| 0.8 R | about 0.13 deg, avoidable: 0.02 deg with a clean read and load | sign and first tenth yes; the 0.366 deg gap to OpenFAST is not a mesh effect |
| 0.95 R | about 0.07 deg (K), 0.14 deg (K_eff) from N20 on, at `mb` 2 | sign yes, to one or two tenths; the 0.473 deg gap is not explained by the mesh alone |

A model question remains that no mesh will settle: outboard of 92 m the ring twist contains 0.5 - 0.8 deg (0.95 R) of panel deflection computed far outside the range of a linear shell. A beam code has no such term. INFERENCE: this is a serious candidate for the 0.95 R gap; it was not tested against OpenFAST here.

## 8. What would fix or confirm it (each needs the user's decision; all but the last two change `src/`)

1. Read the section twist on a flat cut, or skip crooked rings.
2. Spread the strip load per unit skin area instead of per node.
3. Reword the warning when the wall flow is switched off on purpose.
4. Confirm 1 and 2 in one N20 / N30 coupled pair.
5. A geometrically nonlinear static solve of the outboard blade: how much of the panel deflection survives.
6. The eigen run on N40_S30 (floored), to test the 0.95 R drift.

## 9. Gates, process, limits

* PASS: T119's reads reproduced to 2.1e-9 deg (limit 1e-6; other factorisation); backward error <= 4.5e-17 on all 28 solves; load resultants against T119's 1.8e-14 force, 4.1e-5 moment; modal amplitudes checked to 3e-9; `K_eff - K - K_G` is the spin softening alone to 7e-6 of the largest K_G entry.
* Jobs, all COMPLETED 0:0: 11799171 (smoke, meshes), 11799190 (N20), 11799191 (N30, eigen), 11799219 (area load). Family, bands and tables: login node, no solve.
* Tests for the pure functions were written before the solver tool (RED = module missing). Not test-first: the read tool's first tests, the cut functions and the area load (test and code together), and the drivers, which have no unit tests. 49 pass with T119's.
* `bands.md` (section 4, last numbers) had no criterion fixed beforehand.
* Not done: coupled runs, nonlinear solve, floored meshes, `N15` / `N40` eigen runs, area load on T119's other meshes. The per-area load is still not a real pressure distribution.
* No class, band, default, estimator, anchor or `src/` change. Nothing committed.
