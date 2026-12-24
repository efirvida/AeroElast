# L5 T123 RESULT (2026-12-24): does a flat-cut read with a per-area load give a mesh-converged outboard twist?

Static, linear unless stated, clamped root, T119's common load. Seven meshes `N<chord>_S<span>` = element sizes c / N by c / S. K = aero load only; K_eff = K + K_G + K_SP with aero + centrifugal load. Twist = increment from eta 0.25.
* Reads: **R0** production ring; **R1** flat section cut; **R2** ring nodes with their wall lengths projected on the section plane.
* Loads: **L0** production, equal weight per node; **L1** per unit skin area, same strip force and moment.

Rule fixed before any number: `README.md` (5a36499f..., 16:38:29). Addendum 1 (budget and stop rule of the nonlinear runs only) came after the first nonlinear load step. Items marked POST HOC were not in the plan. Worker result, not independently verified.

## 1. Conclusion

1. **No read and load gives a converged twist over the whole outboard blade** (z 85 - 113 m), neither in the strict band (max of 1 % and 0.01 deg) nor in the engineering band (0.05 deg).
2. **R1 + L1 is converged to 0.05 deg from z 85 to 93.5 m, 0.8 R included, under both operators.** In the strict band it holds to z 90.5 m; at 0.8 R it passes under K (0.012 deg against 0.020) and just misses under K_eff (0.023 against 0.020). 0.6 R passes everywhere.
3. **The production read R0 fails at 0.8 R with either load** (0.075 - 0.109 deg between the four finest meshes). R2 is not a substitute for R1.
4. **What does not converge outboard is one thing: the bending of the thin suction-side trailing panel.** The rotation of the box between the webs does converge once the load is per area.
5. **That panel is outside what a linear shell can describe.** The thin suction skins buckle, by linear buckling analysis, at a few per cent of the rated aero load, and the nonlinear solver stops in this very panel at about 4 %. Its 0.2 - 0.5 m deflection at full load is therefore not a physical prediction, and a finer mesh does not make it one.
6. **The nonlinear solve did not reach the rated load**, so how much of the deflection would survive is not known, not even whether it would be smaller.

## 2. (A) Profile test, 72 heights

"Four finest" = N20_S25, N20_S30, N30_S30, N40_S30 lie within the band. Passing = four finest or all seven.

| read + load | operator | heights passing, strict | heights passing, 0.05 deg | unbroken part from z 85 m, 0.05 deg | 0.8 R: spread of the four finest / all seven | 0.95 R | worst height, four finest |
|---|---|---|---|---|---|---|---|
| R0 + L0 (production) | K | 3 | 30 | 85 - 91.5 | 0.109 / 0.134 fail | 0.069 / 0.097 fail | 95.0 m: 0.228 |
| | K_eff | 7 | 32 | 85 - 92.5 | 0.101 / 0.122 fail | 0.140 / 0.333 fail | 95.0 m: 0.659 |
| R0 + L1 | K | 17 | 40 | 85 - 90.5 | 0.075 / 0.105 fail | 0.065 / 0.091 fail | 95.0 m: 0.313 |
| | K_eff | 14 | 23 | 85 - 90.5 | 0.075 / 0.134 fail | 0.197 / 0.284 fail | 95.0 m: 0.710 |
| R1 + L0 | K | 5 | 37 | 85 - 91.5 | 0.046 / 0.046 pass | 0.052 / 0.083 fail | 113.0 m: 0.092 |
| | K_eff | 9 | 38 | 85 - 93.5 | 0.030 / 0.035 pass | 0.102 / 0.336 fail | 95.5 m: 0.319 |
| **R1 + L1** | K | 21 | 45 | 85 - 94.5 | **0.012 / 0.038 pass** | 0.053 / 0.088 fail | 113.0 m: 0.078 |
| | K_eff | 16 | 27 | 85 - 93.5 | **0.023 / 0.075 pass** | 0.160 / 0.282 fail | 95.5 m: 0.310 |
| R2 + L0 | K | 4 | 31 | 85 - 91.5 | 0.088 / 0.088 fail | 0.062 / 0.089 fail | 93.1 m: 0.097 |
| | K_eff | 8 | 34 | 85 - 92.5 | 0.093 / 0.093 fail | 0.113 / 0.333 fail | 95.0 m: 0.334 |
| R2 + L1 | K | 17 | 46 | 85 - 94.5 | 0.044 / 0.068 pass | 0.061 / 0.091 fail | 113.0 m: 0.107 |
| | K_eff | 15 | 24 | 85 - 93 | 0.061 / 0.117 fail | 0.173 / 0.285 fail | 95.0 m: 0.338 |

* Best height in every row: 0.6 R, 0.001 - 0.002 deg.
* **By the pre-set outcome rule R1 + L1 is case 2:** evidence for the change up to z 93.5 m, no claim outboard of it. R0 and R2 + L0 are case 3 (no support). R1 + L0 is also case 2 (to z 91.5 m).
* **Unfavourable for L1:** under K_eff it passes FEWER heights than L0 (27 against 38) and its largest N30_S30 - N20_S20 difference is larger (0.125 against 0.086 deg). With L1 the chordwise step N30 -> N40 is negative at 71 - 72 of 72 heights: a steady drift that has not ended. L0 adds scatter of its own that partly hides this drift. So L1 is needed for the strict result at 0.8 R, not for the 0.05 deg one.
* The strips that production feeds to the BEM and that fail with R1 + L1 (0.05 deg): 40, 43, 45, 46, 47 (K); 40 and 42 - 47 (K_eff).

## 3. (B) The 1 mm web floor does not change the picture

* Floored minus unfloored: at most 0.003 deg under K and on N20_S20. On N30_S30 under K_eff at most 0.014 deg, at two heights next to the web end (up to z 112.5 m), so NOT NEUTRAL there by the 0.01 deg rule. At 0.6 / 0.8 / 0.95 R at most 0.002 deg.
* It moves the N30 - N20 difference by at most 0.014 deg (rule 0.02): no change of the mesh picture for any read or load.
* It does remove the negative eigenvalues of K_eff on both meshes (one on each without the floor, none with it). Among the unfloored meshes only N15_S30 has none; N40_S30 has two.

## 4. (C)(i) Where the non-converging part is

**One panel.** The flat-cut twist splits exactly into box rotation plus what each wall adds by moving relative to the box. Under K_eff + L1 at z 95.5 m, spread over the seven meshes: whole section 0.413 deg, **suction trailing panel 0.439**, pressure trailing panel 0.042, box 0.019, nose 0.005, caps 0.001. At 0.95 R: 0.325, **0.339**, 0.033, 0.061, 0.016, 0.025. The suction panel leads at every height checked between z 94 and 97 m and at 0.95 R, except L0 + K_eff at z 97 m.

| suction trailing panel | z 95.5 m | 0.95 R (z 110.95 m) |
|---|---|---|
| wall width, web to trailing edge | 1.47 - 1.50 m | 0.94 - 0.96 m |
| laminate, mean over the width | 5.2 - 5.6 mm; the foam core ends here | 2.8 - 2.9 mm, no foam |
| deflection relative to the box, K + L1, over the meshes | 170 - 188 mm | 145 - 163 mm |
| same, K_eff + L1, N15_S30 -> N40_S30 | 352 -> 480 mm | 238 -> 312 mm |

**The box converges (POST HOC).** Rotation of the wall between the webs alone, spread of all seven meshes with L1: at most 0.046 deg over z 85 - 112 m (K), at most 0.062 deg and within 0.05 up to z 109 m (K_eff). With L0 it is within 0.05 deg only up to z 96 m (0.15 - 0.17 deg at worst). This is a different quantity from the section twist, not a replacement proposed here.

**The panel's own stiffness has not converged.** mu = stiffness left in the panel's softest shape under the centrifugal prestress (K_eff x = mu K x):

| mode | N15_S30 | N20_S15 | N20_S20 | N20_S25 | N20_S30 | N30_S30 | N40_S30 | last chordwise / spanwise step | rule (2 %) |
|---|---|---|---|---|---|---|---|---|---|
| trailing panel, z 95.3 m | 0.419 | 0.349 | 0.348 | 0.365 | 0.367 | 0.325 | 0.306 | -6.0 % / +0.3 % | DOES NOT CONVERGE |
| first beyond the webs, z 112.6 - 113.1 m | 0.357 | 0.244 | 0.242 | 0.237 | 0.236 | 0.202 | 0.173 | -14.1 % / -0.5 % | DOES NOT CONVERGE |
| second beyond the webs, z 112.5 - 113.2 m | 0.463 | 0.267 | 0.263 | 0.258 | 0.257 | 0.221 | 0.192 | -13.2 % / -0.4 % | DOES NOT CONVERGE |

* The missing resolution is chordwise, not spanwise. A lower mu is a larger response, so refinement keeps adding deflection.
* That one z 95.3 m mode carries -0.51 to -0.83 deg of the twist at z 95 - 95.5 m. Without it the four-finest spread at z 95.5 m falls from 0.319 to 0.022 deg (L0) and from 0.310 to 0.062 (L1).
* POST HOC: the laminate that the meshes give this panel is the same within 0.1 % on N30 and N40 at z 95 - 96.5 m, so the last 6 % is discretisation. Between N20 and N30 it is not the same (equivalent bending thickness 11.3 against 12.8 mm at z 95 m, junction moved by 25 mm): part of that step is a different panel.

## 5. (C)(ii) Nonlinear solve: runs without a `src/` change, but stops at 4 % of the load

`StaticNonlinearSolver` (total-Lagrangian Newton) accepts this blade, its laminates and both loads as it is. N20_S20 with the 1 mm floor; ratios are nonlinear / (lambda x linear K) at the last accepted state.

| case | last load accepted | first load refused | panel deflection, z 95.5 m | same, 0.95 R | R1 twist, z 95.5 m | R1 twist, 0.95 R |
|---|---|---|---|---|---|---|
| aero L0 | 4.28 % | 4.30 % | 14.3 mm, x 1.86 | x 1.82 | x 1.30 | x 1.20 |
| aero L1 | 4.04 % | 4.06 % | 13.3 mm, x 1.83 | x 1.69 | x 1.30 | x 1.18 |
| aero L0 + centrifugal | 4.00 % | 4.02 % | 14.2 mm, x 1.83 | x 1.78 | x 1.26 | x 1.17 |
| aero L1 + centrifugal | 3.81 % | 3.83 % | 13.4 mm, x 1.81 | x 1.67 | x 1.26 | x 1.15 |

* **How much of the deflection survives at the rated load: NOT AVAILABLE.** All four cases ended by the stop rule after eight halvings of the step. Nothing is extrapolated.
* **Up to the barrier the panel gets softer, not stiffer:** x 1.42 - 1.46 at 2.5 % of the load, x 1.7 - 1.8 at 3.75 %. The box rotation stays within 1.6 % of linear (checked up to 4.2 %, POST HOC).
* **The barrier is in the panel of section 4.** More than 99.7 % of the out-of-balance force of the failing iterate lies within 1 m of z 95.2 m, in the trailing panel, in all four cases. T56 failed at the same place under centrifugal load alone. It is not the mode with the lowest linear buckling factor (z 114.6 m, 0.042); that the numbers are close is a coincidence.
* **Not decided:** whether the panel really snaps through there (a limit load, which load control cannot pass) or whether only the Newton iteration fails. Neither the load rule nor the centrifugal load removes the barrier.
* **What the solver would need** (each a `src/` change, none written here): a way past a limit point (arc length, damping or a transient solve); a constant preload, so that the rotation acts in full while the aero load rises (now one factor scales both); an extra stiffness term for the spin softening K_SP, so that the centrifugal load follows the displacement; a start from a stored state.

## 6. (C)(iii) Is a 0.3 - 0.47 m panel deflection physical?

**No: it is a linear extrapolation far beyond the load at which these panels lose stability, so it predicts nothing.** The real value could be smaller or larger; this unit does not settle which. It is not an artefact of the load rule. This is a judgement from the evidence below.

* **The panels buckle early.** Linear buckling under the aero load itself, factor on that load, floored meshes, N20_S20 / N30_S30, L1: parked 0.042 / 0.042 (z 114.7 m), 0.056 / 0.053 (z 112.8 m), 0.071 / 0.068 (first between z 100 and 107 m). Rotating: 0.011 / 0.009 (z 112.2 m), 0.026 / 0.023 (the z 95.3 m panel). All are in the suction skin, which bending compresses. The production K_G does not contain this aero compression at all.
* **The size is credible (POST HOC).** The suction cap carries about -1 100 microstrain at z 95 m. A flat plate 4.8 mm thick and 1.47 m wide buckles at about 40 microstrain, 3 - 4 % of that; the skin's curvature raises it.
* **The load rule is not the cause.** The trailing panel receives 0.32 - 0.35 of the strip force whether the load goes per node, per area or with a thin-airfoil chordwise shape (L2), because the strip moment fixes where the force acts. Panel deflection at z 95.5 m, N30_S30, K_eff: 442 / 462 / 512 mm. A pressure-like load makes it larger, not smaller. L2 is an idealisation; no measured pressure distribution was used. It moves the K_eff twist at 0.8 R by about -0.12 deg against L1, so the load pattern matters for the twist at that level.
* **What a real blade would do.** With this laminate (no core outboard of z 95.5 m, 3 mm skin over about 1 m) the suction skin would buckle early and then carry load by stretching. For scale, a 1.5 m strip 4.8 mm thick under the panel's mean 1.2 kPa, with edges that cannot approach each other, deflects about 14 mm (linear plate theory: 80 - 410 mm, clamped - hinged); the trailing edge can move, and up to 4 % of the load the nonlinear panel is softer than linear (section 5), so this is a lower bound only. INFERENCE: a built blade would carry core or stiffening there, so the thin panel may be a gap of the reference model's layup; not checked against any source.

## 7. What a `src/` change would rest on

* **Supported by this unit, static, to 0.05 deg:** reading the twist on a flat cut (R1), up to z 93.5 m with L1. With the production load it holds to z 91.5 m and at 0.8 R, but misses at z 92.0 and 92.5 m under K (0.056 deg). At 0.8 R it brings the four-finest spread from 0.10 - 0.11 to 0.03 - 0.05 deg with the production load, and to 0.01 - 0.02 deg with L1.
* **L1** is supported by the box rotation (converged to z 109 - 112 m) and by the strict result at 0.8 R under K. It does not improve the section twist outboard of z 94 m under K_eff.
* **Not supported:** projected weights (R2) as the cheaper fix; the web floor as a remedy; any claim about the twist at 0.95 R or near z 95 m.
* **Still needed:** a coupled N20 / N30 pair with the changes, the anchors that use the estimator or the projector, and a decision on what the thin trailing panels should be: read only the box, stiffen or correct the layup, or model them nonlinearly. That is the user's decision.
* Per L264 nothing is said here about OpenFAST.

## 8. Gates, process, limits

* **All gates pass.** L0 against T119's stored load, nodes matched by coordinates: 4e-15 (limit 1e-9). R0 on T119's stored fields against its stored strip reads: 8e-13 deg (limit 1e-9), all strips, seven meshes; on this unit's own solves 2.4e-12 (limit 1e-8). L1 strip force and moment: 3e-15. R1 against T122's function: 1.6e-13 deg. L1 fields against T122's stored ones: 2.1e-9 deg (limit 1e-6). Backward error at most 4.1e-17. Split adds up to 1.5e-13 deg.
* On the 0.5 m grid R0 and R2 use the ring of the node nearest the height. That rule returns production's own ring on 46 - 51 of the 53 strips; at the strip heights the production rings themselves are used.
* Jobs: 11799373 (smoke, dev), 11799384 (N40, N30 buckling), 11799386 (solves), 11799387 (modes), 11799398 (nonlinear, 2 h 50 min). Read stage on the login node.
* **Tool change after the first jobs:** the tool was edited once after the solves and modes (snapshot 1 -> 2): the wall-following split of the two trailing-panel sides, and the stop rule and linear reference of addendum 1. The first side split counted part of the pressure wall as suction; found on the first mesh, before any table, with a failing test first. Twist reads, box part, loads and solves are unaffected.
* A last edit after all jobs removed one unused variable.
* **Tests:** 21 pass. `test_l5tw_t123.py` was written before the tool (13 tests; first run failed because the module was missing), its two later tests also failed first. The read tool's six tests were written together with it; the drivers have none.
* POST HOC scripts, kept in this folder: `posthoc_box.py`, `posthoc_panel.py`, `posthoc_strain.py`, `posthoc_plate.py`; numbers in `posthoc.json`, `posthoc_box.json`.
* **Limits.** Static, one load set. No spanwise refinement beyond c / 30 (quality gate). The panel mode on N15_S30 was matched to the others by height and region only. The buckling factors are linear and scale the whole aero load.
* **Not done:** N30_S30 nonlinear (only planned if N20_S20 reached full load), a half-step rerun (same condition), a real pressure distribution, any coupled run.
* No class, band, default, estimator, anchor or `src/` change. Nothing committed.
* Files: `tables.md`, `result.json`, `profiles.npz`, `solve_*.json`, `eig_*.json`, `nl_*.json`, `fields/` (full displacement fields and all three loads, git-ignored).
