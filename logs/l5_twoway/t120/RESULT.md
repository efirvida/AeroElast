# L5 T120 RESULT (2026-12-24): is T119's mesh spread of the ring twist read in the read or in the section rotation?

Pre-set `README.md` (sha256 `976700ae...`, 2026-12-24T13:37:41, no addendum; verifies). No structural solve: T119's 14 stored `base` fields (static, one common load, meshes N<chord>_S<span>). Rings rebuilt by the production participant, job 11799078 (`sequana_cpu_dev`, 8 tasks, 11.5 min, 0:0). Tables: `tables.md`, `result.json`, `gates.json`, `profiles.npz`. NOT BLIND (all of T119 seen). **Not independently verified.** Every read other than `strip` is NOT the production read; none is proposed for production.

## 1. Answer

**The hypothesis, as T119 stated it, is SUPPORTED at no radius. It is not refuted at a whole radius either.**

| radius | verdict | cells (K chord / K span / K_eff chord / K_eff span) |
|---|---|---|
| 0.6 R | NOTHING TO EXPLAIN | strip spread 0.001 - 0.002 deg, band 0.01 |
| 0.8 R | **UNDECIDED** | REFUTED / UNDECIDED / UNDECIDED / UNDECIDED |
| 0.95 R | **UNDECIDED** | nothing to explain / UNDECIDED / REFUTED / UNDECIDED |

Picking one ring makes part of the scatter, but when the same estimator is smoothed over all rings 40 - 82 % of the strip spread remains in the seven testable cells, and in six of them the remainder is above the band.

## 2. Gates: all pass

Field hashes; coordinates 0.0 m apart, one to one; every strip ring is a ring of the full list; **T119's `ring_strip_deg` and `box_strip_deg` reproduced to 2.8e-12 deg or better in all 14 fields (limit 1e-9)**; rigid motion read to 1e-12 deg by all estimators; smoother exact on a quadratic.

The first read run failed the gates and withheld everything (`gates_run1_failed_node_order.json`): the node ORDER of the participant's coupling mesh changes from process to process, so T119's stored `idx` does not index a rebuilt participant. Nodes are now matched by coordinates, as G-coords says. No criterion moved. Anyone reusing T119's `fields/*.npz` with a new participant must do the same.

## 3. Measures (spread = max - min over the last three levels, deg)

| cell | band | strip (production) | M1 smooth, all rings | W-skin | W-box | rho (M2) | M1 / M4 | verdict |
|---|---|---|---|---|---|---|---|---|
| 0.8 R, K, chordwise | 0.0196 | 0.109 | 0.078 | 0.061 | 0.0205 | 2.3 | REFUTES / REFUTES | REFUTED |
| 0.8 R, K, spanwise | 0.0202 | 0.059 | 0.024 | 0.0204 | 0.015 | 0.9 | UNDECIDED / UNDECIDED | UNDECIDED |
| 0.8 R, K_eff, chordwise | 0.0199 | 0.101 | 0.075 | 0.056 | 0.019 | 0.9 | REFUTES / UNDECIDED (a) | UNDECIDED |
| 0.8 R, K_eff, spanwise | 0.0203 | 0.071 | 0.044 | 0.040 | 0.015 | 0.6 | REFUTES / UNDECIDED (a) | UNDECIDED |
| 0.95 R, K, spanwise | 0.0393 | 0.0415 | 0.034 | 0.016 | 0.133 | 0.4 | UNDECIDED / UNDECIDED (b) | UNDECIDED |
| 0.95 R, K_eff, chordwise | 0.0426 | 0.140 | 0.115 | 0.075 | 0.057 | 0.8 | REFUTES / REFUTES | REFUTED |
| 0.95 R, K_eff, spanwise | 0.0412 | 0.106 | 0.068 | 0.005 | 0.139 | 0.6 | UNDECIDED (c) / UNDECIDED (b) | UNDECIDED |

(a) W-skin alone REFUTES, W-box alone SUPPORTS. (b) W-skin alone SUPPORTS, W-box alone REFUTES. (c) window dependent: REFUTES at W, SUPPORTS at 2 W (0.0409 deg).

* **M1 (smooth profile of the production estimator):** SUPPORTS in no cell at the primary window.
* **M2 (roughness on one mesh):** CONSISTENT in every testable cell: residual rms over z 60 - 112 m is 0.03 - 0.09 deg, large enough to make the spread. It assumes independent draws, and adjacent rings are not (lag-1 autocorrelation 0.57 - 0.94).
* **Cross-mesh residual correlation:** 0.81 (K) and 0.92 (K_eff) between N30_S30 and N40_S30 at equal z, 0.18 - 0.70 between coarser pairs. On the two finest meshes the ripple is largely the same function of z: a feature of the computed displacement field, not of which nodes a mesh gives a ring.
* **M3 (attribution only):** |ring residual| goes with the ring's local non-affine deformation (median Spearman 0.85 K, 0.89 K_eff: ASSOCIATED), only weakly with missing / repeated wall (0.30, 0.34) and ring z extent (0.22, 0.22). Both sides of the first correlation come from the same ring fit, so part of it is built in.
* **Fragility:** REFUTED at 0.8 R / K / chordwise hangs on W-box missing the band by 0.001 deg (0.0205 against 0.0196); below it W-box would SUPPORT and the cell would be UNDECIDED like its neighbours. The W-skin ratios of the refuting cells are 0.54 - 0.56, close to the 0.5 limit.

**What this separates.** Ring membership and position do not look like the main mechanism (M3, cross-mesh correlation). Local panel deformation entering the fit remains the candidate, but as a pattern that survives averaging over metres of span and changes with the mesh, not as noise from one ring. At 0.8 R the box-only window, which leaves out nose and trailing panels, is 4 - 5 times quieter than the strip read. That fits a mesh-dependent deformation outside the box; it is an INFERENCE, not a verdict: M1 and W-skin cannot tell a persistent panel deformation from a section rotation. At 0.95 R W-skin and W-box contradict each other in the spanwise family and nothing isolates the cause; that read brackets the webs' free end (z 112.2 m).

## 4. Which twist number is mesh-converged (T119's criterion, NOT the production read)

**None, in both families, at any radius.** Of strip, smooth, W-skin and W-box, the only CONVERGED cells are K / chordwise / 0.95 R for the first three; K_eff and the spanwise family do not confirm them.

0.8 R, deg, levels coarse to fine:

| operator, family | read | values | T119 label |
|---|---|---|---|
| K, N15 / 20 / 30 / 40 at S30 | smooth | -1.978 / -2.032 / -1.955 / -1.964 | WITHIN BAND, NON-MONOTONE |
| | W-skin | -1.987 / -2.026 / -1.964 / -1.972 | WITHIN BAND, NON-MONOTONE |
| | W-box | -1.980 / -1.985 / -1.983 / -2.004 | NOT CONVERGED |
| K, S15 / 20 / 25 / 30 at N20 | smooth | -1.980 / -2.014 / -2.009 / -2.032 | NOT CONVERGED |
| | W-skin | -1.990 / -2.005 / -2.006 / -2.026 | WITHIN BAND, NOT CONTRACTING |
| | W-box | -1.973 / -1.970 / -1.972 / -1.985 | WITHIN BAND, NOT CONTRACTING |
| K_eff, chordwise | smooth | -1.958 / -2.062 / -1.987 / -2.005 | WITHIN BAND, NON-MONOTONE |
| | W-skin | -1.991 / -2.077 / -2.021 / -2.050 | NOT CONVERGED |
| | W-box | -1.900 / -1.906 / -1.904 / -1.923 | WITHIN BAND, NON-MONOTONE |
| K_eff, spanwise | smooth | -1.988 / -2.033 / -2.018 / -2.062 | NOT CONVERGED |
| | W-skin | -2.025 / -2.050 / -2.037 / -2.077 | NOT CONVERGED |
| | W-box | -1.894 / -1.891 / -1.893 / -1.906 | WITHIN BAND, NOT CONTRACTING |

0.6 and 0.95 R: `tables.md`. The reads are different quantities, not better estimates of one: on N40_S30, K, W-box gives -0.54 deg at 0.6 R where the ring gives -0.27, and -3.79 at 0.95 R where the ring gives -3.90. Quiet is not accurate; no independent reference was used.

**Whole profile (33 strips, z 30 - 108 m):** strips with spread within the band, strip ring / smooth / W-box: K chordwise 21 / 23 / 24, spanwise 30 / 31 / 33; K_eff chordwise 23 / 24 / 24, spanwise 30 / 30 / 33. Smoothing rescues at most two strips.

**Consequence for T119:** its uncertainty statement stands (about 0.1 deg at 0.8 R, 0.15 deg at 0.95 R). This unit gives no ground to write it off as an artefact of picking one ring.

## 5. Post hoc (after the verdicts; `posthoc.json`; describes, decides nothing)

* The ripple falls to half correlation in 0.15 - 0.35 m of span and crosses zero at 0.25 - 0.65 m, far below the 2.39 m strip spacing. A strip samples it at one point.
* Ring profiles compared at the same z within 2.4 m of 0.8 R (K): N20 -> N30 mean shift 0.031, scatter 0.033 deg; N30 -> N40 0.009 and 0.024 deg. Smaller at the last chordwise step; no such trend spanwise, and with K_eff the mean shift hardly shrinks (0.051, 0.046).

## 6. Limits and what stays untested

* Three levels per spread; N20_S30 belongs to both families, so they are not independent.
* M1 and W-skin use the same nodes. The windows and the 0.5 factor are pre-set choices, and several labels sit near them (section 3).
* Untested: where on the contour the mesh-dependent deformation sits (nose, trailing panel, caps); whether it is a real shell deformation or an element artefact; the nodal rotation dofs (T119 did not store them); spanwise sizes below c / 30; coupled runs.
* No W / D row, class, band, default or `src/` change.

## 7. Process

Unit tests were written before the tool; that RED run is only a collection error, module missing (`tests_red.out`). `match_nodes` has a real RED (`tests_red2.out`). Not test-first: the `Rings` class, the gate and statistics drivers (no unit tests; exercised by the gates on real data) and the post hoc tool with its test. 34 tests pass, ruff clean. The ring job ran with an earlier tool version (`90de1733...`); only the node matching and the gate code changed since, not the export.
