# L5 T119 RESULT (2026-12-24): static mesh convergence of the twist profile under one common load

Pre-set `README.md` (sha256 `adb65cb2...`, 2026-12-24T11:06:41), addendum 1 (`cb42742a...`: strips matched by index, as T35), addendum 2 (`067e995b...`, 11:34:51, adopted by the user: common load = current production projector; chain control as a run of its own). All three hashes verify at the read. Job J2 = 11798988 (`sequana_cpu_bigmem`, 32 tasks, COMPLETED 0:0 in 30 min 28 s, snapshot `snapshot_J2c`, tree 37ad32a7 + the uncommitted T119 tool files frozen in the snapshot). Full tables: `tables.md`, `tables/*.csv`, `result.json`. **Not independently verified** (the task line asks for worker + verifier; only the worker part exists).

Every number below is a STATIC solve (clamped root, MUMPS LU) of the production linear shell under the mean strip loads of the N30 coupled run (`logs/l5_twoway/t28/means.npz`) put on each mesh by its own current projector; quantity = twist increment from eta 0.25, production ring read (skin wall-length weights) and `box_skin` read. Meshes are named N<chord divisions>_S<span divisions per chord>.

## 1. Gates: all pass

* G-mesh-build: the seven solved meshes. G-store-BE: 24 solves, backward error 9e-18 ... 4.4e-17 (limit 1e-12). G-strips, G-nodes: pass.
* G-conserve against this unit's N30_S30 field: force 0 ... 1.8e-14 (limit 1e-9), moment 8e-6 ... 7.1e-5 (limit 1e-3).
* G-ctl-T115 (N30_S30 under T35's stored field): reproduces T115's N30s strip reads to 3.0e-13 deg (K) and 2.9e-13 deg (K_eff), limit 1e-9. The chain is T115's.
* Information: N30_S30 under the current projector minus under T35's old-projector field: ring -0.002 / -0.004 / +0.021 deg (K), -0.002 / -0.005 / +0.012 deg (K_eff) at 0.6 / 0.8 / 0.95 R; box within 0.008 deg. The projector corrections move the static twist by at most 0.02 deg.

## 2. Verdicts (criterion of pre-set section 4; band = max(1 %, 0.01 deg))

Twist increment from eta 0.25, deg, ring / box:

| mesh | K 0.6 R | K 0.8 R | K 0.95 R | K_eff 0.6 R | K_eff 0.8 R | K_eff 0.95 R |
|---|---|---|---|---|---|---|
| N15_S30 | -0.2919 / -0.5363 | -1.9805 / -1.9854 | -3.8703 / -3.4353 | -0.2893 / -0.5181 | -1.9555 / -1.9052 | -3.9313 / -3.3135 |
| N20_S30 | -0.2749 / -0.5364 | -2.0195 / -1.9958 | -3.9258 / -3.4734 | -0.2727 / -0.5191 | -2.0350 / -1.9205 | -4.1245 / -3.3870 |
| N30_S30 (N30 coupled-run sizing) | -0.2751 / -0.5323 | -1.9101 / -1.9911 | -3.9014 / -3.4997 | -0.2729 / -0.5149 | -1.9343 / -1.9144 | -4.1692 / -3.4073 |
| N40_S30 | -0.2736 / -0.5332 | -1.9569 / -2.0016 | -3.8978 / -3.5499 | -0.2711 / -0.5157 | -1.9949 / -1.9212 | -4.2644 / -3.4433 |
| N20_S15 | -0.2741 / -0.5359 | -1.9710 / -1.9745 | -3.9295 / -3.4679 | -0.2719 / -0.5184 | -1.9808 / -1.8961 | -4.1475 / -3.3567 |
| N20_S20 (N20 coupled-run sizing) | -0.2746 / -0.5358 | -2.0438 / -1.9841 | -3.9552 / -3.4568 | -0.2724 / -0.5182 | -2.0564 / -1.9090 | -4.1862 / -3.3483 |
| N20_S25 | -0.2738 / -0.5360 | -1.9852 / -1.9729 | -3.9672 / -3.5809 | -0.2716 / -0.5184 | -1.9850 / -1.8938 | -4.2308 / -3.4552 |
| N20_S30 | (row 2) | | | | | |

Combined verdict (worst of the chordwise family S30 and the spanwise family N20):

| operator | read | 0.6 R | 0.8 R | 0.95 R | strips CONVERGED |
|---|---|---|---|---|---|
| K | ring | WITHIN BAND, NON-MONOTONE | **NOT CONVERGED** | **NOT CONVERGED** | 3 of 53 |
| K | box | WITHIN BAND, NOT CONTRACTING | **NOT CONVERGED** | **NOT CONVERGED** | 0 of 53 |
| K_eff | ring | WITHIN BAND, NON-MONOTONE | **NOT CONVERGED** | **NOT CONVERGED** | 2 of 53 |
| K_eff | box | WITHIN BAND, NOT CONTRACTING | **NOT CONVERGED** | **NOT CONVERGED** | 0 of 53 |

No radius is CONVERGED. The single CONVERGED family cell (K, ring, chordwise, 0.95 R: last difference +0.004 deg, order 4.3) is not confirmed by K_eff (last difference -0.095 deg) nor by the spanwise family (+0.042 deg).

* **0.6 R:** every level of both families within 0.002 deg of the finest (band 0.01 deg), except N15 (0.018 deg off, ring). The differences are at the noise level and alternate in sign, hence no order.
* **0.8 R:** the ring read moves without a trend: chordwise -1.981 / -2.020 / -1.910 / -1.957 (K), spanwise -1.971 / -2.044 / -1.985 / -2.020. Range 0.11 deg (chord) and 0.07 deg (span); last differences 2.4 % and 1.7 % (K), 3.0 % and 2.5 % (K_eff). The box read is quieter (range 0.016 deg chordwise, 0.023 deg spanwise; last differences 0.5 % and 1.2 %).
* **0.95 R:** ring K range 0.055 deg chordwise and 0.041 deg spanwise; ring K_eff 0.33 deg chordwise (0.14 deg without N15) and 0.11 deg spanwise, last differences 2.2 % and 2.6 %; box drifts monotonically with N (K -3.435 / -3.473 / -3.500 / -3.550; last step 1.4 %, not contracting) and jumps 0.12 deg in the spanwise family.
* **Profile:** between 0 and 3 of the 53 strips are CONVERGED. The largest last differences are at strips 48 - 50 (the web end and the tip): ring 0.21 deg chordwise, 0.34 deg spanwise; the box read at strip 48 changes 12.6 deg between N30 and N40 (a fallback strip on some meshes: the box read is unusable there).

## 3. The meshes of the coupled runs against the finest level N40_S30 (sizing, pre-set section 4)

| operator, ring read | radius | N20_S20 minus finest | of which span step / chord step | N30_S30 minus finest | gap of the coupled row to OpenFAST 0R (L253) |
|---|---|---|---|---|---|
| K | 0.6 R | -0.001 deg | -0.000 / +0.001 | -0.002 deg | +0.576 deg |
| K | 0.8 R | -0.087 deg | +0.024 / +0.063 | +0.047 deg | +0.366 deg |
| K | 0.95 R | -0.058 deg | +0.030 / +0.028 | -0.004 deg | -0.473 deg |
| K_eff | 0.6 R | -0.001 deg | | -0.002 deg | +0.576 deg |
| K_eff | 0.8 R | -0.061 deg | +0.021 / +0.040 | +0.061 deg | +0.366 deg |
| K_eff | 0.95 R | +0.078 deg | +0.062 / -0.140 | +0.095 deg | -0.473 deg |

The finest level is not a converged value (section 2), so these are distances between meshes, not errors.

## 4. Web floor and rotations

* The floors leave the twist inboard of z = 105 m alone (largest change 9e-4 deg, limit 0.005). F5 (5 mm) removes the web-end rotation group on both meshes and both operators; F1 (1 mm, the value the production run meshes carry) does not by the pre-set's rule, though the largest rotation drops (K_eff N30_S30: 32.3 -> 2.47 rad). At 0.95 R the ring read changes by at most 0.004 deg with either floor; the box read by up to 0.026 deg (K) / 0.038 deg (K_eff) with F5. **The web end is not what moves the 0.8 R and 0.95 R ring reads.**
* Unfloored, the largest rotation is at z = 112.2 m on a non-coupling node on every mesh except N15, and does not converge: K 2.3 - 4.7 rad, K_eff 7.3 / 6.8 / 58.6 rad (N20 S20 / S25 / S30), 32.3 / 39.6 rad (N30 / N40). Rotation dofs above 0.5 rad grow with refinement (K: 1 006 on N20_S15 to 4 095 on N40_S30), i.e. they are not confined to the web end: with the floors about 2 600 - 3 600 remain on N30_S30. Where they are was not located in this unit.

## 5. What this says, and what it does not

* **Answer to the user's statement (L253), at fixed strip loads:** the structural mesh does not explain the 0.6 R gap (mesh spread 0.002 deg against 0.576 deg). At 0.8 R and 0.95 R the twist is NOT mesh-converged in the static problem either: the mesh-to-mesh spread of the production read is 0.07 - 0.11 deg at 0.8 R and 0.04 - 0.14 deg at 0.95 R (0.33 deg with N15), i.e. about 10 - 30 % of the gaps there. It is a real numerical uncertainty of the size of a tenth of a degree, without a refinement trend (non-monotone in both directions), so it cannot be extrapolated away, and it is smaller than the gaps (0.366 and 0.473 deg). Attributions of less than about 0.1 deg at 0.8 R and 0.15 deg at 0.95 R are unsupported (pre-set section 5, third statement).
* **The spread does not look like discretisation error of a smooth field:** it alternates in sign with both N and S, and the box read at 0.8 R is 3 - 7 times quieter than the ring read on the same displacement fields. That points at the read (which nodes a strip's ring contains on each mesh, local panel deformation entering the ring fit) rather than at the section rotation of the structure. HYPOTHESIS, not tested here.
* **Limits:** static, fixed loads: no coupled amplification (in a coupled run a twist change feeds the loads). Spanwise only c / 15 - c / 30 at N20 (the quality gate rejects everything else, pre-set section 1). No cross term. One load case. The observed order means little on non-monotone data. The finest mesh is not a reference.
* No W / D row class, band, table, default or anchor changes.

## 6. Process notes

Test-first was not strict for the read-stage additions of this session (`family_gate`, `production_distance`, `global_gates`, `conserve_vs_own_reference`: test and code written together, no RED run captured); the matrix change after the scan and both addenda are recorded with their hashes. Smokes: 11798970 (failed: addendum 1), 11798975, 11798983 (load numbers of addendum 2). The `JOBS` list of the first smoke was cut by `--export` at its comma. 36 tests pass, ruff clean (`tests_green_5_addendum2.out`, `ruff.out`).
