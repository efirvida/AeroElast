# L5 T98 RESULT (2026-12-22): does a shell whose cross-sections are rigid in their own plane recover the BeamDyn (SONATA 0R) shear-twist response?

Pre-set, never edited: `README.md` (`preset_sha256.txt`), `README_addendum1.md` (mesh finding, configurations), `README_addendum2.md` (the defect of the first constraint and the correction); the driver and both job scripts check the hashes. **Specs covered: S5** (the W1 / W2 / W3 linear terms and D3's twist channel by derivation), **S6** (N20, one mesh named; SONATA 0R as the structural arbiter), **S12** (formulation of the shell against a rigid-section 6x6, or implementation). User go-ahead recorded in the README: "q esperamos?", read by the parent as the go-ahead for this test. Tags: **M** measured (job JSON or stored product), **D** derived by arithmetic on those, **G** my prior / guess. Sign: shell - BeamDyn(0R), nose-down negative (positive = the shell twists less nose-down). Mesh: **N20, one mesh** (38485 nodes, 230910 dofs), the node coordinates of the run 11790528 mesh (`A` and every B) or of the T14 builder (`A_t14`); nothing is mesh-converged; the convergence evidence of this mesh is T96's N20 - N30 stability of the (b + c) pair (0.006 deg), not a measurement of this unit.

## 1. Answer

**The hypothesis is CONTRADICTED at r/R 0.4 - 0.7** (descriptive reading; the strict classes of the pre-set rule were not issued, see section 5): with every ring of section nodes rigid in its plane (warping free), the shell's shear-twist response does not rise toward the beam's, it stays or falls: slab-minus-BeamDyn S(0.6 R) = +0.3218 (free) -> +0.3582 (every ring rigid, `ALL`) / +0.3623 (rings >= 1 m apart) / +0.3758 (>= 4 m); the share of the free residual removed is q = -0.11 / -0.13 / -0.17, against the predicted >= 0.93. The shear state of the T5f loads at 0.6 R is -0.1678 (free), -0.1619 (ALL), -0.1684 (1 m), -0.2078 (4 m) against BeamDyn's -0.4760; `f` (share of the K16 / K26 effect reproduced) 0.144 -> 0.150 / 0.116 / 0.067. The flap-shear tip load at z = 100 m (far from any read, no local load introduction) gives the same answer: shell twist at 0.6 R +0.0155 free, +0.0130 rigid, against BeamDyn +0.0098 without K16 / K26 and -0.0043 with them: the shell has no shear-centre effect of the beam's sign, rigid rings or not.

**Where distortion IS real: outboard.** The free shell's ring distortion (rms residual from the best rigid body motion over the rms radius, equivalent degrees) is 0.06 / 0.09 / 0.15 / 0.43 at 0.4 / 0.5 / 0.6 / 0.7 R and **2.3 / 6.0 at 0.8 / 0.95 R** (M). With rigid rings the wild slab states of T96 (bend +8.1, shear -9.0 deg at 0.8 R; +1.9 / -4.7 at 0.95 R: invalid) become a valid split (|state| < 3 deg at ALL and 1 m), and **the torque-state deficit of the shell (shell GJ 8 - 17 % low outboard, T96 a = -0.254 / -0.451) disappears: a_B = -0.008 / +0.019 (ALL), -0.046 / -0.051 (1 m)**, the torque state at 0.95 R is -1.2242 against BeamDyn -1.2435. So the outboard torsional softness of the shell is an in-plane section-distortion property of the un-ribbed thin-walled blade (formulation difference from a rigid-section beam) [M, T5f states, N20]. Once the distortion is out, the linear difference at 0.8 / 0.95 R is measurable and is **the same shear-twist pair (b + c) that carries 0.6 R**: pair gap +0.582 / +0.690 (ALL) beside +0.328 at 0.6 R (a monotone profile +0.086 / +0.181 / +0.328 / +0.487 / +0.582 / +0.690 at 0.4 .. 0.95 R); a + pair accounts for 97 % (0.8 R) and 99 % (0.95 R) of S_B [D, T5f states against the t64 total]. T96's "NOT EXPLAINED" outboard was the distortion hiding the carrier.

**Load introduction matters, and it is not in-plane distortion.** Realising the same strip wrench of the shear state through the web nodes instead of the skin nodes (V1, statically equivalent: resultant error 0 to round-off, 206 of 236 strips realised through webs, the rest on skin) moves the free-shell shear-state twist by -0.2206 (0.6 R) and -0.3338 (0.7 R), i.e. 72 % and 55 % of the c gap, and by -0.1774 / -0.3464 with every ring rigid; at 0.4 / 0.5 R it moves it +0.035 / +0.030 (wrong way, small). The production-field vs minimum-norm skin realisation (T14 `intro`) moves it by < 0.0002 deg at 0.4 .. 0.7 R. So the shell's response to a given strip wrench depends on where on the contour it enters (the wrench is not a sufficient statistic for the shell), and rigid rings do not remove that.

## 2. What was run

* Tools (new, `tools/l5tw_t98_{core,run,report}.py`; existing tools imported, none edited): `core` = the exact constraint (transformation `T`, `K_B = T^t K T`; no penalty, so no penalty value to vary; a ring's in-plane motion is a rigid body motion with warping and nodal rotations free, ring rotation about the in-plane axes = mean of the nodal rotations), `run` = one configuration per invocation (one factorisation, every right-hand side), `report` = controls, shares, classes, predictions.
* Tests (`tools/tests/test_l5tw_t98_*.py`): **44 passed**, ruff clean (`tests_final.out`, `ruff_final.out`). RED recorded: `tests_red.out` (module absent), `tests_red_report.out`, `tests_red_report2.out` (3 failed), `tests_red_skew.out` (the skewed-tube cantilever ratio **0.224**, 4 failed), `tests_red_distortion.out`; GREEN: `tests_green_core.out`, `tests_green_report.out`, `tests_green_skew.out`. Mutation check of the first constraint (sign of the omega term flipped in a scratch copy): 2 of 12 tests failed. **Deviation**: `state_loads` (T14 glue plus the web realisation V1) was written before its test (`test_l5tw_t98_states.py`, synthetic blade); the driver glue (`Context`, `cmd_shell`) has no unit test, its gates are the checks.
* **Job 1** 11796173 (`scripts/slurm/l5_t98_run.sbatch`, `sequana_cpu_dev`, `--ntasks=12`): COMPLETED 0:0, 00:06:36; five shell configurations and the two BeamDyn tip runs (0R table and 0R table with K16 = K26 = 0, unchanged T14 tool). A_t14, A and the BeamDyn runs are valid; **the three B runs were INVALID** (defect below), kept as `invalid_job1_shell_B_*.json`, used for nothing.
* **Job 2** 11796179 (`scripts/slurm/l5_t98_rerunB.sbatch`, dev, `--ntasks=8`): COMPLETED 0:0, 00:06:49; A (rerun), B_all, B_1m, B_4m with the corrected transform. One dev job more than "the fewest" (declared); each waited with one blocking command.
* **The defect of job 1 (mine)**: the first transform tied every ring node's in-plane displacement to `(a, b, omega)` only; the rings of the unstructured skin are helices of one turn (270 of 663 rings span > 0.05 m in z, up to 0.63 m), so it tied each ring to zero relative bending slope: tip flap -69 / -35 / -6 % and tip edge -78 / -56 / -11 % at ALL / 1 m / 4 m, work 0.39 / 0.68 / 0.93 of the free value. Found from the pre-set side condition P6, reproduced on a skewed steel tube (tip deflection 0.224 of the free), corrected test-first (tube ratio 0.888 with every ring rigid). **I read the job-1 log, which prints a few B twist numbers per configuration, before I found the defect** (listed in addendum 2); none is used. The corrected run was read with the unchanged rule and unchanged predictions.
* **Mesh finding** (addendum 1, M; the exact numbers, measured after the addendum was hashed, correct its wording "every skin node to 1.4e-14"): the production / run-11790528 mesh and `l5tw_t14_run.build_shell` have the same node order; all 5394 web-interior nodes differ (median 0.0156 m, mean 0.0162 m, maximum 0.0701 m) and **2 of the 33091 skin nodes differ too (up to 0.0244 m; neither carries load, the A_t14 run matched every loaded node of the t64 means)**; the other 33089 skin nodes agree to 1.4e-14 m. Effect on the comparison T96 made, A (run mesh) - A_t14 (T14 mesh), t64 total: slab -0.0008 / -0.0017 / -0.0021 / -0.0024 / -0.0051 / -0.0082 and box -0.0003 / -0.0016 / -0.0025 / -0.0025 / -0.0049 / -0.0125 at 0.4 .. 0.95 R, T5f states <= 0.0093 deg: inside eps everywhere (prior G4 hit). T96's own slab S differs from this unit's by 0.004 / 0.020 / 0.028 deg at 0.6 / 0.8 / 0.95 R **because T93's slab fit of the coupled field takes every node with U != 0 (38421, web nodes included) while T14 and this unit fit the coupling (skin) nodes**: reproduced to 1e-5 (`slabcheck`, scratch).
* Stations (corrected run): ALL 662 rings (38359 nodes slaved, 153 web nodes named by two rings, assigned to the first), 1 m 107 stations (6478 nodes), 4 m 28 stations (1689 nodes); 662 / 107 / 28 stations of 663 rings, the root ring dropped (clamped). Factorised at 295 - 311 s, solves 2 - 3 s each.

## 3. Controls (README section 4, tolerances unchanged)

| control | result |
|---|---|
| G0 mesh coordinates | `A` vs the t64 means: 0 differing nodes (max distance 0.0); `A_t14` vs the T5f means: 0 differing nodes (1.4e-14 m) |
| G1 `FactoredSolver` vs `solve_static` (A_t14, base load) | relative 0.0 |
| C-A1 A_t14 vs the stored T14 N20 shell values (120 values, slab and ring, base / 4 states / 5 tip loads, 6 radii) | **MET**: 0 over tolerance, worst 1.5e-11 of the tolerance |
| C-A2 read machinery on the stored coupled mean U | per-strip box and ring profiles vs T83: 3.9e-13 deg (**met**); L at 0.6 / 0.8 / 0.95 R vs T96: 0.00000 (**met**); **slab S vs T96: +0.00432 / +0.02013 / +0.02791 deg against the 0.005 limit: MISSED at 0.8 and 0.95 R** (cause: the node set of T93's slab fit, above; T96's S is reproduced to 1e-5 with all nodes of U != 0). Under the pre-set rule **the class is NOT ISSUED** |
| C-A3 static A under the t64 loads vs the coupled mean U | slab 0.0000 at 0.4 .. 0.8 R, -0.0053 at 0.95 R (eps 0.2014), tip flap +6e-5: **MET** (A_t14: <= 0.0051) |
| C-B every B | stations rigid: max distortion 3.0e-11 / 8.1e-12 / 6.8e-12 deg; max (W_B / W_A - 1) -0.0329 / -0.0232 / -0.0102 (a constraint cannot soften): **MET** |
| C-BD unchanged BeamDyn tool vs the stored 0R t64 totals | 0.0 (bitwise) **MET**; C-rep A job 2 vs job 1: 0.0 **MET** |

## 4. Predicted against measured (README section 6; `tables.md` has every number)

| id | prediction | measured | verdict |
|---|---|---|---|
| P1 | S_B(0.6 R) inside +-0.0225, ALL and 1 m (S_A +0.3218 here, +0.3175 T96) | +0.3582 / +0.3623 | MISS |
| P2 | L_B(0.6 R) inside +-0.0225 (L_A +0.2671) | +0.3575 / +0.3571 | MISS |
| P3 | pair (b + c) gap inside +-0.0225 at 0.4 / 0.5 / 0.6 R, f_B >= 0.8 at 0.4 .. 0.7 R | gap +0.086 / +0.181 / +0.328 (ALL), +0.096 / +0.192 / +0.341 (1 m); f_B 0.267 / 0.199 / 0.150 / 0.323 (ALL) | MISS |
| P4 | torque state changes little, <= 0.02 at 0.4 .. 0.6 R | B - A <= 0.0143 (ALL), 0.0092 (1 m) | HIT |
| P5 | 0.8 / 0.95 R: valid split, |S_B|, |L_B|, |a_B| inside eps | valid split TRUE at ALL and 1 m; a_B inside eps (-0.008 / +0.019, -0.046 / -0.051); **S_B +0.593 / +0.720, L_B +0.593 / +0.693 (ALL) outside eps** | MISS (the part about the states HIT) |
| P6 | tip flap and tip edge move <= 1 % | flap -2.39 / -1.58 / -0.71 %, edge -4.17 / -2.22 / -0.94 % (ALL / 1 m / 4 m) | MISS at the two dense spacings |
| P7 | premise D_A(0.6 R) >= 0.16 deg | 0.148 deg (between 0.05 and 0.16) | MISS (by 0.012) |
| P8 | V1 - skin < 0.05 deg in A, < 0.02 in B at 0.4 .. 0.6 R | A: +0.035 / +0.030 / **-0.221**; B_all: +0.038 / -0.005 / **-0.177** | MISS |
| P9 | tip Mz: |B - A| <= 0.02; shear tips: >= 0.8 of the resolved beam effect | Mz: -0.0123 at 0.6 R (ALL), -0.0195 at 0.7 R (hit); shear tips: Fy shell +0.0057 (A) / +0.0032 (B_all) above the no-K baseline against the beam's -0.0141, shares -0.41 / -0.23; Fx shares 5.4 / 2.3 dominated by the torsion difference (not a clean ratio) | MISS |
| G1 | prior: S_B(0.6 R) in +0.20 .. +0.32 | +0.358 / +0.362 | MISS (the direction is right, the size is not) |
| G2 | prior: f_B(0.6 R) in 0.14 .. 0.35 | 0.150 / 0.116 | MISS (1 m below 0.14) |
| G3 | prior: D_A(0.6 R) < 0.10 | 0.148 | MISS |
| G4 | prior (addendum 1): |A - A_t14| inside eps | <= 0.0125 | HIT |

Hits 2 of 13 (P4, G4); my prior class (CONTRADICTED 55 % at 0.4 .. 0.7 R) is the outcome; at 0.8 / 0.95 R the prior "wild states become a valid split (60 %)" HIT and "S stays outside eps (65 %)" HIT.

## 5. The class (README section 7)

**Strict rule: not issued.** C-A2 (the slab S element of the stored-field check) missed at 0.8 and 0.95 R, so no class is issued at any radius; separately, ALL and 1 m both overreach P6 at every radius (tip flap -2.39 / -1.58 %, tip edge -4.17 / -2.22 %), so the pre-set would give "NOT DECIDED (overreach)" at every radius on S and on L (`tables.md`). The 4 m spacing stays inside the 1 % condition (flap -0.71 %, edge -0.94 %) but is a sensitivity, never a class.

**Descriptive reading of the same arithmetic (no gate applied, labelled so):**

| r/R | S_A | S_B ALL / 1 m / 4 m | q_S ALL / 1 m / 4 m | L_A | L_B ALL / 1 m / 4 m | q_L ALL / 1 m / 4 m | reading |
|---|---|---|---|---|---|---|---|
| 0.4 | +0.098 | +0.0995 / +0.1046 / +0.1305 | -0.02 / -0.07 / -0.33 | +0.052 | +0.099 / +0.100 / +0.115 | -0.91 / -0.93 / -1.22 | CONTRADICTED |
| 0.5 | +0.186 | +0.203 / +0.208 / +0.230 | -0.09 / -0.12 / -0.24 | +0.132 | +0.203 / +0.204 / +0.215 | -0.54 / -0.55 / -0.63 | CONTRADICTED |
| **0.6** | +0.3218 | +0.3582 / +0.3623 / +0.3758 | **-0.11 / -0.13 / -0.17** | +0.2671 | +0.3575 / +0.3571 / +0.3635 | **-0.34 / -0.34 / -0.36** | **CONTRADICTED** |
| 0.7 | +0.332 | +0.5045 / +0.5031 / +0.3869 | -0.52 / -0.52 / -0.17 | +0.423 | +0.503 / +0.495 / +0.494 | -0.19 / -0.17 / -0.17 | CONTRADICTED |
| **0.8** | -0.167 | +0.593 / +0.476 / -0.039 | n/a (the free residual is a cancelling pair of distorted states) | +0.331 | +0.593 / +0.487 / +0.432 | -0.79 / -0.47 / -0.30 | not a share question: see section 6 |
| **0.95** | -1.505 | +0.720 / +0.337 / -0.567 | idem (S: +0.52 / +0.78 / +0.62 by arithmetic, L: -1.84 / -1.10 / -0.46: the reads disagree) | +0.244 | +0.693 / +0.513 / +0.357 | | not a share question |

The **share of the shell-vs-beam linear twist difference recovered by rigid sections at 0.6 / 0.8 / 0.95 R** is therefore: 0.6 R none (S -0.11, L -0.34: it grows); 0.8 R none on L (-0.79 ALL), on S the arithmetic is meaningless (S_A is the residual of a distortion-cancelling pair, section 6); 0.95 R none on L (-1.84 ALL).

## 6. What rigid sections do outboard (M, T5f states, slab read, A -> B_all / B_1m)

| r/R | torque a (shell - BD0R) | bend state | shear state | pair gap b + c | f | valid split |
|---|---|---|---|---|---|---|
| 0.8 | -0.254 -> -0.008 / -0.046 | +8.13 -> -0.06 / +0.43 | -9.00 -> -0.39 / -0.94 | +0.164 -> +0.582 / +0.520 | 0.87 -> 0.54 / 0.59 | false -> true / true |
| 0.95 | -0.451 -> +0.019 / -0.051 | +1.93 -> -1.05 / -0.25 | -4.67 -> -0.11 / -1.19 | -0.892 -> +0.690 / +0.413 | 1.41 -> 0.68 / 0.81 | false -> true / true |

The free-shell outboard pair gap (+0.164, -0.892) was a cancellation of distorted states; with the section rigid it is +0.58 / +0.69 and continues the inboard profile. At 4 m spacing the states stay invalid (+5.1 / -6.0 at 0.8 R): the distortion has a wavelength below 4 m.

## 7. What it means for W1 - W3 and for D3 (D, derived by the README rule; nothing is measured in AeroDyn's frame)

* **W1 (0.6 R) linear term (+0.267, the shear-twist term)**: NOT a section-distortion property of the un-ribbed blade; q = -0.34 on L, and rigid rings make the box and slab reads coincide (-0.3977 / -0.3970 at 0.6 R, ALL; the free shell differs by 0.055) without moving the difference. It stays unexplained between the thin-wall content (A4 - A7 of the README) and load introduction (A2).
* **W2 / W3 (0.8 / 0.95 R)**: the free-shell difference is a mixture; its torsion part (a = -0.254 / -0.451) IS section distortion (formulation difference from a rigid-section beam), is of the opposite sign to the shear-twist carrier, and removing it makes the difference larger: with rigid rings L_B = +0.593 / +0.693 against +0.331 / +0.244 (ALL).
* **D3 (+2.025 pp U-rest, twist channel)**: by the README rule D3 changes by -q x (+0.437, +0.740, +0.291 pp) at radii classed SUPPORTED or PARTLY: none, so **D3 is not reduced by this unit**. A weaker derivation (T93's gains per degree of L, our chain, one mesh): a rigid-section shell would carry L = +0.358 / +0.593 / +0.693 at 0.6 / 0.8 / 0.95 R and widen the three terms to about +0.58 / +1.33 / +0.83 pp = +2.74 pp [D, weak]; the sign says distortion is not what puts the shell on the D3 side of the beam.

## 8. Misses, limits, NOT SHOWN

* Misses: section 4 (P1, P2, P3, P5 partly, P6, P7, P8, P9, G1 - G3); the first constraint (mine) and the one extra dev job; C-A2's slab element; the strict classes not issued; my numerical priors for S_B, f_B and D_A.
* Limits: one mesh (N20); one SONATA 0R build per station; T5f loads (older projector) for the states, t64 for the totals; the constraint is an assumption (rigid in-plane motion of whole rings incl. web rows, ring rotation = mean nodal rotation, warping and nodal rotations free): a free ring rotation would be weaker and was not run (singular for planar rings); the constraint stiffens the free-shell tip flap by 2.4 % and tip edge by 4.2 % at ALL (more than the 1 % allowed): bending is partly distortion-softened or the mean-rotation tie over-ties; **which, is NOT SHOWN**; the unit tip loads' beam effect (0.001 - 0.03 deg) is small against the torsion difference, so the shear tip shares are not clean ratios; the web realisation V1 is one of many statically equivalent realisations (it puts the whole shear wrench through the webs and moves the twist toward the beam; another realisation could move it elsewhere).
* NOT SHOWN: why V1 moves the 0.6 - 0.7 R twist by 0.2 - 0.3 deg and not the 0.4 - 0.5 R one; the T93 slab (skin + web) read on the constrained fields; wall-by-wall shear flow against the T97 solution (A4 / A6 / A7); the same test at N30; a free ring rotation; whether the 2 - 4 % stiffening is physical; any W / D row by a run; Zhou rows.
* Scratch outside the worktree, not removed: `$SCRATCH/l5_twoway/t98/` (BeamDyn work dirs), `$SCRATCH/tmp/t98/` (probes, smoke logs and JSON, the mutation copy `mut.2FKc`, job TMPDIRs `job-11796173`, `job-11796179`). `git status` shows only this unit's files plus untracked `tools/l5tw_t99_*.py`, which are not mine.

## 9. Files

`README.md`, `README_addendum1.md`, `README_addendum2.md`, `preset_sha256.txt`, `addendum1_sha256.txt`, `addendum2_sha256.txt`, `*_time.txt`, `blade_r0_noK1626.dat` + `blade_noK_sha256.txt`, `shell_{A_t14,A,B_all,B_1m,B_4m}.json`, `job1_shell_A.json`, `invalid_job1_shell_B_*.json`, `bd_r0_tip.json`, `bd_r0nok_tip.json`, `job-t98_run-11796173.out`, `job-t98_rerunB-11796179.out`, `sacct_*.out`, `jobid_*.txt`, `submit_time*.txt`, `result.json`, `tables.md`, `tests_*.out`, `ruff_final.out`, `RESULT.md`, `log_entry_proposed.md`; `tools/l5tw_t98_{core,run,report}.py`, `tools/tests/test_l5tw_t98_{constraint,report,states}.py`, `scripts/slurm/l5_t98_{run,rerunB}.sbatch`.
