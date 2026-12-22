# L5 T101b RESULT (2026-12-22): the shear-centre / coupling offset of the shell blade against the 0R 6x6 outboard of 0.7 R, and what it does to `P_rest` at 0.8 / 0.95 R

Pre-set, never edited: `README_b.md` (`preset_b_sha256.txt`, 16:58:26); `README_b_addendum1.md` (before job 1) and `README_b_addendum2.md` (after job 1 and the control, before job 2); the job scripts check all three hashes. **Specs covered: S5, S6, S12, S16** (as T101). **Linked S# not satisfied: `P_rest` at 0.8 / 0.95 R is not attributed; W2 and W3 stay PARTLY.** Tags: **M** measured (job), **D** derived, **G** prior. Mesh: N20 shell of run 11790528 (38485 nodes), one mesh; SONATA 0R, one build per station; T102's 0.4-0.7 R segments appear only as controls. NOT independently reviewed. No change of `src/`, `crates/`, the mesher, an existing tool or test, default, anchor, band, registry or store row; no coupled run; no commit.

**State at resume (session stopped on a quota limit).** Re-read from disk and `sacct`: job 1 `11796366` (`t101b_ctl`) had COMPLETED 0:0 in 00:07:12 and written `tb/bd.json` and the three z_L = 100 shell files; job 2 had not been submitted. Job 1 was NOT resubmitted. After the control was read (addendum 2) job 2 `11796393` (`t101b_out`) was submitted: COMPLETED 0:0, 00:07:22 (17:29:49 - 17:36:52). Both ran with one blocking `--wait`, `sequana_cpu_dev`, `--ntasks=8`.

## 1. Operator, controls (read before any outboard number)

Operator [M]: N20 shell, clamped root; `K` and `K_eff = K + K_G + K_SP`; the nearest physical ring to z_L made one rigid body (T100), all other 661 station rings (ring + web rows) rigid in their own plane (T98 `B_all`), groups touching the loaded ring dropped (1 per case: the ring's own); `T = T_ring @ T_rb`, `K_B = T^t K T`, exact elimination; a 1e4 N force along `h_hat` at six chordwise positions; rings at z 100.013 / 108.013 / 113.004 m (52 / 52 / 51 nodes). BeamDyn 0R, the T14 tip-load recipe (Fx, Fy 2e4 N, Mz 3e4 N m), preload ON = 7.56 rpm with the K_eff shell, OFF = rotor stopped (cone kept) with the K shell, full and K16 = K26 = 0 blade (`t98/blade_r0_noK1626.dat`): 36 runs, 0 failed (also at z = 113 m). `De = p0_shell - p0_BD`.

| control | pre-set limit | observed | verdict |
|---|---|---|---|
| C0 free shell + rigid load ring == T100's stored K_eff sweep | 1e-4 deg | 0.0 | PASS |
| C1 shell p0 ALL - T100 free, K 0.4-0.5 / 0.5-0.6, K_eff 0.4-0.5 / 0.5-0.6 | 0.0315 m (G prior 0.015) | -0.0031 / +0.0131 / -0.0081 / +0.0086 m | PASS, inside the prior (T100's prism: +0.009) |
| C2 BeamDyn z = 100, ON, full and noK vs `t98/bd_r0_tip.json`, `bd_r0nok_tip.json` | 1e-6 relative | 0.0 | PASS |
| C3 `e_BD` spread between usable levels | 0.005 m | 0.7-0.8 R: K 0.00504, K_eff 0.00451; inboard control segments 0.0022-0.0074 | K 0.00004 over, K_eff inside; the control segments exceed it (K_eff 0.0069 / 0.0074): `De` is formed per level with its own `e_BD`, the conversion uses the mean |
| gates: K_G translation residual, loaded ring rigid | 1e-6, 1e-9 | 3.35e-8; <= 8.6e-17 in all seven shell cases | PASS |

At z_L = 100 the segment 0.5-0.6 R reproduces T100: `De_Keff` +0.0881 m against T100's free-shell +0.0795 (difference +0.0086, C1).

## 2. Measured offsets [M], N20

`De(seg)` in m, per load station, ALL rings rigid (`report_b.md` has `p0_shell`, `p0_BD`, `p0_noK`, `e_BD`, `e_shell`). **Usable = loaded ring >= 6 m above the upper reading radius.**

| segment | op | z_L = 100 (lever) | 108 | 113 | usable levels | lever slope [m/m] | `De` at the production lever `l_eff` |
|---|---|---|---|---|---|---|---|
| 0.7-0.8 | K_eff / BD ON | +0.0120 (13.3) | +0.0574 (21.3) | +0.0752 (26.2) | 3 | **+0.0049** (residual 0.0042) | **+0.0158** at 13.7 m |
| 0.7-0.8 | K / BD OFF | +0.0172 | +0.0549 | +0.0886 | 3 | +0.0054 (0.0041) | +0.0180 |
| 0.8-0.9 | K_eff | beside (-0.0086, 1.2 m) | beside (+0.0173, lever 9.2 m, 3.1 m above the read) | **+0.0162 (14.1)** | **1** | none | +0.0162 as measured (`l_eff` 8.35 m) |
| 0.8-0.9 | K | beside | beside | +0.0154 | 1 | none | +0.0154 |
| 0.4-0.5 / 0.5-0.6 (controls) | K_eff | +0.1004 / +0.0881 | +0.1292 / +0.1242 | +0.1287 / +0.1445 | 3 | +0.0023 / +0.0044 | (T102's domain) |

Beside, never used for a class: 0.8-0.9 R at 108 m (3.1 m) and 0.9-0.95 R at 113 m (2.1 m: `De` +0.0233 K_eff, +0.0215 K); the 0.9-0.95 R segment at z_L = 100 (load below the read: `De` +36 m) and 0.8-0.9 R at 100 (load 1.2 m above the segment mid) are meaningless, listed in `report_b.md` as not usable. **The last 0.05 R of W3 (0.9-0.95 R) cannot be measured by this design under the 6 m rule: stated in the pre-set, confirmed.** Effective lever of the production loads (T5f means) [D]: 33.3 / 26.2 / 13.7 / 8.35 / 4.3 m for 0.4-0.5 / 0.5-0.6 / 0.7-0.8 / 0.8-0.9 / 0.9-0.95 R.

**What the numbers say [M].** (a) The shell's zero-twist position sits TOWARD the trailing edge of the 6x6's by +0.012 .. +0.016 m at the production lever in 0.7-0.8 R and +0.016 m (one level) in 0.8-0.9 R, 5 - 10 times smaller than inboard (+0.09 m at 0.5-0.6 R, +0.10 at 0.4-0.5 R, K_eff, z_L = 100): the offset difference that builds the pair is an inboard property, as the T101 S-d arithmetic suggested. (b) `De` grows with the lever in EVERY segment, preload on or off, by +0.0023 .. +0.0054 m per metre, 2.5 - 5 times my prediction: a bending-moment dependence of the shell's shear centre that a prismatic 6x6 does not have. (c) The preload part of the offset difference `De_Keff - De_K` at the production lever is -0.0022 m (0.7-0.8 R) and +0.0008 m (0.8-0.9 R): the preload does not carry the offset difference outboard (it does inboard: -0.027 m at 0.5-0.6, at the production lever 26 m), consistent with T101's `P_pre` being small there.

## 3. Predicted against measured

| id | prediction | measured | verdict |
|---|---|---|---|
| P0 | C0 1e-4, C1 <= 0.015, C2, C3 hold | 0.0, <= 0.0131, 0.0, K 0.00504 vs 0.005 | HIT, HIT, HIT, MISS by 0.00004 (K) |
| P1 | `e_BD` (ON) 0.7-0.8 in [-0.21, -0.13], 0.8-0.9 in [-0.19, -0.09] | -0.1680, -0.1349 | HIT x2 |
| P2 | `De_Keff` 0.7-0.8 at the three levels in [0, +0.08]; level mean about +0.035 | +0.0120, +0.0574, +0.0752; mean +0.048 | HIT x3 (the mean 0.013 above the central value) |
| P3 | lever slope 0.7-0.8 in [-0.0005, +0.002], central +0.0009 | **+0.0049** | **MISS** by 0.0029 |
| P4 | `De_Keff` 0.8-0.9 at 113 m in [-0.02, +0.05], central +0.016 | +0.0162 | HIT |
| P5 | preload part in [-0.005, +0.020] | -0.0022 (0.7-0.8), +0.0008 (0.8-0.9) at `l_eff`; control segment 0.5-0.6 R -0.0269 (outside, seen before the addendum) | HIT x2 outboard |
| P6 | converted K_eff increment of 0.7-0.8 R within +-0.03 deg of the stored +0.0947 | +0.0523 (miss -0.0424) | **MISS** |
| P7 | class of 0.7-0.8: O1 55 %, O2 15 %, O3 30 % | O3 | the 30 % branch |

11 hits and 3 misses of 14 items (P7 is a class prior, not counted).

## 4. The P_rest split at 0.8 / 0.95 R (README_b section 4; conversion `De / (-e_BD) x |dE_BD|`, D)

| segment | stored pair increment (T98, K_eff) | `P_pre` increment (T101) | converted K_eff | converted K | miss K_eff / K | class |
|---|---|---|---|---|---|---|
| 0.7-0.8 R | +0.0947 deg | +0.0241 | +0.0523 | +0.0547 | -0.0424 / -0.0160 | **O3, unattributed** |
| 0.8-0.95 R (the measured 0.8-0.9 `De` taken for the whole) | +0.1083 | +0.0211 | +0.1056 | +0.0950 | -0.0027 / +0.0078 | **O1 as pre-set, not robust** |
| sensitivity: the single level of 0.8-0.9 R moved to `l_eff` with the lever slope of 0.7-0.8 R | | | -0.0815 | -0.0989 | | O3 |

* **0.7-0.8 R: the offset difference explains 55 % of the pair increment** (+0.052 of +0.095 deg; K with the preload off: +0.055 of +0.071), by direct measurement at a lever (13.3 m) within 0.4 m of the production one (13.7 m): not an extrapolation. The remaining +0.042 deg of the K_eff increment is not carried by a shear-centre offset difference. Under the pre-set rule (|miss| > 0.03) the segment is O3: not attributed.
* **0.8-0.95 R: O1 by the pre-set rule, and I do not rely on it.** The segment has ONE usable level (113 m, lever 14.1 m) against a production lever of 8.35 m, so there is no lever line; at the measured level the conversion reproduces the stored increment to 0.003 deg (K_eff) and 0.008 (K), but the offset difference falls with the lever, and with the slope measured one segment inboard it would be negative at 8.35 m (sensitivity row: O3). The 0.9-0.95 R part is not measured. Counted in `U` as the rule says, flagged.
* **`U` (remainder after attribution; `P_rest` of T101: +0.4962 at 0.8 R, +0.5748 at 0.95 R):** `U(0.8) = +0.4962` (nothing attributed up to 0.8 R: 0.7-0.8 is O3, everything inboard is T102's / T100's), `U(0.95) = +0.4877` if the fragile O1 stands (+0.5748 if not). eps = 0.1288 / 0.2014: **the pair is not attributed at either radius.**

## 5. Class, and what completes it

**W2: PARTLY. W3: PARTLY.** The T101 rule (2.3) is unchanged; its clause "`P_rest` attributed iff |P_rest| <= eps" is applied to `U` as README_b states. The measurement moved the unattributed part, it did not remove it: of `P_rest(0.8)` = +0.496 deg, +0.071 is the 0.7-0.8 R increment (pair increment +0.0947 less `P_pre` +0.0241; the measured offset difference carries +0.052 of the pair increment and +0.042 is not carried) and the rest, **about +0.43 deg, is built inboard of 0.7 R** (D: 0.4962 - 0.0706); inboard of 0.4 R about +0.07 of it. T100 closed 38-57 % of the 0.6 R pair with offsets; T102 is working there. **Combined rule for the parent (README_b 4):** W2 becomes EXPLAINED iff the inboard increments attributed by T102 (and T100) make `U(0.8) = 0.4962 - inboard attributed <= 0.1288`, i.e. **at least +0.367 deg of the inboard `P_rest` attributed**; W3 iff `U(0.95) <= 0.2014`: at least **+0.287 deg** (+0.374 if the 0.8-0.95 R O1 does not stand). The numbers of this unit alone cannot do it.

**What would attribute the rest, exactly.**
1. *The inboard offsets* (T102): the 0.4-0.7 R segments at the production lever, with the same operator and the OFF / ON pairs; this unit's lever slopes (+0.002 .. +0.005 m/m) mean the production lever (26-33 m) must be used, not z_L = 100.
2. *Bend-twist coupling, not a shear-centre offset.* The 0.7-0.8 R increment is only 55 % offset: the pair `b + c` of T96 / T98 contains the bend state; a pure-moment sweep on the same rigid-ring operator (a flap and an edge bending moment applied through the rigid load ring, no shear, twist read per segment) against BeamDyn (K36 = K46 = K56 = 0 exactly) would measure the bend-twist part that this shear-force sweep cannot see. Prediction: it carries +0.03 .. +0.06 deg of the 0.7-0.8 R increment. Cost: no new operator code (the same composition; a moment instead of a force at the master), one dev job of about 8 min.
3. *A second usable level for 0.8-0.9 R and a usable one for 0.9-0.95 R*: needs a load ring at z >= 111 m + 6 m = 117 m, i.e. the tip (K66 7e4 N m^2 in the SONATA table: BeamDyn does not converge; the shell could, the beam comparison could not); or relax the 6 m rule with a validation on a segment where both exist (0.7-0.8 R: compare 6 m and 3 m results), one more shell job.
4. *Is the lever slope real or a BeamDyn artefact?* The BeamDyn tip runs are the nonlinear driver at full load (scale 1, as T14); a rerun at scale 0.01 separates a BeamDyn nonlinearity from the shell's bending-moment dependence of the shear centre (login-node size, minutes). NOT done: not among the two jobs of this unit.

## 6. What this does for W2 / W3 [D, M tags as above]

* The pair outboard of 0.7 R is mostly NOT a shear-centre offset difference: +0.016 m at the production lever against +0.09 m inboard. At 0.7-0.8 R the offset explains 55 % of the pair increment; the rest of the increment, and by the rule the 0.8-0.95 R increment (if O1 is fragile), is unexplained or not robust.
* The shell's shear centre moves toward the trailing edge with the lever (bending moment) at +0.0023 .. +0.0054 m/m in every segment 0.4-0.8 R, with and without the preload, relative to a prismatic 6x6: the largest single mechanism visible in the data; T100's chain item (iii) (+0.125 deg at 0.6 R, kappa_c) measured at levers of 15-37 m gave +0.0009 m/m: the two differ by a factor 4-5; the cause is not isolated (item 4 above is the first test).
* Consequence for the D rows: none changes. The effect of the unattributed pair on D3 stays as T101 gave it (derived +3.43 pp for the whole pair; the unattributed `P_rest` is about 84 % of it).

## 7. Misses, deviations, NOT SHOWN

* Misses: P3 (lever slope 5x), P6 (the 0.7-0.8 R closure), C3 for K by 0.00004, the 0.9-0.95 R segment not usable (pre-set limit), my P2 level mean (+0.035 against +0.048).
* Deviations (declared): (1) `tools/l5tw_t101_tb.py` changed after job 1 in two places, both in the login-node `control` / `report` commands (`_thetas` takes the stored readings of the record; the lever-transfer sensitivity row was added after job 2's numbers were read, without its own RED test; the sensitivity does not enter the class); the `shell` and `bd` job code is unchanged since the hash of addendum 1; (2) the session was interrupted between job 1 and the control; no number was read in between; (3) smoke runs on the login node before addendum 1 (declared there): 24 BeamDyn runs and a `--dry` assembly, none of their numbers read.
* NOT SHOWN: the 0.9-0.95 R increment; a lever line for 0.8-0.9 R; the bend-twist part (item 2); whether the lever slope is physical (item 4); N30 (the rigid-ring operator exists at N20 only); the free shell outboard (reads invalid); the production loads themselves (only through `l_eff`, a resultant lever); anything inboard of 0.7 R beyond the controls; the conversion's equal-V and equal-GJ assumption per segment (T98's torque state `a_B` is inside 0.02 deg of BeamDyn's at 0.8 / 0.95 R, which supports it there).
* Scratch outside the worktree, not removed: `$SCRATCH/l5_twoway/t101b/` (BeamDyn cases), `$SCRATCH/tmp/t101b/` (job TMPDIRs), `$SCRATCH/tmp/t101b_smoke/` (login-node smoke).

## 8. Checks

* `scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t101_tb.py tools/tests/test_l5tw_t101_budget.py tools/tests/test_l5tw_t101_bd.py -q`: 42 passed in 2.94 s (`tests_final_b.out`); RED of the new tests: `tests_red_tb.out` (module absent), GREEN `tests_green_tb1.out`, `tests_green_tb2.out`.
* `scripts/aeroenv.sh ruff check tools/l5tw_t101_*.py tools/tests/test_l5tw_t101_*.py`: All checks passed.
* `sbatch --wait ... scripts/slurm/l5_t101_tb1.sbatch`: 11796366 COMPLETED 0:0 00:07:12; `... l5_t101_tb2.sbatch`: 11796393 COMPLETED 0:0 00:07:22.
* `l5tw_t101_tb.py control`: C0, C1, C2, gates pass; `... report`: `tb/report_b.{md,json}`.
* `sha256sum -c preset_b_sha256.txt b_addendum1_sha256.txt b_addendum2_sha256.txt`: all OK before job 2.

## 9. Files

`README_b.md`, `README_b_addendum{1,2}.md`, `preset_b_sha256.txt`, `b_addendum{1,2}_sha256.txt`, `b_*_time.txt`, `b_submit_hashes*.txt`, `tb/{bd.json, shell_*.json, control_b.json, report_b.{md,json}}`, `job-t101b_{ctl,out}-*.out`, `sacct_b{1,2}.out`, `control_b_run.out`, `report_b_run.out`, `tests_{red_tb,green_tb1,green_tb2,final_b}.out`, `ruff_final_b.out`, `RESULT_b.md`, `log_entry_proposed.md` (T101 + T101b; the T101-only version kept as `log_entry_proposed_T101_only.md`); `tools/l5tw_t101_tb.py`, `tools/tests/test_l5tw_t101_tb.py`, `scripts/slurm/l5_t101_tb{1,2}.sbatch`.
