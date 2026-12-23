# L5 T107 RESULT: the coupled N20 run 11796547 (both follower keys on) READ as the pre-set and its addendum 1 prescribe

Written 2026-12-23. Mesh for EVERY number below: the N20 chord-scaled merged mesh of run 11790528 (`chord_divisions=20 span_aspect=1 min_band_elements=2 skin_reference=mid tip_cap=True web_min_thickness=0.001`), ONE mesh; the D rows have no N30 point; nothing is mesh-converged (AGENTS physics discipline 9). Nothing of the pre-set, the addendum, any band / tolerance / gate / class rule / default / anchor / registry / store row / `src/` / `crates/` / AGENTS.md / skill was changed. No amendment was needed: the procedure ran as written.

## 1. Hash checks (before any number of the run was read)

| file | sha256 computed | expected | verdict |
|---|---|---|---|
| `logs/l5_twoway/t107/README.md` (pre-set) | `49795e00d785b6054bb0630ef300c20fe8ae55c0713752aa91eeb6ce26d267f7` | `preset_sha256.txt` (2026-12-22T19:48:50-03:00) and addendum 1 section header | MATCH |
| `logs/l5_twoway/t107/README_addendum1.md` | `8a664e49446e24a6c97817a89d0c252b8f97e88532f20b102a1b915fc88a63ac` | `addendum1_sha256.txt` | MATCH |

Both re-computed at the end of the task: unchanged. The tool and sbatch are the ones of commit 0b4e5bcf (in HEAD 65033684; working-tree copies of `tools/l5tw_t107_read.py`, `tools/l5tw_t107_replay.py` equal their HEAD blobs: the sbatch refuses otherwise, exit 3).

## 2. Health and provenance gates (addendum steps 0 and 2; `read/gates/`, `read/result/read.md`)

Step 0: `sacct -j 11796547 -X`: `COMPLETED|0:0`, 05:14:47, `sequana_cpu`; all named files exist.

| gate | result |
|---|---|
| G-S job COMPLETED 0:0 | PASS |
| G-H health (T61 rule vs run 11790528 + T51 drift) | PASS: 6000 windows to t = 60 s, converged 5999 (minimum 5999 = reference 6000 - 1; the pre-set's literal 5997 is that rule on 5998, addendum G), mean iterations ratio 1.0283 (limit 1.5), non-finite 0, growth 0.99997 (limit 1.001), drift power -4.2e-07, thrust -2.1e-07, torque -4.2e-07 (limit 1e-4) |
| root-search failures | `bem_fsi_results/bem_root_failures.csv` EXISTS with 428 rows in 52 windows: 40 with Converged = 1, all at start-up t = 0.06-0.48 s; 388 with Converged = 0, last at t = 50.69 s (1 row at t >= 46). In the read window (54-60 s): 0 rows. The T61 rule (a converged failure at 54-60 s = NOT HEALTHY) is not triggered. NOTE: the tool prints the status "recorded, none"; that label means "none in the read window", NOT "header only": 428 rows are recorded and outside the window they are counted, not failed (addendum section 6). The reference run 11790528 has no such file (unknown, not zero). `fluid.log` carries 9730 "NaNs at 52/53" lines (reference 9408): the strip 52/53 NaNs of T62, not a csv non-finite value. |
| G-P1 `proof.out` `T107 PROOF OK`; case diff only the two key lines | PASS |
| G-P2 construction line `bem.deformed_moment_axis on` | PASS (1 line) |
| G-P3 `bem_sectional.csv` last revolution (794 windows) provenance columns equal, tip departure from reference slope > 5 deg | PASS (minimum tip departure 12.15 deg, 0 bad windows) |
| G-P4 `case/fluid.yaml` = committed `t107_n20/fluid.yaml` | PASS (3389 bytes, byte equal) |
| G-R2 rigid twin of the run's keys = pre-set replay `rigid/full` (6676226.4 N m, 829657.5 N per blade) at 1e-9 | PASS |
| G-R2b the same against the run's own replay | PASS |
| G-T65 measure / flex / table `failed_gates` | PASS (empty); G1' flexible nodal vs csv: torque 3.1e-08, thrust 5.6e-08 |
| G-C T103 table gates on this field (G-N0 x8, G-dir) | PASS |
| G-B0a ring twist re-read vs the run's csv | PASS (0.0012 deg at the station, 0.0013 deg over the strips) |
| strip identity (reported, not a gate): 3.995e-07 against the pre-set 1e-9 | recorded limit 1e-6 PASS; known to fail 1e-9 (addendum 5); guards the lever split, not D1-D3 |

Every gate passed: all rows below are T107 results (N20, one mesh).

## 3. Rows (addendum 3 definitions; judged against q0 style 0R, band / rule as pre-set)

D rows: nodal at X + U for flexible AND rigid, the rigid twin built from the run's own `case/fluid.yaml` (both keys on): rotor nodal power / torque / thrust flex 15.4271 MW / 19.4867 MN m / 2.23328 MN, rigid 15.8563 MW / 20.0287 MN m / 2.48897 MN (`read/nodal/table.md`). D = 100 (flex - rigid) / rigid, in pp. The D rows are judged by attribution (gap to q0 0R in pp of rigid, `resolved` above 0.2 pp; L185 (1)); the 5 % colour of the T65 tool (against q0 style 2) is a diagnostic.

| row | definition | ours | q0 0R | gap to 0R (pp) / rel | class vs 0R | pre-set prediction (centre / band) | measured - centre | pre-set class |
|---|---|---|---|---|---|---|---|---|
| D1 | NODAL at X + U (reported) | **-2.7068** | -3.8421 | **+1.1352 pp** | resolved+ (T65 5 % colour vs style 2: RED) | N2 -3.0299; point -2.9707; HIT +-0.06, contradicted > 0.12 | **+0.3231** (+0.2639 from the point) | **CONTRADICTED** |
| D2 | NODAL at X + U | **-2.7060** | -3.8421 | +1.1360 pp | resolved+ | `|D1 - D2| <= 0.02` | D1 - D2 = 0.0008 | rule not triggered |
| D3 | NODAL at X + U | **-10.2731** | -12.4287 | **+2.1556 pp** | resolved+ (colour RED) | -10.6714 (printed -10.69; Note B point -10.7030); HIT +-0.06, contradicted > 0.12 from -10.6714 and from -10.703 | **+0.3983** from -10.6714; +0.4299 from -10.703 | **CONTRADICTED** (both rules) |
| D1 = D2 | AeroDyn's definition C (C2 cell + own hand-off, note E) | **-3.1095** (C2 -3.1304 + 0.0209) | -3.8421 | g_C **+0.7326 pp** | resolved+ | -3.4379, HIT +-0.06; g_C +0.43 +- 0.12 | +0.3284 | **CONTRADICTED** (g_C outside the band) |
| D3 | definition C | **-10.2731** | -12.4287 | +2.1556 pp | resolved+ | gap +1.75 +- 0.12 | +0.4056 | **CONTRADICTED** |
| D1 / D2 | CCBlade integral (diagnostic, not a verdict) | -3.4463 | -3.8421 | +0.3957 pp | resolved+ | -3.669 +- 0.06, contradicted > 0.12 | +0.2227 | CONTRADICTED (diagnostic) |
| D3 | CCBlade integral (diagnostic) | -10.2705 | -12.4287 | +2.1582 pp | resolved+ | not predicted | -- | -- |
| P1 / P2 / P3 | T64 table def., CCBlade integral, flexible | 15.2851 MW / 19.3072 MN m / 2.23333 MN | 15.274 / 19.293 / 2.175 | +0.07 % / +0.07 % / +2.68 % | PASS / PASS / PASS | 15.2499 / 19.2627 / 2.2226 +- 0.3 % | +0.0352 / +0.0445 / +0.0107 | HIT / HIT / **INSIDE-NEITHER** (P3: +0.48 % vs +-0.3 %); no verdict leaves PASS |
| R1-R3 | rigid, CCBlade integral | 15.8307 / 19.9963 / 2.48896 | 15.884 / 20.064 / 2.4837 | -0.34 / -0.34 / +0.21 % | PASS x3 | identical to T64 (1e-9 rel.) | 0.0000 | HIT x3 |
| F1 tip flap | T64 table def. | 13.9495 m | 13.608 | +2.51 % | PASS | 13.826 +- 0.10, contradicted > 0.2 | +0.1235 | INSIDE-NEITHER |
| E1 tip edge | T64 table def. | -1.43459 m | -1.4343 | +0.02 % | PASS | -1.4363 +- 0.02 | +0.0017 | HIT |
| W1 / W2 / W3 | twist 0.6 / 0.8 / 0.95 R, production ring read | -0.3840 / -2.1304 / -4.1877 deg | -0.9710 / -2.5525 / -3.8499 | -60.5 / -16.5 / +8.8 % | diag RED- / diag RED- / RED+ | -0.4097 / -2.2104 / -4.3327 +- 0.03 / 0.05 / 0.05 | +0.0257 / +0.0800 / +0.1450 | HIT / INSIDE-NEITHER / INSIDE-NEITHER; no row PASS (contradiction rule not triggered) |
| W1 / W2 / W3 box_skin read of this field (beside, no verdict row; NOT a coupled box_skin run) | `l5tw_t107_read.py boxskin` | -0.4771 / -1.8390 / -3.2340 deg | -- | -- | -- | -0.504 / -1.911 / -3.339 +- 0.10 | +0.0269 / +0.0720 / +0.1050 | HIT / HIT / INSIDE-NEITHER |

Beside (not judges): against q0 style 0 the D1 / D3 gaps are +1.2074 / +2.0865 pp, against the stored style-2 q0 +1.2550 / +1.8983 pp; the T65 table's "stored ref" column (OpenFAST t3 at DT 0.01, which carries the tight-coupling time-step artefact of T44) puts D1 = -2.7261 and D3 = -11.7799: it is history, not the reference the reading judges by. Twist ring - box offsets of this field +0.0936 / -0.2906 / -0.9526 deg (pre-set transplant +0.0939 / -0.2990 / -0.9942).

## 4. Predicted against measured: misses reported as misses

Against the pre-set's own contradiction rules (section 5, last column; evaluated by `evaluate` in the tool):

* **D1 = D2 nodal: CONTRADICTED.** Measured -2.7068 against N2 -3.0299 (HIT bound 0.06, contradicted above 0.12): **+0.323 pp**, 2.7 times the contradiction limit. The gap to q0 0R is **+1.135 pp** against the predicted +0.87 (+0.81 at the replay value). The sign claim of the pre-set (above the reference) held; its size did not.
* **D3 nodal: CONTRADICTED**, +0.398 pp from -10.6714 and +0.430 from -10.703 (the direction-only run). The pre-set's rule "thrust moved by the axis option" is triggered by its letter; see the diagnosis below: the axis step on D3 in the replay of this run's own field is exactly 0.0.
* **D1 / D3 definition C and the CCBlade-integral diagnostic: CONTRADICTED** (g_C +0.7326 against +0.43 +- 0.12; D3_C gap +2.156 against +1.75 +- 0.12; integral -3.446 against -3.669 +- 0.06).
* Not contradicted: P1-P3 (verdicts PASS; P3 INSIDE-NEITHER by its +-0.3 % tolerance), R1-R3 (identical to T64), F1 (INSIDE-NEITHER, +0.12 m; inside the 0.2 m limit), E1, W1 (HIT), W2 / W3 (INSIDE-NEITHER; no row turned PASS), box reads (HIT / HIT / INSIDE-NEITHER).
* Note A (D1 point on the edge of its HIT band) and Note B (D3 point -10.703) of addendum 1 did not decide anything: D1 is 0.32 pp away from the band centre, the D3 class is the same for either point.

**Where the miss sits [M], from the tool's own replay of THIS run's mean field (`read/replay_own.json`, nodal at X + U, flexible and rigid twin in the same option state, 24 azimuths):**

| state | D1 on 11790528's field (pre-set replay) | D1 on this run's own field | D3 on 11790528's field | D3 on this run's field |
|---|---|---|---|---|
| dead (off, off) | -4.3574 | -4.0583 | -11.1513 | -10.7609 |
| follow (direction) | -2.4626 | -2.1665 | -10.6714 | -10.2649 |
| full (direction + axis) | -3.0299 | -2.7278 | -10.6714 | -10.2649 |
| step direction D1 / D3 | +1.8948 / +0.4799 | +1.8918 / +0.4959 | | |
| step axis D1 / D3 | -0.5672 / 2e-14 | -0.5613 / 0.0 | | |

* The projector steps the pre-set transplanted from T103 are reproduced on the new field (direction D1 +1.892 against +1.895, axis D1 -0.561 against -0.567, rigid torque with the axis +0.1707 %, axis step on D3 zero). The own hand-off (coupled nodal minus the replay of this run's own `full` cell) is **+0.0209 pp D1, -0.0082 pp D3**: the static replay of a field is a sufficient model of its own nodal torque (what README 6.4 asked to read first). Coupled D1 -2.7068 = own replay -2.7278 + 0.0209.
* What was not modelled by the pre-set is the FIELD: the coupled run's mean field differs from 11790528's in the sense that the dead cell moves by **+0.299 pp (D1) and +0.390 pp (D3)** (the pre-set transplanted the direction-only run's hand-off 0.059 / -0.032 as `h`; the realised `h` against N2 is +0.323 / +0.398, `against_n2` in the tool). The same shift is in the rows beside: tip flap 13.9495 m against the predicted 13.826, twist 0.95 R -4.188 against -4.333, thrust (P3 +0.48 % above the predicted).
* Cross-run arithmetic (two different jobs, so not an isolated effect): the coupled D1 of the direction-only run 11791380 is -2.40345; this run's is -2.70683: the realised change from adding the axis key is **-0.303 pp**, 53 % of the replay's -0.567 pp step. D3 moved from -10.703 to -10.273 (+0.430) although the axis step on D3 is 0.0 in the replay.
* WHY the field moved with the axis key (the structure's response to the changed moment, the load feedback) is NOT shown here: there is no coupled run with the axis key alone, no N30 and no control repetition (NOT SHOWN, section 6).

**State of the D rows against the resolution rule (L185 (1)):** the production run was -0.494 pp BELOW q0 0R in D1 (pre-set section 5: -4.336 against -3.842); the completed follower puts the nodal D1 **+1.135 pp ABOVE** it (resolved+, > 0.2 pp), D2 +1.136, D3 +2.156 above. In AeroDyn's definition (C) the D1 gap is +0.733 pp. The two projector corrections reproduce their expected steps but D1-D3 do NOT close against style 0R in either definition; the arm term of the linear shell (-0.41 pp, T103) stays inside the nodal number. D3 and the twist rows keep the structural-field cause of T105 / T106 (not touched by this task).

## 5. What the result may and may not say

It measures, on one coupled N20 run, the effect of `bem.deformed_load_direction` + `bem.deformed_moment_axis` on D1-D3. It does not show a mesh-converged delta (N20 only; the S6 band is not available for any row), does not change the production defaults, the twist estimator (`ring` stays; the box_skin reads are beside) or any band, and does not close L5. The torsion declaration with its bound is the user's closing step (L233 decision, L224 "No aceptar todavia" stands).

## 6. NOT SHOWN

* Why the coupled field moved by +0.30 / +0.39 pp (dead cell) with the axis key: no run with the axis key alone, no control repetition of the run, no N30 point.
* Any mesh other than N20; any convergence of any term; the arm term; the AeroDyn twin with one switch per case.
* A coupled `box_skin` run (the box reads are a read of this run's field, no load feedback of the changed twist).
* Root-search failures of the reference run 11790528 (file absent: unknown); whether the 388 non-converged failure rows up to t = 50.69 s (sub-iterations) affect the read window beyond the T61 criterion (the rule only fails converged rows at 54-60 s).
* The T92 flags of q0 0R travel with every q0 0R number: control CO not met as pre-set, K symmetrised at eta 0.50 (SONATA mesh not converged there), OpenFAST q0 first-order Richardson of four DT, one SONATA build per station.
* An independent review of the reading tool and of this reading.

## 7. Jobs and files

Jobs (run): 11796547 COMPLETED 0:0, 05:14:47, `sequana_cpu` (the run; not submitted by this task). Reading jobs (all COMPLETED 0:0, `sequana_cpu_dev`, snapshot `$SCRATCH/tmp/l5_t107/readsnap`, COMMIT `650336848b9ae4a379dd3da44920cda373cbec67`, src equal to the run's own snapshot, `.so` md5 `8d1ae33ad5c32e2b6310420b5b270fb6`): 11797281 `t107_long` (T61 long read, 2:19), 11797283 `t107_measure` (5:16), 11797297 `t107_flex` (0:11), 11797298 `t107_replay` (~5 min), 11797302 `t107_defc` (4:17), 11797305 `t107_boxskin` (0:12), 11797308 `t107_table` (<1 min). Seven jobs, submitted one or two at a time (never more than 3 of mine at once): `AssocMaxSubmitJobLimit` refused submissions while the user's three pending jobs of other units and T113's job held the slots (retried every 15-20 s; `read/submit_chain.sh` and `read/submit_chain.out` hold the retry loop of the second half; the longest wait was about 6 min); the login-node steps (gates, read) ran directly. Other units' jobs were not touched.

Files written (all under `logs/l5_twoway/t107/`): `RESULT.md` (this file); `read/gates/{gates.json,health_t22.json,health_t61.json,health_t61.out}`, `read/gates.log`; `read/long/` (T61 long read products: `means.npz`, `report.json`, `table.json`, `health.json`, `rebase/`, ... and its slurm log); `read/nodal/{measure.json,flex.json,table.json,table.md}`; `read/replay_own.json`; `read/defc/{replay_defc.json,table_defc.json}`; `read/boxskin.json`; `read/result/{read.md,read.json}`, `read/result.log`; `read/job-t107_*-<id>.out` (six); `read/submit_chain.{sh,out}`. Scratch outside the worktree: `$SCRATCH/tmp/l5_t107/readsnap` (frozen read snapshot), `$SCRATCH/tmp/l5_t107_read/job-<id>/` (job TMPDIR, one per job), `$SCRATCH/tmp/l5_t61long` (the long read's own). Nothing committed, pushed or formatted; `odd/tasks/l5-two-way.md` not edited.

## 8. Ready-to-paste log entry (draft; number to be fixed at paste: the last entry present is L242, T113 / T112 may take L243)

- L243 (2026-12-23, T107, worker; S5 S7 S10; follows L234; READ of the coupled N20 run 11796547 by the pre-set `logs/l5_twoway/t107/README.md` (sha256 `49795e00d785b6054bb0630ef300c20fe8ae55c0713752aa91eeb6ce26d267f7`, checked: MATCH) and its addendum 1 (sha256 `8a664e49446e24a6c97817a89d0c252b8f97e88532f20b102a1b915fc88a63ac`, checked: MATCH), with the prepared tool `tools/l5tw_t107_read.py` and `scripts/slurm/l5_t107_read.sbatch` (commit 0b4e5bcf, snapshot of HEAD 65033684; nothing designed anew, no amendment needed, no band / tolerance / gate / class rule / default / anchor / registry / store row / src / crates / AGENTS.md / skill touched; not independently reviewed; products in `logs/l5_twoway/t107/read/`, reading in `logs/l5_twoway/t107/RESULT.md`). Run 11796547 (`bem.deformed_load_direction` and `bem.deformed_moment_axis` on) COMPLETED 0:0 in 05:14:47 (`sequana_cpu`); reading jobs 11797281 (long), 11797283 (measure), 11797297 (flex), 11797298 (replay), 11797302 (defc), 11797305 (boxskin), 11797308 (table), all COMPLETED 0:0; the order of the submissions was bounded by `AssocMaxSubmitJobLimit` (one at a time). ONE MESH (N20 chord-scaled merged mesh of run 11790528); nothing mesh-converged. GATES all PASS: G-S; G-H HEALTHY (6000 windows to 60 s, converged 5999 = minimum, iteration ratio 1.028, non-finite 0, growth 0.99997, drift <= 4.2e-07); `bem_root_failures.csv` EXISTS with 428 rows (40 converged at start-up 0.06-0.48 s, 388 non-converged up to t = 50.69 s), 0 in the read window 54-60 s (the tool's label "recorded, none" means "none in the read window", not "header only"); G-P1..G-P4 (proof OK, case diff only the two key lines, construction line, `load_cone` / `moment_axis_cone` columns equal in 794 windows with the tip 12.15 deg off the reference slope, `case/fluid.yaml` byte equal to the committed one); G-R2 / G-R2b (the rigid twin of the run's own keys equals the pre-set replay cell and the run's own replay); G-T65 (G1' 3.1e-08 / 5.6e-08); G-C; G-B0a. ROWS (judged against q0 style 0R; D rows by L185 (1), gap in pp of rigid; definition stated for each): D1 nodal at X + U **-2.7068** (gap to 0R **+1.135 pp**, resolved+; the production run was -0.494 pp below), D2 nodal -2.7060 (+1.136 pp), D3 nodal **-10.2731** (+2.156 pp), D1 = D2 in AeroDyn's definition C -3.1095 (g_C **+0.733 pp**), D3 C gap +2.156 pp, CCBlade integral D1 = D2 -3.4463 (diagnostic, +0.396 pp); P1-P3 15.2851 MW / 19.3072 MN m / 2.23333 MN PASS (+0.07 / +0.07 / +2.68 %); R1-R3 identical to T64 PASS; F1 13.9495 m PASS (+2.51 %); E1 -1.4346 m PASS (+0.02 %); W1 / W2 / W3 ring -0.384 / -2.130 / -4.188 deg diag RED- / diag RED- / RED+ (no row turned PASS); box_skin reads of the same field (beside, not a coupled box_skin run) -0.477 / -1.839 / -3.234 deg. PREDICTED AGAINST MEASURED (the pre-set's own classes): D1 nodal **CONTRADICTED** (-2.7068 against N2 -3.0299: +0.323 pp, limit 0.12; the point -2.97 was missed by +0.264), D3 nodal **CONTRADICTED** (+0.398 / +0.430 pp), D1_C, D3_C and the CCBlade-integral diagnostic CONTRADICTED; D1 vs D2 0.0008 pp (rule not triggered); P1 / P2 / R1-R3 / E1 / W1 / box W1, W2 HIT; P3, F1, W2, W3, box W3 INSIDE-NEITHER; no P row left PASS, F1 inside 0.2 m, no W row turned PASS. WHERE THE MISS IS [M]: the replay of this run's OWN field reproduces the steps the pre-set transplanted (direction D1 +1.892 against +1.895, axis D1 -0.561 against -0.567, axis D3 0.0, rigid torque with the axis +0.1707 %) and the own hand-off is +0.021 / -0.008 pp, so the static replay models the nodal torque of its own field; what the pre-set did not model is the FIELD of the coupled run: its dead cell is +0.299 (D1) / +0.390 (D3) pp above that of run 11790528's field (the transplanted hand-off was +0.059 / -0.032, the realised one against N2 +0.323 / +0.398). Across jobs the axis key moved the coupled D1 by -0.303 pp (11791380 -2.40345 -> -2.70683), 53 % of the replay's -0.567, and D3 by +0.430 although the replay's axis step on D3 is 0. WHY the field moved with the axis key is NOT SHOWN (no run with the axis key alone, no repetition, no N30). RESULT: the two projector corrections do what the replay says on a given field, but D1-D3 do NOT close against style 0R in either definition (nodal D1 +1.14 pp above it, definition C +0.73 pp); the arm term of the linear shell (-0.41 pp) and the structural-field cause of D3 and the twist rows (T105 / T106) are not touched. Does not accept L5, change the production defaults, the twist estimator or any band; the torsion declaration with its bound remains the user's closing step. NOT SHOWN: the cause of the field shift, any mesh other than N20, a coupled box_skin run, the root failures of the reference run (file absent: unknown), an independent review.

T107 task-line status update (replace the status field `implemented (L234; 8ee8b4ff; independently verified, no blocker for the commit), coupled N20 run 11796547 SUBMITTED, not read` by):

`READ (L243; run 11796547 COMPLETED 0:0 05:14:47, all gates PASS, HEALTHY; reading jobs 11797281 / 11797283 / 11797297 / 11797298 / 11797302 / 11797305 / 11797308; N20 one mesh; not independently reviewed): D1 nodal -2.7068 (+1.135 pp above q0 0R, resolved+), D2 -2.7060, D3 nodal -10.2731 (+2.156 pp), D1 definition C -3.1095 (g_C +0.733 pp): D1 / D3 CONTRADICTED against the pre-set (+0.323 / +0.398 pp from the replay of the predecessor field), P / R / E1 / W1 HIT, P3 / F1 / W2 / W3 INSIDE-NEITHER; the projector steps reproduce on the run's own field (hand-off +0.021 / -0.008 pp), the miss is the coupled field (cause NOT SHOWN); D1-D3 do not close against style 0R; no band, default or anchor changed`
