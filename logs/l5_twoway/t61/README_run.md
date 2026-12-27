# L5 T61 long run (odd/tasks/l5-two-way.md T61; S5, S11): coupled rated two-way rerun, N20, 60 s, with `bem.twist_estimator: box_skin` (follower loads OFF)

Question: the production section-rotation estimator (`ring`) carries the local rotation of the trailing-edge panel, near-critical under centrifugal pre-stress (L156 / L159: 4.8x between two codes), while the box read differs 5 % (L159). `box_skin` (README.md section 2: the skin between the outer shear-web junctions, ring fallback; NOT the T53 `box`, README.md section 1) removes the panel from the twist the BEM receives.
What is NOT shown anywhere: a coupled 60 s result with it. The one-pass static effect is in `README.md` section 9 (`onepass.md`); this run measures the coupled change on the same N20 mesh. **The production default is not changed by this run or by the key.** Nothing in this file is a result until a section 6 ("Results") exists; sections 0-5 were written BEFORE the job was submitted.
Written 2026-12-16 by a worker, before any commit of T61 and before submission. No change under `crates/`.

## 0. The run: the T51 recipe, copied exactly, with ONE difference

| item | value |
|---|---|
| reference | run 11786724 (T51: `$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724`, COMPLETED 0:0), its read `logs/l5_twoway/t51/{table.md, report.json, rebase/table.md, health.json}` |
| case | merged N20 coned mesh, `bem.tilt -6`, `bem.precone -4` (`cone_structure true`), `shear_exp 0`, gravity off, `bem.structural_velocity` on, `kg_use_deformed_coords false`, coupling limit 1e-6, 60 s; `deformed_twist`, `deformed_radius`, `deformed_precurve`, `deformed_presweep` true as in T51; `deformed_load_direction` NOT set (follower loads off: the T59 effect is measured separately) |
| the ONE difference | `twist_estimator: box_skin` under `bem:` in `fluid.yaml`, on the line after `deformed_twist`. The source tree differs too, by construction: the T61 commit instead of 4e8b57f4 (T51's snapshot): the `src` difference is the default flip of the presweep key (T51's case already writes it explicitly), T58's key (absent here), T61's key |
| generator | `scripts/slurm/l5_t24_tight.sbatch` with T51's variables `WF=false MAXT=60 SV=true KGU=false CONVLIM=1e-6 TAG=n20_sv_tight60_box_kgu_false N=20 CONE=true OUT=t61 PRESWEEP=true`, plus the default-off variable `TWEST=box_skin`; unset, the generated case is byte-identical to T51's (checked: `logs/l5_twoway/t61/dry_off.log`, `case_diff_vs_t51.txt`) |
| submission wrapper | `scripts/slurm/l5_t61_long.sbatch` (md5 / COMMIT check of the snapshot, the in-job proof, then `exec` of the generator) |
| snapshot | `$SCRATCH/tmp/l5_t61long/snap` = `git archive <COMMIT> src tools/l5tw_t5_cases scripts/aeroenv.sh` + `COMMIT` + the `.so` of T34 (section 5) |
| `.so` | **md5 8d1ae33ad5c32e2b6310420b5b270fb6** (T34's, identical to T51's / T59's). Valid because the Rust tree is unchanged by T58-T61 (`git rev-parse <COMMIT>:crates` = 593ad63de1e06591695cc16782e8bdc1dd152540, the tree of T51 / T59) |

**Case diff (login-node DRY generation from the working-tree snapshot, `case_diff_vs_t51.txt`)**: `solid.yaml` and `precice-config.xml` byte-identical to run 11786724's `case/`; `fluid.yaml` differs by exactly one line:
```
45a46
>   twist_estimator: box_skin   # T61 (S5 S11): section rotation read on the skin between the outer web junctions (not the T53 box); ring fallback where there is no junction window
```
The knob needs a snapshot that carries the key: with `TWEST=box_skin` the generator stops (exit 2) if `$SNAP/src/aeroelast/solvers/bem/fsi_participant.py` does not mention `twist_estimator` or if `TWIST` is not true, and (exit 3) if the line did not reach the generated file.
**In-job proof** (`l5_t61_long.sbatch`, before the long run, exit 4 if any line fails): `tools/l5tw_t46_frame_rerun.py proof ... --label T61 --require-presweep` (imports from the snapshot, CCBlade precone +4 / tilt +6, rigid twin vs the stored T23 record, presweep path) and the estimator line (`T61 PROOF estimator OK`: the case selects `box_skin` through the snapshot's `twist_estimator_mode`, follower loads off). The participant itself logs, at start-up, which strips fall back to the ring read (README.md section 9: strips 0-3, 37 and 48-52 on this mesh, 10 of 53).

## 1. Mesh statement (AGENTS.md rule 9)

Both `fluid.yaml` and `solid.yaml`: `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001` (N20 chord-scaled, merged mesh; no `V2_BLADE` / `GMSH` / `IEA15` / `MESH` override in the shell), the mesh of T46, T51, T59 and the reference.
Convergence evidence per quantity as in T51 / T46 (flap tip, edge, W and the integral means converged N20 vs N30 for 12 of 16 quantities; the production twist at 0.8 R and the three rigid-slab twists OUTSIDE the N20-N30 band, declared limitation). T53: the production twist and `box` at 0.95 R are not mesh converged either, and `skin_between_arc` (the `box_skin` definition) moves +0.0542 deg between O20 and O30 against a 0.0367 deg band (T53 section 3). **This run measures a CHANGE between two runs on the same N20 mesh, same mesher configuration; it is not a convergence claim and the N20-N30 band of the change is not measured.**

## 2. Pre-set reading (fixed before the run exists; nothing below is widened afterwards)

Quantities and classes: the 16 quantities of T46's table (power, torque, thrust; flex-minus-rigid power / torque / thrust; tip flap and tip edge by the axis read z 117 and by the tip node; twist at 0.6 / 0.8 / 0.95 R by the production and by the rigid-slab read), **reference = run 11786724**: `d = (new - 11786724) / |11786724|` in % (pp for the three deltas); **IDENTICAL** if `|d| <= 1e-4`; otherwise CHANGED, then **inside scale** if `|d| <= 1 %` (`<= 0.2 pp` for the deltas) or **OUTSIDE scale**.
**What "production twist" means in the table of THIS run**: the rows named production are read by the estimator the run used, so the 0.6 / 0.8 / 0.95 R "production" twist rows of the new run ARE `box_skin` values (the rigid-slab rows are independent of the estimator). The S5 twist row (0.95 R, user L137) is therefore judged under the new definition, and nothing is decided by that: whether the S5 row definition changes is the user's, and the stored production-read value of the reference stays -4.28891 deg (T51).

**(iv) Health FIRST, a precondition of every reading below (the T51 criteria, unchanged).** windows 6000 and `t_end` 60; `nan_or_inf_cells` 0; `maxU_growth_last5s_over_prev5s` <= 1.001; |power / thrust / torque drift, last vs previous revolution| <= 1e-4. A run that fails any of these is an unsettled or growing run and is NOT read as a result: the table is then reported as a health finding only. A job that ends other than COMPLETED 0:0 is not read. Reported with them, as information: windows that hit the 30-iteration cap and the mean coupling iterations per window against the reference (T51: 1 of 6000 at the cap, window 44, mean 5.79). The short 10 s run (`health.json`, README.md section 9.5: HEALTHY under the pre-set 'not worse than the reference' rule, 998 / 1000 converged against 999, 6.317 against 6.417 iterations per window, NaN 0, growth 1.00014) was read before this text was written.

**(i) S5 verdicts, tolerances unchanged (5 %; the deltas against the OpenFAST delta), against BOTH reference sets**: stored OpenFAST references (`table.md` section 4) and the artefact-free references of T47 (`rebase/table.md`, against `logs/l5_twoway/t51/rebase/table.md`), row by row by id (P1-P3, D1-D3, F1, E1, W1-W3, R1-R3). A verdict that moves is reported whatever `d` is; "none moved" is a result.

**(ii) Expectations from the one-pass static evidence (README.md section 9: box_skin minus ring on the T51 mean field, N20, not coupled), to be confirmed or refuted, not assumed.** Read with a stated rule, factor 3, not a tolerance on a physical quantity:
- *Flex-minus-rigid torque = power delta (D1 / D2) and thrust delta (D3)*: the one-pass change of the flexible mean is **+1.41 pp** (torque = power) and **+1.87 pp** (thrust) of the rigid value; the rigid twin is unchanged, so the same figures are the expected change of the deltas. CONFIRMED iff the change of the coupled delta (new minus reference, pp) is positive and within a factor 3 of the one-pass figure (torque / power 0.47 .. 4.24 pp, thrust 0.62 .. 5.61 pp); otherwise a FINDING: opposite sign; right sign but larger / smaller than the factor; no change. Caveat stated before the run: the one-pass has no structural feedback and no change of the loads on the shell, and the pre-set reading of the one-pass against the T49 range was a MISS on size (above the band by 7 %), so a coupled change below the one-pass is plausible (feedback damps) and is read as measured.
- *Twist at 0.95 R (the W3 row in the new definition)*: the one-pass value of `box_skin` at 0.95 R is **-3.2890 deg** (T53 `skin_between_arc`, T51 field), against q0 = -3.67061 (-10.40 %, RED, opposite sign to the production row's +16.84 %). CONFIRMED iff the coupled 0.95 R twist of the new run lies within **0.5 deg** of -3.2890 (-3.789 .. -2.789) AND its S5 verdict stays RED; a value inside the 5 % band of q0 (-3.487 .. -3.854) would be a FINDING ("the feedback moved the row into the band"), reported as measured. The 0.5 deg is a stated reading rule (14 % of |q0|), not a tolerance.
- *Tip flap, tip edge, thrust / torque / power means, twist at 0.6 / 0.8 R*: NO prior, reported as measured with the classes. (The one-pass moves the 0.6 R twist by -0.0935 deg and the 0.8 R twist by +0.2947 deg; they are not used as expectations.)

**(iii) Information, no criterion:** the 1P of tip flap and tip edge toward the TE, thrust and torque, before / after (the T46 tool; the "before" is the reference run 11786724).

**What would not be shown even if every row comes out as expected:** that `box_skin` is the right twist (no independent reference, L101; the BeamDyn F2 / F3 / AeroDyn twists span a factor 3); the effect of the literal T53 `box` read (webs are not coupled); that the TE-panel rotation is non-physical (it is a property of this model and mesh: L156 / L159, 4.8x between two codes); a convergence of the change with the mesh (N20 only; N30 not run); the mixed 47 / 53 % weight of the two strips bracketing 0.95 R; T6 itself.

## 3. Which rigid twin

The stored rigid twin of T23 (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`, the one T34 / T46 / T51 / T59 used) is reused. The rigid twin is a zero-displacement evaluation: with no displacement every section rotation is zero whatever the estimator (a rigid-rotation test of the key is in `tests/validation/bem/test_twist_estimator_box_skin.py`), so it is bit-identical to the key-off one; the in-job proof re-measures it on the snapshot.

## 4. Harvest: one command when the job ends

```
sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t61_main --export=ALL,RUN=$SCRATCH/l5_twoway/t61/n20_sv_tight60_box_kgu_false-<jobid> scripts/slurm/l5_t61_read.sbatch
```
About 2-3 min. Refuses unless the job is COMPLETED 0:0. Steps: core -> spread -> health -> report -> table (default reading; its T46 "frame" expectation block is not read for T61) -> rebase (against `logs/l5_twoway/t51/rebase/table.md`). Products in `logs/l5_twoway/t61/long/`: `means.npz`, `spread.json`, `health.json`, `growth.{md,json}`, `cost.json`, `report.{md,json}`, **`table.{md,json}`**, **`rebase/table.{md,json}`**. The pipeline is the unchanged T51 one on another run directory; it was NOT exercised on a T61 run (no such run exists yet).

## 5. Job: preparation and submission (to be done by the parent after committing; the worker does not submit)

With `<COMMIT>` the hash the parent makes (the commit must contain `src/aeroelast/**`, `scripts/slurm/l5_t24_tight.sbatch`, `scripts/slurm/l5_t61_long.sbatch`):
```
S=$SCRATCH/tmp/l5_t61long/snap; mkdir -p $S && git archive <COMMIT> src tools/l5tw_t5_cases scripts/aeroenv.sh | tar -x -C $S && mkdir -p $S/src/_aeroelast && cp -p $SCRATCH/tmp/l5_t59/snap/src/_aeroelast/* $S/src/_aeroelast/ && echo "<COMMIT> (archive of the commit; T61; .so of T34 md5 8d1ae33a)" > $S/COMMIT && md5sum $S/src/_aeroelast/*.so | cut -c1-32 && sbatch --partition=sequana_cpu_bigmem --ntasks=8 --nodes=1 --time=14:00:00 --job-name=l5t61_n20_box --export=ALL,SNAP=$S,COMMIT_EXPECTED=<COMMIT> scripts/slurm/l5_t61_long.sbatch
```
(the `.so` copy source is T59's snapshot, md5 8d1ae33a; the wrapper refuses any other md5; partition choice as AGENTS.md: the one of `sequana_cpu` / `sequana_cpu_bigmem` with fewer of the user's running jobs; `--nodes=1` as T51's resubmission needed one node.) Output: `$SCRATCH/l5_twoway/t61/n20_sv_tight60_box_kgu_false-<jobid>/`, SLURM log `logs/l5_twoway/t61/long-run-l5t61_n20_box-<jobid>.out`. Restart-safe: NO. Start-up checks to read first: `grep -n 'snapshot .so md5\|T61 PROOF\|mesher:\|bem flags\|twest=\|twist_estimator\|box_skin' logs/l5_twoway/t61/long-run-l5t61_n20_box-<jobid>.out | cut -c1-300` (expect md5 8d1ae33a, the three imports under the snapshot, `T61 PROOF estimator OK`, `twest=box_skin`, the WARNING naming strips 0 1 2 3 37 48 49 50 51 52).

## 6. Results

Written 2026-12-16 after the read; sections 0-5 are unchanged. Job 11789299 (snapshot of fb33c0ec, `$SCRATCH/tmp/l5_t61long/snap`), COMPLETED 0:0 in 4:21:45; reference run 11786724; products in `logs/l5_twoway/t61/long/`.
**Import proof.** Every python of the read imported `aeroelast` from the snapshot (the working tree carries another writer's uncommitted `src/` edits): `IMPORT PROOF aeroelast /scratch/leahk/eduardo.donestevez/tmp/l5_t61long/snap/src/aeroelast/__init__.py` (read job 11789788, longread job 11789793, nodal job 11789801; `_aeroelast` from the snapshot too in the read job). Read job log: 0 tracebacks (`l5_t61_read.sbatch` had never run on a real run; it now sets `PYTHONPATH=$SNAP/src`, proves the import and exits 5 otherwise: its only change). Case diff against run 11786724: one line, `twist_estimator: box_skin`.

### 6.1 Health (iv) FIRST, T51's criteria unchanged: HEALTHY
windows 6000 and `t_end` 60 (both runs); `nan_or_inf_cells` 0 (also solid.log / fluid.log 0); `maxU_growth_last5s_over_prev5s` 0.999998 (limit 1.001; reference 0.99992); drift last vs previous revolution: power -4.56e-7, thrust -2.60e-7, torque -4.41e-7 (limit 1e-4; reference -2.3e-7 / -1.0e-7 / -2.2e-7); tip-flap sigma -0.0004 +- 0.0036 1/s, neutral (reference -0.0000 +- 0.0035). Information: 2 windows at the 30-iteration cap (13 and 14, the start-up transient; the short run had the same two) against 1 (window 44) in the reference; mean 5.813 against 5.794 iterations per window (first 10 s 6.393 against 6.417); tip-flap peak-to-peak last revolution 0.297 against 0.251 m.

### 6.2 The 16 quantities (`table.md`; d = (new - reference) / |reference|, pp for the deltas)
IDENTICAL 0, CHANGED inside scale 1, CHANGED OUTSIDE scale 15. INSIDE: twist 0.95 R rigid-slab read +0.447 % (-5.0367 -> -5.0143 deg). OUTSIDE (new - reference): power +0.1841 MW (+1.207 %), torque +0.2326 MN m (+1.207 %), thrust +0.0511 MN (+2.297 %); flex-minus-rigid power / torque +1.163 pp (-3.6669 -> -2.5039), thrust +2.054 pp (-10.558 -> -8.504); tip flap axis +0.677 m (+4.81 %; 14.070 -> 14.747), tip flap node +0.672 m (+4.81 %); tip edge axis -0.0426 m (-3.00 %; -1.4180 -> -1.4606), tip edge node +0.0425 m (+2.98 %); twist 0.6 R production -0.0498 deg (-12.69 %), 0.6 R slab +0.0479 deg (+11.00 %), 0.8 R production +0.371 deg (+17.14 %), 0.8 R slab +0.0771 deg (+3.24 %), **0.95 R production -4.2889 -> -3.2194 deg, +1.070 deg (+24.94 %)**. 1P (information): tip-flap amplitude +18.5 %, phase -8.9 deg; tip edge +13.7 %, -5.4 deg; thrust 1P +3.2 %; torque 1P +12.8 %.

### 6.3 Expectation (ii): CONFIRMED on all three, nothing refuted
- Torque = power delta: change +1.163 pp, positive and inside 0.47 .. 4.24 pp (one-pass +1.41): confirmed. Thrust delta: +2.054 pp inside 0.62 .. 5.61 (one-pass +1.87): confirmed. The coupled change is 0.83 x and 1.10 x the one-pass figure.
- 0.95 R twist (the W3 row, now the `box_skin` read): -3.2194 deg, within 0.5 deg of -3.2890 (difference +0.070), verdict RED (-12.3 %), not inside the 5 % band: confirmed (the FINDING branch "moved into the band" did not occur).
- Rows with no prior (tip flap +4.8 %, tip edge, means, 0.6 / 0.8 R twist) are reported as measured above.

### 6.4 S5 verdicts, tolerances unchanged (`table.md` section 4 for the stored references; `rebase/table.md` against `logs/l5_twoway/t51/rebase/table.md` for stored / q0 / loose)
Moved: **F1 tip flap (axis z 117 and tip node) RED -> PASS in all three reference sets** (stored -6.420 -> -1.920 %, q0 -6.195 -> -1.684 %, gap q0 -0.929 -> -0.253 m). Unchanged: P1-P3 PASS (P3 thrust vs q0 +2.05 -> +4.39 %, still inside 5 %), D1-D3 RED, E1 RED (gap q0 +0.142 -> +0.0996 m, -6.39 %), W1-W3 RED, R1-R3 PASS. **W3**: -4.28891 -> -3.21941 deg; gap q0 -0.618 -> +0.451 deg (+16.85 % -> -12.29 %): RED in both, the sign flipped. D1-D3 gaps to q0 (CCBlade definition): D1 / D2 +0.295 -> +1.458 pp, D3 +1.614 -> +3.668 pp (WORSE: the flexible deltas moved away from OpenFAST's, which are more negative). No re-base verdict change; loose = q0.

### 6.5 INFORMATION, not the table's definition: D1-D3 in the NODAL definition (nodal resultant at deformed positions; `tools/l5tw_t63_torque.py`, `l5tw_t63_rigid.py`, unedited; `nodal/`)
Rigid twin: CCBlade T 2 488 961.9 N / Q 19 996 329.6 N m (= stored, gate R), nodal T 2 490 472.2 / Q 19 992 217.1 (gate N PASS). Flexible rotor means: nodal torque 19.0308 -> 19.2297 MN m, thrust 2.20143 -> 2.25028 MN (CCBlade 19.2631 -> 19.4956, 2.22618 -> 2.27731). Deltas, ours (pp), colour against stored / q0 (S5 5 %):

| | D1 = D2, run 11786724 | D1 = D2, T61 | D3, run 11786724 | D3, T61 |
|---|---|---|---|---|
| CCBlade | -3.667 (RED / RED) | -2.504 (RED / RED) | -10.558 (RED / RED) | -8.504 (RED / RED) |
| nodal | -4.809 (RED / RED) | **-3.814 (RED / PASS)** | -11.606 (PASS / PASS) | **-9.645 (RED / RED)** |

Changes with the estimator, pp: CCBlade D1 / D2 +1.163, D3 +2.054; nodal D1 / D2 +0.995, D3 +1.961. OpenFAST: D1 stored -2.7261, q0 -3.9618; D3 stored -11.7799, q0 -12.1715. In the nodal definition D1 / D2 move to -3.7 % of q0 (gap +0.148 pp; still +40 % off the stored reference) while D3 leaves its PASS (gap q0 +0.566 -> +2.527 pp). No definition is chosen here.

### 6.6 The 0.95 R twist under each read, against OpenFAST (mesh sense, deg, nose-down negative; `twist095.md`; field = this run's four-snapshot mean)
| read | value | gap q0 | err q0 % | err stored % | colour |
|---|---|---|---|---|---|
| production ring (`skin_arc`, re-read on this field; what the key-off participant would feed) | -4.2410 | -0.570 | +15.54 | +15.51 | RED |
| box_skin as fed (run csv, per-window mean; the table's W3 is -3.21941) | -3.2196 | +0.451 | -12.29 | -12.31 | RED |
| box_skin re-read on the mean field (T53 `skin_between_arc`) | -3.2183 | +0.452 | -12.32 | -12.35 | RED |
| T53 `box` (webs; NOT coupled, not fed) | -3.2390 | +0.432 | -11.76 | -11.78 | RED |

OpenFAST q0 -3.67061, stored -3.67158. All three reads are RED; the ring read here is +15.5 % (T51 field: +16.8 %), the box reads -11.8 .. -12.3 % (T51 field: `box` -9.9 %). The participant reproduces the T53 tool's `skin_arc` and `skin_between_arc` on this field to 3.7e-13 / 4.3e-13 deg (`onepass_t61field.json`; the title line of `onepass_t61field.md` says "run 11786724" from the T51 text, the field is this run's `means.npz`).

### 6.7 box_skin fallback counter
Construction time (log of the run, `fluid.log`): `43 of 53 strips read the box`; fallback strips 0, 1, 2, 3, 37, 48, 49, 50, 51, 52 (r/R 0.0328, 0.0526, 0.0723, 0.0920, 0.7631, 0.9803, 0.9855, 0.9903, 0.9952, 1.0000), as in the short run and the one-pass. Run time: `last_box_skin_runtime_fallbacks` is an attribute and is not logged, so the 6000 windows of the run have NO record of it; replayed on the run's mean field with the snapshot code it is **0** (no box read returned None). Not observed per window.

### 6.8 NOT shown
A converged value (N20 only, N30 not run; `skin_between_arc` O20-O30 is outside its band, T53); that `box_skin` or the production ring is the right twist (no independent reference); the effect of the literal T53 `box` read on loads; the per-window run-time fallback counter; follower loads (off); the 1P reading beyond the table; the nodal definition is information, nothing is chosen; T6 itself.
