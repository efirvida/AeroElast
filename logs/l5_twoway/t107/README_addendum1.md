# T107 PRE-SET, addendum 1: the reading procedure, the row definitions, the reference columns, the gates, and two arithmetic notes on the frozen pre-set. Hashed (`addendum1_sha256.txt`) BEFORE any coupled number exists.

`README.md` (sha256 `49795e00d785b6054bb0630ef300c20fe8ae55c0713752aa91eeb6ce26d267f7` = `preset_sha256.txt`, 2026-12-22T19:48:50-03:00) is NOT edited. This addendum adds a procedure and tools the pre-set did not have (an independent verifier found it named gates and a read but no tooling) and records two arithmetic inconsistencies of the pre-set with the value the reading uses for each. It moves no band, tolerance, prediction, class or reference of the pre-set and it changes no default, anchor, registry or store row.
Written 2026-12-22 (about 20:45 -03:00) while the coupled N20 run, job 11796547, was `PENDING` in `sequana_cpu_bigmem` (`squeue -j 11796547`, nothing of the run exists): no output of the run was read; only the existence of files is named below. The tool of section 2 and its tests were written and run on STORED products (rehearsal, section 9); none of its numbers is a T107 result.
Mesh statement for every number this procedure produces: the N20 chord-scaled merged mesh of run 11790528 (`gmsh_blade` `chord_divisions=20 span_aspect=1 min_band_elements=2 skin_reference=mid tip_cap=True`), ONE mesh; the D rows have no N30 point; nothing is mesh-converged (AGENTS physics discipline 9; `README.md` section 4).

## 1. Two arithmetic notes on the frozen pre-set, and the value the reading uses (stated before any coupled number)

Stored inputs of the notes: replay of run 11790528's field with both options `N2`: D1 -3.0299, D3 -10.6714 (`README.md` section 3, `replay_n20.json`); replay with the direction option alone `N1`: D1 -2.4626, D3 -10.6714; the coupled run 11791380 (direction key alone): nodal D1 **-2.40345**, D3 **-10.70303** (`logs/l5_twoway/t68/coupled.json`). The pre-set's "hand-off" `h` of section 5 is coupled minus the replay of 11790528's field in the same option state: D1 `-2.40345 - (-2.4626) = +0.0592` (the "+0.059" of the pre-set), D3 `-10.70303 - (-10.6714) = -0.0316` (the "-0.032").

**Note A, D1 (D1 point on the edge of its own HIT band).** The pre-set's point prediction is `N2 + h = -3.0299 + 0.0592 = -2.9707` (printed "-2.97"); its HIT rule is `|D1 - N2| <= 0.06`, i.e. `-3.0899 <= D1 <= -2.9699`. The point lies 0.0008 inside the upper edge: a coupled hand-off equal to the direction-only run's is a HIT by 0.0008 and a hand-off larger by 0.0009 is INSIDE-NEITHER. The band is centred on `N2`, the point is not; both are in the frozen file.
*The reading uses:* the written inequality, applied to the unrounded `D1` of the nodal table (a double, never the printed 2-decimal figure) and to `N2 = -3.0299` as printed. The class is that of the letter. The point `-2.9707` is reported beside it, with the signed `D1 - N2` and `D1 - point`, and a HIT within a tenth of the band of its end is labelled `(edge)` (`classify` in `tools/l5tw_t107_read.py`; the label is information, not a class). *Why:* the inequality is the only class rule fixed before the number; re-centring the band on the point (or moving the point to `N2`) would be a new tolerance chosen in knowledge of how the two sit, and the asymmetry is visible in the table, so the reader judges it with the numbers in front.

**Note B, D3 ("-10.69" does not follow from the stated hand-off).** The pre-set prints "-10.6714 + h = -10.69 (direction-only run: hand-off -0.032)". `-10.6714 - 0.0316 = -10.7030` (the coupled run 11791380 itself printed -10.70303, and the pre-set's own "contradicted if" cell names `-10.703`); `-10.69` would need `h = -0.019`.
*The reading uses:* the point `D3 = -10.7030` (= `N2 + h`, `D3_POINT` in the tool), the HIT band exactly as written (`|D3 - (-10.6714)| <= 0.06`, `[-10.7314, -10.6114]`, which contains both -10.69 and -10.703) and both contradiction rules as written (`> 0.12` from -10.6714 and `> 0.12` from -10.703). The class is therefore the same for either point; what changes is the prediction printed beside it: gap to q0 0R `-10.703 + 12.4287 = +1.7257` (+1.73; the pre-set's +1.74 follows from -10.69) and the relative difference -13.9 % (pre-set -14.0 %). *Why:* -10.703 is the value that follows from the hand-off the pre-set states and from its own contradiction cell; -10.69 has no derivation in the file.

**Conventions fixed now (the pre-set is silent or uses words of an older rule; none moves a number):**

* **C. D rows are classed by the rule of L185 (1)**, the rule of the closing table: gap `ours - q0` in pp of rigid, `resolved+` / `resolved-` above 0.2 pp, `not resolved` below (`l5tw_t92_pred.row_class`, the function that built T92's table). The words "RED (-22.7 %)" of the pre-set are the 5 % colour of the T65 / T68 tools, which stays as the last column of the table ("T65 5 % colour"), a diagnostic. W1, W2 are `diag` rows, W3 a band row, as in T92.
* **D. Reference columns.** The tools of T65 / T68 compute `rel_q0` and `verdict_q0` against the Richardson q0 of `dt_refs5.json` = **style 2** (the stored deck), NOT against style 0R. The reading therefore re-reads every row against the three q0 columns of `logs/l5_twoway/t92/closing_table.json` (`reread`), judging against **style 0R** (user decision L214 (2), the closing table), with style 0 and style 2 beside. The T65 5 % colour is printed as it is, labelled "q0 style 2".
* **E. D1 / D3 in AeroDyn's definition C ("definition C" row).** The tools of T103 on the run's own mean field (section 4 step 8) give the C-family cells by strip-level formulas; the T103 convention adds the hand-off of the run's own field: `D1_C = C2 cell + (coupled nodal D1 - replay full cell of this run's field)`, as T103's `g_C = C2 + I_hand - q0` (+0.425 = C2 + 0.021 for run 11790528). `D3_C` likewise with the D3 hand-off; its `gap = D3_C - q0 0R`. Both the C2 cell and the own hand-off are printed.
* **F. Two hand-offs, not to be confused.** `h` of the pre-set = coupled minus the replay of **11790528's** field (`against_n2`, what the HIT bands of D1 / D3 are written against). `own` = coupled minus the replay of **this run's own** field (`hand_offs()["own"]`, the quantity of T93 / T103, and what the README section 6.4 means by "the per-window hand-off ... against the replay of the run's own mean field"). The table prints both.
* **G. Health reference and the number 5997.** The health criteria are the T61 verdict with reference run 11790528 (`README.md` section 5 last row; `tools/l5tw_t61_health.py`): converged windows `>= reference - 1` (the pre-set's literal `5997` is that rule with the reference's 5998), mean iterations per window `<= 1.5 x` the reference's, no non-finite value, growth `<= 1.001`, 6000 windows with `t_end` 60. If the tool's minimum differs from 5997 both are printed and the T61 rule governs (it is the criterion the pre-set names). The T51 drift criterion (iv) is read beside it (section 6).

## 2. What exists now (all untracked / uncommitted until the parent commits them)

* `tools/l5tw_t107_read.py` (`gates`, `replay`, `defc`, `boxskin`, `read`), `tools/tests/test_l5tw_t107_read.py` (RED `read/tests_red.out`: collection error, module absent; GREEN in the report of the task), `scripts/slurm/l5_t107_read.sbatch` (STEP = measure | flex | table | replay | defc | boxskin). They orchestrate by import: `l5tw_t61_health`, `logs/l5_twoway/t22/health.py`, `l5tw_t65_nodal` (its own CLI), `l5tw_t68_inventory.build`, `l5tw_t92_pred.row_class`, `l5tw_t107_replay.run_replay`, `l5tw_t103_replay.run_replay` + `l5tw_t103_table.main`, `l5tw_t53_reads.build` + `l5tw_t68_profiles.station_values`. They change no existing tool, test, default or product.
* The tool never mutates a participant of the run: the replay steps build the participant from the run's own `case/fluid.yaml` on the frozen snapshot (import proof) and toggle option keys in memory only.

## 3. Row definitions (what each number is)

| definition | what it is | produced by |
|---|---|---|
| **nodal at X + U** (reported; the definition S5 judges, L169 b / L176) | flexible: `results/rotor_performance.csv` `Aero Torque` / `Aero Thrust` per blade x 3 (the nodal resultants of the stored forces at the deformed positions), last-revolution mean of the window of `l5tw_t5_core.rev_mask` (T = 60 / 7.56 s); power = omega x torque. Rigid twin: **the participant built from this run's own `case/fluid.yaml` (BOTH keys on)** at zero displacement, 24 azimuths of 15 deg, rotor = 3 x the blade mean. D = 100 (flex - rigid) / rigid, both in this definition. | `tools/l5tw_t65_nodal.py measure` (rigid twin, gates R, N, lever block), `flex` (gate G1'), `table` (rows) |
| **AeroDyn's definition (C)** (T103; what OpenFAST's `RtAeroPwr / Mxh / Fxh` are) | strip loads `Np`, `Tp`, `Mp` through `l5tw_t103_def.definition_c`: `Np` rotates with the cant of the node axis only, `Tp` never rotates, the moment acts about the cant-rotated axis, arms at the handed positions (`X + U` with the BEM-handed prebend / sweep), CCBlade's own path weights. Table cells `C0 / C1 / C2` on this run's mean field; `C2` = full follower (direction + axis). Reading value = `C2 + own hand-off` (note E). | `tools/l5tw_t107_read.py defc` (T103 replay with `bem.deformed_moment_axis` forced off in the participant, because the C cells are strip formulas and the nodal dead / follow cells of T103's gates assume the dead axis) + `l5tw_t103_table.main` (non-`--stored` branch) |
| **CCBlade integral** (diagnostic, never a verdict) | `bem_report.csv` rotor values, last-revolution mean; rigid = the stored T23 twin (the CCBlade integral does not depend on the projector or on the two keys; T65 gate R checks it). | `l5tw_t65_nodal.py table`, `rows.ccb` |
| other rows (P1-P3, R1-R3, F1, E1, W1-W3 ring) | the T64 table definition: last-revolution csv means, `l5tw_t5f_report` / `l5tw_t47_rebase` rows of the T61 long read | `scripts/slurm/l5_t61_read.sbatch` |
| W1-W3 box_skin (beside, no verdict row) | the `box_skin` twist read of THIS run's mean field (skin between the outer web junctions, T61 definition `skin_between_arc`) at r/R 0.6 / 0.8 / 0.95 (hub datum, R = 120.97 m, linear interpolation of the strip reads). Not a coupled `box_skin` run: the BEM of this run was fed the ring read. | `l5tw_t107_read.py boxskin` |

## 4. The procedure, in order (from `/scratch/leahk/eduardo.donestevez/fem-shell`; shell state does not survive between commands: repeat the exports)

```
export JOB=11796547
export RUN=$SCRATCH/l5_twoway/t107/n20_sv_tight60_t107_follow_axis_kgu_false-$JOB
export REF=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528
export R=logs/l5_twoway/t107/read
export READSNAP=$SCRATCH/tmp/l5_t107/readsnap
```

**Step 0, preconditions (login node, seconds).** `sacct -j $JOB -X -n -P -o State,ExitCode` must print `COMPLETED|0:0`; anything else (TIMEOUT, FAILED, CANCELLED, still RUNNING): nothing below is read, the state is reported. Then only existence is checked: `ls $RUN/{proof.out,case_diff_vs_t64.txt,fluid.log,solid.log,precice-Solid-iterations.log} $RUN/case/fluid.yaml $RUN/results/rotor_performance.csv $RUN/bem_fsi_results/bem_report.csv $RUN/bem_fsi_results/60/bem_sectional.csv`; `bem_fsi_results/bem_root_failures.csv` may be absent (rule in section 6).

**Step 1, the frozen read snapshot (after the parent has COMMITTED `tools/l5tw_t107_read.py`, its test, `scripts/slurm/l5_t107_read.sbatch` and this addendum; never touch `$SCRATCH/tmp/l5_t107/snap`, the run's own snapshot).**
```
S=$READSNAP; mkdir -p $S && git archive HEAD src/aeroelast | tar -x -C $S \
  && mkdir -p $S/src/_aeroelast && cp -p $SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/*.so $SCRATCH/tmp/l5_t64/snap60/src/_aeroelast/__init__.py $S/src/_aeroelast/ \
  && echo "HEAD $(git rev-parse HEAD)" > $S/COMMIT
```
Every job of `l5_t107_read.sbatch` refuses (exit 3) unless the commit in `$S/COMMIT` contains `tools/l5tw_t107_read.py` and `tools/l5tw_t107_replay.py`, the working-tree copies equal those blobs, the snapshot's `force_projection.py` / `fsi_participant.py` equal that commit's, the `.so` md5 is `8d1ae33ad5c32e2b6310420b5b270fb6` (the T34 one) and `src/aeroelast` equals the run's own snapshot's (`diff -rq`, read only). It proves the import (exit 5) and that the run is `COMPLETED|0:0` (exit 2). It does not stop the login-node steps below, which import no aeroelast.

**Step 2, gates and health (login node, about 35 s; health first).**
```
scripts/aeroenv.sh python -I tools/l5tw_t107_read.py gates --run $RUN --ref $REF --out $R/gates
```
Read the `G-H health` line first. If it is NOT HEALTHY: report it with its numbers and stop (`README.md` section 6.1: no row is read). Then G-S, G-P1 (proof.out `T107 PROOF OK` AND `case_diff_vs_t64.txt` showing only `deformed_load_direction: true` and `deformed_moment_axis: true`, once each), G-P2 (`fluid.log` carries the construction line `bem.deformed_moment_axis on`), G-P3 (every `bem_sectional.csv` of the last revolution, 794 windows: ends with `load_cone[deg]`, `moment_axis_cone[deg]`, the two columns equal, 53 strips, and at the last three strips the applied angle leaves the reference slope by more than 5 deg; the reference slope is `reference.a_ref` of `logs/l5_twoway/t103/replay_n20.json`, same mesh), G-P4 (`case/fluid.yaml` equals `git show HEAD:cases/l5_twoway_rated/t107_n20/fluid.yaml` byte for byte). The run is not read if one of them fails (the product `gates.json` is written, exit 6): it ran as if an option were off.

**Step 3, the long read of the T61 pipeline (compute node, about 3 min; creates `means.npz`, `report.json`, `rebase/table.json`, `health.json`; reference = run 11790528).**
```
mkdir -p $R/long && sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t107_long --output=$R/long/read_%x-%j.out \
  --export=ALL,RUN=$RUN,SNAP=$READSNAP,OUTDIR=$R/long,REF=$REF,REFREPORT=logs/l5_twoway/t64/long/report.json,OURS=T107_N20_follow_axis scripts/slurm/l5_t61_read.sbatch
```
(six steps core, spread, health, report, table, rebase; the script's `rebase` title line says "T61": cosmetic. Its case-diff print compares against 11790528: expect exactly the two key lines. The log must end with `tracebacks in this log: 0` and every step product written. `AssocMaxSubmitJobLimit` refusal: resubmit one at a time.)

**Step 4, the nodal rigid twin of the run's own keys and the flexible gate (compute node; independent of step 3, may run beside it).**
```
sbatch --job-name=t107_measure --export=ALL,RUN=$RUN,SNAP=$READSNAP,STEP=measure scripts/slurm/l5_t107_read.sbatch    # about 4 min -> $R/nodal/measure.json
sbatch --job-name=t107_flex    --export=ALL,RUN=$RUN,SNAP=$READSNAP,STEP=flex    scripts/slurm/l5_t107_read.sbatch    # about 1 min -> $R/nodal/flex.json
```
**Step 5, the nodal table (after steps 3 and 4).** `sbatch --job-name=t107_table --export=ALL,RUN=$RUN,SNAP=$READSNAP,STEP=table scripts/slurm/l5_t107_read.sbatch` (seconds; `$R/nodal/table.{json,md}`; T65's exit 6 = a gate failed: the product is written and lists `failed_gates`). The T65 / T68 chain written by hand in the earlier sbatch scripts (`l5_t68_nodal.sbatch`: RUN / VARIANT / SNAP / REPORT, output fixed to `logs/l5_twoway/t68/`) is NOT used: it would write into T68's directory.

**Step 6, the replay of the run's own field (after step 3; hand-off and the own-field option steps).** `sbatch --job-name=t107_replay --export=ALL,RUN=$RUN,SNAP=$READSNAP,STEP=replay scripts/slurm/l5_t107_read.sbatch` (about 5 min; `$R/replay_own.json`: the four option states for rigid and flexible; the tool drops `G-off-T103`, which compares with T103's stored replay of another field, and files T103's bands under `gates_info_only`; the stamped `G-off-T103: FAIL` line in the log is that comparison and is expected).

**Step 7, definition C (after step 3).** `sbatch --job-name=t107_defc --export=ALL,RUN=$RUN,SNAP=$READSNAP,STEP=defc scripts/slurm/l5_t107_read.sbatch` (about 4 min; `$R/defc/{replay_defc.json,table_defc.json}`; T103's gates `G-N0`, `G-dir` of the table are read as gates `G-C`).

**Step 8, the box_skin read (after step 3).** `sbatch --job-name=t107_box --export=ALL,RUN=$RUN,SNAP=$READSNAP,STEP=boxskin scripts/slurm/l5_t107_read.sbatch` (about 1 min; `$R/boxskin.json`).

**Step 9, the table (login node, seconds).**
```
scripts/aeroenv.sh python -I tools/l5tw_t107_read.py read --run $RUN --long $R/long --nodal $R/nodal --replay $R/replay_own.json --defc $R/defc \
  --boxskin $R/boxskin.json --gates $R/gates/gates.json --title "L5 T107 reading, run $JOB (N20, one mesh)" --out $R/result
```
`$R/result/read.md` / `read.json`: banner with the failed gates (exit 6 if any), the gate table, every row against the three q0 columns, the predicted-against-measured table with the classes of the pre-set, the notes (hand-offs, definition C, telescope, box reads, T92 flags, rows not evaluated because an input is absent). A number is a T107 result only if every gate of that table passed.

The partition of each job: the scripts carry `sequana_cpu_dev` (under 20 min, `--ntasks=N` only, AGENTS); `scontrol update JobId=<id> Partition=<p>` if the dev queue is long. TMPDIR is `$SCRATCH/tmp/l5_t107_read/job-<id>` (the long read keeps its own `$SCRATCH/tmp/l5_t61long`).

## 5. Gates (what each one guards; a failed gate is evidence: the product is written, the numbers it guards are not read as results)

| gate | tool | limit |
|---|---|---|
| G-S job `COMPLETED 0:0` | `gates` (`sacct`) | exact |
| G-P1 `proof.out` + case diff | `gates` (`check_proof`, `check_case_diff`; the same rule as the EXTRA count of `l5_t107_n20.sbatch`) | `T107 PROOF OK`; only the two key lines, each once, `true` |
| G-P2 construction line | `gates` (`check_fluid_log`) | at least one `bem.deformed_moment_axis on` line |
| G-P3 csv provenance columns | `gates` (`check_csv_provenance`, over `rev_mask(t, 60, 60/7.56)` windows) | columns present and equal, strip count, tip departure from the reference slope > 5 deg |
| G-P4 case file | `gates` (`check_case_equal`) | byte equal to the committed file |
| G-H health | `gates` (T61 verdict by `H61.main` + `logs/l5_twoway/t22/health.py` drift) | section 6 |
| G-R2 rigid twin of the run's keys | `read` (`check_rigid_twin`) against the PRE-SET's replay (`replay_n20.json`, `rigid/full`: 6676226.4 N m, 829657.5 N per blade) | 1e-9 relative, measure is this run's, no failed gate |
| G-R2b the same against this run's own replay | `read` | 1e-9 relative |
| G-T65 `failed_gates` of measure / flex / table | `read` | empty (T65's gates R, N, G1', the CCBlade column against the existing table; the strip identity `strip_torque_nodal_weights` is reported by T65, not a gate, its pre-set 1e-9 known to fail at about 1e-6) |
| G-C T103 table gates on this field | `read` (`G-N0` of the C cells, `G-dir`) | T103's own limits (1e-3 relative; 0.15 pp) |
| G-B0a re-read of the ring twist against the run's csv | `read` (from `boxskin.json`, `l5tw_t68_profiles.gate_b0a`) | 0.005 deg at the station, 0.02 deg over the strips r/R >= 0.5 |

## 6. Health criteria, including the CCBlade root-failure file rule

HEALTHY iff all of: the run reached 6000 windows and `t_end` 60 (`reached_span`); converged windows `>= reference - 1` (reference run 11790528; flag 1 and iterations below the cap 30); mean iterations per window `<= 1.5 x` the reference's; zero non-finite cells and no `nan` / `inf` count against the T61 rule; growth (max `|U|` of the last 5 s over the previous 5 s) `<= 1.001`; and the T51 criterion (iv): `|drift|` of power, thrust and torque, last revolution against the previous one, `<= 1e-4` (`logs/l5_twoway/t22/health.py`, 794-window revolution). Any criterion failing = NOT HEALTHY, reported with its numbers; nothing is relaxed and no criterion is added after the numbers are seen.
**CCBlade root-search failures** (`bem_fsi_results/bem_root_failures.csv`, T66; AGENTS rule): the file with only the header line = "recorded, none"; the file ABSENT = **unknown, never zero** (carried in the health line as `root_failures_unknown`, it does not fail the verdict, and the reading says "unknown" about it, not "none"); rows with `Evaluations = not observable` inside the read window = unknown; a CONVERGED failure row (`Converged = 1`) with `Time` in 54-60 s = NOT HEALTHY (T61's rule: the reported means would carry a zeroed strip). Failure rows outside the read window (start-up t = 0.14-0.48 s, intermediate sub-iterations) are counted, not failed.

## 7. The box_skin read (the pre-set's section 5 predicts it; its section 6 had no procedure)

Quantity: the twist the `box_skin` estimator would read on THIS run's mean displacement field (revolution mean of the four snapshots 54 / 56 / 58 / 60 s, `$R/long/means.npz`), at r/R 0.6 / 0.8 / 0.95, beside the production ring read of the same field. Tool: `l5tw_t107_read.py boxskin` = `l5tw_t53_reads.build` (ring `skin_arc`, `box_skin` = `skin_between_arc`, T61's definition) + `l5tw_t68_profiles.station_values`; gate G-B0a (the ring re-read equals the run's csv twist). Class: HIT `|measured - prediction| <= 0.10 deg`, CONTRADICTED `> 0.2 deg` (the pre-set's stated tolerance and contradiction limit), INSIDE-NEITHER between; no verdict row, no change of any S5 class, the production estimator stays `ring` (user's open decision L5). The predictions -0.504 / -1.911 / -3.339 deg are the pre-set's transplant of 11790528's ring - box offsets; the read itself needs no transplant. NOT a measurement of what a coupled `box_skin` run would do (the load feedback of the changed twist is not in it).

## 8. Reading rules carried from the pre-set, unchanged

Classes per quantity HIT / INSIDE-NEITHER / CONTRADICTED with the tolerances of `README.md` section 5, none moved; the contradiction rules of its last column are evaluated by `evaluate` (D1 vs D2 > 0.02; D3 thrust moved by the axis > 0.12; `g_C` outside +0.43 +- 0.12; a P row or F1 / E1 leaving PASS; any W row turning PASS; R rows differing from 11790528's by more than 1e-9 relative). A CONTRADICTED D row means the static replay is not a sufficient model of the coupled feedback: the first thing to read is `own` hand-off of the notes. What the result may and may not say is `README.md` section 6.6: it measures the effect of the two projector terms on D1-D3 at N20, one mesh; it shows no mesh-converged delta, changes no default, band or estimator, and does not close the twist rows or D3.

## 9. Rehearsal (plumbing only; NOT T107 results)

The tool was run end to end on STORED products of run 11791380 (T68 direction-only follower; `$SCRATCH/l5_twoway/t68/n20_sv_tight60_t68_follow_kgu_false-11791380`, its `long_follow` and `nodal_follow` reads) on a snapshot of HEAD in `$SCRATCH/tmp/l5_t107_read/rehearsal_snap`, outputs in `$SCRATCH/tmp/l5_t107_read/rehearsal/` and copies in `logs/l5_twoway/t107/read/rehearsal_NOT_T107_RESULTS/`. That run has only the direction key, so G-P1..G-P4 FAIL there by construction (it ran as if the moment axis were off): that is the rehearsal showing the gates trigger. Its D1 / D3 / box numbers are the T68 run's and mean nothing for T107.

## 10. NOT SHOWN, limits

The tool was exercised on a run of another option state; the gates G-P1..G-P4 and G-H have been exercised on synthetic good / bad run directories (unit tests) and on a real run that must fail them, never on a run that passes them; G-R2 and the T65 / T103 / T53 plumbing passed on stored products of 11791380 but the new run's `measure.json` format (with `failed_gates`) was exercised only by the unit test. The long read (`l5_t61_read.sbatch`) was not re-run in the rehearsal (T68's stored products stand for it). No independent review of the tool. The T92 flags travel with every q0 0R number (printed in the notes of `read.md`). The S6 mesh band is not available for any row (one run, one mesh).
