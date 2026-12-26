# L5 T131 reading chain: DRY VALIDATION (2026-12-26), written before any number of the T131 runs exists

**Nothing here is a T131 result.** No T131 or T129 run directory was opened. The chain is `tools/l5tw_t131_read.py` + `scripts/slurm/l5_t131_read.sbatch`
(tests `tools/tests/test_l5tw_t131_read.py`, 21 passed). Job 11800928 (`sequana_cpu_dev`, `--ntasks=4`, COMPLETED 0:0, 4:38; script `job_both.sh`, log
`job-t131_standin-11800928.out`) ran two things side by side on the frozen T131 snapshot (`$SCRATCH/tmp/l5_t131/snap`, import proof in the log).

## 1. Stand-in chain: T71's finished run 11792251 in the place of `zhou_n20` (`STANDIN=true STEP=all`, then `table --stand-in` on the login node)

Run: `$SCRATCH/l5_twoway/t71/n20_zhou00_grav_t71_kgu_false-11792251` (pre-fix mesher, T69 code, `ring` read, N20). Products: `zhou_n20/`, `rigid_n20.json`, `result.json`, `table.md`.

| step | what ran | result |
|---|---|---|
| health (0:19) | job state, T71's log names, case = `logs/l5_twoway/t71/dry_case` (cmp), `l5tw_t61_health --windows 6000` against BOTH references (11790528 and the T32 run), drift, root-failure file, estimator line | 7 gates PASS. Against the T32 run: 6000 converged, iteration ratio 0.98900, growth 1.0000021, drifts 3.78e-6 / 1.67e-6 / 3.77e-6 = the numbers of T71 README 10.2. Against 11790528: ratio 1.07714 (limit 1.5) |
| core | NOT RUN: the run's `fields.vtu` were deleted on 2026-12-26; `logs/l5_twoway/t71/means.npz` copied (`zhou_n20/core.json` says so) | not exercised |
| rigid twin (3:15 with the mesh and the ring attempt) | `l5tw_t5_rigid.rigid_record` of the run's own `case/fluid.yaml` on the T131 snapshot; mesher line printed for fluid and solid (`chord_divisions=20 ... skin_reference=mid tip_cap=True web_min_thickness=0.001`), no environment override | 5 checks PASS; thrust 2.544467 MN, power 16.395659 MW, 33091 / 33138 |
| ring read beside Z9a | the participant of the twin against the stored mean field | REFUSED as it must: the field is of the pre-fix mesh, max node distance 1.09 mm against 1e-5 m. So no ring value on the stand-in |
| read (0:58) | `l5tw_t5f_report.py --cone-deg 0` rebuilt from the run's csv with the new twin; `logs/l5_twoway/t71/zhou_read.py` unedited, its snapshot-spread block fed the stored mean field | written |
| table | `table --stand-in`: N20 column filled, N30 column "run not finished" | exit 0 |

**Identity against `logs/l5_twoway/t71/zhou.json`: all 13 rows (Z1 - Z9c and the two csv diagnostics) equal, largest relative difference 0 (bit-equal), every class equal.**
That includes Z1 / Z2: the twin rebuilt on the T131 snapshot with the corrected mesher gives the same CCBlade integral to the last bit as T71's twin (T69 snapshot).
Z9a equals T71's (-3.7636 deg) and is labelled "fed by ring": that run fed the BEM the ring read, so on it "the estimator that fed the BEM" IS the ring; it shows the label follows
the run's own estimator line, it shows nothing about `flat_cut`. The pre-set prediction evaluates to MISS on these values (Z5 gap +1.501 against +1.9 pp): expected, they are the
"known before" values of README 3, not a reading.
The snapshot-spread column of `zhou_n20/zhou.json` is zero by construction (one stored field for every group); it is an information column of T71, not a row.

Found on the way: the corrected mesher's N20 mesh has the same node / element counts as the pre-fix one (33091 / 33138), so the count gate G-M of T71's rigid step cannot tell
the two meshers apart. The tool proves the mesher by the sha256 of the imported `gmsh_skin.py` against the one recorded in T128's corrected-mesher twin
(`logs/l5_twoway/t128/rigid_n<N>.json`), the counts against that twin, and every module path inside the snapshot; the 1.09 mm above is the two meshes differing.

## 2. Ring step alone on a finished `flat_cut` run with fields: T126 `cut_n20-11800099` (deck configuration, NOT a Zhou case) -> `ring_step_on_t126_cut_n20/`

`twin --run ... --means logs/l5_twoway/t128/cut_n20/long/means.npz` (3:14; rc 0). Field nodes map to the participant's to 1.4e-14 m; fallback strips [0] = T126's `gates.json`.
`flat_cut` re-read of the 54 - 60 s snapshot-mean field minus the per-window csv mean that fed the BEM (T126 `gates.json` `strip_twist_deg`): tip strip +0.0010 deg, largest
over the strips 0.0011 deg (strip 50); strip 0 (ring fallback) ring re-read minus csv -5.8e-9 deg. Tip: fed -3.8580, flat-cut re-read -3.8570, ring read -3.8754 deg (ring minus
flat cut -0.018 deg). These are T126 numbers re-read, shown only as the proof that the two reads beside Z9a are the participant's own.

## 3. NOT exercised (first run on real T131 data)

* Any T131 run. The T131 log names (`T131 PROOF OK`, `T131 <case> COMPLETE`, the case-diff line ending in `True`) are read by `l5tw_t129_read.log_gates` (imported) and the
  repeated case check by `l5tw_t131_cases.check`: tested on synthetic text only (the two lines do appear in `logs/l5_twoway/t131/dryrun_zhou_n20.out`).
* The `flat_cut` estimator gate on a Zhou-configuration `fluid.log` (function of T126, strips counted against T126's 53).
* The core step (`l5tw_t5f_core.py`) on a Zhou run, and `zhou_read.py`'s snapshot-spread block on real snapshots (it re-reads 12 `fields.vtu`).
* N30 everything: time and memory of the N30 twin on 4 tasks (T128's N30 twin with a 24-azimuth ladder took 8:31; limit of the job 19:30), the N30 mesh counts against T128's.
* The two-mesh table, N30 minus N20, S6 and HIT on real products: synthetic tests only.
* The ring read on a Zhou-configuration field (done on the coned T126 run only).
* `tools/l5tw_t131_read.py` was edited once after job 11800928 (the job log prints sha 8f97a976...): in `twin --run` mode the Zhou-configuration check is no longer printed. The
  `table --stand-in` here ran on the final file; the compute steps were not re-run on it.

## 4. Readings of the pre-set made by the tool (strict side, for the parent to confirm or overrule before the read)

* README 4 names `tools/l5tw_t61_health.py --windows 6000` without a reference run. T126's is 11790528 (coned), T71's the T32 run (same configuration). The tool requires the
  verdict against BOTH.
* Fallback strips are listed; strips bracketing 0.6 R / 0.8 R (T126's W rows) are not a gate for Z rows. If the tip strip is a fallback strip, Z9a is labelled "fed by ring (fallback strip)".
* `table` with no `--case` reads every finished run and refuses (exit 6, `refused.json`, no table) if one of them failed a gate; `--case zhou_n20` reads that one alone and labels the other by its state.
