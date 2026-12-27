# L5 T136: the key-less `bem.twist_estimator` consumers written before T127 are pinned to `ring`

2026-12-27, branch `feat/windio2-support`, base bede6e8c (the task started at 7b7a9842; bede6e8c only adds tracked files under
`logs/` and `docs/`). Nothing committed. `src/`, `AGENTS.md`, the skills, the odd document, `scripts/known-red-*.txt` and
`tests/validation/bem/test_twist_estimator_box_skin_t53.py` are untouched by this task (the last one is modified in the working tree
by another worker). No production default changes. No number of a run is re-measured here: T136 changes which estimator a case or a
tool ASKS for, and proves it with configuration reads and tests, not with a coupled run.

## 1. Inventory

`logs/l5_twoway/t136/inventory.md` (taken before the edits; one correction, stated there). Counts of its section 1, 100 tracked files
with a `bem:` block:

| class | files |
|---|---|
| key-less fluid case / template written before T127, inside the edit surface | 63 |
| key-less fluid case written before T127, OUTSIDE the edit surface | 12 |
| carries an explicit key (`flat_cut` 6, `box_skin` 2, `ring` 2: T126, T129, T131, T135) | 10 |
| `deformed_twist: false` inside `bem:`, no estimator acts (`cases/l5_oneway_rated/fluid`, `smoke`) | 2 |
| not a fluid case (12 `solid.yaml` with the solid-side `bem:` block, 1 python test with an inline yaml) | 13 |

Beyond the `bem:`-line search (inventory sections 2 to 5): 14 generator scripts that `sed` the template
`tools/l5tw_t5_cases/fluid.yaml.in`, 3 of them with an estimator variable; 9 tools of the T127 list that rebuild a participant from a
stored run (150 stored cases on scratch: 126 key-less, 15 `flat_cut`, 9 `box_skin`); 15 python files with an in-code key-less `bem`
configuration; 4 equal-weight callers.

## 2. What was pinned

### 2.1 Case files and templates: 63 files, one added line each

`  twist_estimator: ring   # T136: written before T127 (b1778715), when an absent key read the ring; pinned to the read this case was made with`

directly after the `deformed_twist` line where the block has one, else after the last key of the `bem:` block (`deformed_twist`
defaults to true). `git diff --numstat` gives `1 0` for each of the 63 files. All 61 yaml files load with `bem.twist_estimator == "ring"`
(`yaml.safe_load`; the two `.in` templates are not yaml before substitution).

| file | line |
|---|---|
| `cases/l5_twoway_rated/fluid/fluid.yaml`, `smoke/fluid.yaml` | 43 |
| `cases/l5_twoway_rated/t107_n20/fluid.yaml` | 46 |
| `cases/l5_twoway_rated/t118_n20/fluid.yaml`, `t118_n20_smoke_ctl/fluid.yaml`, `t118_n30/fluid.yaml` | 46 |
| `tools/l5tw_t5_cases/fluid.yaml.in` | 44 |
| `tools/ladder_case3_cases/fluid.yaml.in` | 24 |
| `tests/IEA15MW/ch6_prepared_cases/*fluid*.yaml` (32 files: `fluid_dlc_1.1`, `_6.1`, `_6.3`, `gen_op_v{8,10,12}_fluid`, `gen_v*_s*_fluid`) | end of the `bem:` block |
| `tests/IEA15MW/frontiersin_2025_yaw/fluid_yaw_{0,10,20,30,40}.yaml`, `frontiersin_2025_yaw_anim/fluid_yaw_0.yaml`, `yaw_smoke_cases/fluid_yaw_0.yaml` | end of the `bem:` block |
| `tests/IEA15MW/convergence_b1_b2/fluid_{dt_coarse,dt_fine,h_coarse,h_fine}.yaml`, `ab_test/fluid_yaml.yaml`, `ab_test/fluid_yaml_dt005.yaml` | end of the `bem:` block |
| `tests/IEA15MW/_short_hcoarse/fluid_h_coarse.yaml`, `_short_hcoarse_dt5e3/fluid_h_coarse.yaml`, `_short_yaw0/fluid_yaw_0.yaml`, `_short_yaw0_dt5e3/fluid_yaw_0.yaml`, `parked_v50/fluid_v50.yaml` | end of the `bem:` block |
| `tests/exp_aero_damp_off/yaw_0/fluid_yaw_0.yaml`, `tests/exp_twist_feedback_off/yaw_0/fluid_yaw_0.yaml`, `tests/exp_feedback_off/{radius_off,twist_off,both_off}/fluid_yaw_0.yaml` | end of the `bem:` block |

The exact `file:line` list of the 63 is `pinned.txt` beside this file.

### 2.2 Generator scripts: `scripts/slurm/l5_t24_tight.sbatch`, `scripts/slurm/l5_t71_tight.sbatch` (the same change in both)

- `TWEST` defaults to `ring` (`"${TWEST:=ring}"`, t24 `:39`, t71 `:43`; an empty exported `TWEST=` is the default too). Accepted values:
  `box_skin | ring` (t24 `:86`, t71 `:106`).
- The generated `fluid.yaml` gets exactly ONE estimator line: any line inherited from the (now pinned) template is deleted, then the
  one asked for is written after `deformed_twist`, and the script exits 3 unless that line is the only `twist_estimator` line.
- A `$SNAP` whose participant has no `twist_estimator` (before T61): `ring` writes nothing (the ring is that code's only read),
  `box_skin` is refused as before.
- Checked by evaluating the block of each script on the pinned template (login node, no launch): `ring` -> line 44
  `twist_estimator: ring`; `box_skin` -> line 44 `twist_estimator: box_skin`, one line; a snapshot without the key -> no line (`ring`)
  / refusal (`box_skin`); any other value -> refusal. `bash -n` clean. Neither script was launched.
- Consequence to know: a case generated now is one line longer than the same case generated before T136. A wrapper that diffs
  the generated case against a STORED key-less case and allows only named lines stops on that line, loudly: `l5_t71_run.sbatch:89-92`
  (through `l5_t71_tight`). With a snapshot made after T136 the same happens through the pinned template in `l5_t69_run.sbatch:69-70`,
  `l5_t70_run.sbatch:75-76, 83-84`, `l5_t77_run.sbatch:74-75, 80-81` (through `l5_t64_tight`), and in `l5_t107_n20.sbatch:70-72`,
  `l5_t118_run.sbatch:94-108` (the committed cases of 2.1). All of them are outside the edit surface; with their frozen snapshots of
  before T136 they behave as before.

The 11 generators without an estimator variable (`l5_t5_run`, `l5_t5_rigid`, `l5_t5d_cone_run`, `l5_t5e_run`, `l5_t5f_run`,
`l5_t15_run`, `l5_t17_run`, `l5_t18_run`, `l5_t19_run`, `l5_t20_run`, `l5_t26_run`) need no edit: they copy the template, which now
carries the key. This holds for a template read from the working tree or from a snapshot made after T136; a snapshot made before keeps
the key-less template.

### 2.3 Tools that rebuild a participant from a stored run

New shared helper `tools/l5tw_t136_pin.py` (test `tools/tests/test_l5tw_t136_pin.py`):

- `pin_stored(cfg, run)`: key present -> untouched; key absent and the run carries the participant's own record
  `bem_twist_estimator.json` (written since T127) -> untouched (the run read its code's default); key absent and no record ->
  `bem.twist_estimator = "ring"` in the in-memory dictionary. The stored file is never written. It returns a sentence, which the
  tools print to stderr (`T136 twist_estimator of <case>: pinned: ...`).
- `build_participant(run, T58.build_participant)`: calls the builder it is given and wraps `fsi_participant.build_from_config` for the
  duration of the call, so the pin reaches the dictionary `tools/l5tw_t58_axial.build_participant` loads (that file is outside the
  edit surface). Because the attribute is looked up at call time, the tools that REPLACE `T58.build_participant` by a participant
  already built (`l5tw_t107_read.py:415`, `l5tw_t130_terms.py:218`, both on later runs) keep their participant and nothing is pinned.

| tool | line | stored runs it reads | their case | read before T136 on this tree -> after |
|---|---|---|---|---|
| `l5tw_t30_delta_split.py` | 81 (`PIN.pin_stored`) | 11780239 (T24) | key-less | `flat_cut` -> `ring` |
| `l5tw_t64_ladder.py` | 215, 228 | 11789095 (T59), 11786724 (T51) | key-less | `flat_cut` -> `ring` |
| `l5tw_t64_tip.py` | 153 | 11786724 (T51) | key-less | `flat_cut` -> `ring` |
| `l5tw_t65_nodal.py` | 363 | 11790528 (T64), 11786724 | key-less | `flat_cut` -> `ring` |
| `l5tw_t73_bands.py` | 208 | 11790528 (T64) | key-less | `flat_cut` -> `ring` |
| `l5tw_t75_dec.py` | 128 | 11790528 (T64) | key-less | `flat_cut` -> `ring` |
| `l5tw_t86_zhou_bands.py` | 221 | 11792251 (T71, Zhou) | key-less | `flat_cut` -> `ring` |
| `l5tw_t103_replay.py` | 54 | 11790528 (T64, N20), 11791945 (T69, N30) | key-less | `flat_cut` -> `ring` |
| `l5tw_t107_replay.py` | 123 | 11790528 (T64) | key-less | `flat_cut` -> `ring`; its stamp `case bem keys` now shows `'twist_estimator': 'ring'` (the key the participant was built with, not a key of the stored file) |

"flat_cut -> ring" is what the configuration asks for; the strips without a cut (strip 0) read the ring in both. None of these tools
was re-run on a stored run in this task: the change of read is shown by the unit test on synthetic case files, not by a re-measured
number of T30 .. T107.

## 3. Deliberately NOT pinned, and why

| what | why |
|---|---|
| `cases/l5_twoway_rated/t126_cut_n20`, `_n30`, `t126_ring_n20`, `_n30`, `t129_fol_*`, `t131_zhou_*`, `t135_box_*` (10 fluid yamls) | they carry an explicit key; the production L5 cases and T129 / T131 / T135 are excluded by the task |
| `cases/l5_oneway_rated/fluid/fluid.yaml`, `smoke/fluid.yaml` | `bem.deformed_twist: false` inside the block: no estimator acts, before and after T127 (`effective = none`); outside the edit surface as well |
| `tools/l5tw_t46_frame_rerun.py` (`proof`) | it does not rebuild from a stored run: it is the in-job proof on the case ABOUT to run (wrappers of T46, T51, T59, T61-long), on the snapshot's own code, evaluated at zero displacement, where no estimator changes a number. A pin there would report `ring` for a key-less case that the run itself then reads with its code's default. Its `table` subcommand builds no participant |
| `tools/l5tw_t64_variant.py`, `l5tw_t75_bd.py`, `_core`, `_fields`, `_read`, `_twin`, `l5tw_t103_budget.py`, `_def`, `_table` | they build no participant from a case file (inventory section 3) |
| tests whose subject is the default (`tests/validation/bem/test_twist_estimator_flat_cut.py`, `test_twist_estimator_box_skin.py`, the key-less rows of `tests/validation/fsi_analytic/test_case3_static_flow.py`) | excluded by the task; not touched |
| the top-level `deformed_twist: false` / `deformed_radius: false` of `tests/exp_feedback_off/*` | a finding (section 6), not an estimator key: left where it is |

## 4. Tests, before / after

One job, 11801619 (`sequana_cpu_dev`, `--ntasks=8`, 20 min, `TMPDIR=$SCRATCH/tmp/l5_t136/job-11801619`; the first submission was
refused by `AssocMaxSubmitJobLimit`, the retry after 5 min was accepted), same command and same node for both sides, one pytest
process per file: `python -m pytest <file> -q -p no:cacheprovider -o addopts="" --tb=line -W ignore --junitxml=...`.
BEFORE = `git archive` of HEAD bede6e8c (`tests tools cases scripts pyproject.toml`) in `$SCRATCH/tmp/l5_t136/head`, with `logs docs
odd src crates benchmarks` as symlinks to the checkout (`src/` is identical on both sides). AFTER = the working tree with every pin of
section 2 except the two late ones (`tests/exp_feedback_off/twist_off`, `both_off`, pinned after the job started; no pytest file reads
them: their only consumer is `tests/submit_exp_feedback_off.sh`). Files: every test that names a pinned case, template or generator,
the tests of the edited tools, and `test_case3_static_flow.py` for the ladder helpers. Products: `tests-11801619/` beside this file
(junit and output per file, `summary_before.txt`, `summary_after.txt`).

| test file | before (bede6e8c export) | after (working tree) |
|---|---|---|
| `tests/software/test_fsi_output_switch.py` | 4 failed, 10 passed | 4 failed, 10 passed |
| `tests/test_deformed_presweep_default.py` | 16 passed | 16 passed |
| `tests/test_structural_velocity_default.py` | 11 passed | 11 passed |
| `tests/software/test_windio2_rigid_variant.py` | 4 passed | 4 passed |
| `tests/test_ccx_fsi_parity_parked_v50.py` | 4 passed, the 5th cut by the job limit | 4 passed, the 5th cut by the job limit |
| `tests/test_ch6_dlc_prepared_cases.py` | 45 passed | 45 passed |
| `tests/test_frontiersin_2025_yaw_fsi.py` | 39 passed, 3 skipped | 39 passed, 3 skipped |
| `tests/test_removed_config_keys.py` | 8 passed | 8 passed |
| `tests/test_solver_type_removed_inertial.py` | 8 passed | 8 passed |
| `tests/software/rotor/test_rotor_solver_wiring.py` | 3 passed | 3 passed |
| `tests/validation/fsi_analytic/test_case3_static_flow.py` | 10 passed | 10 passed |
| `tools/tests/test_l5tw_sbatch_exit_status.py` | 16 passed | 16 passed |
| `tools/tests/test_l5tw_t103_budget.py` | 5 passed | 5 passed |
| `tools/tests/test_l5tw_t103_def.py` | 15 passed | 15 passed |
| `tools/tests/test_l5tw_t107_read.py` | 41 passed | 41 passed |
| `tools/tests/test_l5tw_t107_replay.py` | 6 passed | 6 passed |
| `tools/tests/test_l5tw_t114_sbatch.py` | 2 failed, 6 passed | 2 failed, 6 passed |
| `tools/tests/test_l5tw_t118_cases.py` | 11 passed | 11 passed |
| `tools/tests/test_l5tw_t118_read.py` | 25 passed | 25 passed |
| `tools/tests/test_l5tw_t118_ref0r.py` | 9 passed | 9 passed |
| `tools/tests/test_l5tw_t118_smoke.py` | 11 passed | 11 passed |
| `tools/tests/test_l5tw_t136_pin.py` | does not exist | 15 passed |
| `tools/tests/test_l5tw_t46_frame_rerun.py` | 39 passed | 39 passed |
| `tools/tests/test_l5tw_t58_axial.py` | 10 passed | 10 passed |
| `tools/tests/test_l5tw_t58_health.py` | 3 passed | 3 passed |
| `tools/tests/test_l5tw_t5_core.py` | 14 passed | 14 passed |
| `tools/tests/test_l5tw_t61_health.py` | 15 passed | 15 passed |
| `tools/tests/test_l5tw_t61_longread.py` | 3 passed | 3 passed |
| `tools/tests/test_l5tw_t61_onepass.py` | 11 passed | 11 passed |
| `tools/tests/test_l5tw_t64_ladder.py` | 5 passed | 5 passed |
| `tools/tests/test_l5tw_t64_tip.py` | 2 passed | 2 passed |
| `tools/tests/test_l5tw_t64_variant.py` | 4 passed | 4 passed |
| `tools/tests/test_l5tw_t65_nodal.py` | 41 passed | 41 passed |
| `tools/tests/test_l5tw_t73_bands.py` | 16 passed | 16 passed |
| `tools/tests/test_l5tw_t75_bd.py` | 4 passed | 4 passed |
| `tools/tests/test_l5tw_t75_core.py` | 34 passed | 34 passed |
| `tools/tests/test_l5tw_t75_dec.py` | 6 passed | 6 passed |
| `tools/tests/test_l5tw_t75_fields.py` | 8 passed | 8 passed |
| `tools/tests/test_l5tw_t75_read.py` | 11 passed | 11 passed |
| `tools/tests/test_l5tw_t75_twin.py` | 2 passed | 2 passed |
| `tools/tests/test_l5tw_t86_zhou_bands.py` | 29 passed | 29 passed |

Totals from the junit files: before 565 tests (556 passed, 6 failed, 3 skipped); after 580 (571 passed, 6 failed, 3 skipped); 565
common, **0 outcomes moved**; the 15 tests only on the after side are the new `test_l5tw_t136_pin.py`.

- The 6 failures are the same 6 on both sides: 4 in `tests/software/test_fsi_output_switch.py` (pre-existing, L282) and 2 in
  `tools/tests/test_l5tw_t114_sbatch.py` (section 6 item 4; same assertion lines on both sides).
- NOT COMPLETED on either side: `tests/test_ccx_fsi_parity_parked_v50.py::test_dynamic_deck_runs_in_ccx` (a CalculiX dynamic run; the
  job reached its 20 min limit, state TIMEOUT). The four tests before it passed on both sides. It was not run again. It reads
  `tests/IEA15MW/parked_v50/fluid_v50.yaml` only to copy it next to the CalculiX deck; whether it passes was not shown here.
- What these tests can and cannot say: they read the pinned files as configuration (structure, keys, defaults, case diffs,
  generated decks). None of them builds a participant from a pinned file and reads a twist, so no test passed before only because of
  the silent `flat_cut`, and none shows the pinned read either. That the pin reaches the participant is shown by
  `test_l5tw_t136_pin.py` (the dictionary handed to `build_from_config`) and by the yaml load of section 2.1.
- No test changed outcome, so nothing was un-pinned and no tolerance, band or registry was touched.

Helper, test-first: `tools/tests/test_l5tw_t136_pin.py` was written before `tools/l5tw_t136_pin.py` and seen failing (collection
error `ModuleNotFoundError: No module named 'l5tw_t136_pin'`), then 12 passed with the helper. The 3 tests of
`build_participant` were added together with its second design (through `T58.build_participant`, after the replaced-builder callers
were found) and were NOT seen failing first. 15 passed on the login node (3.8 s) and in the job.

`scripts/check.sh quick` on the final tree (login node, background): **75 passed, 1 xfailed in 79.01s**, ruff clean,
`logs/check/quick-20261227T102318.log` (an earlier run before the two late pins: 75 passed, 1 xfailed in 86.75s,
`quick-20261227T100637.log`). `ruff check` is clean on the 11 changed python files. `ruff format --check` is clean on the two new
files; the 9 edited tools were not format-clean at HEAD (checked on the bede6e8c export: "9 files would be reformatted") and were
left in their own style, the edits being one or two lines each.

## 5. `tools/l5tw_t61_preserve.py` and the equal-weight callers

`tools/l5tw_t61_preserve.py` does NOT "treat an absent key as ring": it records two families of digests, key absent and key `ring`,
and its premise (docstring line 1, "PRESERVE") is that both are the same read. That premise is no longer right, and the tool no longer
runs on this tree: `PYTHONPATH=src scripts/aeroenv.sh python tools/l5tw_t61_preserve.py --out <json>` ends in
`AttributeError: 'BEMFSIParticipant' object has no attribute '_strip_centres'` at `fsi_participant.py:1951` (`_init_flat_cut`),
reached from `tools/l5tw_t61_preserve.py:114` with the key absent: the stub of the T61 test takes the default `flat_cut` path, which
needs attributes the stub never sets (run on the login node, 6 s, log `$SCRATCH/tmp/l5_t136/t61_preserve.log`). It fails loudly, it
is outside the edit surface, and it was not changed. As a T61 differential it can only be reproduced on a tree before T127.

Equal-weight callers (inventory section 5; measured in `equal_weights.json`, the wing of `test_case3_static_flow`, `q/q_D = 0.6`,
one mesh, a diagnostic of which estimator is read and not a converged physical number):

| caller | reads now |
|---|---|
| `tests/validation/fsi_analytic/test_case3_static_flow.py:218` | `ring`, pinned by T127 (D3): -0.582 % against the closed form |
| `tools/ladder_case3_run.py:116-126` (`setup`, static reference) | key absent. Two-way: `flat_cut`, and with `--weights equal` the result is BITWISE the production-weights result (+1.876 %): degenerate, the D3 defect. One-way: nothing at construction, the ring when the twist is read |
| `tools/ladder_case3_run.py:278-288` (`read`, both weightings on the stored dump) | the ring (feedback switched on after construction): the two weightings differ, not degenerate |
| `tools/ladder_case3_cases/fluid.yaml.in` -> `tools/ladder_case3_fluid.py` (the coupled run; `eq06 ... --weights equal` of `scripts/slurm/ladder_case3_batch.sbatch:19`) | before T136: as the row of `setup`, degenerate for two-way + equal. After T136 (template pinned): `ring` |

Consequence of pinning the template and not `tools/ladder_case3_run.py` (outside the edit surface): for a two-way case generated now,
the coupled run reads the ring and the tool's own static reference (`:116`) reads the flat cut. With production weights the two reads
differ by 2e-9 relative in the tip twist; with `--weights equal` they differ by 2.46 points of the closed form (-0.582 % against +1.876 %).
The fix is one argument, `twist_estimator="ring"`, in the `h.wing_participant(...)` call at `tools/ladder_case3_run.py:116`
(`wing_config` already takes it, `case3_helpers.py:331`). Until then a `--weights equal` two-way comparison of coupled against static
in that tool is a comparison of two estimators. Before T136 both halves were degenerate together and agreed.

## 6. Findings outside the task

1. `tests/exp_feedback_off/twist_off`, `both_off`, `radius_off`: `deformed_twist: false` / `deformed_radius: false` sit at the TOP
   level of the yaml (line 56 / 57, column 0), and the participant reads `bem.*` only. On today's code "twist off" and "both off" feed
   the elastic twist, and "radius off" follows the deformed radius. Not changed. Whether the code of 2026-09-23 read the top level
   was not checked, so nothing is claimed here about the experiment's stored results.
2. `tools/l5tw_t61_preserve.py` no longer runs (section 5).
3. `scripts/slurm/l5_t64_tight.sbatch` (outside the edit surface) has the old block: with a snapshot made after T136 (pinned
   template) and `TWEST=box_skin` it inserts `twist_estimator: box_skin` after `deformed_twist` and the template's `ring` line
   stays below it. `yaml.safe_load` takes the LAST duplicate key (checked: `{'twist_estimator': 'ring'}`), and the script's own
   `grep` check passes: the case would ask for `ring` while saying `box_skin` on the line above. Its known caller with `box_skin`,
   `l5_t68_run.sbatch:52-57`, has a proof that compares the mode with the wanted one and aborts; a direct call has no such guard.
   It needs the block of `l5_t24_tight.sbatch:86-103`. With `TWEST` unset it now generates `ring` through the template, as intended.
4. Two tests are red on both trees and absent from `scripts/known-red-full.txt` (not re-derived here, the registry is not edited by
   hand): `tools/tests/test_l5tw_t114_sbatch.py::test_a_stale_pass_of_an_earlier_run_does_not_count` and
   `::test_all_cases_normal_gives_exit_zero_and_a_provenance_record`. `tools/tests` is outside `testpaths`, so the registry may not
   be the place for them at all. The 4 `tests/software/test_fsi_output_switch.py` reds are the ones already known (L282).

## 7. NOT covered

- The 12 key-less fluid cases outside the edit surface (`tests/smoke_fix/**` 8, `tests/zeta_sweep/**` 3,
  `tests/archive/numad_xlsx_configs/IEA15MW/ab_test/fluid_xlsx.yaml`): they still read `flat_cut`.
- `scripts/slurm/l5_t64_tight.sbatch` (section 6 item 3) and `tools/ladder_case3_run.py:116` (section 5).
- The tools outside the surface that rebuild from key-less stored runs and still read `flat_cut` on this tree:
  `tools/l5tw_t58_axial.py` (its own `run`), `l5tw_t62_replay.py`, `l5tw_t62_startup.py`, `l5tw_t63_rigid.py`, `l5tw_t63_torque.py`,
  `l5tw_t66_replay.py`, `l5tw_t68_instrument.py`, `l5tw_t76_instrument.py`, `l5tw_t80_reverse_swap.py`, `l5tw_t5_rigid.py`, and
  `l5tw_t118_read.py` when it is given a key-less case. Changing `tools/l5tw_t58_axial.build_participant` itself to call
  `l5tw_t136_pin.pin_stored` would cover eight of them at once.
- The 126 key-less stored cases on scratch are not edited (they are evidence). A tool that is not listed in 2.3 reads them with
  today's default.
- The in-code key-less configurations of inventory section 4 (15 python files).
- Snapshots made before T136 keep the key-less template and cases: a generator run on such a snapshot with post-T127 code and no
  `TWEST` handling of its own still produces a key-less case. `l5_t24_tight` and `l5_t71_tight` write the key themselves and are
  not affected.
- No edited tool was re-run on a stored run, no generator was launched, no coupled run was made: the read each one asks for is shown
  by configuration and unit test only.
- `tests/test_ccx_fsi_parity_parked_v50.py::test_dynamic_deck_runs_in_ccx` did not finish on either side (section 4).
- The stale documents that still describe the old behaviour (the header comments of the wrappers that say "TWEST unset = nothing
  written", `docs/`) were not searched.

## 8. FINDINGS (user instruction of 2026-12-27: anything that explains an open item, and any defect however small)

### (a) The open items of the L5 closure

Nothing found here explains the twist gap, D3, the trailing-panel deflection outboard of 0.7 R, the Zhou gaps or the tip estimator.
What was checked, so that the null is a result and not an omission:

- The production cases (`t126_cut_n20` / `_n30`) carry no key that the code ignores except `include_pitching_moment` (b1 below, a
  declared no-op: Mp is always applied).
- `t131_zhou_n20/fluid.yaml` differs from `t126_cut_n20/fluid.yaml` in exactly three lines (`tilt`, `precone`, `cone_structure`
  absent): no unintended difference between the Zhou case and the production case on the fluid side. The solid side was not diffed.
- `t129_fol_*` differs from `t126_cut_*` in exactly the two follower keys.
- The tools written after T127 that read the closing numbers guard the estimator themselves (`l5tw_t132_d3.py:756`,
  `l5tw_t133_split.py:486` refuse a case that is not `flat_cut`); `l5tw_t130_terms.py:218` hands its own participant to the older
  tools. So the silent change of read of section 2.3 did not enter T128 .. T135 through these three. Any OTHER number produced
  between b1778715 (2026-12-26 08:58) and T136 by a tool of section 2.3 / section 7 on a key-less stored run was read with
  `flat_cut`, not with the ring of the run: none was identified, the logs were not searched for one.
- The only fallback strip of the flat cut on the blade meshes is strip 0 (root), not the tip.

### (b) Defects and inconsistencies, none fixed

1. `include_pitching_moment` is read by no code: its only occurrence in `src/aeroelast` is the dataclass field
   `core/config.py:555`. 19 fluid cases carry it inside `bem:` (e.g. `tools/l5tw_t5_cases/fluid.yaml.in:48`,
   `cases/l5_twoway_rated/t107_n20/fluid.yaml:53`; their comment says so: "the projector always applies Cm").
   `tests/smoke_fix/mp_off/fluid_yaw_0.yaml:56` sets it `false`, at the top level: the "Mp off" case switches nothing off.
2. Top-level `deformed_twist: false` / `deformed_radius: false` in `tests/exp_feedback_off/{twist_off,both_off,radius_off}/fluid_yaw_0.yaml:56-57`:
   not read (section 6 item 1). The three "feedback off" cases are, on today's code, the feedback-on case.
3. `tools/l5tw_t61_preserve.py:114` crashes on this tree (section 5).
4. `scripts/slurm/l5_t64_tight.sbatch`: duplicate-key hazard with a post-T136 snapshot and `TWEST=box_skin` (section 6 item 3); its
   line 139 prints `twest=unset(ring)` for an unset `TWEST`, which with post-T127 code and a pre-T136 template is `flat_cut`.
5. Comments that contradict the value: the `deformed_twist` line says "(production estimator, skin wall-length weights)" in cases
   whose estimator is not the weighted ring: `t126_cut_n20/fluid.yaml:45`, `t131_zhou_n20/fluid.yaml:44`, `t135_box_n20/fluid.yaml:45`
   (and the N30 siblings, `t129_fol_*`). `cases/l5_twoway_rated/fluid/fluid.yaml:42` and `smoke/fluid.yaml:42` say "(production
   estimator, equal nodal weights)": the ring has skin-length weights since S46. In the 8 cases / templates pinned here the same
   comment now stands above `twist_estimator: ring`, where "production estimator" is no longer true either (not edited: one line
   per file was the task).
6. `twist_estimator: flat_cut   # T126 (L275): opt-in` (`t126_cut_*/fluid.yaml:46`, `t131_zhou_*/fluid.yaml:45`): `flat_cut` is the
   default since T127, not an opt-in.
7. The estimator line sits at a different place in sibling cases: line 46 (after `deformed_twist`) in `t126_cut_n20`, line 49 in
   `t126_ring_n20`. Cosmetic, but a line-based diff of the two shows two hunks for one difference.
8. `cases/l5_twoway_rated/fluid/fluid.yaml` and `smoke/fluid.yaml` (2026-11-16) have no `deformed_precurve` (default FALSE,
   `fsi_participant.py:554, 1443`) and no `deformed_presweep` (default TRUE, `:808, 1494`): the edge channel is fed and the flap
   channel is not, with no stated reason; no `cone_structure` with `precone: -4.0`; their header (line 2) names only twist and radius.
   They are not the cases of any closing run; the only tracked reader found is `tools/l3v2_t37_conservation.py`.
9. `cases/l5_twoway_rated/t107_n20/fluid.yaml` (and the `t118_*` copies): the header still says "template; the sbatch substitutes
   the REPO, N and WF markers" although the file is a substituted case, and `blade_file` / `yaml_file` are absolute paths of this
   machine (`/scratch/leahk/eduardo.donestevez/fem-shell/...`): the committed case does not run from another checkout.
10. Stale line references in the generator headers: `l5_t24_tight.sbatch:19-21`, `l5_t71_tight.sbatch:23-25`, `l5_t64_tight.sbatch:19-21`
    (and `l5_t18/19/20/26_run`) cite `fsi_participant.py:913`, `:912`, `:1045` as where the keys are read; they are read at
    `:1231`, `:1230`, `:1443` today (`:911-914` is the partner-angle comment).
11. `tools/l5tw_t107_replay.py:124`: `keys_in_case` is taken from the dictionary the participant was built with; after T136 it
    shows `'twist_estimator': 'ring'` for a stored file that has no such key (introduced by this task, stated in 2.3).
12. `tools/tests/test_l5tw_t114_sbatch.py`: 2 tests red on both trees (`:89` `AssertionError: ../STEP_A_PRESET.md: OK`, `:110`
    `assert 1 == 0`), in no registry (section 6 item 4). Cause not investigated.
13. The tests of section 4 pass without ever building a participant from the pinned files: `tests/test_ch6_dlc_prepared_cases.py`
    (45) and `tests/test_frontiersin_2025_yaw_fsi.py` (39 passed, 3 skipped) are green with or without the key, i.e. they do not
    guard which estimator those cases read. Not a wrong pass, a missing guard.
14. `tests/exp_twist_feedback_off/yaw_0/fluid_yaw_0.yaml` carries no `deformed_twist` key at all, at any level: by its directory
    name it is a twist-feedback-off experiment, by its content it feeds the twist. How the experiment switched it off (code branch,
    environment) was not found in the file.
