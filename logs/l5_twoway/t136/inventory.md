# L5 T136: inventory of the key-less `bem.twist_estimator` consumers written before T127

Taken on 2026-12-27 on `feat/windio2-support` at bede6e8c (the task started at 7b7a9842; bede6e8c only adds tracked files under `logs/`
and `docs/`), BEFORE any file was edited: the table of section 1 is `inv.tsv` of `$SCRATCH/tmp/l5_t136/`, written by `inv.py` there
before `pin.py` ran. T127 = commit b1778715 (2026-12-26 08:58), where an absent `bem.twist_estimator` started to mean `flat_cut`.

Facts read in the code, not assumed:

- `bem.deformed_twist` defaults to **true** (`src/aeroelast/solvers/bem/fsi_participant.py:1231`, `:1785`, `:1837`,
  `_bem_cfg.get("deformed_twist", True)`), so a `bem:` block with neither key feeds the elastic twist and reads the default estimator.
- `twist_estimator_mode` (`fsi_participant.py:526-542`) accepts an explicit `ring` with `deformed_twist: false`; `box_skin` and
  `flat_cut` there raise. A pin to `ring` is therefore legal in every case, one-way cases included.
- What a key-less case reads now: `flat_cut` on a coupling mesh with skin elements, with the ring on the strips that have no cut at
  their centre (strip 0 on the N20 / N30 blade meshes); the ring by a named fallback on a mesh without skin elements; nothing
  (`none`) with `deformed_twist: false`.

Method of section 1: every tracked file outside `src/`, `odd/`, `logs/`, `docs/` with a line `bem:` (`git grep -lE '^\s*bem:\s*$'`,
100 files); per file the `deformed_twist` and `twist_estimator` values found, the commit that last touched it
(`git log -1 --format='%h %ad' --date=short -- <file>`) and whether that commit is an ancestor of `b1778715~1` (`before`), of
`b1778715` itself (`at`) or neither (`after`) (`git merge-base --is-ancestor`). The date 2026-11-19 of b5d5c49a on the `tests/` files
is a tree-wide commit, not the date they were written (all older); "before" holds either way.

Sections 2 to 5 cover what a `bem:`-line search cannot find: generators, tools that rebuild from stored runs, in-code configurations
and the equal-weight callers.

## 1. Tracked files with a `bem:` block

CORRECTION made during the task (after the first pins, before the report): the first version of this table read
`tests/exp_feedback_off/twist_off/fluid_yaw_0.yaml` and `both_off/fluid_yaw_0.yaml` as `deformed_twist: false`. Their line 56 is a
TOP-LEVEL key (column 0, after the `output:` block), and the participant reads `bem.deformed_twist` only
(`fsi_participant.py:538, 1231, 1785, 1837`; no other reader in `src/aeroelast`): on today's code both cases feed the elastic twist
and were key-less, so they belong to the pinned set. The same holds for the top-level `deformed_radius: false` of `both_off` and
`radius_off`. Whether the code of 2026-09-23 (5234b489, when the files were written) read top-level keys was not checked. This is a
finding on those three cases, not something T136 changes: the keys were left where they are.

| file | `deformed_twist` | `twist_estimator` | last commit | vs b1778715 | decision |
|---|---|---|---|---|---|
| `cases/l5_oneway_rated/fluid/fluid.yaml` | false | absent | 7735daa5 2026-12-15 | before | NOT pinned: `deformed_twist: false`, no estimator acts (effective `none` before and after T127) |
| `cases/l5_oneway_rated/smoke/fluid.yaml` | false | absent | 7735daa5 2026-12-15 | before | NOT pinned: `deformed_twist: false`, no estimator acts (effective `none` before and after T127) |
| `cases/l5_twoway_rated/t135_box_n20/fluid.yaml` | true | box_skin | ccc82221 2026-12-26 | after | NOT pinned: carries `twist_estimator: box_skin` |
| `cases/l5_twoway_rated/t135_box_n30/fluid.yaml` | true | box_skin | ccc82221 2026-12-26 | after | NOT pinned: carries `twist_estimator: box_skin` |
| `cases/l5_twoway_rated/t126_cut_n20/fluid.yaml` | true | flat_cut | 137b3dff 2026-12-25 | before | NOT pinned: carries `twist_estimator: flat_cut` |
| `cases/l5_twoway_rated/t126_cut_n30/fluid.yaml` | true | flat_cut | 137b3dff 2026-12-25 | before | NOT pinned: carries `twist_estimator: flat_cut` |
| `cases/l5_twoway_rated/t129_fol_n20/fluid.yaml` | true | flat_cut | 4747105f 2026-12-26 | after | NOT pinned: carries `twist_estimator: flat_cut` |
| `cases/l5_twoway_rated/t129_fol_n30/fluid.yaml` | true | flat_cut | 4747105f 2026-12-26 | after | NOT pinned: carries `twist_estimator: flat_cut` |
| `cases/l5_twoway_rated/t131_zhou_n20/fluid.yaml` | true | flat_cut | 514db55e 2026-12-26 | after | NOT pinned: carries `twist_estimator: flat_cut` |
| `cases/l5_twoway_rated/t131_zhou_n30/fluid.yaml` | true | flat_cut | 514db55e 2026-12-26 | after | NOT pinned: carries `twist_estimator: flat_cut` |
| `cases/l5_twoway_rated/t126_ring_n20/fluid.yaml` | true | ring | b1778715 2026-12-26 | at | NOT pinned: carries `twist_estimator: ring` |
| `cases/l5_twoway_rated/t126_ring_n30/fluid.yaml` | true | ring | b1778715 2026-12-26 | at | NOT pinned: carries `twist_estimator: ring` |
| `cases/l5_twoway_rated/fluid/fluid.yaml` | true | absent | 9e27d312 2026-11-16 | before | PIN -> ring |
| `cases/l5_twoway_rated/smoke/fluid.yaml` | true | absent | 9e27d312 2026-11-16 | before | PIN -> ring |
| `cases/l5_twoway_rated/t107_n20/fluid.yaml` | true | absent | 8ee8b4ff 2026-12-22 | before | PIN -> ring |
| `cases/l5_twoway_rated/t118_n20/fluid.yaml` | true | absent | e580b156 2026-12-23 | before | PIN -> ring |
| `cases/l5_twoway_rated/t118_n20_smoke_ctl/fluid.yaml` | true | absent | e580b156 2026-12-23 | before | PIN -> ring |
| `cases/l5_twoway_rated/t118_n30/fluid.yaml` | true | absent | e580b156 2026-12-23 | before | PIN -> ring |
| `tests/IEA15MW/_short_hcoarse/fluid_h_coarse.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/_short_hcoarse_dt5e3/fluid_h_coarse.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/_short_yaw0/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/_short_yaw0_dt5e3/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ab_test/fluid_yaml.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ab_test/fluid_yaml_dt005.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/fluid_dlc_1.1.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/fluid_dlc_6.1.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/fluid_dlc_6.3.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_op_v10_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_op_v12_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_op_v8_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v11_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v13_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v15_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v17_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v19_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v21_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v23_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v25_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v3_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v3_s2_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v3_s3_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v3_s4_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v3_s5_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v3_s6_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v5_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v5_s2_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v5_s3_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v5_s4_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v5_s5_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v5_s6_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v7_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v7_s2_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v7_s3_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v7_s4_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v7_s5_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/ch6_prepared_cases/gen_v9_s1_fluid.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/convergence_b1_b2/fluid_dt_coarse.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/convergence_b1_b2/fluid_dt_fine.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/convergence_b1_b2/fluid_h_coarse.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/convergence_b1_b2/fluid_h_fine.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/frontiersin_2025_yaw/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/frontiersin_2025_yaw/fluid_yaw_10.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/frontiersin_2025_yaw/fluid_yaw_20.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/frontiersin_2025_yaw/fluid_yaw_30.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/frontiersin_2025_yaw/fluid_yaw_40.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/frontiersin_2025_yaw_anim/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/parked_v50/fluid_v50.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/IEA15MW/yaw_smoke_cases/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/exp_aero_damp_off/yaw_0/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/exp_feedback_off/both_off/fluid_yaw_0.yaml` | absent in `bem:` (a top-level `deformed_twist: false`, which the participant does not read) | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/exp_feedback_off/radius_off/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/exp_feedback_off/twist_off/fluid_yaw_0.yaml` | absent in `bem:` (a top-level `deformed_twist: false`, which the participant does not read) | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tests/exp_twist_feedback_off/yaw_0/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | PIN -> ring |
| `tools/l5tw_t5_cases/fluid.yaml.in` | true | absent | 80ec7c13 2026-12-06 | before | PIN -> ring |
| `tools/ladder_case3_cases/fluid.yaml.in` | @DEFORMED_TWIST@ | absent | 3c1ac252 2026-12-09 | before | PIN -> ring (see section 5: the matching call in `tools/ladder_case3_run.py` is outside the edit surface) |
| `tests/archive/numad_xlsx_configs/IEA15MW/ab_test/fluid_xlsx.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/smoke_fix/base_fix/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/smoke_fix/base_fix/fluid_yaw_0_tplus.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/smoke_fix/frame_ab/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/smoke_fix/frame_ab_abs/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/smoke_fix/mp_off/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/smoke_fix/short_diag/fluid_short.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/smoke_fix/twistfix_5s/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/smoke_fix/twistfix_cosine_5s/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/zeta_sweep/z_000/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/zeta_sweep/z_00048/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tests/zeta_sweep/z_003/fluid_yaw_0.yaml` | absent | absent | b5d5c49a 2026-11-19 | before | needs the pin, OUTSIDE the edit surface: not edited |
| `tools/tests/test_l5tw_t118_cases.py` | absent | absent | e580b156 2026-12-23 | before | not a case file (python test with an inline yaml) |
| `cases/l5_twoway_rated/t107_n20/solid.yaml` | absent | absent | 8ee8b4ff 2026-12-22 | before | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t118_n20/solid.yaml` | absent | absent | e580b156 2026-12-23 | before | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t118_n20_smoke_ctl/solid.yaml` | absent | absent | e580b156 2026-12-23 | before | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t118_n30/solid.yaml` | absent | absent | e580b156 2026-12-23 | before | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t126_cut_n20/solid.yaml` | absent | absent | 137b3dff 2026-12-25 | before | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t126_cut_n30/solid.yaml` | absent | absent | 137b3dff 2026-12-25 | before | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t126_ring_n20/solid.yaml` | absent | absent | 137b3dff 2026-12-25 | before | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t126_ring_n30/solid.yaml` | absent | absent | 137b3dff 2026-12-25 | before | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t129_fol_n20/solid.yaml` | absent | absent | 4747105f 2026-12-26 | after | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t129_fol_n30/solid.yaml` | absent | absent | 4747105f 2026-12-26 | after | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t135_box_n20/solid.yaml` | absent | absent | ccc82221 2026-12-26 | after | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |
| `cases/l5_twoway_rated/t135_box_n30/solid.yaml` | absent | absent | ccc82221 2026-12-26 | after | not a fluid case (solid yaml whose `bem:` block is the solid-side rotor geometry) |

- 12 : NOT pinned
- 62 : PIN -> ring
- 1 : PIN -> ring (see section 5
- 12 : needs the pin, OUTSIDE the edit surface
- 1 : not a case file (python test with an inline yaml)
- 12 : not a fluid case (solid yaml whose `bem

The 12 files "OUTSIDE the edit surface" are named in section 6.

## 2. Generators that write a fluid yaml

All of them `sed` the template `tools/l5tw_t5_cases/fluid.yaml.in` (key-less before T136, `deformed_twist: true`) into
`$RUN/case/fluid.yaml`. The template is read from the working tree or from a frozen snapshot `$SNAP`; a snapshot made before T136
keeps the key-less template.

| script | last commit | estimator handling before T136 | reads now with the key-less template on post-T127 code |
|---|---|---|---|
| `scripts/slurm/l5_t24_tight.sbatch` | fb33c0ec 2026-12-16, before | `TWEST` unset = nothing written; `TWEST=box_skin` inserts the line after `deformed_twist` | `flat_cut` (unset) |
| `scripts/slurm/l5_t71_tight.sbatch` | 717eb111 2026-12-18, before | same block, byte for byte | `flat_cut` (unset) |
| `scripts/slurm/l5_t64_tight.sbatch` | 2559cea5 2026-12-17, before | same block | `flat_cut` (unset); OUTSIDE the edit surface |
| `scripts/slurm/l5_t5_run.sbatch`, `l5_t5_rigid.sbatch`, `l5_t5d_cone_run.sbatch`, `l5_t5e_run.sbatch`, `l5_t5f_run.sbatch`, `l5_t15_run.sbatch`, `l5_t17_run.sbatch`, `l5_t18_run.sbatch`, `l5_t19_run.sbatch`, `l5_t20_run.sbatch`, `l5_t26_run.sbatch` | 2026-12-06 .. 2026-12-16, before | no estimator variable: the template as it is | `flat_cut`; covered by the pin of the template, no edit of the script needed |

Wrappers that call a generator and do not write the case themselves: `l5_t46_run`, `l5_t51_run`, `l5_t58_run`, `l5_t59_run`,
`l5_t61_run`, `l5_t61_long` (through `l5_t24_tight`); `l5_t64_run`, `l5_t66_run`, `l5_t68_run`, `l5_t69_run`, `l5_t70_run`,
`l5_t77_run` (through `l5_t64_tight`); `l5_t71_run` (through `l5_t71_tight`). `l5_t107_n20.sbatch` and `l5_t118_run.sbatch` copy the
committed cases `cases/l5_twoway_rated/t107_n20`, `t118_*` from their snapshot. The generators at or after T126
(`tools/l5tw_t126_cases.py`, `t129`, `t131`, `t135`) write an explicit key and are not part of this task.

Other tracked writers of a `bem` configuration (python, in code; found with a search for `"bem": {`, `["bem"] =`, `bem_config = {`):
section 4.

## 3. Tools that rebuild a participant from a STORED run's `case/fluid.yaml`

Stored cases on scratch, counted on 2026-12-27 (`$SCRATCH/l5_twoway/t*/*/case/fluid.yaml`, 150 files): 126 without the key, 15
`flat_cut`, 9 `box_skin`, 0 `ring` (the two ring runs of T126 are key-less: they were launched before T127 gave the cases the key, D5).
No run directory carries `bem_twist_estimator.json` (`find -maxdepth 6` under t126, t129, t131, t135: 0 files): the stored runs were made on
frozen snapshots that do not write the record.

| tool | how it builds | runs it reads (docstring / pre-set) | stored key | reads on today's tree, before T136 |
|---|---|---|---|---|
| `l5tw_t30_delta_split.py` | own `yaml.safe_load` + `build_from_config` (`:76-85`) | 11780239 (T24) | absent | `flat_cut` |
| `l5tw_t46_frame_rerun.py proof` | own load + `build_from_config` (`:444-450`) | the case ABOUT to run in the job (T46, T51, T59, T61-long wrappers), not a stored run | whatever the generator wrote | the default of the code it runs on; evaluated at zero displacement only |
| `l5tw_t64_ladder.py` | `T58.build_participant(a.on)`, `(a.off)` | 11789095 (T59), 11786724 (T51) | absent | `flat_cut` |
| `l5tw_t64_tip.py` | `T58.build_participant(a.off)` | 11786724 (T51) | absent | `flat_cut` |
| `l5tw_t64_variant.py` | pytest plugin, builds no participant | none | - | - |
| `l5tw_t65_nodal.py` | `T58.build_participant(a.run)` | 11790528 (T64), 11786724 | absent | `flat_cut` |
| `l5tw_t73_bands.py` | `T58.build_participant(a.run)` | 11790528 (T64) | absent | `flat_cut` |
| `l5tw_t75_dec.py` | `T58.build_participant(a.run)` | 11790528 (T64) | absent | `flat_cut` |
| `l5tw_t75_bd.py`, `_core`, `_fields`, `_read`, `_twin` | no participant from a case file | - | - | - |
| `l5tw_t86_zhou_bands.py` | `T58.build_participant(a.run)` | 11792251 (T71, Zhou configuration) (`"run"` of `logs/l5_twoway/t86/*.json`) | absent | `flat_cut` |
| `l5tw_t103_replay.py` | `T58.build_participant(a.run)` | 11790528 (T64, N20) and 11791945 (T69, N30) (`"run"` of `logs/l5_twoway/t103/*.json`) | absent | `flat_cut` |
| `l5tw_t103_budget.py`, `_def`, `_table` | no participant | - | - | - |
| `l5tw_t107_replay.py` | `T58.build_participant(a.run)` | 11790528 (T64) | absent | `flat_cut` |
| `l5tw_t61_preserve.py` | stub participants with the key absent and `ring`, no stored run | none | - | see RESULT.md section 5: it no longer runs |

`T58.build_participant` is `tools/l5tw_t58_axial.py:85` (outside the edit surface). `l5tw_t107_read.py:415` and
`l5tw_t130_terms.py:218` REPLACE that attribute by a participant they already built before calling into these tools: a pin must go
through the attribute at call time, not around it.

Other callers of `T58.build_participant` on stored runs, outside the edit surface (same change of read, not touched):
`l5tw_t58_axial.py` itself, `l5tw_t62_replay.py:262`, `l5tw_t62_startup.py:113`, `l5tw_t63_rigid.py:111`, `l5tw_t66_replay.py:104`,
`l5tw_t68_instrument.py:135`, `l5tw_t76_instrument.py:138`, `l5tw_t80_reverse_swap.py:315, 347`; and with their own loader
`l5tw_t5_rigid.py:28-34`, `l5tw_t63_torque.py:232`, `l5tw_t118_read.py:340` (also used by `l5tw_t128_read.py`, `l5tw_t135_read.py`,
which read keyed cases).

## 4. In-code `bem` configurations without the key (python, written before T127)

Not case files; listed because they are the same kind of consumer. All outside the edit surface, none edited.
`tests/bem/ccblade_frame_handoff_states.py`, `tests/software/test_fsi_output_switch.py`, `tests/software/test_ring_rotation_tilt.py`,
`tests/software/test_ring_skin_weights.py`, `tests/test_aero_fsi_dispatch.py`, `tests/test_rotor_aero_participant.py`,
`tests/validation/bem/test_coupling_diagnostics.py`, `tests/validation/bem/test_deformed_presweep.py`,
`tests/validation/bem/test_wall_flow_activation.py`, `tools/l3v2_t37_conservation.py`, `tools/l5_t18_acswap.py`,
`tools/l5tw_t33_twist_diag.py`, `tools/l5tw_t7_check.py`, `tools/tests/test_l5tw_t119.py`, `tools/tests/test_l5tw_t85_panel.py`.
The tests among them were measured head -> after3 by T127 (0 outcomes moved; the numbers that moved are in
`logs/l5_twoway/t127/RESULT.md` section 5). `tools/l7a_common.py:99` and `tests/validation/fsi_analytic/case3_helpers.py:389` switch
`deformed_twist` on after construction and read the ring (T127 D2).

## 5. Callers that build a participant with `section_weights="equal"` and no estimator key (T127 section 6 item 6)

`section_weights` exists only on `SyntheticStripParticipant` (`tests/support/synthetic_strip_aero.py:184-201`): `"equal"` clears the
skin edges after construction so that the RING estimator weights its nodes equally. The flat cut takes no ring weights, so a two-way
participant that reads the flat cut is the same with either weighting (T127 D3). Searched: `git grep -n 'section_weights'` and
`'"equal"'` over `tools tests scripts cases`.

| caller | key | `deformed_twist` at construction | reads now | degenerate? |
|---|---|---|---|---|
| `tests/validation/fsi_analytic/test_case3_static_flow.py:218` ("equal nodal weights" row) | `ring` (T127 D3 fix) | true | ring, equal weights | no |
| `tools/ladder_case3_run.py:116-126` (`setup`: the preCICE-free static reference, `section_weights=args.weights`) | absent | `two_way` | two-way: `flat_cut`; one-way: `none` at construction, the ring when `static_flow` reads the twist | two-way with `--weights equal`: YES |
| `tools/ladder_case3_run.py:278-288` (`read`: re-read of the stored dump with both weightings) | absent | false | the ring (switched on after construction, T127 D2) | no |
| `tools/ladder_case3_cases/fluid.yaml.in` -> `tools/ladder_case3_fluid.py` (`build_synthetic_participant`: the coupled run; `--weights equal` -> `synthetic.section_weights: equal`; batch line `eq06 0.6 0.25 --weights equal` of `scripts/slurm/ladder_case3_batch.sbatch:19`) | absent before T136 | `@DEFORMED_TWIST@` | two-way: `flat_cut`; one-way: `none` | two-way with `--weights equal`: YES before T136 |

No other caller passes `"equal"`: every other `"equal"` hit of the search is unrelated (load distributions, matplotlib aspect, the
diagnostic estimator names of `tools/l5tw_t33_twist_diag.py`, `t41`, `t53`, which compute their own reads and build no synthetic
participant). `tools/l5tw_t61_preserve.py:53, 109` clears `_skin_edges` by hand on stub participants, key absent and `ring`: RESULT.md
section 5.

Measured (not inferred), `logs/l5_twoway/t136/equal_weights.json`, script `$SCRATCH/tmp/l5_t136/equal.py`: the wing of
`test_case3_static_flow` (its `MESH` and `N_STRIPS`, one mesh, a diagnostic of what is read and not a converged physical number),
`q/q_D = 0.6`, tip twist against the closed form:

| feedback | weights | key | effective | tip twist vs closed form |
|---|---|---|---|---|
| two-way | production | absent | `flat_cut` | +1.876 % |
| two-way | production | `ring` | `ring` | +1.876 % (2e-9 relative from the flat cut) |
| two-way | equal | absent | `flat_cut` | +1.876 %, **bitwise the production row** |
| two-way | equal | `ring` | `ring` | -0.582 % |
| one-way | production | absent or `ring` | `none` | +0.328 % (read after construction: the ring) |
| one-way | equal | absent or `ring` | `none` | -0.514 % (bitwise equal with and without the key) |

So the degenerate case is exactly one: two-way, equal weights, key absent.

## 6. Outside the edit surface (found, not edited)

Key-less fluid cases written before T127, `deformed_twist` absent (= true), read `flat_cut` now:
`tests/smoke_fix/base_fix/fluid_yaw_0.yaml`, `tests/smoke_fix/base_fix/fluid_yaw_0_tplus.yaml`, `tests/smoke_fix/frame_ab/fluid_yaw_0.yaml`,
`tests/smoke_fix/frame_ab_abs/fluid_yaw_0.yaml`, `tests/smoke_fix/mp_off/fluid_yaw_0.yaml`, `tests/smoke_fix/short_diag/fluid_short.yaml`,
`tests/smoke_fix/twistfix_5s/fluid_yaw_0.yaml`, `tests/smoke_fix/twistfix_cosine_5s/fluid_yaw_0.yaml`,
`tests/zeta_sweep/z_000/fluid_yaw_0.yaml`, `tests/zeta_sweep/z_00048/fluid_yaw_0.yaml`, `tests/zeta_sweep/z_003/fluid_yaw_0.yaml`,
`tests/archive/numad_xlsx_configs/IEA15MW/ab_test/fluid_xlsx.yaml` (12 files).

Scripts and tools: `scripts/slurm/l5_t64_tight.sbatch` (section 2), `tools/ladder_case3_run.py:116` (section 5),
`tools/l5tw_t58_axial.py:85` and the callers listed at the end of section 3, the in-code configurations of section 4.
