# T139 RESULT: case keys that do nothing

Date 2026-12-27. Tree: HEAD 70cc8fce + this task's edits, NOT committed. Other workers (T138, T140 - T142) were editing the
same working tree while this ran (`git status` showed `scripts/slurm/l5_t64_tight.sbatch`, `tools/l5tw_t61_preserve.py`,
`tools/tests/test_l5tw_t114_sbatch.py` modified by others).

Files of this task: `src/aeroelast/solvers/bem/case_keys.py` (new), `src/aeroelast/solvers/bem/fsi_participant.py` (+27 -1),
`tests/bem/test_unread_case_keys.py` (new, 16 tests), a comment block in five case files, and this directory:
`cases.md` (the cases), `key_inventory.md` (every key with file:line), `warning_lines.txt` (what the warning prints),
`tests_before_code.txt` (the tests seen failing).

## 1. Facts

- The fluid yaml is parsed in three files: `cli/run_bem_fsi.py` (`main` `:519`, `_build_mesh`, `_effective_element_properties`),
  `solvers/bem/fsi_participant.py` (`build_from_config` and `BEMFSIParticipant`), `core/mesh/cone.py` (`structure_precone`).
  `core/config.py` does NOT parse it: `BEMConfig` (`:499-555`) belongs to the solid-side / standalone loader
  (`FSISimulationConfig`, `BEMConfig(**bem_data)` at `:1392`).
- Keys read: 64 in 8 blocks. Top level 10, `bem` 33, `bem.omega` 5, `output` 3, `mesh` 5, `mesh.file` 2, `mesh.generator` 3,
  `mesh.export_parts` 3. Each with its file:line in `key_inventory.md`. `mesh.generator.params` goes whole to the mesh
  generators and is not inventoried.
- `include_pitching_moment`: read once, at the TOP LEVEL (`build_from_config`, `cfg.get("include_pitching_moment", True)`,
  `fsi_participant.py:1473` at 5234b489, 2026-09-23, handed to `ForceProjector` as `include_pitching_moment`). Dead since the
  merge 26ffe6ee (2026-10-04), which kept `origin/main`'s file (0 occurrences). Today its only occurrence in `src/` is the
  dataclass field `core/config.py:555`. The projector applies `Mp` whenever the BEM result carries one
  (`force_projection.py:1482-1488`), and the engine always computes it (`engine.py:583-598`).
- `deformed_twist` / `deformed_radius`: the same top-level read in the same period, dead from 26ffe6ee, read again from a8130d00
  (2026-11-15) but under `bem:`. Table in `cases.md`.

## 2. What the participant says now

`case_keys.READ_KEYS` is the one registry (block -> keys). `BEMFSIParticipant.__init__` names the unread keys of the `bem`
block; `build_from_config` names those of every other block (it is the only place that sees the whole case). So a case can
produce two WARNING lines, one per place; a participant built directly by a tool still reports its `bem` block. The list is
also written at run start to a NEW sibling of `bem_twist_estimator.json`: `bem_unread_case_keys.json`, only when the list is
not empty. A case with no unread key gets no line and no file. The lines on the known cases are in `warning_lines.txt`.

Guard that the registry follows the code: `test_registry_equals_the_keys_the_code_reads` scans the three files' syntax trees
for literal keys (`X.get("k")`, `X["k"]`, `"k" in X`) on the variables that hold a config block and requires equality in both
directions. Limits: a key read through a computed name is not seen; a config dict under a new variable name is caught only if
the name ends in `cfg` / `config`; `mesh.generator.params` is not checked.

No number can move: the check reads the dictionaries and writes a log line. `test_factory_warns_once_and_hands_over_the_same_arguments`
shows the factory hands the participant identical arguments with and without the unread keys.

## 3. Conclusions that rested on the affected cases

Searched: `odd/tasks/*.md`, `docs/*.md` for `exp_feedback_off`, `twist_off`, `both_off`, `radius_off`, `exp_twist_feedback_off`,
`mp_off`, `smoke_fix`. Every `smoke_fix` hit outside L322 names `base_fix`, `frame_ab`, `frame_ab_abs` or run directories,
never `mp_off`.

| # | where, date, commit | what was concluded | key read where it stood, at that commit? | verdict |
|---|---|---|---|---|
| 1 | `odd/tasks/coupled-divergence.md:492` (T6c), 2026-10-08, 958645c1 | the `exp_feedback_off` yamls are inert at HEAD: nothing under `src/` reads either key | 0 occurrences of both keys in `fsi_participant.py` from 26ffe6ee to a8130d00^ | STANDS |
| 2 | commit a1a0279a, 2026-10-09 | `smoke_fix/frame_ab/fluid_{both,radius,twist}_off.yaml` deleted as inert | same | STANDS |
| 3 | `coupled-divergence.md:397` (T6b) and `docs/validation_closures.md:1284`, 2026-10-08 | `nofeed`: freezing both feedbacks does not restore the convergence (144 of 500 windows) | not through the yaml keys: a shadow worktree whose `_compute_deformed_geometry` returns the reference (T6c text, `:497-500`) | STANDS (did not rest on the keys) |
| 4 | `odd/tasks/l5-one-way.md:134` (L6), 2026-11-15, b66094c9, about a8130d00 | "the exp_feedback_off cases ran two-way until today" | a8130d00 reads `self._bem_cfg.get(...)` (`:813-814`), the `bem` block; the cases keep the keys at the top level; a8130d00 did not touch them | DOES NOT STAND as written: they ran as named from 09-23 to 10-04, two-way from 10-04, and STILL run two-way after a8130d00 |
| 5 | `docs/validation_plots/compute_cross_baseline_rigid.py:41`, 2026-09-23, 5234b489 | "a shear-based rigid anchor ... inflates the flexible-vs-rigid comparison by ~1.7 % (see Engram: both_off closure)" | at 5234b489 the top-level keys were read (`:1471-1472`), so `both_off` on that code was feedback-off | CANNOT TELL: the Engram entry is not in the store (search on 2026-12-27: none), the revision the run used is not recorded. The key was live at the commit that introduced both the case and the remark |
| 6 | `tests/run_step1c_mp_off.srm:9-10`, 2026-09-23, 5234b489 | purpose only: isolate the Mp share of a "-32 % vs expected -10 %" de-loading | at 5234b489 the top-level key was read | no recorded result found in `odd/` or `docs/`; nothing to judge. A re-run today would NOT switch Mp off |
| 7 | `odd/tasks/l5-one-way.md:491`, 2026-11-16, c67694e0 | "`include_pitching_moment` is never read (Cm always on)" | 0 occurrences at that date | STANDS |
| 8 | `l5-two-way.md` L46 (T18), 2026-12-09, 86bd9481 | the 0.79 Hz flap growth disappears with `deformed_twist` off | the launcher edits `  deformed_twist:` inside `bem:` (`scripts/slurm/l5_t18_run.sbatch:50`) and prints the flags read back from `cfg['bem']` (`:78`); 86bd9481 reads `self._bem_cfg` (`:912-913`) | STANDS |
| 9 | `l5-two-way.md` L199 (T80b), 2026-12-19 | thrust equal with and without Mp to 2e-16, rigid torque differs 0.288 % | Mp removed with `dataclasses.replace(res, Mp=None)`, not with the key | STANDS (did not rest on the key) |
| 10 | `l5-two-way.md` L322 and `AGENTS.md` "Traps", 2026-12-27 | the three cases are feedback-ON on today's code; `include_pitching_moment` is read by no code | confirmed | STANDS; to add: both were live at the top level from 2026-09-23 to 2026-10-04 |

`exp_twist_feedback_off`: no conclusion names it in `odd/` or `docs/` (only L322). By its file it never switched anything off.

Not searched: the Engram store beyond four queries, `logs/` other than the hits `git grep` gave, scratch result directories
that no longer exist.

## 4. Verification

- `tests/bem/test_unread_case_keys.py`: before the code 15 failed, 1 passed (the scan's self-check, which needs no new code);
  after, 16 passed (login node, 2.9 s).
- `ruff check` clean on the three python files; `ruff format --check` clean on the two new ones. `fsi_participant.py` was
  already not format-clean at HEAD (24 hunks of `ruff format --diff`); none of the hunks is in a line of this task.
- `scripts/check.sh quick`: 75 passed, 1 xfailed, OK (`logs/check/quick-20261227T125915.log`), run before the five comment
  blocks were added to the case files.
- BEM suite: see section 6.

## 5. FINDINGS (none fixed unless said)

1. a8130d00 (2026-11-15) brought the two feedback keys back under `bem:` although every case written for them had them at the
   top level; its log entry (row 4 above) says the cases work again. They do not.
2. `tests/exp_twist_feedback_off` never carried a toggle at any commit (`cases.md`).
3. Two lists of "known `bem` keys" disagree. `BEMConfig` lacks six keys the participant reads (`azimuth`, `partner_frame`,
   `rotation_axis`, `structural_velocity`, `twist_feedback_scale`, `wall_flow_realisation`) and declares two that nothing reads
   (`include_pitching_moment`, `polar_source`: only occurrence `core/config.py:519`). A fluid yaml loaded through
   `BEMConfig(**bem_data)` is refused for the six (seen before: `odd/tasks/gmsh-official-mesher.md:194`, `partner_frame`).
4. `aeroelast-bem-fsi --template` prints a yaml that does not parse: `azimuth` is indented four spaces inside `bem:`
   (line 29 of the output; `ScannerError`). The same template says `omega: 7.56  # rad/s (7.23 rpm for IEA-15)`: 7.56 is the
   rated speed in rpm (0.7917 rad/s), and 7.56 rad/s is 72 rpm.
5. `docs/validation_l5_two_way.md:616` lists `include_pitching_moment | true` among the settings of the production case; it is
   a no-op. `logs/l5_twoway/t103/README.md:60` names the key as what applies `Mp`.
6. `tests/submit_exp_feedback_off.sh` requests `--nodes=1` and 24 h and submits `twist_off radius_off` by default: on today's
   code both jobs run the same feedback-on case.
7. `tests/smoke_fix/mp_off` has no `twist_estimator` key (reads `flat_cut` today) and `tests/run_step1c_mp_off.srm:41-43`
   hard-codes `/scratch/leahk/eduardo.donestevez/smoke_fix_results/...`.
8. The engram CLI refuses to start with its data directory on NFS unless `ENGRAM_DATA_DIR=/var/tmp/engram-<user>` is set.
9. The production cases will now log one WARNING per run for `bem.include_pitching_moment`. Removing the key from them is
   outside this task (`cases/l5_twoway_rated/`), and would be a text change of the closed cases: the user's call.

## 7. Added by the parent (the worker stopped on a usage limit after section 5)

- Finding 4 FIXED: the `--template` text of `cli/run_bem_fsi.py` parses (`azimuth` indentation) and gives `omega: 0.7917` rad/s
  (it said 7.56, the speed in rpm). `tests/bem/test_bem_fsi_template.py` was seen failing first (2 failed), then passes. The
  docstring of `BEMFSIParticipant` that gave `omega` in RPM now says rad/s, which is what the code reads.
- Finding 5: the row of `docs/validation_l5_two_way.md` now says that no code reads the key.
- BEM suite (section 4): job 11801742, `check.sh full --only tests/bem --only tests/validation/bem`, COMPLETED 0:0, 59:47: 469 passed,
  1 xfailed, 4 failed, the 4 KNOWN-RED ones of the registry. The template fix above was made after the job had imported the code; it is
  covered by its own tests (18 passed with the T139 file). `test_twist_estimator_box_skin_t53.py` was edited by T141 while the job
  ran: that file is judged by job 11801765, not by this one.
