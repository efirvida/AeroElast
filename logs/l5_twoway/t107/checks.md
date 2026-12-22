# L5 T107: checks run (2026-12-22, login node; none of them is a coupled run, a SLURM job or a Rust build)

Not part of the hashed PRE-SET (`README.md`). Every command from `/scratch/leahk/eduardo.donestevez/fem-shell`, through `scripts/aeroenv.sh`, `-p no:cacheprovider`, `--basetemp` under `$SCRATCH/tmp/l5_t107/`.

## New tests

| command | result |
|---|---|
| RED, tree before the implementation (`tests_red.out`) | `tests/validation/bem/test_deformed_moment_axis.py`: 14 failed, 2 passed |
| RED, final tests on a HEAD copy of `src` (`PYTHONPATH=$SCRATCH/tmp/l5_t107/base/pp`, import proof printed; `tests_red_final.out`) | `test_deformed_moment_axis.py` + `tools/tests/test_l5tw_t107_replay.py`: 13 failed, 9 passed (3 key-off PRESERVE cases + the 6 tool tests, which do not import the changed code) |
| RED of the tool tests before the tool existed (`tests_red_replay.out`) | collection error, `ModuleNotFoundError: l5tw_t107_replay` |
| GREEN (`tests_green.out`): `python -m pytest tests/validation/bem/test_deformed_moment_axis.py tools/tests/test_l5tw_t107_replay.py -q` | 22 passed in 63 s |

## The BEM suite, before and after (PRESERVE)

`scripts/aeroenv.sh python -m pytest tests/bem tests/validation/bem -q -p no:cacheprovider` does NOT fit the login node in one process: it was killed at 30 min of CPU at 85 % in both trees, inside `test_ring_grouping_production.py` (AGENTS: login-node kills). It was therefore run in three parts per tree; "before" = a HEAD copy of `src` (`git archive HEAD src/aeroelast`, `PYTHONPATH=$SCRATCH/tmp/l5_t107/base/pp`, import proof printed), the same tests directory minus the new test file. 407 tests collected before, 423 after (the 16 new).

| part | before (HEAD copy) | after (working tree) |
|---|---|---|
| `tests/bem/test_bem_failed_strips.py`, `test_ccblade_frame_handoff.py` | 29 passed | 29 passed |
| `tests/bem/test_ccblade_frame_independent.py` | 11 passed (in the 1st run) | 11 passed |
| 1st run, `tests/bem/test_structural_velocity.py` ... `tests/validation/bem/test_ring_grouping_fine_mesh.py` (killed at 30 min inside `test_ring_grouping_production.py`) | 320 progress marks incl. the file above, 3 F: `test_force_projection_load_frame.py FFF` | 325 marks (the visible part starts one file later: 320 - 11 + the 16 new tests), 3 F: the same `FFF` |
| the rest: `test_ring_grouping_production`, `test_section_force_output`, `test_section_rotation_bending_leak`, `test_tip_cap_ring_topology`, `test_torque_sense_vs_openfast`, `test_twist_estimator_box_skin`, `test_twist_estimator_box_skin_t53`, `test_wall_flow_activation` (58 tests) | 53 passed, 1 failed, 4 errors (22:38) | 57 passed, 1 failed (24:59) |

The failures are exactly the 4 documented-red BEM tests of `scripts/known-red-full.txt`, unchanged: `test_force_projection_load_frame.py` x 3 and `test_wall_flow_activation.py::test_without_the_property_map_every_strip_falls_back`. The 4 "before" errors are `test_twist_estimator_box_skin_t53.py` x 4: `tools/l5tw_t30_delta_split.py:67` refuses to run unless `aeroelast` is imported from the repository checkout (`RuntimeError: aeroelast imported from .../base/pp/..., not from the snapshot`), an artefact of the HEAD-copy method, not a result about HEAD; those 4 were NOT measured on the unmodified code and pass on the working tree. Everything else that ran before ran identically after.
Option-off bit identity: 16 projector output arrays on a synthetic prebent blade equal under `np.array_equal` between the HEAD copy and the working tree (`diff_off_synthetic.out`, `diff/`); the real-field replay agrees with the HEAD copy to 1.1e-13 relative (`replay_n20.json` `gates.G-off`; the replay's own run-to-run noise is 1e-14 .. 1e-13).

## Other

| command | result |
|---|---|
| `scripts/aeroenv.sh ruff check` on `force_projection.py`, `fsi_participant.py`, `tests/validation/bem/test_deformed_moment_axis.py`, `tools/l5tw_t107_replay.py`, `tools/tests/test_l5tw_t107_replay.py` | All checks passed |
| `scripts/check.sh quick` (background, `logs/check/quick-20261222T192524.log`) | `check[quick]: ruff: clean`, `mesh-size: OK`, `pytest: 75 passed, 1 xfailed in 102.40s`, `check[quick]: OK`, exit 0 |
| `bash -n scripts/slurm/l5_t107_n20.sbatch`; `DRYONLY=true bash scripts/slurm/l5_t107_n20.sbatch` (snapshot of the uncommitted working tree) | syntax ok; proof OK, case diff OK (only the two key lines), mesher printed, exit 0 (`dryrun_login.out`) |
| `aeroelast cases/l5_twoway_rated/t107_n20/solid.yaml --validate` / `--preview` | "Configuration is valid", rc 0 / configuration printed |
| the fluid case through `tools/l5tw_t58_axial.build_participant` (`smoke_fluid_build.out`) | participant builds (53 strips); both keys reach it; construction log line printed |

## Addendum (2026-12-22, parent request: declare the key in `BEMConfig`)

`src/aeroelast/core/config.py` +3 lines (comment + `deformed_moment_axis: bool = False` after `deformed_load_direction`); test `test_moment_axis_key_is_declared_defaults_off_and_reads_the_same_through_both_paths` in `tests/validation/bem/test_deformed_load_direction.py` (beside the sibling's config test). RED `tests_red_config.out`: `KeyError: 'deformed_moment_axis'`, 1 failed / 11 passed. GREEN `tests_green_config.out`: `test_deformed_load_direction.py test_deformed_precurve.py test_deformed_presweep.py test_twist_estimator_box_skin.py test_deformed_moment_axis.py tests/test_removed_config_keys.py tests/test_span_direction_default.py tests/test_aero_fsi_dispatch.py`: 83 passed in 120 s. `ruff check src/aeroelast/core/config.py tests/validation/bem/test_deformed_load_direction.py`: All checks passed. `scripts/check.sh quick`: `pytest: 75 passed, 1 xfailed in 75.85s`, `check[quick]: OK`, exit 0 (`logs/check/quick-20261222T200404.log`).
