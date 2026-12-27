# L5 T66 — CCBlade root-search failures made visible (odd/tasks/l5-two-way.md T66, S5 S11; diagnosis L170, `logs/l5_twoway/t62/README.md`)

Scope: report, record, log and health-check the strips whose CCBlade root search fails. **No change of the physics**: CCBlade's value for the failed strip (zeroed when its `phi = 0` load is NaN) is returned as it was.
`odd/tasks/l5-two-way.md`, `scripts/known-red-*.txt`, `tools/l5tw_t65_* / t5* / t63*` are not touched. HEAD at the start: 56b40f6e (T64 included). Mesh: the N20 chord-scaled mesh of run 11789095 (T59) for the replays and
of the T51 recipe for the coupled run; no convergence claim is made (the subject is a property of the inflow at a strip, not a mesh-converged quantity: AGENTS rule 9).

## 1. What was built (Additions are listed in section 8)

| item | where | what |
|---|---|---|
| (1) engine | `src/aeroelast/solvers/bem/engine.py` `BEMSolver._watch_root_searches`, `BEMResult.failed_strips / failed_sector_strips / n_failed_evaluations` | during `_compute` an instance `distributedAeroLoads` and a spy on `ccblade.ccblade.brentq` (re-raising what it raised) record, per CCBlade call (1 real-azimuth + the sector calls of the two `evaluate`: 3 calls at `tilt = 0`, 17 on the tilted production rotor), the strips whose `brentq` raised. `failed_strips` = the real-azimuth call (the projected loads), `failed_sector_strips` = the other calls (feed thrust / torque / power), `n_failed_evaluations` = (call, strip) pairs. Loads untouched. |
| (2) participant | `src/aeroelast/solvers/bem/fsi_participant.py` `_init_root_failure_csv`, `_record_root_failures`, called in `run()` right after `advance` | one WARNING log line and one row of `bem_fsi_results/bem_root_failures.csv` per sub-iteration with a failure: `Time [s],Window,Iteration,Converged,Real-azimuth strips,Sector strips,Evaluations`. `Time` = window end time (= `Time [s]` of `bem_report.csv`), `Window`/`Iteration` 1-based, `Converged` = `adapter.is_time_window_complete` after `advance`. The file exists (header only) from the start of `run`. |
| (3) health | `tools/l5tw_t61_health.py` `root_failure_check`, `verdict_not_worse(..., root_failures_read_window=None)`, `--read-window T0 T1` (default 54 60) | counts rows; FAILS (`healthy` false, `root_search_ok` false, exit code 1) on any converged row inside the read window (ends included); a run without the file → `recorded: false`, counts `None` ("not recorded", never 0), verdict unchanged; the unstamped `NaNs at` lines of such a run's `fluid.log` are counted as information (`fluid_log_nan_lines`). The `t2x/health*.py` copies are untouched. |

Pinning test named in L170 (e): `tests/solvers/bem/test_bem_failed_strips.py::test_compute_reports_strips_whose_root_search_failed`. `tests/solvers/` is outside the allowed edit surface, so it lives at
`tests/bem/test_bem_failed_strips.py::test_compute_reports_strips_whose_root_search_failed` (same test name).

### A correction made after RED (stated, not hidden)
The first design detected the *zeroed* strips (`Np = Tp = a = ap = alpha = 0` and `W` NaN: CCBlade's NaN branch). While writing the "unloaded strip is not a failure" test, `Vx_eff == 0` showed CCBlade's `UserWarning: error. check input values.`
(brentq raised) with a finite `Np = 0` and no `NaNs at` line: a failed search the fingerprint misses — the "superset" of L170 A1 (b), which L170's replay saw by spying `brentq`. The engine therefore spies `brentq` (the only exact signal) and the
test file's metrics were rewritten before GREEN (its docstring says so). In the 778 start-up failures of T62 and in everything measured here, every failure ends NaN (so the count equals the printed `NaNs at` lines exactly); the silent kind is covered by a unit test only.
Limitation: the spy swaps a module attribute for the duration of `compute` (not thread-safe; the participant is single-threaded), and the strip index is the nearest `rotor.r` to the `brentq` argument.

## 2. RED → GREEN (tests written first)

| item | RED (observed) | GREEN |
|---|---|---|
| engine + participant, 9 tests `tests/bem/test_bem_failed_strips.py` | `red_engine_participant.txt` (first version of the tests): 8 failed, 1 passed (`AttributeError: 'BEMResult' object has no attribute 'failed_strips'`, no `bem_root_failures.csv`). After the correction above, the FINAL tests against the HEAD src (`git archive HEAD src/aeroelast` in `$SCRATCH/tmp/l5_t66/headpkg`, `PYTHONPATH`): `red_engine_participant_final_tests_on_head_src.txt` 7 failed, 2 passed (the two passes are the hook-removal tests, vacuous before the hook existed) | 9 passed on the working tree (also inside the 2 h tests job, section 5) |
| health, 6 new tests `tools/tests/test_l5tw_t61_health.py` | `red_health.txt`: 6 failed (`root_failure_check` absent, `--read-window` unrecognised), the 5 existing passed | 11 passed |
| `tools/tests/test_l5tw_t66_replay.py` (comparison helper) | collection error "No module named l5tw_t66_replay" before the tool existed | 4 passed; with the t61 health and the t62 tool tests: 53 passed (`green_tools_tests.txt`) |

Cases covered: a failing state reports exactly the failed strip (3 calls at `tilt = 0`, `printed == n_failed_evaluations == 3`), and the strip stays zeroed (`Np = Tp = 0`); a healthy state reports `()`, `()`, `0` and prints nothing; a failed search with a finite load (`Vx_eff == 0`) is reported
with no printed line; 17 calls on the tilted rotor counted (`n_failed_evaluations == 17 == printed lines`); the `distributedAeroLoads` hook and the `brentq` spy are removed after the call; participant rows / log lines for a non-converged and a converged sub-iteration, header only
for a clean run, time = window end; health: missing file, header only, read-window ends inclusive, non-converged and out-of-window rows not counted, verdict fields, `main` exit codes (old run → 0 "not recorded"; start-up-only → 0; converged read-window row → 1).

## 3. A state that really triggers it, and the bit-identity check

`tools/l5tw_t66_replay.py` (job `scripts/slurm/l5_t66_replay.sbatch`): the production `_compute_forces` of the participant built on run 11789095's own `case/fluid.yaml` (N20), on the stored displacement and velocity at t = 2, 20, 60 s, the zero-displacement reference, and the L170 start-up sweep
(t = 60 s state + the unit flap shape of t = 2 s times s × 10.6 m/s nodal velocity: the T62 sweep). `IEA15_DECK_DIR` as in the T62 jobs. Each case evaluated with the working-tree engine and with the HEAD engine on the SAME participant in the same process
(`--head-engine`: HEAD's `engine.py` loaded under another module name; the participant's `BEMSolver` and the reference solver's class swapped for the second pass; `_compute_forces` itself is unchanged by T66). Job **11791353**, 222 s.

| case | printed `NaNs at` lines | `failed_strips` (real azimuth) | `failed_sector_strips` | `n_failed_evaluations` |
|---|---|---|---|---|
| reference, stored t = 2, 20, 60 s, s = 0.5 | 0 | () | () | 0 |
| s = 0.96 | 4 | () | (49) | 4 |
| s = 0.98 | 54 | (51, 52) | (48, 49, 50, 51, 52) | 54 |
| s = 1.0 | 17 | (50) | (48, 49, 50) | 17 |
| s = 1.2 | 7 | (45) | (45) | 7 |
| s = 1.5 | 6 | () | (41) | 6 |

`n_failed_evaluations` equals CCBlade's own printed count in every case (the printed counts are the T62 sweep's: 4, 54, 17, 7, 6). Cases s = 0.96 and 1.5 fail only in sector calls: the real-azimuth `Np` is fine and the reported thrust / torque / power carry a zeroed strip, which is exactly
what a check of `Np` alone would miss (s = 1.5, strip 41, is a strip outside the L170 band 45-52, at a state the T62 sweep also lists as 6 lines).

**Bit-identity (loads without / with the change), same participant, same process (`bit_identity_inproc.json`): `bit_identical: true` in all 10 cases**, 23 fields each (`forces`, `applied_lengths`, `Np Tp alpha cl cd a ap cm Mp cn ct W Re`, `thrust torque power`, `CP CT CQ Mb`, printed `NaNs at` count), `array_equal` with NaN equal, no tolerance.
That includes the five states that fail (the zeroed strips are identical bit for bit) and the five that do not.

**Not bit-identical across two separate processes, and not because of the engine (`bit_identity.json`, jobs 11791332 = HEAD src copy on `PYTHONPATH`, 11791340 = working tree):** two independent builds of the participant differ: round-off in `Np` (≤ 1.7e-10 absolute), `thrust` (≤ 1.4e-9 N on 2.2e6),
and nodal `forces` up to 93 N; even the zero-displacement reference differs only in `forces`, not in any BEM field. Both runs execute the same participant code except the engine and `run()`. The cause is NOT diagnosed (a non-deterministic mesh / projector build is the suspect; unverified). This is why the comparison is in-process.

## 4. Coupled start-up run (optional item): SHOWN

Job **11791358** (`scripts/slurm/l5_t66_run.sbatch`, `sequana_cpu_dev`, 8 tasks, 11 min 56 s, exit 0 / 0): the T51 / T64 recipe (`N=20 WF=false SV=true KGU=false CONVLIM=1e-6 CONE=true PRESWEEP=true`, generator `l5_t64_tight.sbatch` unchanged) for MAXT = 0.6 s = 60 windows, on a frozen copy of the working tree
(`$SCRATCH/tmp/l5_t66/snap`; proof in-job: the imports are the snapshot's and `_record_root_failures` exists, `.so` md5 8d1ae33a…, the T34 one). Run dir `$SCRATCH/l5_twoway/t66/n20_sv_tight0.6_t66_kgu_false-11791358`. `record_summary.json` (`evidence_record.py`):

- `bem_root_failures.csv`: 391 rows over 47 windows, t = 0.02 … 0.50 s; `fluid.log`: 391 `CCBlade root search failed` WARNING lines (rows = lines; the last line equals the last row); strips 42-52 seen.
- Σ `Evaluations` of the rows = **8787** = the 8787 `NaNs at` lines CCBlade printed (unstamped, at the end of `fluid.log`): the record carries the time and window of every line, and the two counts agree exactly.
- Converged sub-iterations with a failure: 41 rows at 0.06 … 0.49 s; 28 of them with a real-azimuth strip, first at t = 0.13 s (strip 52), last at 0.48 s (strip 45) — L170's converged real-azimuth hits of the T59 / T51 runs were at 0.14 … 0.48 s; the first 0.13 s is a consequence of the T64 loads (the run is a different run, one start-up, not a re-measurement of L170).
- Health reading: the default read window 54-60 s → 0 converged rows, `root_search_ok` true; a read window set to 0.10-0.60 s → 37 converged rows, `healthy` false, `root_search_ok` false. The whole `l5tw_t61_health` verdict cannot be run on 0.6 s (its growth measure needs 10 s), only `root_failure_check` and `verdict_not_worse` were read.

## 5. Suites

- `tests/validation/bem` + `tests/bem` once, job **11791366** (`l5_t64_tests.sbatch`, `sequana_cpu_bigmem`, 4 tasks, 2 h): see section 7 for the result line.
- `scripts/check.sh quick`: exit 0, 75 passed, 1 xfailed (89 s); its ruff reports one issue in 9 changed files: `tools/l5tw_t65_nodal.py:364 ISC004`, another worker's file (not touched); my changed files pass `ruff check` (`check_quick.txt`).
- `tools/tests`: 53 passed (health 11, T66 replay 4, T62 38).

## 6. Docs

`docs/formulations/teoria_formulacion_fsi_rotor.md` (note "CCBlade root-search failures are reported, L5 T66", after the T58 note) and `docs/validation_results_v01_v02_v04.md` (T66 note under §5.9, next to the T64 note on `bem_sectional.csv`): the record file, its columns and numbering,
the log line, the "not recorded" rule and the health criterion. Docstrings: `BEMResult`, `_watch_root_searches`, `_record_root_failures`, `tools/l5tw_t61_health.py` header, the test files.

## 7. Result of the suites

Job **11791366** (`sequana_cpu_bigmem`, 4 tasks, 44 min 52 s of pytest, exit 1): `tests/validation/bem` + `tests/bem` on the working tree: **4 failed, 397 passed, 1 xfailed** (`tests-t66_tests-11791366.out`). The 4 failures are exactly the documented-red ones of
`scripts/known-red-full.txt` (lines 38, 43-45): `test_force_projection_load_frame.py::{test_normal_load_rides_the_rotor_plane_normal, test_tangential_load_rides_the_rotor_plane_tangential, test_load_direction_does_not_follow_the_section_twist}` (c_hat 33.2 deg off the ring's max-extent direction, bound 10) and
`test_wall_flow_activation.py::test_without_the_property_map_every_strip_falls_back`; no other failure. The 9 tests of `tests/bem/test_bem_failed_strips.py` pass inside it. (`known-red-*.txt` untouched.)

## 8. Additions beyond the smallest change, each with its reason

- `failed_sector_strips` and `n_failed_evaluations` next to `failed_strips`: the 16 sector calls feed the reported thrust / torque / power (L170 (b)); s = 0.96 and 1.5 above fail only there. The count ties the record to the `NaNs at` lines (8787 = 8787).
- the `brentq` spy instead of a zeroed-strip fingerprint: see the correction in section 1.
- `fluid_log_nan_lines` in the health output: information for a run written before T66 (no file), which otherwise says nothing.
- exit code 1 only for the root-search failure (other criteria keep exit 0 as before).
- `tools/l5tw_t66_replay.py` + test, `scripts/slurm/l5_t66_{replay,run}.sbatch`, `evidence_record.py`: the evidence of sections 3-4 (requested: a really-triggering state, the bit-identity, the optional coupled run).

## 9. NOT SHOWN

- The 60 s run or any read window of a real run with the new record: no such run was made (the 0.6 s run has no read window); the 54-60 s result of L170 (no failure) is unchanged and not re-measured.
- A failed search with a finite load in a real run (only the unit test and the Vx_eff = 0 state show the silent kind); all 8787 real failures were NaN.
- The cause of the cross-process difference of section 3 (not the engine; in-process identical).
- Thread-safety of the `brentq` spy (single-threaded participant assumed).
- Mesh convergence of any number here (not the subject).

Risk: closed by the follow-up (section 11): a CCBlade the spy cannot observe is now reported as unavailable, not as `()`. The remaining blindness is a CCBlade that calls `brentq` through the module-level name but whose failure mode is something other than `ValueError` (not the case for the pinned build).

## 11. Follow-up (2026-12-17): the spy that sees nothing is loud, not silent; one lint finding

**Engine.** `BEMSolver._watch_root_searches` yields a status dict; `observable` is True iff the spy was installed (`ccblade.ccblade` has a module-level `brentq`) and was called at least once during the compute (a rotor always searches every strip, so zero calls = bypassed).
When not observable: `BEMResult.root_search_observable = False` and `failed_strips`, `failed_sector_strips`, `n_failed_evaluations` are `None` (unavailable, not `()` / 0); one WARNING per process from `aeroelast.solvers.bem.engine`
("CCBlade root search not observable: ..."); the engine neither crashes nor re-creates a missing `brentq`; the loads are CCBlade's own, unchanged. **Thread-safety:** checked, `src/aeroelast/solvers/bem` starts no thread or pool (`grep` for thread / concurrent / multiprocessing / joblib: nothing) and
`BEMFSIParticipant.run` calls `_compute_forces` sequentially in one coupling loop, one process per participant, so the module-attribute swap is acceptable and not guarded; stated in the docstring, with what to do if a caller ever evaluates two solvers from two threads.
**Participant.** A sub-iteration with `root_search_observable` False writes a row `Time,Window,Iteration,Converged,,,not observable` (one per sub-iteration; a row-less file would read as "no failure"); no failure log line is claimed (the engine's warning is the log).
**Health.** `root_failure_check` returns `status` `"not recorded"` | `"recorded"` | `"not observable"`; observed rows are counted as before; `not observable` rows are counted apart (`unobservable_rows`, `unobservable_read_window_converged`); `read_window_converged` is `None` (the "not recorded" state, never 0) when it would be 0 but a converged
`not observable` row lies in the read window; a known converged failure in the window still fails; the verdict with `None` is unchanged (as for a run without the file); exit code unchanged.

RED (`red_unobservable_engine_participant.txt`, `red_unobservable_health.txt`): engine/participant 6 failed, 8 passed, among them `test_a_bypassed_spy_reports_unavailable_not_an_empty_tuple` with `assert () is None` (a failing state, 3 printed `NaNs at` lines, reported as `()` today), the no-name case (`AttributeError: module 'ccblade.ccblade' has no attribute 'brentq'`: the
engine would crash on a stripped name rather than degrade), the one-warning test (0 warnings), the participant row (`TypeError: 'NoneType' object is not iterable`); health 4 failed, 11 passed. GREEN: `tests/bem/test_bem_failed_strips.py` 14 passed; `tools/tests/test_l5tw_t61_health.py` + `test_l5tw_t66_replay.py` + `test_l5tw_t65_nodal.py` 38 passed
(health 15, replay 4, t65 19) (`green_followup_tests.txt`).

**Bit-identity re-run, in-process (job 11791403, same replay tool and cases as section 3, HEAD engine = the pre-T66 `engine.py`, which is unchanged at HEAD 7703504e): `bit_identical: true` in all 10 cases** (`bit_identity_inproc2.json`), including the failing states (s = 0.98: real azimuth (51, 52), sector (48-52), 54 evaluations = 54 printed lines; unchanged from section 3).

**Lint.** `tools/l5tw_t65_nodal.py` (ISC004, `render_table`: two string literals concatenated implicitly inside a list) now wraps them in parentheses: same string value, behaviour unchanged; `tools/tests/test_l5tw_t65_nodal.py` 19 passed; `ruff check` on that file and on every file I changed: clean.
`scripts/check.sh quick` (`check_quick_followup.txt`): exit 0, 75 passed, 1 xfailed; its ruff now lists 3 findings, none mine: `tools/l5tw_t68_loads.py:114,117 F841` and `tools/l5tw_t68_profiles.py:107 ISC004` (another worker's uncommitted T68 files, outside the allowed surfaces, not touched).

NOT SHOWN (follow-up): the unavailable state was exercised only with a bypassed or stripped `brentq` in unit tests, never with a real different CCBlade; the coupled-run record (section 4) predates it and was not re-run; the participant's `not observable` rows were not seen in a real run.

## 10. Jobs

11791332 (replay, HEAD src copy), 11791340 (replay, working tree), 11791353 (in-process pair, bit-identity), 11791358 (coupled start-up run, 0.6 s), 11791366 (tests/validation/bem + tests/bem), 11791403 (follow-up: in-process bit-identity).
Submissions hit `AssocMaxSubmitJobLimit` repeatedly (three jobs of this account that stay pending or running for hours, plus another worker's); they were resubmitted when a slot freed.
