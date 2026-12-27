# L5 two-way T140: the six tool defects of L322 (2026-12-27)

Tree: HEAD 70cc8fce + the working-tree edits of this task. No `src/` change, nothing committed, no tracked product regenerated.
Other workers (T138 - T142) edited `src/aeroelast/solvers/bem/fsi_participant.py`, `tests/**` and cases while this task ran: every
measurement below was taken on that moving tree (the md5 of the files a measurement depends on is in the job / proof output where it matters).

## 1. `tools/tests/test_l5tw_t114_sbatch.py`: the two reds

- Root cause: `scripts/slurm/l5_t114_run.sbatch:45` accepts a case only when `rc.txt` and `run.log` are STRICTLY newer (`-nt`) than the
  provenance record written at the job start. Lustre `$SCRATCH` stores mtimes in whole seconds (two files written one after the other:
  `.000000000`, `-nt` false, 5 of 5); xfs `/tmp` has ns stamps. The stub OpenFAST of the test ends in the same second, so with the pytest
  basetemp on scratch (`--basetemp=$SCRATCH/tmp/...`, the rule since SLURM 11619021) every good case is `FAILED case ok1 (rc 0)`.
  With `--basetemp=/tmp/...` the unchanged test gave 8 passed. Nothing was deleted, the sbatch and the tool did not change (one commit, 5bfd6fb7).
- Decision: the script is right (a real case runs for minutes; the strict comparison errs on the safe side) and is NOT changed. The test
  was fragile: its stub `srun` now waits 1.1 s before starting the tasks. What the two tests assert is unchanged.
- Added `test_a_job_whose_tasks_never_ran_does_not_inherit_an_earlier_pass`: the old "stale pass" test never exercised `-nt` (the script's
  `> run.log` truncates the log, so the missing line fails the case first); the new one leaves `rc.txt` (0) and `run.log` (with the line)
  untouched and `srun` returning 0, where `-nt` is the only guard.
- Proof: 9 passed with the basetemp on scratch and 9 passed on `/tmp`.

## 2. `tools/l5tw_t61_preserve.py`

- Root cause: `:114` sends the key-less stub of `tests/validation/bem/test_twist_estimator_box_skin._stub` to `_init_twist_estimator`; since
  T127 a key-less participant initialises the flat cut (`fsi_participant.py:1843 -> :1951`), which needs `_strip_centres`, absent in the stub.
- It has a caller (`scripts/slurm/l5_t61_checks.sbatch:14-16`), so it was made to run instead of being retired: it asks the imported tree
  what an absent key reads (`TWIST_ESTIMATOR_DEFAULT`; a tree older than T61 has no such name = ring). Where that is the ring it records both
  families as before; elsewhere it records the `ring` family only and prints why. The premise is stated in the module docstring.
- Proof: `tools/tests/test_l5tw_t140_preserve.py` (2 tests, red before: `AttributeError`). The 10 `section|...|key=ring` digests equal the
  tracked `logs/l5_twoway/t61/preserve_tree.json` bit for bit. Full run: 26 records; `--compare` with the tracked file lists the 26
  `key=absent` records (present in one file only) and 16 `force|...|key=ring` records as different.
- NOT explained: those 16 force digests (thrust / torque / nodal forces of the flat test mesh) differ from T61's. The force path changed
  after T61 (L172 - L175 strip lengths and later); which commit moved them was not searched. No tracked file was rewritten.

## 3. `scripts/slurm/l5_t64_tight.sbatch`

- Root cause: the `TWEST=box_skin` block (`:84-90` at HEAD; the task text says 44 - 45) INSERTS `twist_estimator: box_skin` after
  `deformed_twist`. Since T136 the template already carries `twist_estimator: ring` three lines below: two keys, yaml keeps the last, the
  script's own `grep` passes. `:139` printed `twest=unset(ring)` whatever the case said.
- Who checks this file: `l5_t71_run.sbatch:44` diffs the FROZEN copy in the snapshot against HEAD's `l5_t71_tight.sbatch` (not against
  HEAD's `l5_t64_tight.sbatch`); `l5_t68 / t69 / t70 / t77_run` execute the frozen copy; only `l5_t64_run.sbatch:32,52` and
  `l5_t66_run.sbatch:28,48` execute HEAD's file, with no textual check. So HEAD's file can be edited without breaking any of them.
- Fix: a template that already carries the key has its line REPLACED; a key-less template gets the inserted line as before. More than one
  key in the generated case stops the job (exit 3). The estimator the case really asks for is printed before the DRY exit and on the launch line.
- Proof: `tools/tests/test_l5tw_t140_t64_tight.py` (5 passed, 1 skipped by design; 4 red before). It runs the generator with `DRY=true` on a
  stand-in snapshot and compares with the unchanged, formerly byte-identical sibling `l5_t24_tight.sbatch`: pinned template + `box_skin` = one
  key, yaml reads `box_skin` (the sibling: two keys, yaml reads `ring`); key-less template with or without `TWEST` and pinned template
  without `TWEST` = byte-identical case files. `DRYONLY=true bash` on the login node with the edit in place: `l5_t71_run` exit 0 ("20 added
  line(s) ... none removed"), `l5_t68_run VARIANT=box` exit 0, `l5_t69_run` exit 0, `l5_t77_run` exit 6 for an unrelated reason (finding F3).
- Stale after the edit, outside the edit surface: the header comments that call this file "byte-identical" to `l5_t24_tight.sbatch`
  (`l5_t64_run.sbatch:5`) and to the frozen copies (`l5_t69 / t70 / t68_run.sbatch`, `l5_t71_tight.sbatch:2`). md5 now 2467b252..., frozen 490fef2f....

## 4. `tools/ladder_case3_run.py:116`

- Root cause: `setup` built the static reference with a key-less `wing_participant` (default `flat_cut` since T127) while the generated
  `fluid.yaml` says `ring` (template pinned by T136).
- Fix: the estimator is read from the `fluid.yaml` just generated and passed explicitly; a template without the key raises. `case.json`
  gains `twist_estimator` and `twist_estimator_effective`, the setup line prints it.
- Row, `setup --ratio 0.6 --ac 0.25 --weights equal`, mesh (160, 8), 20 strips, static tip twist against the closed form 1.884243e-03 rad
  (a diagnostic of which read is used, not a converged physical number):
  before 1.919593e-03 = +1.876 % (bitwise the production-weights value, the degenerate case of T127 D3); after 1.873279e-03 = -0.582 %.
- Stored products: all 13 run directories under `$SCRATCH/ladder/case3/` are dated 2026-12-08, before b1778715 (2026-12-26): none was made
  with the mismatch. Stored `eq06-11777510/static.json` tip 1.873279e-03 (-0.582 %) = the value after the fix; `tw06-11777510` +1.876 %.
  No tracked file is a product of this tool made after T127 (the `B_test_case3_*` logs of `logs/l5_twoway/t127/` are pytest output of
  `tests/validation/fsi_analytic`, which pins `ring` itself since T127 D3).
- Proof: `tools/tests/test_l5tw_t140_ladder_case3.py` (2 passed; red before).

## 5. `tools/l5tw_t33_twist_diag.py`

(a) False flag. `:105-108` (HEAD) compared sorted skin edges with the unsorted `all_edges` (73 - 74 % of its rows are not ascending after the
index map). New pure function `edges_inside` sorts both. On the stored structures the stored flag is `false` and the fixed answer `True` for
all three: `logs/l5_twoway/t33/structure_n20.json`, `structure_n30.json` (neither tracked) and `logs/l5_twoway/t137/structure_t137.json`
(tracked). The stored files were NOT rewritten: they still say `false`. Nothing reads the flag (grep: only the line that writes it).

(b) Spurious web window. `junction_window` took any ring with exactly four nodes of in-ring degree >= 3. It now also requires that the four
are touched by a web element (`ring_geometry` hands over `g["web"] = Mesh.touches_web[ring]`); the count rule is unchanged, so the fix can only
remove a window, never create one (a seam ring with five such nodes still has none: tested).

Effect, measured by recomputing the reads from the tracked / stored structures and mean fields (`reads_recompute.py`, tolerance 1e-9 deg):

| stored file | tracked | before the fix (tool at HEAD) | after the fix |
|---|---|---|---|
| `logs/l5_twoway/t137/reads_t137.json` | yes | 0 of 424 reads differ, max diff 0.0 | 6 reads -> NaN, 4 book entries -> null |
| `logs/l5_twoway/t53/reads_t51.json` | yes | 0, 0.0 | 6 reads -> NaN, 4 book entries -> null |
| `logs/l5_twoway/t53/reads_o20.json` | yes | 0, 0.0 | 6 reads -> NaN, 4 book entries -> null |
| `logs/l5_twoway/t53/reads_o30.json` | yes | 0, 0.0 | nothing moves (N30 had no spurious window) |

The six reads are `skin_noTE_arc`, `skin_noTE_equal`, `full_noTE_arc` at strips 48 and 49 (stored, t137: -3.5408 / -3.8032, -3.6620 / -3.8981,
-3.5408 / -3.8032 deg); the book entries are `f_min` (0.6119) and `n_skin_removed` (29 / 30) of the same strips. `box` and `skin_between_arc`
were already NaN there. No station value (0.95 R) moves, no read of strips 0 - 47 or 50 - 52 moves, in any of the four files
(`reads_before.json`, `reads_after.json`). The three tracked files keep the spurious values: they were not regenerated; a regeneration
would change exactly those 10 entries per file.

Does a number used by a test, the closing table or a log entry change? No:
- `tests/validation/bem/test_twist_estimator_box_skin_t53.py` reads `skin_between_arc` and `skin_arc` of the STORED `reads_t137.json`
  (strips 28 / 29 / 46 / 47 and all strips) and imports `l5tw_t30_delta_split` only: neither the file nor that tool is touched.
- `tools/tests/test_l5tw_t53_reads.py`: 4 passed before and after.
- Other callers of `Mesh.window` / `junction_window` (`l5tw_t83_section_read`, `l5tw_t85_panel`, the T33 stages `:400, :602, :620, :668`):
  their stored products were NOT recomputed. A product of theirs that used strips 48 / 49 on an N20 field carries the same spurious window;
  none is quoted at those strips in L317 / L320 / L322 (searched: the three entries, not the whole document).
- Committed version of the box_skin_t53 test (blob 5534658534cf, copy with its one `REPO` line pointed at the checkout,
  `committed_test_path_diff.txt`): see section 7.

## 6. The loaders that rebuild a participant from a stored key-less case

- `tools/l5tw_t58_axial.build_participant` (loader of `t62_replay`, `t62_startup`, `t63_rigid`, `t66_replay`, `t68_instrument`,
  `t76_instrument`, `t80_reverse_swap`): now applies `l5tw_t136_pin.pin_stored` to the dictionary and prints the T136 sentence on stderr.
  Inside the T136 wrapper (`PIN.build_participant(run, T58.build_participant)`, the nine tools of T136) it does not pin a second time, so
  those tools still print one sentence and the wrapper never claims that the FILE says ring. `pin=False` keeps the old behaviour for the proof.
- `tools/l5tw_t63_torque.py`: NOTHING to pin. Its own loader builds no participant (no `fsi_participant`, no `build_from_config`, no
  `twist_estimator` in the file): blade aerodynamics from the yaml, loads from the stored csv, CCBlade's integral of the stored strip loads.
  Its numbers cannot depend on the estimator; a test pins that property.
- `tools/l5tw_t5_rigid.py`: deliberately NOT pinned (docstring says why). `rigid_record` evaluates a zero displacement, where
  `_compute_forces` takes the reference solver and projector and reads no section rotation. A pin would only add a key to `bem_cfg` of the
  record (the tracked rigid records would no longer be reproduced key for key), and the tool is also given post-T127 cases.

Proof on one stored run, `$SCRATCH/l5_twoway/t126/ring_n20-11800098` (N20, corrected mesher, code before T127, no key, no
`bem_twist_estimator.json`), `pin_proof.py` -> `pin_proof.json`, login node, today's tree. Reference independent of any rebuild: the twist
the run itself fed (per-window csv mean in the tracked `logs/l5_twoway/t128/ring_n20/long/means.npz`), against the section rotation the
rebuilt participant reads on the mean field of the same windows:

| loader | reads | max / mean distance to the fed twist, r/R >= 0.5 | thrust, torque on the mean field | rigid twin thrust, torque |
|---|---|---|---|---|
| with the pin | `ring` | 0.00136 / 0.00090 deg (strip 50) | 2235034.2 N, 19293281 N m | 2488961.9207933424 N, 19996329.61373665 N m |
| without (`pin=False`) | `flat_cut` | 0.70110 / 0.03553 deg (strip 48) | 2232524.5 N, 19280133 N m | 2488961.9207933424 N, 19996329.61373665 N m |

Pinned against unpinned: 0.702 deg, thrust +0.112 %, torque +0.068 % (one blade evaluation at the participant's default azimuth: the size of
the silent change, not a rotor mean). The rigid twin is bitwise the same for both and equals the tracked `logs/l5_twoway/t128/rigid_n20.json`
/ `ring_n20/long/report.json` (2488961.9207933424 N, 19996329.61373665 N m): the proof for `l5tw_t5_rigid`.
The 0.00136 deg left with the pin is the mean of a field against the mean of fed values, not an identity (T33 closure).

NOT done: no tool of the seven was re-run end to end against its own tracked product. Their runs are gone or cannot be rebuilt on this tree:
`fields.vtu` of 11786724 (t51) and 11789095 (t59) were deleted, and run 11790528 (t64, fields present) was meshed before the mesher
correction f7f18809: the rebuilt nodes are 1.09e-3 m from the stored ones and `match_nodes` stops at 1e-9 m
(`pin_proof_run11790528_NODES_DO_NOT_MATCH.out`). On the run's own snapshot (pre-T127 code) those tools read the ring with or without the pin.
Unit proof: `tools/tests/test_l5tw_t140_pins.py` (7 tests; 4 red before the fix, the wrapper test and the two property tests green before).

## 7. Added by the parent (the worker stopped on a usage limit while re-running the failed tool tests)

- Committed version of the box_skin_t53 test with the edited tools: 4 passed (`box_skin_t53_committed_login.out`; login node, four
  refusals of the submit limit). `check.sh quick`: 75 passed, 1 xfailed. The six test files of this task: 31 passed, 1 skipped.
- **F3, caused by the clean-up of 2026-12-27.** `l5_t70_run.sbatch` and `l5_t77_run.sbatch` compared their case with the DRY case
  `t69/n30_sv_tight60_t69_kgu_false-login1768278`, which the first tier deleted as a login-node attempt without a result. Both now
  name the N30 run itself (`-11791945`); its `case/` is identical (`diff -r`) to the dry case the same generator writes today.
  The final name of every other deleted path (1240 names of ten characters or more; shorter ones not) was searched in `scripts/`, `tools/`, `tests/`: the only other hits are output
  names that `l5_t102_bd.sbatch` writes itself.
- **All of `tools/tests` (3823 tests, login node, 22:39): 3798 passed, 19 failed, 6 errors.** With `IEA15_DECK_DIR` set the 25 were
  re-run: 15 pass, 10 FAIL. None is in a file or function this task or T139 changed:

| tests | cause | since |
|---|---|---|
| `test_l7a_common.py` (5) | the stub lacks `_section_kinematics_table`, which the participant calls | 2c248d10, 2026-11-29 |
| `test_l7c_loads.py::test_rows_to_global_...` | asserts the rotation that T70 declared defective; `rows_to_global` is now a no-op by decision | 2d3e963e, 2026-11-29 |
| `test_l5tw_t113.py::test_the_zero_width_prism_yaml_...` | expects the yaml read to fail; T116 fixed that read | dc826bec, 2026-12-25 |
| `test_l5tw_t113.py::test_the_shell_driver_smoke_run_...` | stored coupling mesh of the old mesher (1.094e-3 m) | f7f18809, 2026-12-24 |
| `test_validation_matrix.py` (2) | 14 of 63 row files of the store are stale; 22 validation files are in no group | not dated |

  They went unseen because `testpaths = ["tests"]` (`pyproject.toml:151`): `check.sh full` never runs `tools/tests`. NOT fixed here.
