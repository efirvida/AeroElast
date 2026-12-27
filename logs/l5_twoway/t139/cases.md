# T139: tracked fluid cases that carry a key no code reads

Date 2026-12-27, tree HEAD 70cc8fce + T139 (not committed). Method: every tracked `*.yaml`, `*.yml`, `*.yaml.in` (405 files,
`git ls-files -z`) was parsed; a file counts as a BEM-FSI fluid case when it has a `bem:` mapping and `blade_file` and no
`solver` key (86 files), or when a key of the participant's `bem` block stands at its top level (0 further files). Each was
checked with `aeroelast.solvers.bem.case_keys.unread_case_keys` (the function behind the participant's warning). Four templates
do not parse as yaml (`@MARKER@` substitution) and were read by `grep`: `tools/l5tw_t5_cases/fluid.yaml.in`,
`tools/ladder_case3_cases/fluid.yaml.in` (and their `solid.yaml.in`).

Result: 23 of 86 fluid cases carry an unread key, and only three key names occur. No other unread key exists in any tracked
fluid case (no typo, no key in the wrong block besides those below): that null is a result.

| unread key | where | files |
|---|---|---|
| `include_pitching_moment` | inside `bem:` | 19 (+ the template `tools/l5tw_t5_cases/fluid.yaml.in:48`) |
| `include_pitching_moment` | top level | 1 |
| `deformed_twist` | top level | 2 |
| `deformed_radius` | top level | 2 |

## When each key was read (the code, not the case)

`src/aeroelast/solvers/bem/fsi_participant.py`, checked with `git show <commit>:<file>`:

| period | `deformed_twist`, `deformed_radius` | `include_pitching_moment` |
|---|---|---|
| before 5234b489 (2026-09-23) | not read | not read |
| 5234b489 (2026-09-23) .. 37a00eef (2026-10-02), the local line | read at the TOP LEVEL: `build_from_config`, `cfg.get("deformed_twist", True)` (`:1471-1473` at 5234b489) | read at the TOP LEVEL, same lines |
| merge 26ffe6ee (2026-10-04) .. a8130d00^ (2026-11-15) | not read (0 occurrences in the file; the merge kept `origin/main`'s unconditional `_compute_deformed_geometry`) | not read |
| a8130d00 (2026-11-15) .. today | read under `bem:` (`self._bem_cfg.get`, `:813-814` at a8130d00; `:1249-1250` today) | not read (dead since 26ffe6ee; the projector applies `Mp` whenever the BEM result carries one, `force_projection.py:1482-1488`, and the engine always computes it, `engine.py:583-598`) |

So the keys of the cases below stand where the code of 2026-09-23 .. 2026-10-04 read them. The cases were never moved when the
read came back under `bem:`.

## The cases whose name says "off"

| case | unread keys | what its name / launcher says | what it runs today | what it ran by the code of each period |
|---|---|---|---|---|
| `tests/exp_feedback_off/twist_off/fluid_yaw_0.yaml` | top-level `deformed_twist: false` | `tests/submit_exp_feedback_off.sh:5`: "twist_off - deformed_twist: false (twist_def = ref_twist)" | twist feedback ON, radius feedback ON | 09-23 .. 10-04: twist off (as named). Since 10-04: feedback on |
| `tests/exp_feedback_off/radius_off/fluid_yaw_0.yaml` | top-level `deformed_radius: false` | same script `:6`: "radius_off - deformed_radius: false (r_def = ref_r)" | both feedbacks ON | 09-23 .. 10-04: radius off. Since 10-04: feedback on |
| `tests/exp_feedback_off/both_off/fluid_yaw_0.yaml` | top-level `deformed_twist: false`, `deformed_radius: false` | directory name; not in the launcher's default list (`EXP_CASES` defaults to `twist_off radius_off`) | both feedbacks ON | 09-23 .. 10-04: both off. Since 10-04: feedback on |
| `tests/smoke_fix/mp_off/fluid_yaw_0.yaml` | top-level `include_pitching_moment: false` | `tests/run_step1c_mp_off.srm:9-10`: "smoke FSI with the BEM pitching moment DISABLED - isolates the Mp contribution to the excessive aeroelastic de-loading (-32% vs expected -10%)" | pitching moment APPLIED | 09-23 .. 10-04: Mp off. Since 10-04: Mp applied |
| `tests/exp_twist_feedback_off/yaw_0/fluid_yaw_0.yaml` | none (it has no `deformed_twist` key at all) | directory name only; no launcher in the tree names it | twist feedback ON (default true) | at 5234b489 the file equals `exp_feedback_off/twist_off` minus the key: by its content it was feedback ON at every commit. How the experiment switched the twist off is not in the tree (a code change of the uncommitted tree is the only candidate; not recorded) |

Other differences of these cases from a plain two-way case, read from the files and not judged: `velocity_data: null` in the
three `exp_feedback_off` cases ("velocity feedback already inert" in the launcher); `twist_estimator: ring` pinned by T136 in
the `exp_*` cases; `tests/smoke_fix/mp_off` carries no estimator key, so on today's code it reads `flat_cut` (T136 section 7
lists `tests/smoke_fix` as not pinned).

Stored results: none found. `$SCRATCH/exp_feedback_off_results`, `$SCRATCH/smoke_fix_results` and any `$SCRATCH/exp_*`
directory are absent on 2026-12-27.

Readers: no pytest file and no committed python tool opens any of the five files (`git grep` over `*.py`); the only readers are
the two launchers above (`tests/submit_exp_feedback_off.sh`, `tests/run_step1c_mp_off.srm`), which hand the path to the CLI.

What was done to them (T139): a comment block at the top of each of the five files stating the fact (4 - 6 lines; the parsed
yaml is identical before and after, asserted when written). No key was moved, added or removed.

## The 19 cases with `bem.include_pitching_moment` (all `true`): not edited

The key is a no-op, and its value `true` equals what the code does anyway (Mp applied), so none of these runs something other
than what it says. They get the warning line from now on.

- `cases/l5_oneway_rated/{fluid,smoke}/fluid.yaml`
- `cases/l5_twoway_rated/{fluid,smoke}/fluid.yaml`
- `cases/l5_twoway_rated/{t107_n20,t118_n20,t118_n20_smoke_ctl,t118_n30}/fluid.yaml`
- `cases/l5_twoway_rated/{t126_cut_n20,t126_cut_n30,t126_ring_n20,t126_ring_n30}/fluid.yaml` (the production cases)
- `cases/l5_twoway_rated/{t129_fol_n20,t129_fol_n30,t131_zhou_n20,t131_zhou_n30,t135_box_n20,t135_box_n30}/fluid.yaml`
- `logs/l5_twoway/t71/dry_case/fluid.yaml`

`cases/l5_twoway_rated/` is outside this task's edit surface; `logs/l5_twoway/t71/` too. Their comment already says it
("production behaviour (the projector always applies Cm)").

## Stored runs on scratch

The case files of the coupled runs still on scratch (`$SCRATCH/l5_twoway/*/*/case/fluid.yaml` and one level deeper,
`$SCRATCH/l5_oneway*/...`: 41 files found by glob, not by a full `find`, which timed out) were checked with the same function:
all 41 carry `bem.include_pitching_moment` and nothing else unread. No stored L5 run had a switch in a block that does not read
it. Runs deleted in the clean-ups of 2026-12-27 could not be checked.
