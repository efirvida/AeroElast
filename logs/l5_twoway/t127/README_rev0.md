# L5 T127 pre-set: `flat_cut` becomes the default of `bem.twist_estimator`

Decision: odd/tasks/l5-two-way.md L281. Baseline revision: 0c821d7f. Written before any "after" number.

## Design fixed here
- Key absent = `flat_cut`; explicit `ring` / `box_skin` / `flat_cut` as before the change.
- `twist_estimator_effective` (what is really read) and `twist_estimator_reason` on the participant, after the pattern of `section_weights_mode`.
- Key absent + coupling mesh without skin element: ring read, named reason, one WARNING. Explicit `flat_cut` there: ValueError.
- `deformed_twist: false` + key absent: legal, nothing built. Explicit `flat_cut` / `box_skin` there: ValueError.
- The strip fallback rule (no cut at the centre: ring, listed, WARNING) is unchanged.

## Measurements and gates
- M1. Set A = `tests/validation/bem tests/bem`, before (git archive of 0c821d7f) and after (the same archive + the working tree's changed files under src/ and tests/), same script, logs/ linked into both.
  Set B (information, consumers outside the BEM suite) = tests/validation/rotor/test_bem_*.py, tests/software/test_ring_rotation_tilt.py, tests/software/test_ring_skin_weights.py, tests/software/test_fsi_output_switch.py,
  tests/validation/fsi_analytic/test_case3_*.py, tests/test_deformed_presweep_default.py, tests/validation/blade/test_blade_twist_anchor_beam.py, tests/validation/blade/test_blade_deloading_vs_reference.py.
  Per test: same / outcome moved / new / removed; and, for unchanged outcomes, whether the captured output or failure message differs (timings and paths masked).
  Expected on the baseline: 4 known-red (3 load frame, 1 wall flow) and 4 setup errors of test_twist_estimator_box_skin_t53.py.
  No gate: every move caused by the default is a finding. No band, anchor, expected value or registry is edited. A test that pins the old default on purpose gets `twist_estimator: ring` explicitly, listed with its reason.
- M2. `scripts/check.sh quick`: no failure outside known-red.
- M3. Gate `np.array_equal`: participant of t126_ring_n20 (key absent, new code) against t126_cut_n20 (explicit flat_cut, new code): per-strip nodes and gains, fallback strips, `_strip_rotation` of every strip and the twist of
  `_compute_deformed_geometry` on a stored field of run cut_n20-11800099. Same for N30 with run cut_n30-11800097.
- M4. Gate `np.array_equal`: explicit `ring` on the new code against explicit `ring` and against key absent on the 0c821d7f export, same fields: `_strip_rotation` and the deformed twist.
