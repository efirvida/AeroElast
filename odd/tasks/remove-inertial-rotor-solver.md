# Remove the inertial-frame rotor solver

Opened 2026-12-09 (user L1). The inertial-frame rotor FSI solver (deprecated 2026-12-05) is deleted from the package, the Rust
crates, the prepared cases, the tests and the documentation; the corotational rotor solver is the only rotor solver.

## Specs

- S1 (user L1, verbatim): "si eliminalo no quiero verlo mas, puedes hacerlo mientras medimos"
- S2 (parent's proposal the user answered, verbatim): "Sería sacar el `.py`, el `.rs`, el enum y el despacho en el runner, los 9 YAML y sus tests (`test_inertial_rotor_rust_parity.py`, `test_rotor_inertial_fixes.py`, los de casos preparados de frontiersin y ch6 en la parte inercial). Es un cambio de contrato con rebuild de Rust y medición de suite completa"
- S3 (user, earlier in the session, verbatim): "hace rato pedi q el solver inercial fuera eliminado, solo consideramos el solver corotacional"

## Tasks

- T1 | S1 S2 S3 | worker + parent | done (L2), commit below | delete the solver (Python `solvers/fsi/rotor_inertial.py`, Rust `petsc/fsi/rotor_inertial.rs`, the PyO3 binding, `SolverType` member and runner dispatch, re-exports), its prepared cases and tests, its validation-matrix row and group entries, and the documentation that presents it; a yaml that still asks for `LinearDynamicFSIRotorInertial` fails at config load with a message naming the corotational solver; rebuild the extension; quick gate + touched tests + `tools/validation_matrix.py check`
- T2 | S2 | parent | open, after T1 | full-suite measurement on SLURM (`scripts/check.sh full`), known-red registry re-derived only if the removed tests appear in it; AGENTS.md and `.pi/skills/fem-shell/SKILL.md` lines that name the inertial solver updated at session close (prompt files are not edited mid-session)

## Log

- L1 (2026-12-09) User: "si eliminalo no quiero verlo mas, puedes hacerlo mientras medimos". Context: asked during the L5 two-way
  session (odd/tasks/l5-two-way.md L67) after the parent listed what the removal covers (S2). State before: 3299 lines
  (rotor_inertial.py 1599, rotor_inertial.rs 1700), runner dispatch at solvers/fsi/runner.py:1390, enum core/config.py:234, 9 prepared
  yamls (3 ch6_prepared_cases, 6 frontiersin_2025_yaw), 50 tracked files mention it. Running at the time: L5 jobs 11779446 and
  11779467, both on the source snapshot $SCRATCH/tmp/l5_t22/snap (own copy of the .so), so the working tree and the venv .so can change.
- L2 (2026-12-09, T1, worker + parent). Deleted 17 files (5866 + 314 lines): rotor_inertial.py (1599), rotor_inertial.rs (1700),
  tests test_inertial_rotor_rust_parity / test_rotor_inertial_fixes / test_inertial_yaml_threshold_keys /
  test_rotor_inertial_factorization / software/test_rotor_inertial_deprecated, the 9 solid_inertial_* yamls,
  docs/validation_theory/04_rotor_inertial.md. Edited: SolverType member removed, REMOVED_SOLVER_TYPES check in
  SolverConfig.__post_init__ (a yaml asking for LinearDynamicFSIRotorInertial fails at load naming LinearDynamicFSIRotorCorotational),
  RotorConfig.precice_displacement_mode removed (read only by the inertial solver, no yaml sets it), runner dispatch and re-exports,
  PyO3 run_inertial_rotor_fsi_solver (437 lines) and its registration, the inertial halves of the frontiersin / ch6 / dual-solver
  prepared-case tests (corotational assertions kept; ch6_run_matrix.csv 192 -> 96 rows), docs, 6 lines of known-skip-full.txt.
  RED: tests/test_solver_type_removed_inertial.py 2 failed, 3 passed before the change; GREEN 5 passed. Checks: edited test files +
  tests/bem 169 passed, 8 skipped (pre-existing results-CSV skips); check.sh quick OK (75 passed, 1 xfailed); validation_matrix check
  379 rows, 0 errors, 2 warnings (groups 27 / 32 on no level, not compared with the baseline); ruff clean; cargo lib petsc:: 128
  passed (SLURM 11779509), fsi_mock_loop 10 passed, 2 ignored (11779510); maturin develop --release ok, .so md5 b67c66e0 -> 92ae9fdf,
  run_inertial_rotor_fsi_solver absent, run_rotor_fsi_solver present. KEPT on purpose: docs/validation/rows/29-rotor_inertial.yaml,
  group 29 and tests/validation/rotor/test_rotor_inertial.py (they test InertialForcesCalculator, CoordinateTransforms and the Omega
  providers of corotational.py, not the removed solver); tests/test_inertial_corotational_eigen_parity.py (K_SP kernel, dead
  extension probe removed). STILL THERE: rotor_physics.rs compute_rigid_body_acceleration_inertial,
  compute_rigid_body_velocity_inertial, compute_reference_load_vector, pub and used only by fsi_mock_loop.rs and their unit tests
  (not by the corotational solver): a further removal with another rebuild, not done. AGENTS.md and .pi/skills/fem-shell/SKILL.md
  still name the solver (T2, at session close). Not run: full suite (T2), cargo fmt / clippy.
