# Remove the inertial-frame rotor solver

Opened 2026-12-09 (user L1). The inertial-frame rotor FSI solver (deprecated 2026-12-05) is deleted from the package, the Rust
crates, the prepared cases, the tests and the documentation; the corotational rotor solver is the only rotor solver.

## Specs

- S1 (user L1, verbatim): "si eliminalo no quiero verlo mas, puedes hacerlo mientras medimos"
- S2 (parent's proposal the user answered, verbatim): "Sería sacar el `.py`, el `.rs`, el enum y el despacho en el runner, los 9 YAML y sus tests (`test_inertial_rotor_rust_parity.py`, `test_rotor_inertial_fixes.py`, los de casos preparados de frontiersin y ch6 en la parte inercial). Es un cambio de contrato con rebuild de Rust y medición de suite completa"
- S3 (user, earlier in the session, verbatim): "hace rato pedi q el solver inercial fuera eliminado, solo consideramos el solver corotacional"

## Tasks

- T1 | S1 S2 S3 | worker | open | delete the solver (Python `solvers/fsi/rotor_inertial.py`, Rust `petsc/fsi/rotor_inertial.rs`, the PyO3 binding, `SolverType` member and runner dispatch, re-exports), its prepared cases and tests, its validation-matrix row and group entries, and the documentation that presents it; a yaml that still asks for `LinearDynamicFSIRotorInertial` fails at config load with a message naming the corotational solver; rebuild the extension; quick gate + touched tests + `tools/validation_matrix.py check`
- T2 | S2 | parent | open, after T1 | full-suite measurement on SLURM (`scripts/check.sh full`), known-red registry re-derived only if the removed tests appear in it; AGENTS.md and `.pi/skills/fem-shell/SKILL.md` lines that name the inertial solver updated at session close (prompt files are not edited mid-session)

## Log

- L1 (2026-12-09) User: "si eliminalo no quiero verlo mas, puedes hacerlo mientras medimos". Context: asked during the L5 two-way
  session (odd/tasks/l5-two-way.md L67) after the parent listed what the removal covers (S2). State before: 3299 lines
  (rotor_inertial.py 1599, rotor_inertial.rs 1700), runner dispatch at solvers/fsi/runner.py:1390, enum core/config.py:234, 9 prepared
  yamls (3 ch6_prepared_cases, 6 frontiersin_2025_yaw), 50 tracked files mention it. Running at the time: L5 jobs 11779446 and
  11779467, both on the source snapshot $SCRATCH/tmp/l5_t22/snap (own copy of the .so), so the working tree and the venv .so can change.
