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
- T3 | S1 | worker | done on branch chore/rm-inertial-dead-code (L4), merge after the suite | config load order: reject a removed solver type before RotorConfig is built, and a yaml that still sets rotor.precice_displacement_mode gets a message saying the key belonged to the removed solver instead of a bare TypeError; RED-first
- T4 | S1 | worker | done on branch chore/rm-inertial-dead-code (L4), merge + maturin rebuild after the suite | Rust left reachable only from tests or from nothing after the removal: rotor_physics.rs compute_rigid_body_acceleration_inertial / compute_rigid_body_velocity_inertial / compute_reference_load_vector, setup.rs extract_masses / rotate_mesh_coords / reassemble_k, NewmarkStepper update_elastic_stiffness_and_spin_softening / update_tangent_terms, their tests in fsi_mock_loop.rs, and the stale "inertial solver" comments (topology.rs:140, dynamic_newmark.rs, rotor_physics.rs, setup.rs, corotational.py:288)
- S4 (user L7, verbatim): "si sacalo" — answer to the parent's question "Sigue pendiente tu respuesta sobre el código muerto que ya existía antes y no tiene que ver con el inercial: ¿lo saco en una pasada aparte después de cerrar L5?"; the parent had said "Varios de esos nombres pueden ser API reservada a propósito (hay un campo marcado \"reserved\"), así que te pasaría la lista confirmada antes de borrar."
- T5 | S4 | worker | done on the side branch (L8); class C list open for the user; merge + rebuild after the suite | remove the pre-existing dead code listed in L4 (and what the removal chain exposes), on the side branch chore/rm-inertial-dead-code: items with no caller at all go; items called only by their own unit tests go with those tests; anything a validation-matrix row, a theory document or a case yaml presents as an implemented capability is NOT deleted but listed for the user
- S5 (user L9, verbatim): "si borralos" — answer to "¿Borro los tres primeros?": 1. `kg_deflection_rebuild_rel_low` (documented yaml key that nothing reads); 2. the probes chain (`_log_probe_data`, `_probe_node_ids`; the yaml `probes` option does nothing); 3. the nonlinear path of the smoothed MITC3+ (`compute_kt_union_smoothed`, `compute_fint_union_smoothed`, `union_force_to_global`; zero callers). The rest of the class C list of L8 stays.
- T6 | S5 | worker + parent | done on the side branch (L10); merge + rebuild after the suite | delete the three items on the side branch; a yaml that still sets the removed key or the probes option fails at load with a message, not silently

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
- L3 (2026-12-09, independent verify of a773b49d, read-only). S1-S3 met; no surviving import, dispatch, yaml or script of the solver;
  nothing the corotational solver calls was removed (remaining _aeroelast calls: run_fsi_solver, compute_rayleigh_auto,
  run_rotor_fsi_solver, run_stress_stiffened_fsi_solver, all registered); the four prepared-case test files lost inertial
  assertions only; row 29 and tests/validation/rotor/test_rotor_inertial.py (32 passed) rightly kept. ONE GAP (B1): RotorConfig is
  built at core/config.py:1171 before SolverConfig at :1187, so a yaml with the inertial type AND rotor.precice_displacement_mode
  gets "TypeError: RotorConfig.__init__() got an unexpected keyword argument" instead of the removal message, and a corotational yaml
  that set that key (ignored before) no longer loads. No in-repo yaml is affected; the external simulations/ workspace was not
  checked. -> T3. Dead Rust and stale comments -> T4. Full suite 11779519 (sequana_cpu, check.sh full on the working tree at
  a773b49d) submitted; no source edit until it ends. Native review of a773b49d: assess says due (high, 49 paths, 7210 lines); not
  started, user decision pending.
- L4 (2026-12-09) User: "no dejes codigo muerto". T3 + T4 done by a worker in the linked worktree ../fem-shell-rm-dead (branch
  chore/rm-inertial-dead-code, two commits), because the suite 11779519 runs from the main worktree. T3: reject_removed_solver_type and
  reject_removed_rotor_keys (REMOVED_ROTOR_KEYS = precice_displacement_mode) called in from_dict before RotorConfig is built; RED 3
  failed (bare TypeError), GREEN 8 passed. T4 (+23 / -1276, 9 files): rotor_physics.rs compute_rigid_body_acceleration_inertial,
  compute_rigid_body_velocity_inertial, compute_reference_load_vector (+8 tests); setup.rs extract_masses, rotate_mesh_coords,
  reassemble_k (+5 tests); dynamic_newmark.rs update_elastic_stiffness_and_spin_softening, update_tangent_terms (+tests);
  prestress.rs CentrifugalPrestress::refresh_operator (only caller was rotor_inertial.rs:763); topology.rs
  MeshTopology::update_node_coords (no caller); corotational.py InertialForcesCalculator.compute_rigid_body_acceleration_inertial and
  compute_reference_load_vector (142 lines, no caller); fsi_mock_loop.rs six tests of the removed functions; stale comments. The
  corotational numeric path has comment-only changes. Checks: solvers lib 113 passed (128 - 15 removed tests) and fsi_mock_loop 4
  passed, 2 ignored (SLURM 11779537); aeroelast-core 166 passed; Python 67 passed against the worktree package with the venv .so (so
  the Python tests do not exercise the Rust change); validation_matrix check 0 errors; rustc warning counts unchanged (8 / 10 / 8,
  every removed symbol was pub). Pending in the main worktree: merge, maturin develop --release, check.sh quick, then
  tests/IEA15MW/submit_yaw_cases.sh:15,21 (still offers SOLVER_TYPE=inertial) and the wording of
  tests/validation/fsi_analytic/test_case1_integrator_mass.py:24,240. NOT removed, pre-existing and unrelated to the inertial solver
  (listed by the worker): Rust pub with no non-test caller (compute_coriolis_force, estimate_moment_of_inertia, lump_mass_coo,
  rayleigh_c_coo, update_spin_softening, set_initial_conditions, WindowProfiler::time, several PETSc ffi items and constants,
  nonlinear_static_solve_coo, RotorFsiConfig.kg_deflection_rebuild_rel_low, StressStiffenedFsiSolver.n_full_dofs), core helpers
  (integrate_fext_2d, compute_kt_union_smoothed, union_force_to_global, pairwise_smoothed, base_vectors, strain_transformation,
  six MeshModel lookups), Python RotorConfig.kg_initial_prestress_iters, rotate_point_cloud (test-only). User decision.
- L5 (2026-12-09) User, on the native review of a773b49d: "revisala". START on a773b49d^..HEAD refused: lens_context_budget_exceeded
  (49 paths, 7210 lines; no authority created). Parent then split the commit into four slices (same final tree, checked) and
  reviewed slice 1 (Python wiring + test edits, 379 lines) from a detached worktree ../fem-shell-rev: correction_required, one
  CRITICAL finding R3-stale-inertial-case-data: the slice rewrites the prepared-case tests (96 rows, corotational only) while the
  case data they read (run-matrix csv, inertial yamls) changes in later slices, so that commit alone is red. True of the slice, not
  of the final tree (169 passed on it, L2): an artefact of the parent's slicing. It cannot be corrected inside the 190-line budget
  (the data it needs is 96 csv rows + 675 yaml lines). One WARNING (alias dispatch test may patch the wrong name) checked against
  runner.py:1379-1381: the alias branch imports the alias name, the test intercepts it and passes; not a defect. The history is
  restored to the single commit a773b49d (git reset --soft to the pre-split branch backup-pre-split; tree identical, working tree
  never touched). Lineage review-8157bd4417ce9de1 stays open in correction_required on the detached worktree: abandon is a user
  decision. Net: a bisectable removal commit does not fit the reviewer budget; slices that fit are not bisectable.
- L6 (2026-12-09) User on abandoning the open lineage: "ac3pto". review-8157bd4417ce9de1 abandoned (reason operator_disposition, actor user), worktree ../fem-shell-rev and branch backup-pre-split removed. a773b49d stays without a closed native review; cover: the independent verify (L3) and the suite 11779519 when it ends.
- L7 (2026-12-09) User: "si sacalo" (S4). Done on the side branch now rather than after L5, because the Rust rebuild for T4 is
  still pending and one rebuild covers both; the main worktree stays untouched until the suite 11779519 ends.
- L8 (2026-12-09, T5, worker; branch chore/rm-inertial-dead-code: c61e8089 rust-solvers +39/-443, eed84e84 rust core/mesh/py
  +9/-151, ddd5f18d python +2/-442). Class A (no caller) deleted: estimate_moment_of_inertia, OmegaProvider::initial_omega,
  WindowProfiler::time, nine PETSc ffi items, KSPCG/KSPGMRES/PCGAMG/SNESLINESEARCHBASIC, StressStiffenedFsiSolver.n_full_dofs, two
  n_interface_nodes accessors, the two todo!() parity stubs; six MeshModel lookups and four never-constructed MeshError variants
  (crates/aeroelast-mesh), PyMeshAssembler.from_mesh_model, unused aliases/imports; Python PreciceInterfaceConfig, three constants,
  six private functions, LinearDynamicFSISolver._init_probes / _expand_interface_forces_to_full / _export_interface_debug_data /
  _update_debug_pvd, rotor _print_separator, ForceProjector._strip_chord_axis. Class B (own tests only) deleted: Rust
  compute_coriolis_force, lump_mass_coo, rayleigh_c_coo, update_spin_softening, set_initial_conditions (their callers in tests moved
  to the surviving equivalents, assertions unchanged), RotorConfig.kg_initial_prestress_iters, CoordinateTransforms.rotate_point_cloud.
  Kept (live): ksp_omega_threshold (seeds the eps guard, read from yaml; stale comment fixed). rustc lib warnings 26 -> 6 (the six
  are pyo3 deprecations / privacy / one unused py). Tests: solvers lib 113 -> 108 (5 tests of removed items), fsi_mock_loop 4
  passed, core 166, doctests 2 failed -> 4 passed (SLURM 11779591 before, 11779609 after); Python 101 passed 1 xfailed (edited
  files + quick selection by hand), tests/software + tests/bem 640 passed, 2 skipped, 1 failed
  (test_runner_gmsh_blade_dispatch_is_unchanged, FileNotFoundError blade.yaml, identical at the branch tip before the change, in
  the worktree; to recheck in the main worktree); validation_matrix check 0 errors. The Python runs used the venv's older
  extension: extension-level behaviour is unverified until the rebuild in the main worktree. NOT deleted, class C, user decision:
  reference.rs generic 2D integrators (doc claims quad.rs uses them, it does not); smoothing.rs primitives (paper Eq. 16, 18) and
  scaffolding; mitc3.rs compute_kt_union_smoothed / compute_fint_union_smoothed / union_force_to_global (zero callers, the unwired
  nonlinear path of the smoothed MITC3+); polar_decomposition; failure.rs kernels (materials.md 5.4); Laminate::to_shell_constitutive;
  kg_deflection_rebuild_rel_low (documented yaml key, passed by tests, read by nothing); nonlinear_static_solve_coo (validation
  groups 15, 16 call it); the probes chain _log_probe_data / _probe_node_ids (a no-op since 29d7ce74); 10 Python methods with
  dedicated tests; 32 public Python methods with no in-repo reference (possible external use); 17 uncalled PyO3 exports (workstream
  odd/tasks/python-rust-boundary-refactor.md B2, needs typings/_aeroelast.pyi).
- L9 (2026-12-09) User: "si borralos" (S5). T6 opened on the side branch.
- L10 (2026-12-10, T6, worker + parent; side branch c4b36961 probes, 21a1927f MITC3+, a0035ba7 kg key). (1) kg_deflection_rebuild_rel_low
  removed from RotorFsiConfig, the PyO3 signature, RotorConfig, rotor.py forwarding, 03_rotor_corotational.md and the tests that
  passed it (parent removed the three lines of tests/validation/rotor/test_rotor_rust_parity.py: one attribute, two positional
  arguments); kg_deflection_rebuild_rel_high is read (rotor_fsi.rs:626) and stays; load message "solver.rotor.kg_deflection_rebuild_rel_low
  never had an effect (the solver never read it) and must be deleted from the yaml; the live threshold is
  solver.rotor.kg_deflection_rebuild_rel_high". (2) probes: _log_probe_data, _probe_node_ids, _probe_file, 3 call sites, the always-False
  term in rotor.py _needs_stress; dead since 29d7ce74 (2026-04-28); preCICE watch-points untouched; load message "solver.probes was
  removed because it had no effect ... use a <watch-point> of the participant in the preCICE config". (3) compute_fint_union_smoothed,
  compute_kt_union_smoothed, union_force_to_global and the VecUnion alias; smoothing.rs untouched; shell-elements.md 4.3 now says the
  nonlinear smoothed element is not implemented. No in-repo yaml set either key. RED 6 failed / 2 passed, GREEN 36 passed (config
  tests); Rust core 166, solvers lib 108, fsi_mock_loop 4 (SLURM 11779626), doctests 4 passed; rustc warnings 6 -> 6. NOT verified:
  the new PyO3 signature against a rebuilt extension (read only); the parity test after the parent's three-line edit has not run
  against any extension (with the venv's old build its positional calls are now one short).
