# Feature: finish the Python -> Rust migration and clean the boundary

Status: **plan only, nothing executed**; decisions D1-D4 and the mesher decision taken. Measured on `main` at `0a5da9a0` (2026-12-03).
Supersedes the "Deferred" list of `odd/tasks/rust-lib-modularization.md` (that feature is
closed: `lib.rs` was split in `59990b8e`).

## Objective

The code started as pure Python and was migrated to Rust piece by piece. The intended design
was never completed:

- **Rust owns the numerics** (elements, materials, assembly, solvers, the FSI loop).
- **Python owns the user side** (CLI, YAML, mesh generation, I/O, post-processing, monitoring,
  validation tooling).

Today both sides hold pieces of both roles. This plan closes the migration and makes the
boundary explicit, so a future change has one place to go. No step changes a number: every step
is behaviour-preserving and is gated by the anchors in `AGENTS.md`.

## Size of the problem

| side | lines | note |
|---|---|---|
| `src/aeroelast` (Python) | 53 517 | 91 functions over 100 lines, 23 over 200 |
| `crates/` (Rust) | 36 403 | `mitc4.rs` alone 10 635 (7 472 of them tests in the same file) |
| `tests/` | 60 242 | 270 files |
| `tools/` | 42 514 | 204 files, 118 with `sys.path` edits |

## Findings: the boundary

**B1. There is no boundary module.** `_aeroelast` is a top-level extension imported lazily at
20 sites in 11 files (`rotor.py`, `linear_dynamic.py`, `writers.py` x5, `static_nonlinear.py`,
...). The private handle `MeshAssembler._rust` is reached from 8 other files at 27 sites
(`stress_recovery.py` 10, `static_nonlinear.py` 4, `modal.py` 3, ...). Any change of a Rust
signature has to be chased through the whole package.

**B2. The exported surface is mostly unused.** 33 functions are exported. 25 are not called by
the package and 17 are not called from anywhere (`src`, `tests`, `tools`):
`batch_{ke,me,kt,fint}_{mitc3,mitc4}`, `batch_{ke,me}_quad{4,8,9}`, `compute_nnz`,
`newmark_beta_solve_coo`, `run_linear_elastic_fsi`. Eight more are called only by one test file
(`batch_*_composite`, `assemble_smoothed_mitc3`, `coo_assembly`, `petsc_assemble_matrix`,
`petsc_modal_solve`). These are the leftovers of the per-element migration stage, before
`PyMeshAssembler` took over. The type stub `typings/_aeroelast.pyi` is 64 hand-written lines.

**B3. Matrices cross the boundary three times.** Rust assembles `K`/`M` and returns COO triplets
-> Python builds a PETSc matrix through `scipy.sparse` (`assembler.py:536 _coo_to_petsc`) ->
for FSI, Python converts the PETSc matrix back to COO (`_petsc_to_coo`, `rotor.py:1956`) and
passes the arrays to Rust -> Rust builds its own PETSc matrix. 22 call sites of the two
converters. A direct binding (`petsc_assemble_matrix`) exists and the package does not use it.

**B4. The FSI entry points take 70 parameters.** `run_rotor_fsi_solver` and
`run_inertial_rotor_fsi_solver` have 70 parameters each (`fsi.rs`); the call site in
`rotor.py` passes about 67 keyword arguments from inside a 570-line method. The crate carries
16 `#[allow(clippy::too_many_arguments)]`.

**B5. The same physics is implemented on both sides.**

| physics | Python | Rust | state |
|---|---|---|---|
| inertial forces, frame rotation | `fsi/corotational.py` (`InertialForcesCalculator`, `CoordinateTransforms`) | `rotor_physics.rs` (`compute_centrifugal_force`, `compute_coriolis_force`, `compute_euler_force`, `rotation_matrix`) | Rust runs the loop; Python recomputes for output in `_step_cb` (`rotor.py:2186-2199`) |
| torque, performance coefficients, inertia estimate | `rotor.py` (`_compute_axis_torque`, `_compute_performance_coefficients`, `_compute_estimated_inertia`) | `rotor_physics.rs` (`compute_torque`, `compute_performance_coefficients`, `estimate_moment_of_inertia`) | both live |
| Newmark integration | `elasticity/dynamic_newmark.py` (472 lines, its own KSP loop) | `dynamic_newmark.rs` (2 081 lines) | the Rust binding is unused; no test names the Python class |
| nonlinear statics (Newton) | `elasticity/static_nonlinear.py`: the Newton and load-increment loops run in Python and call `linear_static_solve_coo` once per iteration (TL default, UL optional) | `static_nonlinear.rs` (832 lines): PETSc SNES, line search, arc-length by option | production uses the Python loop; the SNES solver is reached only from `test_mitc3_benchmarks.py` |
| laminate, failure criteria | `core/laminate.py` (704), `constitutive/failure.py` | `materials/laminate.rs`, `failure.rs` | 5 Python importers of the Python one, 2 of the Rust one |
| mesh model | `core/mesh/model.py` `MeshModel` (937) | `aeroelast-mesh` `MeshModel` (same name) | converted in `assembler.py:271` (264 lines, through `.tolist()`) |
| assembler construction | "legacy isotropic path" (`assembler.py:467`) | `from_model` composite path | two constructors, two code paths |
| rotor loop | - | `rotor_fsi.rs` and `rotor_inertial.rs` share 17 function names | duplicated loop; resolved by D1 |

`stress_stiffened_dynamic.py:121` also documents a "fallback to the Python path" that is no
longer a Python path.

**B6. The callback returns too little.** Rust calls back with 8 positional values
`(t, step, dt, u, v, a, force_mag, forces_iface)`. Everything else that is logged (inertial
forces, torque, power) is recomputed in Python, which is why B5 exists.

**B7. Rust hygiene.**
- Errors are strings: 104 `PyRuntimeError::new_err` and 51 `PyValueError::new_err`; only two
  error enums exist (`FsiError`, `MeshError`); `aeroelast-core` has none.
- 74 `unsafe` blocks spread over 8 files (`dynamic_newmark.rs` 16, `static_nonlinear.rs` 12)
  instead of being confined to `petsc/infra/`.
- 111 `unwrap()`/`expect()` (tests included) to audit.
- CI runs only `cargo test -p aeroelast-core` and `ruff check`. The 131 tests of
  `aeroelast-solvers` do not run in CI; `aeroelast-mesh` and `aeroelast-py` have no tests; no
  `clippy`, no `rustfmt`, no workspace-level lints or shared dependency versions.

## Findings: Python only

- God classes: `LinearDynamicFSIRotorCorotationalSolver` 2 286 lines, `FSIRunner` 1 677,
  `BEMFSIParticipant` 1 140.
- `_solve_via_rust` exists four times (214, 221, 570, 260 lines).
- Untyped config reaches the solvers: 210 `.get(...)` in `solvers/fsi/`;
  `config.py:1045 from_dict` is 294 lines.
- 103 functions over the argument limit (`write_ccx_mesh` 24, `mesh_chart_structured` 24).
- `C901` is ignored in ruff (82 violations); 216 `print(` in `src/`; 61 broad `except`.
- `tests/` mixes 70 root-level tests with experiment directories (214 tracked files);
  `tools/` is flat.

## Target architecture

```text
Python  cli/  core/config  models/  core/mesh (gmsh, writers)  postprocess/  fsi_monitor/
        solvers/*  = thin orchestration: build config -> call native -> report
        -------------------------------------------------------------------
        aeroelast/native/   the ONLY importer of _aeroelast; typed, stubbed
        -------------------------------------------------------------------
Rust    aeroelast-py        conversion only, no logic
        aeroelast-solvers   PETSc + preCICE: statics, modal, Newmark, FSI loop
        aeroelast-core      elements, materials, assembly (no PETSc, no Python)
        aeroelast-mesh      mesh container and readers
```

Rules that follow:

1. One physics, one implementation. A second implementation may exist only under `tests/` as
   an independent reference.
2. Data crosses once: a typed config goes in, a typed report comes out. Matrices stay in Rust.
3. `_aeroelast` is imported in one package; `._rust` is not reached from outside the assembler.
4. `unsafe` lives in `petsc/infra/`; errors are enums converted to Python exceptions in one
   place.

BEM (`solvers/bem/`, CCBlade) and mesh generation (gmsh) stay in Python: they are separate
participants or pre-processing, not the hot loop (see "Mesher").

## Phases

Each item is one session and one PR. Order is by risk.

### P0 - Guard rails (no behaviour change)

- [ ] Snapshot test of the exported symbols of `_aeroelast` (name list), so P2 is deliberate.
- [ ] Bit-for-bit characterisation fixtures before any P3-P5 item: S-0, S-3 and
      `crates/aeroelast-solvers/tests/fsi_mock_loop.rs` (equality, not tolerance).
- [ ] CI: `cargo fmt --check`, `cargo clippy`, `cargo test -p aeroelast-core -p aeroelast-mesh`;
      `scripts/check.sh quick` if the runner can host PETSc.
- [ ] Ruff: enable `C901`, `PLR0913`, `PLR0915` with the current violations frozen per file.
- [ ] `docs/architecture.md`: the diagram and the four rules above.

### P1 - One boundary module (Python only, mechanical)

- [ ] `src/aeroelast/native/`: the only place that imports `_aeroelast`; re-exports with types.
- [ ] Ruff `TID251` bans `_aeroelast` everywhere else.
- [ ] `MeshAssembler` gets public methods for what the 27 `._rust` sites need; they stop
      reaching the private handle.
- [ ] Regenerate the stub from the real module and check it in CI.

### P2 - Prune the surface

- [ ] Delete the 17 bindings nobody calls.
- [ ] The 8 test-only bindings: move the test to `cargo test` where it checks Rust, or keep the
      binding and document why.
- [ ] Remove the dead "Python fallback" in `stress_stiffened_dynamic.py`.
- [ ] Retire `rotor_inertial` (D1): Python, Rust, binding, `SolverType`, tests. Check first that
      no case YAML outside this tree uses `LinearDynamicFSIRotorInertial`.
- [ ] Retire VLM and SHARPy (D3): `solvers/aero/`, the two CLIs, `AERO_FSI`, the script entry,
      the `sharpy` extra, 21 test files. Re-record the known-red lists (renamed/deleted tests
      need a full `--record`).
- [ ] One assembler constructor (D2): isotropic goes through the same path as orthotropic and
      composite; parity test on the 6 isotropic test files before deleting the old branch.

### P3 - Typed boundary

- [ ] Replace the 70 parameters with grouped config structs (time, Newmark, rotor, omega,
      stiffness updates, checkpoint, interface), built from the Python dataclasses.
- [ ] Replace the 8-value callback with a `StepReport` object that carries what Rust already
      computed: inertial forces, torque, power, kinematics.
- [ ] Collapse the `_solve_via_rust` copies (three after D1) into one template in the base
      solver.
- [ ] Solver registry keyed by `SolverType` instead of the 16 branches in `FSIRunner`.
- [ ] `AeroParticipant` protocol with BEM as its only implementation.

### P4 - One implementation per physics

Per item: write a parity test old-vs-new on a fixed case, switch the caller, delete the old one.

- [ ] Torque, performance coefficients, inertia estimate -> Rust values from `StepReport`.
- [ ] Inertial forces in `_step_cb` -> `StepReport`; `corotational.py` keeps the omega
      providers only.
- [ ] Laminate and failure -> Python `Laminate` becomes a thin wrapper of the Rust one.
- [ ] Newmark -> `DynamicNewmarkSolver` drives the Rust stepper (anchor S-3).
- [ ] Nonlinear statics -> one Newton loop, in Rust. The two differ in formulation (the Python
      one is total-Lagrangian by default, the SNES one is updated-Lagrangian incremental), so
      this is not a mechanical merge: port the total-Lagrangian scheme into the Rust solver,
      prove parity on the nonlinear benchmarks (UL elastica, D-Tube, blade gravity), then
      delete the Python loop.
- [ ] Mesh -> Python `MeshModel` stays the user-facing builder; the Rust one is renamed
      (`NativeMesh`) and filled from numpy arrays, not lists.

### P5 - Matrices stay in Rust

- [ ] Rust assembles straight into PETSc and returns the handle to `petsc4py` when Python
      needs it (BCs, post-processing).
- [ ] Solvers receive the assembler and the BCs, not COO triplets; remove `_coo_to_petsc` and
      `_petsc_to_coo`.
- [ ] Measure memory and wall time before/after on the es 0.25 blade.

### P6 - Rust internals

- [ ] Split `mitc4.rs` into modules (kinematics, membrane, bending, shear tying, drill,
      geometric/nonlinear) with the tests in `mitc4/tests.rs`; delete the
      `*_bounded_superseded` helpers.
- [ ] Rotor kinematics behind a trait in `rotor_fsi.rs` (one implementation after D1), so a
      future formulation is added, not copied.
- [ ] `Element` trait replacing the 25 `match` blocks of `assembly/assembler.rs`; move
      `ElementFamily` to `elements/`.
- [ ] Error enums per crate (`thiserror`), one `From<...> for PyErr`.
- [ ] Confine `unsafe` to `petsc/infra/`; audit `unwrap` outside tests.
- [ ] `[workspace.dependencies]` and `[workspace.lints]`.

### P7 - Python cleanup

- [ ] All YAML parsing inside `core/config.py`; solvers receive typed objects.
- [ ] `_step_cb` becomes a reporter class (logging, metrics, stress recovery, checkpoints).
- [ ] Split `FSIRunner` (dispatch, case preparation, execution) and `writers.py` by format.
- [ ] Option dataclasses for the 20+ argument functions.
- [ ] `tools/` into `diagnose/`, `reference/`, `campaign/`, `archive/`; experiments out of
      `tests/`. A moved tool changes its digest in the validation store: one group at a time
      with `tools/validation_matrix.py regression --group G`.

### P8 - Mesher refactor (after the validation in course)

Scope and checklist in the "Mesher" section. Gate: the reference mesh (gmsh chord-scaled N20
AR 1) must come out identical - same node count, connectivity and coordinates - before and
after every step. A step that changes the mesh is a mesher change, not a refactor, and goes
through the convergence evidence of `docs/records/blade_mesh_size_rule.md`.

### P9 - One CLI and one input language

Findings:

- **11 entry points for 5 programs.** `aeroelast`, `aeroelast-fsi`, `aeroelast-bem-fsi`,
  `aeroelast-monitor`, `aeroelast-reconstruct-csv` plus six deprecated `fem-shell-*` aliases
  (two of them go with D3). Each has its own `argparse` parser; `aeroelast` dispatches `mesh`
  by hand on `argv[0]` (`cli/aeroelast.py:163`). The flags differ per program: `run_fsi` has
  `--validate`, `--preview`, `--view`, `--export-ccx`, `--verbose`; `run_bem_fsi` has only
  `--template`, `--workdir`, `--log-level`. `--element-size` is declared in four parsers.
- **Two input languages.** The structural YAML goes through the dataclasses of
  `core/config.py`. The BEM YAML is read as a raw dict in `cli/run_bem_fsi.py` (39 dict
  accesses) although a `BEMConfig` dataclass exists; YAML is loaded at 7 separate sites.
- **The same concept has different names and places:**

| concept | structural YAML | BEM YAML |
|---|---|---|
| which solver | `solver.type` (and `solver.solver_type`) | implied by the presence of `bem:` |
| preCICE participant | `coupling.participant` | top-level `participant` |
| preCICE config | `coupling.config_file` | top-level `config_file` |
| coupling mesh | `coupling.coupling_mesh` | top-level `coupling_mesh` |
| exchanged data | `coupling.read_data`, `coupling.write_data` | top-level `displacement_data`, `velocity_data` |
| blade input | `mesh.source` | top-level `blade_file` |
| air density, wind speed | `performance.fluid_density`, `performance.flow_velocity` | `bem.air_density`, `bem.wind_speed` |
| output cadence, format | `output.write_interval`, `output.write_vtk` | `output.log_interval`, `output.write_vtu` |

  The repository holds 164 case YAMLs in 13 distinct top-level shapes (87 structural, 67 BEM),
  and more live in the external `simulations/` workspace.

Target:

```text
aeroelast run <case.yaml>          dispatch on solver.type; same flags for every solver
aeroelast validate <case.yaml>     schema check, no PETSc needed
aeroelast preview <case.yaml>
aeroelast template <solver>
aeroelast mesh blade|rotor|nacelle|tower|turbine ...
aeroelast monitor <run-dir>
aeroelast post reconstruct-csv ...
```

```yaml
schema: 2
solver:   {type: BEM | LinearDynamicFSIRotor | Modal | ...}   # always explicit
blade:    {file: IEA-15-240-RWT.yaml}                           # one name for the windIO input
mesh:     {...}
environment: {air_density: ..., wind_speed: ...}                # stated once
coupling: {participant: ..., config_file: ..., mesh: ..., read: [...], write: [...]}
output:   {folder: ..., interval: ..., vtk: ...}
bem:      {...}        # solver-specific block, only for its solver
```

The key names above are a proposal; they are fixed in the first task. A coupled case keeps one
file per participant, because preCICE runs them as separate processes; the gain is that both
files use the same grammar. A single file per case with a `participants:` list is possible
later on top of this and is not part of P9.

Migration policy (user, 2026-12-03): **hard cut, no compatibility layer.** When the migration
lands, the old readers and the old commands are deleted in the same change. No v1 loader, no
deprecation period, no forwarding aliases.

Tasks:

- [ ] Fix the v2 key names and write the schema as dataclasses in `core/config.py`, BEM
      included; one loader, one `yaml.safe_load`.
- [ ] One parser with subcommands; `run`, `validate`, `preview`, `template` work for every
      registered solver (uses the solver registry of P3).
- [ ] Convert the 164 YAMLs of the repository (cases, tests, examples, templates) with a
      one-off script that is not shipped and is deleted once the conversion is merged. Gate:
      before deleting the old readers, each file loads to the same config object through the
      old reader and through the new one.
- [ ] Delete the old readers (the raw-dict parsing in `cli/run_bem_fsi.py`, the v1 branches of
      `config.py:from_dict`), the per-solver entry points and all `fem-shell-*` aliases.
- [ ] Update the SLURM scripts, `README.md`, `AGENTS.md` and the skills that name the old
      commands.
- [ ] A file without `schema: 2` fails with one clear error that names the migration guide.
- [ ] `docs/migration_yaml_v2.md`: old key -> new key table for both dialects, old command ->
      new command table, and one converted example per solver. This is what a user with old
      YAMLs (including the external `simulations/` workspace) follows by hand.

Depends on P3 (solver registry, typed config) and on P7's "all YAML parsing in
`core/config.py`"; P9 absorbs that item. Schedule after the validation in course: the campaign
cases and the SLURM scripts use the current commands and files.

### P10 - Performance review of the computing core (last, after P1-P9)

Runs last on purpose: P3-P5 remove work (Python recomputation, the COO round trip) that would
otherwise be optimised and then deleted.

What is known today:

- **The linear solve is not the bottleneck of the coupled run.** Recorded profile
  (`odd/tasks/l5-one-way.md` L24, 2026-11-16, login node, about 190 k DOF): one window cost
  about 8 s = 6.9 s Python stress recovery in the step callback + about 2 s waiting for BEM
  (4 IQN-ILS sub-iterations) + **50 ms Newmark**. A refactorisation after a `K_G` rebuild cost
  about 15 s per event. Mesh generation 163 s. Stress output was then moved to every 50
  windows. This is one profile on one node; it sets the order of the review, not its result.
- **Everything is sequential (`PETSC_COMM_SELF`) and each solver picks its own method:**

  | solver | linear algebra today |
  |---|---|
  | prestress, Newmark, modal (SLEPc shift-invert) | `KSPPREONLY` + `PCLU`, PETSc's built-in LU |
  | linear statics | CG preconditioned with a full LU; if CG fails (indefinite operator) the solver is rebuilt as GMRES + LU, i.e. a second factorisation |
  | nonlinear statics, Rust SNES | by size: under 5 k DOF built-in LU, 5 k-100 k MUMPS LU, **100 k and above FGMRES(200) + ILU(2)** |
  | nonlinear statics, Python Newton (the one in production) | one `linear_static_solve_coo` call per Newton iteration |

  MUMPS is compiled into PETSc on both the Fedora and the SDumont builds and is used only in
  that one size band. No block size is set on the matrices (6 DOF per node).
- **The solver choices and the size thresholds are hard-coded** in each Rust file; only some
  call `KSPSetFromOptions`.
- **Nonlinear statics pays the full price every iteration.** Per Newton iteration the Python
  loop assembles `K_T`, sends it as COO, and Rust creates a new matrix and a new KSP and
  factorises from scratch: nothing is reused between iterations, not even the symbolic
  factorisation, although the sparsity never changes. The es 0.25 blade (about 190 k DOF)
  falls in the FGMRES + ILU(2) band of the SNES solver. A recorded Newton run of the blade at
  es 0.5 hit a 20 min job limit (`L22`, 2026-10-14); the cause was not profiled.
- **Nonlinearity in the rotor loop** is a stiffness update, not an equilibrium iteration:
  `K_G` every `kg_update_interval` windows and the corotational `K_T` every
  `kt_coro_update_freq` steps (`rotor_fsi.rs:537`, `:659`), each followed by a refactorisation
  (about 15 s in the recorded profile). `dynamic_newmark.rs` has no Newton iteration inside the
  time step. Whether it needs one is a formulation question for the validation plan, not for
  this refactor.
- `assemble_kt`, `assemble_fint` and `assemble_kt_corotational` are already parallel with
  `rayon`.
- **Threads:** `rayon` parallelises element loops in `assembly/assembler.rs` (4 sites); the
  job scripts pin `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=4`.
- **No release profile:** no `[profile.release]` in the workspace (no LTO, default
  codegen units, no target CPU).
- **Slow items that are not the coupled loop:** blade modes at es 0.25 take 15-18 min, the S-4
  test 24-32 min, the full suite 25 min to hours.

Order of work (each step is kept only if it measures faster on the same case and node):

1. **Benchmark harness first.** Fixed cases with recorded wall time and peak memory per phase
   (the `WindowProfiler` of `fsi/profiling.rs` already separates phases): modal es 0.25, linear
   static es 0.25, **nonlinear static es 0.25 (blade under gravity plus a rated load set, with
   Newton iterations, linear iterations and time per iteration)**, 50 coupled windows, and 50
   coupled windows with `K_G`/`K_T` updates on. Same node type, same `--ntasks`, three
   repetitions.
2. **Solver selection from the YAML/command line.** One place sets the KSP/PC/factor package
   and calls `KSPSetFromOptions`/`EPSSetFromOptions`, so every later experiment is a run-time
   option, not a code change. This is also the seam for any future backend (GPU included).
3. **Direct-solver tuning** (expected to matter most for modal, statics and `K_G` rebuilds):
   MUMPS instead of the built-in LU, with threaded BLAS; Cholesky/LDLT where the operator is
   symmetric (modal `K - sigma M`, statics; not the Newmark operator when Coriolis is in,
   `dynamic_newmark.rs:159`); fill-reducing ordering (METIS/PT-Scotch are built); matrix block
   size 6.
3b. **Nonlinear solvers** (after the single Newton loop of P4 exists in Rust):
   - keep the matrix, the KSP and the symbolic factorisation across Newton iterations and load
     increments; refactor numerically only;
   - modified Newton / lagged Jacobian (reuse one factorisation for several iterations) where
     convergence allows, with the iteration count reported next to the time;
   - replace the fixed size thresholds by an explicit, configurable choice, and measure direct
     (MUMPS, LDLT with inertia for indefinite tangents) against FGMRES + ILU(2) on the blade
     instead of assuming either;
   - line search, arc-length and adaptive load increments from the SNES options, so a hard case
     costs fewer increments rather than a timeout;
   - in the rotor loop: reuse the symbolic factorisation on every `K_G`/`K_T` update, and
     review the update criteria (a fixed interval against a change-based trigger such as the
     existing `omega_changed_significantly`).
4. **What dominates the coupled run:** stress recovery (parallel over elements in Rust,
   recover only the requested fields and elements), the BEM participant (`ForceProjector`,
   CCBlade calls, 2 s per window), the number of coupling sub-iterations per window (a
   multiplier on everything), and set-up time (assembly, first factorisation).
5. **Rust build and kernels:** release profile (LTO, one codegen unit, target CPU on the
   cluster), then a profiler (`perf`) on assembly and stress recovery before touching
   `mitc4.rs`.
6. **Threads beyond assembly:** `rayon` in stress recovery and `K_G` rebuilds; threaded
   factorisation through MUMPS. Check that `rayon` and BLAS threads do not oversubscribe the
   `--ntasks` of the job.
7. **MPI (distributed matrices):** decide with data from 1-3. At 190 k DOF with a sparse direct
   solver the expected gain is small, and thin composite shells are badly conditioned for the
   iterative solvers that scale well under MPI. Likely outcome: MPI stays what it is today, the
   preCICE transport and the way campaigns are run as many small jobs. Reopen for much larger
   models (full rotor with 3 blades and tower, or 3D solids).
8. **GPU (optional backend):** last, and only if step 1 shows a solve-dominated workload.
   PETSc's GPU back ends target Krylov methods with algebraic multigrid much more than sparse
   direct factorisation, which is what this problem uses; the gain here is uncertain and has to
   be read from the PETSc documentation and measured at that time, not assumed. Step 2 makes it
   a build-and-option experiment without touching the solver code.

Gate: a different factor package or ordering changes results at round-off level, so P10 is
checked against the anchors with their accepted tolerances (S-2, S-3, S-4, S-5) and, for the
nonlinear path, the UL-elastica and D-Tube benchmarks and the blade nonlinear static, not bit
for bit. A nonlinear change is reported with its Newton iteration counts: fewer seconds with a
looser converged state is not a gain. Report every measurement, including the ones that show no gain.

## Verification

| phase | minimum evidence |
|---|---|
| P0, P1, P2, P7 | `scripts/check.sh quick` plus the tests of the touched module |
| P8 | identical reference mesh before/after, then quick plus the mesh tests |
| P10 | the benchmark harness before/after on the same node, plus the anchors within their recorded tolerances |
| P9 | quick, the 164-YAML old-reader/new-reader equality gate (run once, before the old readers are deleted), and one coupled smoke case through the new command |
| P3, P4 | quick, the parity test of the item, and the matching anchor (S-3 for Newmark, S-5 for the rotor loop) |
| P5, P6 | `maturin develop --release`, then the full suite as a SLURM job |

A moved anchor means revert and report. No pass band is widened.

## Sequencing against the thesis

P0-P2 do not touch numerics and can run alongside the current validation step. P3-P6 touch the
solver that produces the thesis numbers: schedule them between validation levels, never during
one, and re-measure the affected store groups after each. P8 (mesher) and P9 (CLI and YAML)
wait until the validation in course closes: the first produces the reference mesh, the second
changes the commands and files the campaigns use. P10 (performance) is last.

## Decisions (user, 2026-12-03)

- **D1 `rotor_inertial`: retire.** Python 1 589 lines + Rust 1 700, `run_inertial_rotor_fsi_solver`,
  `SolverType.LINEAR_DYNAMIC_FSI_ROTOR_INERTIAL`, and the references in `config.py`,
  `corotational.py`, `rotor.py`, `runner.py`, `fsi/mod.rs`, `rotor_physics.rs`.
- **D3 VLM and SHARPy: retire.** They were never validated. `solvers/aero/` (7 029 lines),
  `cli/run_aero_fsi.py`, `cli/aero_report_info.py`, `SolverType.AERO_FSI`, the
  `fem-shell-aero-fsi` script and the `sharpy` extra. With D1 this is about 10 600 lines and 21
  test files. `aero/participant.py` and `aero/validation.py` import from `solvers/bem`; nothing
  in `solvers/bem` imports from `aero`, so BEM is not affected.
- **D2 isotropic path: remove the path, keep the capability.** It is **used**: 6 test files
  (`test_shell_analytical_validation.py`, `test_rust_assembler.py`, `test_rust_modal.py`,
  `test_mass_matrix_validation.py`, ...), `tools/analytic_beam_cases.py` and
  `core/properties.py` build a model with `material` and no `properties` map. What goes is the
  second constructor and its branch (`assembler.py:467`); isotropic becomes one more material
  through the single constructor.
- **D4 Python duplicates:** none stays in the package; an independent reference worth keeping
  moves under `tests/support/`.
- **Supported matrix:** plane and shell elements; isotropic, orthotropic and composite
  materials; 3D solids possible later. The architecture must allow a new solver, aero model or
  element family to be added without touching the existing ones (see "Extension points").

## Extension points

Retiring code must leave a seam, not a hole. Three seams, each with exactly one implementation
today:

| seam | today | after | adding a new one means |
|---|---|---|---|
| aero model | BEM, VLM and SHARPy each with its own participant class and CLI | one `AeroParticipant` protocol (initialise, read displacements, advance, write forces) over preCICE; BEM is the only implementation | a new class implementing the protocol plus a registry entry |
| structural solver | `FSIRunner` branches on `SolverType` at 16 places; the Rust loop exists twice | a solver registry keyed by `SolverType`; one Rust loop core with the rotor kinematics behind a trait | a new registry entry and, for a new frame formulation, one trait implementation |
| element and material | `assembly/assembler.rs` has 25 `match` blocks over the element type; `ElementFamily` is defined in `materials/mod.rs`; a `Material` trait already exists | an `Element` trait (DOFs per node, `ke`, `me`, `kt`, `fint`, stress recovery) and a section type = family x material; `ElementFamily` moves to `elements/` | 3D solids = a `SOLID` variant, one `Element` implementation and a 6x6 constitutive path; no edit to the assembler |

`MeshAssembler._FAMILY_PROPERTIES` keeps reading the DOF layout from Rust, so a new family is
declared once.

## Mesher: stays in Python (decided 2026-12-03); own refactor after validation

Proposal received: migrate the mesher to Rust because gmsh has Rust bindings. Checked:

- **There is no official Rust API.** Gmsh ships C++, C, Python, Julia and Fortran, all generated
  from `api/gen.py`. The Rust crates are third-party and stale: `rgmsh` 0.1.2 (last registry
  update November 2019) and `gmsh-sys` 0.1.2 ("experimental", generated against the C API of
  gmsh 4.4.1). This repository pins gmsh 4.15.2. Using Rust would mean generating and
  maintaining our own `bindgen` layer over `gmshc.h` and linking `libgmsh` in every build
  (laptop, WSL, SDumont).
- **No speed to gain.** Gmsh does the meshing in C++ whichever language calls it; the Python
  API is a thin wrapper. Meshing is pre-processing, outside the hot loop.
- **Large rewrite.** `gmsh_skin.py` is 2 198 lines with 300 gmsh calls (46 distinct functions);
  the geometry layer under `models/blade/` is about 6 400 more and leans on `scipy.interpolate`,
  `scipy.optimize`, `scipy.spatial` and `shapely`, which have no drop-in Rust equivalent.
- **Validation risk.** Every L3 number rests on the reference mesh (gmsh chord-scaled N20 AR 1).
  A rewrite is not guaranteed to reproduce it node for node, so the convergence evidence would
  have to be re-measured.

Decision: the mesher stays in Python and gets its own refactor (**P8**), which starts only
after the validation in course closes, because it produces the reference mesh. Scope of P8:

- [ ] Rename `models/blade/numad/`: it no longer contains NuMAD's mesher, it is the blade
      geometry model.
- [ ] Split `gmsh_skin.py` (linework, chart meshing, webs, assembly, quality gate) and the
      516-line `mesh_chart_structured`.
- [ ] Fix the contract between mesher and solver as plain arrays (nodes, connectivity, sets,
      per-element section). Anything that produces those arrays can replace the mesher later,
      in any language.

Not measured: the wall time of meshing. If it turns out to be dominated by Python code rather
than by gmsh, that specific routine can move to Rust behind the same array contract.
