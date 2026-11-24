# AGENTS.md

Guidance for coding agents in this repository. The installed Python package is `aeroelast`
(`src/aeroelast/`, `import aeroelast`); the name `fem-shell` survives in the README, the
long-standing CLI names (`fem-shell-fsi`, `fem-shell-monitor`, `fem-shell-bem-fsi`) and the
SLURM scripts. Grep and import `aeroelast`, never `fem_shell`.

## Read this first

- **Bootstrap every command that imports the package.** The extension is built against GCC 14;
  a bare invocation dies at collection with `CXXABI_1.3.15 not found`, and shell state does not
  survive between commands:

  ```bash
  scripts/aeroenv.sh python -c "import aeroelast"     # or: source scripts/aeroenv.sh
  scripts/check.sh quick      # ~13 s smoke gate; exit 1 only for failures outside known-red
  scripts/check.sh full       # the real suite (~25+ min); log kept under logs/check/
  scripts/check.sh full --only <file|node id> [--only ...] [--record]   # a few tests vs the registry
  ```

- `check.sh quick` is a **smoke gate**: it never says anything about physics. Escalate by what
  changed (table in §Validation anchors).
- `.pi/skills/fem-shell/SKILL.md` carries the same workflow in detail — bootstrap, canonical
  commands, landmark map, memory protocol, validity rules. Load it instead of re-deriving.
- **Validation follows a strict order** set by the user for the PhD: `odd/tasks/thesis-validation-plan.md`
  (L1/L2 verification -> L3 blade structure -> L4 BEM rigid -> L5 one-way -> L5 two-way vs OpenFAST and Zhou;
  tower, wake and CFD out of scope). Do not start a step before the previous one closes, and do not open
  work outside the current step without the user's go-ahead.
- Work in **bounded sessions**. Resume from `odd/tasks/<feature>.md` plus one narrow
  `mem_search`; do not continue a session that already carries hundreds of turns, because
  context cost grows with the square of session length. `scripts/token_audit.py` measures it.

## Session economy

Measured here: 94 % of the billed tokens are accumulated conversation history, tool payload is
0.15 %, and cost grows with the square of the session length. Behaviour that follows from it:

- **One thing per session.** If a request mixes unrelated workstreams, say so and propose the
  split instead of doing both in one context.
- **Token notice at 400 k, no close rule.** `.pi/extensions/session-guard.ts` shows the budget
  in the status bar and notifies once when the context passes 400 k. Closing the session is the
  user's call; do not close or propose closing on context size alone. When the user closes,
  `/handoff` writes the handoff into `odd/tasks/<feature>.md` and returns the resume recipe.
- **Never re-read** what is already in context or what a subagent already summarised. Spot-check
  at most one detail.
- **Bound every tool output**: `--stat`, `tail`, `grep -c`, `-q`, or redirect to `logs/check/`
  and read the summary line. Never paste a log you can summarise.
- **Price the verification before running it.** `scripts/check.sh quick` is ~13 s; the full suite
  is 25+ min and gets killed on a login node. State which one you are choosing and why.
- **Do not edit `AGENTS.md` or a skill mid-session** unless asked: the prompt is the front of the
  request prefix, and Pi documents a prompt change as a checkpoint that can invalidate the
  cached prefix for the rest of the session.

## Physics discipline

The product of this repository is numbers that survive scrutiny, not code that runs.

1. **Every number needs a metric, an independent reference, and an accepted tolerance.** A
   deflection with no reference is not evidence. If the tolerance is not written down, the task
   is to find or justify it — not to pick one that passes.
2. **Never widen a pass band to make a test green.** A moved anchor is a finding to report.
   Three of the four documented-red tests here are accuracy questions, not bugs.
3. **Convergence, not single values.** Prefer a mesh-refinement trend or a global scalar such as
   the work done by the load (`W = ½ Σ f·u`) over one node's displacement, which moves with node
   count (`docs/origin_main_integration_2026-09-30.md` §B).
4. **Suspect units, signs, and frames before suspecting the physics.** Nearly every "wrong"
   result in this repo turned out to be one of the three; the `tools/diagnose_*` scripts exist
   for exactly those hunts.
5. **State the baseline.** A before/after claim needs the revision, the environment, and the
   same command on both sides. Read `docs/origin_main_integration_2026-09-30.md` before
   measuring: it holds the suite before/after counts and the anchors that moved.
6. **Rebuild before believing a Rust-side number**: `cd crates/aeroelast-py && maturin develop
   --release`. `pip install -e .` does not recompile Rust, and a stale `.so` silently answers.
7. **Watch the degenerate inputs.** The official windIO v2 yaml
   `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml` is the only blade input; windIO 1.x
   yamls and the UTD xlsx blade are rejected/deleted. The UTD blade had a 30–75 % thinner TE
   reinforcement outboard (≈30 % less edgewise stiffness; +40–55 % static tip deflection); that
   comparison survives only as history in `docs/blade_input_divergence_utd_vs_official.md`.
8. **Report negative and null results.** A reference that disagrees is the deliverable.
9. **Mesh: every physical analysis runs on a mesh demonstrated converged for the quantity it
   reports.** That is the whole rule, and it is a physical criterion, not a number: no element
   size and no chord division count is normative by itself. A result on a mesh whose convergence
   was never shown for *that* quantity is not evidence, however familiar the mesh is — and a mesh
   converged for one quantity is not thereby converged for another (flap tip, torsion, twist and
   the ring-based BEM quantities each converge at their own refinement). Consequences:
   - Every reported number names the mesh it was measured on and where its convergence evidence
     lives. A coarse mesh may appear only as a point of a convergence study.
   - **All numbers compared against each other must come from the same mesh configuration.**
     Comparing an anchor measured on one mesh with a sensitivity measured on another is a defect,
     not a caveat (L3 v2 closure, `odd/tasks/l3-v2-closure.md` L9).
   - Before running any analysis, read the configuration the code will actually build — the
     mesher, the sizing arguments and the environment overrides — and state it. Defaults are not
     self-evident: the v2 blade tests silently built an unconverged-for-purpose mesh for weeks
     because nobody set `V2_BLADE_CHORD_DIVISIONS` (same document, L9).
   - Convergence evidence measured so far, as evidence and not as the rule:
     `docs/blade_mesh_size_rule.md` (element-size meshes; 0.5 m rejected: flap tip 4.6 % from
     0.25 m, 0.84 % between 0.25 and 0.125) and `odd/tasks/gmsh-chord-scaled-mesh.md`
     (chord-scaled meshes: N15-N30 converged, N > 30 out of range for ring-based BEM quantities,
     AR 2 rejected by the quality gate).

## Conventions that bite

| trap | the rule |
|---|---|
| stress units | `element.Cm()` returns the **integrated** `D = C·h` (N/m). For Pa divide by thickness: `C_mat = element.Cm()/h`. |
| geometric stiffness input | `assemble_geometric_k` treats its σ input as **Pa** and multiplies by `h` internally — do not pre-multiply by thickness. |
| composite stress recovery | resolve the **ply**, not the section mean; the MIDDLE tie-break is deliberate (upstream #27). |
| Voigt layout | solid: 6 components `[σxx,σyy,σzz,τxy,τyz,τzx]`; shell: 3 in-plane, but result arrays keep the 6-slot layout with out-of-plane terms zeroed. |
| DOF layout | `ElementFamily` is a **Rust** enum re-exported by `src/aeroelast/elements/__init__.py`. Single source of truth: `MeshAssembler._FAMILY_PROPERTIES` (`core/assembler.py`): `SHELL → (6, [u,v,w,θx,θy,θz])`, `PLANE → (2, [u,v])`. **There is no `SOLID` family** — 3D solid support was removed on 2026-09-30. `dofs_count` prefers the Rust authoritative value; reduced-DOF scatter must use the family's `dofs_per_node`, and mixed meshes infer from `dofs_per_node == 6`. |
| frames and signs | rotating frame with explicit Coriolis; `CoordinateTransforms` (Rodrigues), `InertialForcesCalculator` and the Omega providers live in `fsi/corotational.py`. Sign conventions are recorded in `odd/tasks/rated-twist-sign-convention.md`. |
| centrifugal `K_G` | solved **statically** (`K u = f_cf` on free DOFs), then membrane stresses recovered from `u`; `assemble_geometric_stiffness` **requires `free_dofs`** (clamped-root elimination). The old local `σ = ρω²r·l_char` was 2–3 orders of magnitude too small, so rotating modes looked ≈ parked. |
| solver naming | `LinearDynamicFSIRotorSolver` is an alias of `LinearDynamicFSIRotorCorotationalSolver` (`rotor.py`); the ~66 case YAMLs that still use the alias are correct, not stale. |
| section rotation (twist) | one estimator, `section_contour.ring_section_rotation` (antisymmetric part of the ring's in-plane affine fit). The production BEM twist (`BEMFSIParticipant._section_rotation`) keeps **equal nodal weights** until L5 decides its definition (S8, user L31); the blade guards weight it by **skin** wall length (`ring_tributary_lengths` over `_skin_wall_edges`), because equal weights step where the ring node count changes and a skin+web fit steps where a web enters (z 9.551). Do not switch production without that decision: skin+web arc weights move rated torque −0.56 %, thrust −1.10 % (`odd/tasks/l3-closure.md` "T19 RESULT"). |
| hot-loop boundary | inside a converged preCICE window the loop never re-enters Python: the KSP is factorized once and reused (`solve_with_cached_ksp`, `dynamic_newmark.rs`) because `K_eff` is constant for fixed Δt. Refactorization happens only when `K_G`/`K_SP` change. |

## Where things live

| need | path |
|---|---|
| YAML → solver dispatch | `src/aeroelast/solvers/fsi/runner.py` (keys on `SolverType`) |
| production rotor solver | `src/aeroelast/solvers/fsi/rotor.py` (`:259`) |
| inertial variant (WIP) | `src/aeroelast/solvers/fsi/rotor_inertial.py` |
| stress-stiffened base (`_solve_via_rust`) | `src/aeroelast/solvers/fsi/stress_stiffened_dynamic.py` |
| solver ABC and re-exports | `src/aeroelast/solvers/solver.py`, `solvers/__init__.py` (aliases live here) |
| config dataclasses, `SolverType` | `src/aeroelast/core/config.py` (loads preCICE XML via `auto_complete_from_precice()`) |
| assembler, DOF conventions, `K_G` helpers | `src/aeroelast/core/assembler.py` |
| stress / ply recovery, sectional post | `src/aeroelast/postprocess/` |
| Rust per-sub-iteration FSI loop | `crates/aeroelast-solvers/src/petsc/fsi/rotor_fsi.rs` |
| Rust Newmark stepper, cached KSP | `crates/aeroelast-solvers/src/petsc/elasticity/dynamic_newmark.rs` |
| PyO3 crate (maturin root) | `crates/aeroelast-py/Cargo.toml` |
| theory: FSI rotor formulation | `docs/formulations/teoria_formulacion_fsi_rotor.md` |
| theory: frames, inertial forces, solvers | `docs/formulations/solvers.md` |
| theory: shell elements, MITC4+/D | `docs/formulations/shell-elements.md`, `mitc4plusd-2025-extract.md` |
| merge state, anchors, open decisions | `docs/origin_main_integration_2026-09-30.md` |
| closures and re-run triggers | `docs/validation_closures.md` |
| consolidated rotor validation report | `docs/validation_corotational_rotor_solver.md` |
| validation matrix (`tools/validation_matrix.py check`) | `odd/tasks/validation-matrix-store.md` |
| feature/ODD documents | `odd/tasks/*.md` (up to 156 kB — read the section, not the file) |

`solver.py` defines the ABC; `StaticLinearSolver`, `StaticNonlinearSolver`, `DynamicNewmarkSolver`
(aliased `LinearDynamicSolver`), and `ModalSolver` build on it; `LinearDynamicFSISolver`
(`fsi/linear_dynamic.py`) is the preCICE base for the two rotor solvers.

### Rotor FSI hot loop

```text
FSIRunner.run() → rotor.solve()
  → _assemble_system_matrices()            # PETSc: K, M, K_G, K_SP
  → _solve_via_rust(..., step_callback=_step_cb)
    → _aeroelast.run_rotor_fsi_solver()    # Rust owns the loop from here
      ├─ per preCICE sub-iteration: read_data → transform forces →
      │  centrifugal/coriolis/euler → Newmark step → write_data
      └─ per converged window: calls back into Python `_step_cb` (rotor.py:2021)
           logging, metrics, stress recovery, checkpoints
           (it re-computes inertial forces for output — known wart)
```

## Validation anchors

Anchors are the physics contracts. They are not touched to make a run pass, and their accepted
deltas live in the documents listed here — do not duplicate numbers into this file.

| anchor | what it closes | where its deltas are recorded |
|---|---|---|
| S-0, S-1, S-3 | omega-zero consistency, sectional, Newmark transient | the `tests/test_iea15mw_s*.py` docstrings |
| S-2 | static prescribed (gravity and LC sets) vs beam references | `docs/origin_main_integration_2026-09-30.md`; official blade closes at +8.1 % |
| S-4 | rotating modal vs OpenFAST v5 MBC3 at 7.56 rpm | converged es 0.25 (0.125 within 0.35 %): 1st flap −1.4 %, 1st edge −5.6 % (rejected at 5 %), 2nd flap −1.7 %; one ElastoDyn arbiter, see `odd/tasks/validation-l3-b3-audit.md` "B3-2 RESULT" |
| S-5, S-6 | one-way 100 s rated run; one-way dynamic (S-6 NaN open) | `docs/validation_closures.md` |
| S-7 | torsion ratio | `docs/validation_closures.md` (superseded 2026-10-07: 0.9396 → 0.9336) |
| V-01/V-02/V-03/V-05 | rotor performance, natural frequencies (2F open), gravity, structural properties | `docs/validation_results_v01_v02_v04.md` |
| box EI, D-Tube, UL elastica | element-level benchmarks | test docstrings + the integration doc |

Minimum evidence by change type: docs/refactor → `check.sh quick`; element, DOF, convention or
BC → quick **plus** the matching reference test; solver formulation → the anchor number with its
reference, never "it runs"; anything under `crates/` → `maturin develop --release`, then a
full-suite measurement before a merge.

## Build, environment, dependencies

- Python 3.12 + PETSc/SLEPc (`petsc4py`, `slepc4py`), `mpi4py`, Gmsh, meshio are required;
  preCICE is optional (guarded import — without it the package imports and the FSI solvers are
  disabled); OpenFOAM only for coupled runs. Top-level imports tolerate a missing PETSc so
  `--preview` / `--validate` work in a light environment.
- Extras: `pip install -e .[dev]` (pytest), `.[mesh]` (Triangle), `.[bem]` (CCBlade, manual
  build — see `pyproject.toml`).
- HPC dependency installs use `Makefile.fedora`, `Makefile.sdumont`, `Makefile.wsl`; never run
  `make all` casually, they compile PETSc/preCICE/OpenFOAM from source for hours.
- Cluster build details (module load, `maturin` flags, stale flat `_aeroelast.so`) are in
  `.github/skills/build-aeroelast/SKILL.md`.
- **Temporary directory**: `$SCRATCH/tmp` is the only TMPDIR. The one inherited from a login shell is
  per-session and disappears mid-job (SLURM 11619021: 152 pytest setup errors). `scripts/check.sh` sets
  `TMPDIR=$SCRATCH/tmp/check-<mode>-<jobid>` and `--basetemp`; do the same in any sbatch you write.
- **SLURM requests**: ask for `--ntasks=N` and nothing else (no `--nodes`, `--ntasks-per-node`,
  `--cpus-per-task` or `--mem`); the scheduler finds the resources and the job starts sooner. A
  whole node (cpu=48, mem=750G) rarely starts. Under 20 min go to `sequana_cpu_dev`. Longer jobs go
  to `sequana_cpu` or `sequana_cpu_bigmem`, whichever has fewer of the user's running jobs
  (`squeue -u $USER -h -p <part> -t R | wc -l`): the cap is about 4 running jobs per partition
  (`AssocMaxJobsLimit`), so free nodes do not help. Prefer several small jobs; chain submissions
  when `AssocMaxSubmitJobLimit` blocks. Measured: prestress/buckle diagnostics 2-4 min, blade
  modes es 0.25 about 15-18 min, the S-4 test 24-32 min. Move a pending job with
  `scontrol update JobId=<id> Partition=<p>` (not into dev if `--time` exceeds 20).
- OpenFAST S-4/S-5 reference decks, the v4.2→v5 conversions and the ROSCO build are recorded in
  Engram (`config/openfast-5-0-0-corriendo-iea-15-mw-deck-v4-2-v5-0-convertido`); the `/tmp`
  paths in older notes do not survive a reboot, so rebuild rather than reuse them.

## Suite state

- The full suite takes ~25 min on a good node (a 2026-10-09 run reached 53 % in 40 min) and
  emits 190 k–270 k warnings; the failure set moves between runs on the same tree. Treat it as
  a measurement, not a smoke test. On a login node it can be killed part-way (two attempts died
  around 17 % on 2026-10-09), so submit it as a SLURM job when the result matters.
- `scripts/known-red-quick.txt` / `known-red-full.txt` hold the documented-red tests per mode,
  stamped with the revision they were derived at. Re-derive with
  `scripts/check.sh <mode> --record`; never hand-edit to make a run green. To re-measure only the
  tests a change touched, add `--only <file|node id>` (repeatable): it classifies and, with
  `--record`, rewrites only the ids that run reports, keeps every other entry and stamps a
  "# Partially re-derived" line (T19: 12 tests in 7 min instead of a 5 h suite). A renamed or
  deleted test still needs a full `--record`.
- Store rows are re-measured per group, never by the whole suite:
  `tools/validation_matrix.py regression --group G [--scope <node>]`; `--write` only when the
  residuals are `same` (a source-digest restamp), never over a moved one.
- The four documented-red tests: `test_corotational_is_frame_objective_tl_is_not` (deliberate —
  the MITC4 path of `assemble_kt_corotational` now uses upstream's total-Lagrangian tangent, so
  the asserted property no longer differs), the D-Tube and UL-elastica accuracy cases, and
  `test_iea15mw_s2[LC1_gravity-utd]` (the disowned UTD input).
- `tests/validation/benchmarks/test_ko2017_performance.py`: measured 2026-10-13 (HEAD 890d4e6,
  ~2 min) 29 passed, 2 failed — both `test_3_5_twisted_beam_tables_12_to_13` at t=0.0002667
  (MITC4 thin twisted beam, 8.5 % / 8.7 % vs a 1 % bound). The older "8 failures on coarse
  distributed meshes" figure no longer holds on this tree.
- Removed in the 2026-09-30 merge and therefore absent: 3D solid support and its tests
  (`test_vol_mesh.py`, `test_solid_elements.py`, `test_beam_4cases_parity.py`), plus
  `test_blade_mesh.py` and `test_rotor_inertial.py`. CalculiX helpers read
  `tests/support/ccx_io.py`.

## Adjacent workflows

- **SDD**: `.github/agents/`, `.github/skills/` and `openspec/` carry the Spec-Driven
  Development flow; Engram is the active artifact store. Prefer it for substantial changes.
- **OpenFOAM + preCICE cases** live in a `simulations/` workspace outside this tree
  (`precice-config.xml`, `solid/simulation.yaml`, `fluid/`, `runAll.srm`). Pitfalls:
  `.github/instructions/openfoam-fsi.instructions.md`; SLURM lifecycle:
  `.github/skills/run-fsi-simulation/SKILL.md`.
