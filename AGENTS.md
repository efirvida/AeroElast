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
  scripts/check.sh quick      # smoke gate, 75-98 s on the login node (not ~13 s); exit 1 only for failures outside known-red
  scripts/check.sh full       # the real suite (~25+ min); log kept under logs/check/
  scripts/check.sh full --only <file|node id> [--only ...] [--record]   # a few tests vs the registry
  ```

- `check.sh quick` is a **smoke gate**: it never says anything about physics. Escalate by what
  changed (table in §Validation anchors). Measured 2026-12-17/18 on the login node: 75-98 s per run
  (75 passed, 1 xfailed; one run took 140 s; `logs/check/quick-*.log`), so it does not fit a 30 s
  synchronous call: run it in the background and read the summary line, or `scripts/check_sbatch.sh quick`.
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
- **Price the verification before running it.** `scripts/check.sh quick` is 75-98 s on the login node; the full suite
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
   A documented-red test (`scripts/known-red-full.txt`) is a finding, not a bug to patch away.
3. **Convergence, not single values.** Prefer a mesh-refinement trend or a global scalar such as
   the work done by the load (`W = ½ Σ f·u`) over one node's displacement, which moves with node
   count (`docs/records/origin_main_integration_2026-09-30.md` §B).
4. **Suspect units, signs, and frames before suspecting the physics.** Nearly every "wrong"
   result in this repo turned out to be one of the three; the `tools/diagnose_*` scripts exist
   for exactly those hunts.
5. **State the baseline.** A before/after claim needs the revision, the environment, and the
   same command on both sides. Read `docs/records/origin_main_integration_2026-09-30.md` before
   measuring: it holds the suite before/after counts and the anchors that moved.
6. **Rebuild before believing a Rust-side number**: `cd crates/aeroelast-py && maturin develop
   --release`. `pip install -e .` does not recompile Rust, and a stale `.so` silently answers.
7. **Watch the degenerate inputs.** The official windIO v2 yaml
   `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml` is the only blade input; windIO 1.x
   yamls and the UTD xlsx blade are rejected/deleted. The UTD blade had a 30–75 % thinner TE
   reinforcement outboard (≈30 % less edgewise stiffness; +40–55 % static tip deflection); that
   comparison survives only as history in `docs/records/blade_input_divergence_utd_vs_official.md`.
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
     `docs/records/blade_mesh_size_rule.md` (element-size meshes; 0.5 m rejected: flap tip 4.6 % from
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
| section rotation (twist) | `bem.twist_estimator`, key absent = **`flat_cut`** (production since 2026-12-26: user decision L281, T127, commit b1778715): the section rotation read on the skin cut at the strip centre; a strip with no cut at its centre reads the ring, listed, with a WARNING (strip 0 on the N20 / N30 blade meshes; every strip of the 11-strip synthetic test meshes). `ring` (`section_contour.ring_section_rotation`, skin-length weights, S46) and `box_skin` (T61) are opt-in reads. Outboard of 0.7 R every all-skin read (`flat_cut`, `ring`) contains a linear-theory trailing-panel deflection (L309); `box_skin` does not, but it falls back to the ring where there are no webs (tip strips, z > 112.2 m). The participant reports what it really reads: `twist_estimator_effective` / `twist_estimator_reason`, written to `bem_twist_estimator.json`. A key-less coupling mesh without skin elements reads the ring by a named fallback; explicit `flat_cut` there raises. Traps: a key-less case or tool written before T127 now reads the flat cut (list: `logs/l5_twoway/t127/RESULT.md` section 6); a participant whose `deformed_twist` is switched on after construction (`case3_helpers`, `tools/l7a_common.py`) reads the ring. A test or case that needs the old read asks for `twist_estimator: ring` explicitly. Say which estimator a twist, thrust or torque was read with. |
| strip integration length | the force projector integrates CCBlade's `Np`/`Tp`/`Mp` over CCBlade's own path weights, `ccblade_strip_lengths` (`solvers/bem/force_projection.py`; trapezoid on `[Rhub, r..., Rtip]`, end stations carry half weight), not the radial width `dr`; the section outputs report it as `L_applied[m]`. Pointer: `odd/tasks/l5-two-way.md` L172-L175. |
| torque / thrust definitions | CCBlade's integral and the nodal resultant at X+U are different numbers: the offset traces to the second-order span shortening the BEM radius carries and a linear shell's node positions do not (L176). L5 judges D1-D3 in the nodal definition (user decision L169, L176); CCBlade's integral is the diagnostic. Say which one a torque, thrust or delta is. |
| axial tip displacement | the linear shell's is outward (first-order coupling of the pre-bent axis with the flap deflection); OpenFAST / BeamDyn nonlinear is inward (second-order shortening). Not a defect (L180). |
| CCBlade root-search failures | observed and recorded: `bem_fsi_results/bem_root_failures.csv`, and a health criterion of `tools/l5tw_t61_health.py`. Header only = "recorded, none"; no file, or the status `not observable`, = unknown, never zero (L179). |
| hot-loop boundary | inside a converged preCICE window the loop never re-enters Python: the KSP is factorized once and reused (`solve_with_cached_ksp`, `dynamic_newmark.rs`) because `K_eff` is constant for fixed Δt. Refactorization happens only when `K_G`/`K_SP` change. |

## Where things live

| need | path |
|---|---|
| YAML → solver dispatch | `src/aeroelast/solvers/fsi/runner.py` (keys on `SolverType`) |
| production rotor solver | `src/aeroelast/solvers/fsi/rotor.py` (`:266`; the inertial-frame solver was removed in a773b49d) |
| stress-stiffened (non-rotor) FSI solver | `src/aeroelast/solvers/fsi/stress_stiffened_dynamic.py` (`StressStiffenedFSISolver`, own `_solve_via_rust`) |
| solver ABC and re-exports | `src/aeroelast/solvers/solver.py`, `solvers/__init__.py` (aliases live here) |
| config dataclasses, `SolverType` | `src/aeroelast/core/config.py` (loads preCICE XML via `auto_complete_from_precice()`) |
| assembler, DOF conventions, `K_G` helpers | `src/aeroelast/core/assembler.py` |
| stress / ply recovery, sectional post | `src/aeroelast/postprocess/` |
| Rust per-sub-iteration FSI loop | `crates/aeroelast-solvers/src/petsc/fsi/rotor_fsi.rs` |
| Rust Newmark stepper, cached KSP | `crates/aeroelast-solvers/src/petsc/elasticity/dynamic_newmark.rs` |
| PyO3 crate (maturin root) | `crates/aeroelast-py/Cargo.toml` |
| theory: FSI rotor formulation | `docs/records/formulations/teoria_formulacion_fsi_rotor.md` |
| theory: frames, inertial forces, solvers | `docs/formulations/solvers.md` |
| theory: shell elements, MITC4+/D | `docs/formulations/shell-elements.md`, `mitc4plusd-2025-extract.md` |
| merge state, anchors, open decisions | `docs/records/origin_main_integration_2026-09-30.md` |
| closures and re-run triggers | `docs/records/validation_closures.md` |
| consolidated rotor validation report | `docs/records/validation_corotational_rotor_solver.md` |
| L5 two-way validation record (results, limits, how to reproduce) | `docs/records/validation_l5_two_way.md` |
| validation matrix (`tools/validation_matrix.py check`) | `odd/tasks/validation-matrix-store.md` |
| feature/ODD documents | `odd/tasks/*.md` (up to 747 kB: `l5-two-way.md`; read the section, not the file; that one from the top to `## Log` plus the entries named) |

`solver.py` defines the ABC; `StaticLinearSolver`, `StaticNonlinearSolver`, `DynamicNewmarkSolver`
(aliased `LinearDynamicSolver`), and `ModalSolver` build on it; `LinearDynamicFSISolver`
(`fsi/linear_dynamic.py`) is the preCICE base for the corotational rotor solver and `StressStiffenedFSISolver`.

### Rotor FSI hot loop

```text
FSIRunner.run() → rotor.solve()
  → _assemble_system_matrices()            # PETSc: K, M, K_G, K_SP
  → _solve_via_rust(..., step_callback=_step_cb)
    → _aeroelast.run_rotor_fsi_solver()    # Rust owns the loop from here
      ├─ per preCICE sub-iteration: read_data → transform forces →
      │  centrifugal/coriolis/euler → Newmark step → write_data
      └─ per converged window: calls back into Python `_step_cb` (rotor.py:2070)
           logging, metrics, stress recovery, checkpoints
           (it re-computes inertial forces for output — known wart)
```

## Validation anchors

Anchors are the physics contracts. They are not touched to make a run pass, and their accepted
deltas live in the documents listed here — do not duplicate numbers into this file.

| anchor | what it closes | where its deltas are recorded |
|---|---|---|
| S-0, S-1, S-3 | omega-zero consistency, sectional, Newmark transient | the docstrings of `tests/test_iea15mw_s*.py` and `tests/validation/blade/v2/test_v2_iea15mw_s*.py` |
| S-2 | static prescribed (gravity and LC sets) vs beam references | `docs/records/origin_main_integration_2026-09-30.md`; official blade closes at +8.1 % |
| S-4 | rotating modal vs OpenFAST v5 MBC3 at 7.56 rpm | converged es 0.25 (0.125 within 0.35 %): 1st flap −1.4 %, 1st edge −5.6 % (rejected at 5 %), 2nd flap −1.7 %; one ElastoDyn arbiter, see `odd/tasks/validation-l3-b3-audit.md` "B3-2 RESULT" |
| S-5, S-6 | one-way 100 s rated run; one-way dynamic (S-6 NaN open) | `docs/records/validation_closures.md` |
| S-7 | torsion ratio | `docs/records/validation_closures.md` (superseded 2026-10-07: 0.9396 → 0.9336) |
| V-01/V-02/V-03/V-05 | rotor performance, natural frequencies (2F open), gravity, structural properties | `docs/records/validation_results_v01_v02_v04.md` |
| box EI, D-Tube, UL elastica | element-level benchmarks | test docstrings + the integration doc |

Minimum evidence by change type: docs/refactor → `check.sh quick`; element, DOF, convention or
BC → quick **plus** the matching reference test; solver formulation → the anchor number with its
reference, never "it runs"; anything under `crates/` → `maturin develop --release`, then a
full-suite measurement before a merge.

## L5 two-way state (CLOSED 2026-12-27; pointers; the numbers live in `docs/records/validation_l5_two_way.md` and `odd/tasks/l5-two-way.md`)

- **Closed by the user's decision** (entry L317 of `odd/tasks/l5-two-way.md`; record for a reader and for reproduction:
  `docs/records/validation_l5_two_way.md`). Resume from L317, then L320 - L322. Read the odd document from the top to `## Log` plus the
  entries named, never whole.
- Production, unchanged by the closure: twist read `flat_cut`, dead load. Closing table T128 (`logs/l5_twoway/t128/`, corrected
  mesher f7f18809, N20 / N30, against OpenFAST BeamDyn style 0R): P1 - P3, R1 - R3, F1, E1 PASS; D1 / D2 nodal resolved-, D3 nodal
  resolved+; W1, W2 diag RED-; W3 not classed. Zhou rows: T131. Sensitivities, not production: follower load (T129), `box_skin`
  fed to the BEM (T135).
- **The closing table is accepted WITH a declared compensation; never quote D3 or F1 without it.** Two limits of the linear shell
  act with opposite sign: no geometric nonlinearity of the section twist, and, outboard of 0.7 R, a trailing-panel deflection
  computed in linear theory outside its validity that the production read contains (about 1 deg of twist at 0.9 - 0.95 R, about
  2 pp of D3). With the box read instead D3 is 3.4 - 3.6 pp from OpenFAST and F1 leaves the 5 % band. One limit of the beam
  reference is declared too (a prismatic 6x6 has no taper-induced bend-twist term). No implementation or comparison defect was
  found (L306, L317).
- Production runs and code: `$SCRATCH/l5_twoway/t126/cut_n20-11800099`, `cut_n30-11800097`; frozen code `src/` = commit 137b3dff
  with the extension md5 8d1ae33a..., which is in NO commit: copies in `$SCRATCH/tmp/l5_t126/snap` and
  `/prj/leahk/eduardo.donestevez/aeroelast_frozen/`. Every coupled run of T126 - T135 used that code, not HEAD.
- Open after the closure, none of it an agent's to decide: the geometrically nonlinear static of the shell on the real blade; a
  twist read for the span where the skin is outside linear validity (`box_skin` as implemented steps at the tip: the webs end at
  z 112.2 m and the tip strips fall back to the ring); for L3 the taper bend-twist term against a tapered beam reference and the
  root to 0.3 R; the causes of the Zhou gaps (Z5, Z6, Z8); the provenance of the OpenFAST reference is settled
  (section 4.10 of the validation record; the margin of F1 depends on which of the two SONATA builds is the reference, L328).
- Traps found at the closure: `logs/` is git-ignored, so evidence must be added with `git add -f` (the closing table itself was
  on disk only until 2026-12-27); a case key no code reads is ignored, with a WARNING since T139 (`tests/exp_feedback_off/*` are
  feedback-ON cases; `include_pitching_moment` is read by no code); cases, templates and stored-run tools written before T127 are
  pinned to `twist_estimator: ring` (T136, helper `tools/l5tw_t136_pin.py`); five tool tests SKIP silently when their scratch
  path is absent; the runs start impulsively (`omega_ramp_time: 0`, `force_ramp_time: 0`) and every non-converged window is at
  t < 0.65 s (a health gate allows one; `box_n30` had two and was read only as a labelled diagnostic).
- Scratch after the clean-up of 2026-12-27 (lists in `logs/l5_twoway/cleanup_2026-12-27/`): the runs of the closure, the 0R
  reference decks (`l5_twoway/t92/runs`, `t3/common` through a symlink, `t5d/of_flex`, `t44/ref_*`) and tier S2 (runs a
  committed tool or test opens by path) are kept; `fields.vtu` of the coupled runs before T126 were already gone except t64,
  t69, t68, t107, t118.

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
- **Scratch quota**: the group `leahk` has a 2 TB hard limit on `/scratch` shared by four users; when it is reached every write fails with
  `Errno 122 Disk quota exceeded` (2026-12-26: empty result files, a session cut). Check `lfs quota -h -g leahk /scratch` before a campaign;
  deleting is the user's decision. Restart checkpoints (`*.chkp`), CalculiX `*.frd` and pytest basetemps are the first candidates.
- **Temporary directory**: `$SCRATCH/tmp` is the only TMPDIR. The one inherited from a login shell is
  per-session and disappears mid-job (SLURM 11619021: 152 pytest setup errors). `scripts/check.sh` sets
  `TMPDIR=$SCRATCH/tmp/check-<mode>-<jobid>` and `--basetemp`; do the same in any sbatch you write.
  Helper scratch under node-local `/tmp` is invisible to the compute nodes: use `$SCRATCH/tmp`.
- **SLURM requests**: ask for `--ntasks=N` and nothing else (no `--nodes`, `--ntasks-per-node`,
  `--cpus-per-task` or `--mem`); the scheduler finds the resources and the job starts sooner. A
  whole node (cpu=48, mem=750G) rarely starts. Under 20 min go to `sequana_cpu_dev`. Longer jobs go
  to `sequana_cpu` or `sequana_cpu_bigmem`, whichever has fewer of the user's running jobs
  (`squeue -u $USER -h -p <part> -t R | wc -l`): the cap is about 4 running jobs per partition
  (`AssocMaxJobsLimit`), so free nodes do not help. Prefer several small jobs; chain submissions
  when `AssocMaxSubmitJobLimit` blocks. Measured: prestress/buckle diagnostics 2-4 min, blade
  modes es 0.25 about 15-18 min, the S-4 test 24-32 min. Move a pending job with
  `scontrol update JobId=<id> Partition=<p>` (not into dev if `--time` exceeds 20).
  Coupled 60 s runs: N20 4:22-5:29 h (jobs 11786724, 11790528, T68's three runs 4:43-5:02), N30 7:56 h
  on the old projector (T28), 8-10 h expected; the script is not restart-safe (a requeue starts at t = 0).
  Exceptions and traps measured: an allocation split across nodes can be OOM-killed, so a coupled
  N20/N30 run takes `--nodes=1 --ntasks=8` (the one documented exception to `--ntasks` only, L145);
  never edit a job script while its job is pending or running (bash reads it by offset: job 11789095
  failed 2:0 after the simulation completed, L166); `AssocMaxSubmitJobLimit` refuses a submission:
  resubmit one job at a time when a slot frees.
- **cargo** is on the login node only (`/prj/leahk/eduardo.donestevez/.cargo/bin`); compute nodes have
  none (P0 jobs 11791960/11791963/11791972). Building `aeroelast-mesh` (HDF5) needs a scratch directory of
  symlinks to `libhdf5.so*` on `LD_LIBRARY_PATH`; putting the venv `lib/` first breaks cargo-clippy itself
  (`odd/tasks/python-rust-boundary-refactor.md`, P0 follow-up).
- **Sibling worktrees**: `aeroelast` is an editable install of the main checkout, and
  `PYTHONPATH=<worktree>/src` is shadowed by the tracked `src/_aeroelast/__init__.py`. To import a
  worktree's package use `VENV_DIR=/scratch/leahk/eduardo.donestevez/venv` and a `PYTHONPATH` directory
  holding a symlink `aeroelast -> <worktree>/src/aeroelast` (e.g. `$SCRATCH/tmp/refactor_p0/pp`); print
  `aeroelast.__file__` to prove it.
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
- Registries today (re-read them; do not trust this line): `scripts/known-red-quick.txt` holds no
  entry. `scripts/known-red-full.txt` holds 30 entries in 14 files (2 of `tools/tests/test_validation_matrix.py`, job 11801813; the 4 `test_fsi_output_switch` reds were added on 2026-12-26, job 11800872; the 24 before them: v2 blade S-1 sectional (4), V-02
  natural frequencies (3), S-7 torsion (1), S-2 LC4 (1), BeamDyn p20 modal (3), rated twist (3), blade
  twist mechanism (2), BEM load-frame guards (3), wall-flow fallback (1), deformed-geometry twist (1),
  gmsh adapter dispatch (1), BeamDyn static reference build (1)). `check.sh full` runs `tests/` and, since 2026-12-27 (T143), `tools/tests/` (35 min more on a compute node); the 2 reds of `tools/tests/test_validation_matrix.py` say the validation store is stale (T144). Recorded 2026-12-07 at 7200164d and
  partially re-derived since; the last partial stamp (2026-12-17, 66ab20bc+dirty) removed the tube
  projection and `test_rated_twist_under_production_loads` ids. The BEM suite
  `tests/validation/bem tests/bem` closes at 4 known-red failures: 3 in
  `test_force_projection_load_frame.py`, 1 in `test_wall_flow_activation.py` (job 11791407, L181).
- The older "four documented-red tests" no longer describe the tree:
  `test_corotational_is_frame_objective_tl_is_not` was replaced by
  `test_tangent_is_frame_objective_under_rigid_rotation`; `test_iea15mw_s2[LC1_gravity-utd]` no longer
  exists (S-2 lives in `tests/validation/blade/v2/test_v2_iea15mw_s2_static_prescribed.py`); the D-Tube
  and UL-elastica accuracy cases are in neither registry (their current state was not re-measured).
- `tests/validation/benchmarks/test_ko2017_performance.py`: measured 2026-10-13 (HEAD 890d4e6,
  ~2 min) 29 passed, 2 failed — both `test_3_5_twisted_beam_tables_12_to_13` at t=0.0002667
  (MITC4 thin twisted beam, 8.5 % / 8.7 % vs a 1 % bound). The older "8 failures on coarse
  distributed meshes" figure no longer holds on this tree.
- Removed in the 2026-09-30 merge and therefore absent: 3D solid support and its tests
  (`test_vol_mesh.py`, `test_solid_elements.py`, `test_beam_4cases_parity.py`), plus
  `tests/test_blade_mesh.py` and `tests/test_rotor_inertial.py` (the module of that name under
  `tests/validation/rotor/` exists: it tests the corotational solver's calculators and Omega providers).
  CalculiX helpers read `tests/support/ccx_io.py`.

## Adjacent workflows

- **SDD**: `.github/agents/`, `.github/skills/` and `openspec/` carry the Spec-Driven
  Development flow; Engram is the active artifact store. Prefer it for substantial changes.
- **Review**: receipt-driven development is OFF for this clone (user decision 2026-12-18). The reviewer
  context budget does not take ranges beyond roughly one work unit: review per commit, not per range.
- **Python/Rust boundary refactor**: plan `odd/tasks/python-rust-boundary-refactor.md`, executed on branch
  `refactor/boundary-p2` in the worktree `/scratch/leahk/eduardo.donestevez/fem-shell-refactor` (P0 guard
  rails and the Python-only part of P2; 14 commits ahead of main, not merged, not pushed). The VLM/SHARPy
  backends, the article draft and the SHARPy results are deleted THERE only; on this branch they are
  still present. Anything under `crates/` waits for a window where no job loads the installed extension.
- **OpenFOAM + preCICE cases** live in a `simulations/` workspace outside this tree
  (`precice-config.xml`, `solid/simulation.yaml`, `fluid/`, `runAll.srm`). Pitfalls:
  `.github/instructions/openfoam-fsi.instructions.md`; SLURM lifecycle:
  `.github/skills/run-fsi-simulation/SKILL.md`.
