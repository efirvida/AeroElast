# fem-shell — Workspace Instructions

Finite element library for shell and plane elements, with FSI coupling
via preCICE for rotating structures (wind turbine blades, propellers).
All simulations are configured via YAML and executed through the `fem-shell-fsi` (or `aeroelast`) CLI.

## Package Identity — CRITICAL

The repo is named `fem-shell` but the **installed Python package is `aeroelast`**.

- Source: `src/aeroelast/` — use this in imports and when grepping: `import aeroelast`
- **Never** use `fem_shell` in imports; it no longer exists
- CLI entry points: `fem-shell-fsi` is kept for backwards compatibility; `aeroelast` is the newer dispatcher
- `LinearDynamicFSIRotorSolver` was renamed to `LinearDynamicFSIRotorCorotationalSolver`; the old enum value `LINEAR_DYNAMIC_FSI_ROTOR` still works as an alias

## Architecture

### Python package (`src/aeroelast/`)

```
src/aeroelast/
  cli/           # YAML-driven entry points (fem-shell-fsi, aeroelast, fem-shell-bem-fsi)
  core/
    config.py    # FSISimulationConfig — 30+ dataclasses, preCICE XML parsing
    mesh/        # MeshModel, entities, generators (generators.py, gmsh_blade.py), I/O, quality checks
    material.py  # IsotropicMaterial, OrthotropicMaterial
    bc.py        # DirichletCondition, BodyForce
    laminate.py  # Classical Laminate Theory (CLT)
    assembler.py # PETSc sparse assembly from element K/M
  elements/      # MITC3/4 (shell), QUAD (plane)
  solvers/
    linear.py, modal.py              # Static + modal (PETSc/SLEPc)
    elasticity/                      # Static linear/nonlinear, dynamic Newmark
    fsi/
      linear_dynamic.py              # LinearDynamicFSISolver (preCICE base)
      rotor.py                       # LinearDynamicFSIRotorCorotationalSolver
      corotational.py                # OmegaProviders, InertialForcesCalculator, CoordinateTransforms
      runner.py                      # FSIRunner — YAML-to-simulation executor
      base.py                        # Adapter, ForceClipper, SolverState
    bem/                             # CCBlade-based BEM aero engine
  postprocess/   # StressRecovery, watchpoint plots
  constitutive/  # Composite failure criteria (Tsai-Wu, Hashin, Max Stress)
  models/        # Domain models (blade: windIO, NuMAD integration)
```

### Rust workspace (`crates/`)

The hot path of FSI rotor simulations runs in Rust. `_aeroelast` is the PyO3 extension module.

```
crates/
  aeroelast-core/      # Element kernels (MITC3/4, QUAD, corotational utils)
  aeroelast-mesh/      # Mesh data structures
  aeroelast-solvers/   # PETSc assembly + Newmark stepper + FSI rotor loop
    src/petsc/fsi/rotor_fsi.rs            # per-sub-iteration FSI loop
    src/petsc/elasticity/dynamic_newmark.rs  # KSP with cached factorization
  aeroelast-py/        # PyO3 bindings → builds _aeroelast.so
```

**Key**: inside a converged window the loop never re-enters Python. `_solve_via_rust()` in `rotor.py` calls `_aeroelast.run_rotor_fsi_solver()`, which owns the sub-iteration loop. Python `_step_cb` is invoked only at converged window boundaries.

### Solver Hierarchy

```
Solver (ABC)
├── LinearStaticSolver
├── LinearDynamicSolver (Newmark-β trapezoidal)
├── ModalSolver (SLEPc)
└── LinearDynamicFSISolver (preCICE)
    ├── LinearDynamicFSIRotorCorotationalSolver  # production rotor solver (the only rotor solver; the inertial-frame one was removed in a773b49d)
    └── StressStiffenedFSISolver                 # non-rotor, K_G updated per step (fsi/stress_stiffened_dynamic.py)
```

The corotational solver is production. See [docs/records/formulations/teoria_formulacion_fsi_rotor.md](../docs/records/formulations/teoria_formulacion_fsi_rotor.md) for the theoretical derivation.

### Data Flow

```
YAML config → FSISimulationConfig.from_yaml()
            → FSIRunner._setup_mesh()         # load/generate + renumber + node sets
            → FSIRunner._create_material()
            → FSIRunner._build_model_config()  # dict for solver constructor
            → FSIRunner._create_solver()       # dispatches by SolverType
            → FSIRunner._apply_boundary_conditions()
            → solver.solve()                   # PETSc KSP + preCICE coupling loop
            → FSIRunner._run_postprocessing()  # watchpoint plots
```

Assembly pipeline: `MeshModel` → generators (Gmsh) → `MeshAssembler`
→ PETSc sparse matrices → solver → checkpoint (VTU/PVD via meshio).

## CLI: `fem-shell-fsi`

Registered via `pyproject.toml` as `aeroelast-fsi = "aeroelast.cli.run_fsi:main"`; `fem-shell-fsi` is the deprecated alias of the same entry point.

```sh
fem-shell-fsi --template > simulation.yaml  # generate template
fem-shell-fsi simulation.yaml --validate    # check config
fem-shell-fsi simulation.yaml --preview     # print parsed config tree
fem-shell-fsi simulation.yaml               # run simulation
fem-shell-fsi simulation.yaml --view        # interactive mesh viewer
fem-shell-fsi --list-generators             # available mesh generators
fem-shell-fsi --template -g BoxSurfaceMesh  # template with generator example
```

Full reference: [docs/records/cli-reference.md](../docs/records/cli-reference.md)

## Build and Test

```sh
# Every command that imports the package needs the GCC 14 environment (else: CXXABI_1.3.15 not found)
scripts/aeroenv.sh python -c "import aeroelast"

# Editable install (build backend is maturin; there is no setup.py). It does not replace a
# rebuild of the Rust extension: after any crates/ change run
pip install -e .[dev]                                  # adds pytest stack
(cd crates/aeroelast-py && maturin develop --release)

scripts/check.sh quick     # smoke gate, 75-98 s on the login node: run it in the background
scripts/check.sh full      # the documented suite (~25+ min), log kept under logs/check/
scripts/aeroenv.sh python -m pytest tests/ -m "not slow and not benchmark"   # skip slow / benchmark tests

ruff check                 # lint (line-length=100)
```

Known failures (NOT regressions) are the registry `scripts/known-red-full.txt` (24 entries today;
`known-red-quick.txt` is empty); `check.sh` prints them as `KNOWN-RED`. Never hand-edit the registry:
re-derive it with `--record`. Details: `AGENTS.md` §Suite state.

For HPC system-level installs (PETSc, SLEPc, preCICE, OpenFOAM) use `Makefile.fedora`, `Makefile.sdumont`, or `Makefile.wsl`. **Never run `make all` casually** — compiles from source, takes hours.

## Conventions

### DOF Ordering
- Shell (MITC3/4): 6 DOFs/node `[u, v, w, θx, θy, θz]`
- Plane (QUAD): 2 DOFs/node `[u, v]`
- Mixed meshes use the **max stride** (6) to avoid DOF aliasing

### Voigt Notation
- Shell: `[σ_xx, σ_yy, τ_xy]` — 3 components (plane stress)

### Element Families (`ElementFamily` enum)
| Family | DOFs/node | Elements | Mesh type |
|--------|-----------|----------|-----------|
| `PLANE` | 2 | QUAD4/8 | 2D |
| `SHELL` | 6 | MITC3, MITC4, MITC3Composite, MITC4Composite | 3D surface |

### Naming
- Element kernels live in Rust (`crates/aeroelast-core/src/elements/`, lowercase files: `mitc3.rs`, `mitc4.rs`, `quad.rs`); `aeroelast.elements` re-exports only `ElementFamily`
- Core/solver files: lowercase snake_case
- `@cached_property` for expensive element computations (K, M)
- `@dataclass` for data-oriented types (materials, plies, configs)

### Shell Stress Recovery
`element.Cm()` returns the *integrated* membrane stiffness D = C·h (N/m).
To get actual stress (Pa), divide by thickness: `C_mat = element.Cm() / h`.

### Configuration System
- `FSISimulationConfig` is the top-level YAML config dataclass
- `FSISimulationConfig.from_yaml(path)` loads and validates
- `config.auto_complete_from_precice()` reads `total_time`, `time_step`,
  and watchpoint files from the preCICE XML config
- `RotorConfig.to_dict()` serializes to the dict format `LinearDynamicFSIRotorSolver` expects
- `moment_of_inertia: "auto"` triggers automatic I computation from mesh

### Omega Modes (Rotor Solver)
| `moment_of_inertia` | `omega_ramp_time` | Provider |
|----------------------|-------------------|----------|
| `null` | `0` | ConstantOmega |
| `null` | `> 0` | RampedOmega |
| `"auto"` / float | `0` | ComputedOmega |
| `"auto"` / float | `> 0` | RampedComputedOmega |

When `send_omega_to_precice: true`, the solver writes `AngularVelocity` on
`GlobalSolidMesh` (single vertex at rotation center) — handled internally,
not configured in `coupling.write_data`.

## Mesh Generators

| Generator | Description | Default Node Sets |
|-----------|-------------|-------------------|
| `SquareShapeMesh` | 2D rectangular | left, right, top, bottom, corners |
| `BoxSurfaceMesh` | 3D shell box | left, right, top, bottom, front, back |
| `MultiFlapMesh` | Flaps on base strip | bottom, flaps_left, flaps_right, flaps_top |
| `RotorMesh` | Turbine from blade YAML | RootNodes_blade_N, allOuterShellNods_blade_N |
| `BladeMesh` | Single blade from YAML | root, tip, surface |
| `CylindricalSurfaceMesh` | Cylindrical shell | — |
| `HyperbolicParaboloidMesh` | Saddle surface | — |
| `RaaschHookMesh` | Curved hook benchmark | — |
| `SphericalSurfaceMesh` | Spherical shell | — |

## External Dependencies

| Package | Purpose | Required? |
|---------|---------|-----------|
| PETSc (`petsc4py`) | Sparse assembly, KSP solvers | Yes |
| SLEPc (`slepc4py`) | Eigenvalue problems (modal) | For modal analysis |
| preCICE (`precice`) | FSI coupling | Optional (guarded import) |
| MPI (`mpi4py`) | Parallel computing | Yes |
| Gmsh (`gmsh`) | Mesh generation | Yes |
| meshio | VTU/PVD checkpoint export | Yes |

## Simulations Workspace

The `simulations/` workspace (outside this tree: `/scratch/leahk/eduardo.donestevez/simulations`) contains OpenFOAM + preCICE FSI cases. Each case has:
- `precice-config.xml` — coupling scheme, data mappings, convergence
- `solid/solid.py` — legacy Python script (being replaced by `simulation.yaml`)
- `solid/simulation.yaml` — YAML config for `fem-shell-fsi` (new approach)
- `fluid/` — OpenFOAM case (system/, constant/, 0/)
- `runAll.srm` — SLURM submission script

### YAML-Driven Examples
| Case | Omega Mode | Key Feature |
|------|------------|-------------|
| `LinearDynamicFSIRotorSolver/` | Fixed (158 rad/s) | Basic rotor FSI, `start_from: latestTime` |
| `overset-fsi-dyn/` | Dynamic (computed) | `moment_of_inertia: "auto"`, `send_omega_to_precice: true` |
| `overset-fsi-fixed/` | Fixed (158 rad/s) | Overset mesh, `send_omega_to_precice: false` |

### Related Customizations
- [instructions/openfoam-fsi.instructions.md](instructions/openfoam-fsi.instructions.md) — OpenFOAM coupling pitfalls (applies to `simulations/**`)
- [skills/run-fsi-simulation/SKILL.md](skills/run-fsi-simulation/SKILL.md) — SLURM job lifecycle (submit, diagnose, restart, clean)
- [agents/fem-reviewer.agent.md](agents/fem-reviewer.agent.md) — FEA numerical correctness reviewer

## Development Workflow

### SDD (Spec-Driven Development)
This project uses SDD for substantial changes. The `.github/agents/`, `.github/skills/`, and `openspec/` directories are all SDD artifacts. Use `/sdd-new <change>` for any non-trivial feature or refactor. Engram is the active artifact store.

### Documentation Index
Key docs under `docs/` for context before touching solvers:
- [teoria_formulacion_fsi_rotor.md](../docs/records/formulations/teoria_formulacion_fsi_rotor.md) — full theoretical derivation of the corotational FSI rotor
- [shell-elements.md](../docs/formulations/shell-elements.md) — shell element formulations (MITC4+/D)
- [validation_closures.md](../docs/records/validation_closures.md) — validation closures and re-run triggers
