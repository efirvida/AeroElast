# Developer guide

AeroElast is a Python package on top of a Rust core. Python reads the case, builds the mesh and writes the reports; Rust computes the
elements, assembles the matrices, calls PETSc and SLEPc, and runs the time loop of the coupled structure. This page shows where things are and
what happens during a coupled time step.

| Page | Read it when you |
|---|---|
| [Building](building.md) | touch anything under `crates/` |
| [Conventions](conventions.md) | touch stiffness, stress, degrees of freedom or frames |
| [Extending](extending.md) | add a material, an element, a solver or an aerodynamic model |
| [Testing](testing.md) | want to know whether you broke something |
| [Adding a validation](adding-validation.md) | want to show that a result is right |

## The Python package

Everything is in [`src/aeroelast/`](../../src/aeroelast).

| Directory | Content | Start reading at |
|---|---|---|
| `cli/` | the commands | [`aeroelast.py`](../../src/aeroelast/cli/aeroelast.py), [`run_bem_fsi.py`](../../src/aeroelast/cli/run_bem_fsi.py) |
| `core/` | input files, meshes, materials, supports, assembly | [`config.py`](../../src/aeroelast/core/config.py): the data classes behind the YAML file; [`assembler.py`](../../src/aeroelast/core/assembler.py): the door to the Rust assembler |
| `core/mesh/` | mesh model and generators | [`gmsh_blade.py`](../../src/aeroelast/core/mesh/gmsh_blade.py): the blade mesh |
| `models/blade/` | reads a windIO blade: geometry, laminates, polars | [`model.py`](../../src/aeroelast/models/blade/model.py), [`aerodynamics.py`](../../src/aeroelast/models/blade/aerodynamics.py) |
| `solvers/` | solver base class, modal solver, checkpoints | [`solver.py`](../../src/aeroelast/solvers/solver.py) |
| `solvers/elasticity/` | static, nonlinear static and transient solvers | |
| `solvers/fsi/` | coupled solvers, and the runner that turns a case file into a solver | [`runner.py`](../../src/aeroelast/solvers/fsi/runner.py), [`rotor.py`](../../src/aeroelast/solvers/fsi/rotor.py) |
| `solvers/bem/` | rotor aerodynamics: BEM, loads to nodes, section rotation, coupling | [`fsi_participant.py`](../../src/aeroelast/solvers/bem/fsi_participant.py) |
| `solvers/aero/` | experimental aerodynamic participant with other models | |
| `postprocess/` | stress and strain recovery, section forces | [`stress_recovery.py`](../../src/aeroelast/postprocess/stress_recovery.py) |
| `constitutive/` | failure criteria | |
| `fsi_monitor/` | the terminal monitor | |

## The Rust crates

They are in [`crates/`](../../crates) and depend on each other from top to bottom.

| Crate | Content | Needs |
|---|---|---|
| `aeroelast-core` | element kernels, laminates, failure criteria, assembly into triplets | nothing outside Rust |
| `aeroelast-mesh` | nodes, elements and sets; HDF5 files | HDF5 |
| `aeroelast-solvers` | PETSc and SLEPc solvers; the coupled time loops | PETSc, SLEPc, preCICE |
| `aeroelast-py` | the Python module `_aeroelast` | all of the above |

`aeroelast-core` builds and tests in seconds without any library. Work there whenever the question is about an element or a laminate.

## From the file to the result

`aeroelast case.yaml` creates an `FSIRunner`, whatever the analysis, and calls `run()`. It goes through six steps, which it also prints:

1. **Mesh**: load or generate, cone, renumber, add node sets (`_setup_mesh`).
2. **Material**: from the file, or the laminates of the blade (`_create_material`).
3. **Model**: the dictionary that solvers understand (`_build_model_config`).
4. **Solver**: chosen by `solver.type` (`_create_solver`).
5. **Supports and loads** (`_apply_boundary_conditions`).
6. **Solution**, then printing and files.

The aerodynamics have their own command, because they run as a separate process.

## A coupled time step

```mermaid
sequenceDiagram
    participant PY as rotor.py (Python)
    participant RS as rotor_fsi.rs (Rust)
    participant PC as preCICE
    participant BEM as fsi_participant.py (Python)
    PY->>RS: matrices, state, settings (once)
    loop every time step
        loop until displacement and force have converged
            par
                PC->>RS: nodal forces, fixed axes
                RS->>RS: rotate, add inertia and weight, solve one linear system
                RS->>PC: displacement, velocity, rotor speed and angle
            and
                PC->>BEM: displacement, velocity, rotor speed and angle
                BEM->>BEM: section twist and position, BEM, loads to nodes
                BEM->>PC: nodal forces, fixed axes
            end
        end
        RS->>RS: update rotor speed, rebuild matrices if it changed
        RS->>PY: converged state (_step_cb)
        PY->>PY: reports, stresses, checkpoint
    end
```

Three consequences for a developer:

- **On the structure side, no Python runs inside the iterations.** Rust calls Python once per *converged* step. A new load or a new term of the
  equation of motion therefore belongs in Rust: [`rotor_fsi.rs`](../../crates/aeroelast-solvers/src/petsc/fsi/rotor_fsi.rs)
  for the loop, [`rotor_physics.rs`](../../crates/aeroelast-solvers/src/petsc/fsi/rotor_physics.rs) for the term.
- **The matrix is factorised once and reused** while the rotor speed and the time step stay the same. Anything that changes the matrix
  in every step makes the run many times slower.
- **Some quantities are computed twice.** For the reports, `_step_cb` evaluates the forces of the rotating frame in Python
  ([`corotational.py`](../../src/aeroelast/solvers/fsi/corotational.py)). If you change such a term in Rust, change it there too.

The equations are in [Rotating frame](../theory/rotating-frame.md), [Aerodynamics](../theory/aerodynamics.md) and
[Coupling](../theory/coupling.md).
