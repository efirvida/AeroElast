# Extending the code

Each section names the files to change, in order, and the tests that show whether it works. Read [Conventions](conventions.md) first.

**For every extension:** existing results must not change unless that is the purpose. Make the new behaviour optional, describe the key in the
[configuration reference](../reference/configuration.md), and add a line to the [changelog](../../CHANGELOG.md).

## An input key

1. Add a field to the data class of its block in [`config.py`](../../src/aeroelast/core/config.py). A physical value that only the user can know, such as a wind speed,
   gets no default: raise an error when it is missing.
2. Pass it on in `FSIRunner._build_model_config` ([`runner.py`](../../src/aeroelast/solvers/fsi/runner.py)). A key that is parsed and
   not passed on has no effect and gives no message.
3. For the aerodynamics file, read it in [`fsi_participant.py`](../../src/aeroelast/solvers/bem/fsi_participant.py) and register it in `READ_KEYS` in
   [`case_keys.py`](../../src/aeroelast/solvers/bem/case_keys.py). A key that is not registered is reported to the user as unknown.

Tests: `tests/software/test_unknown_structure_keys.py`, `tests/software/test_validated_defaults.py`, `tests/bem/test_unread_case_keys.py`. The last one
compares the register with the code.

## A material

*Another elastic law for a ply or a homogeneous shell.* The elements see a material only through the matrices $\mathbf A$, $\mathbf B$, $\mathbf D$, the
transverse shear stiffness, the mass per area and the rotational inertia. A linear law therefore needs no change in the elements.

1. Compute these from the new parameters in [`crates/aeroelast-core/src/materials/`](../../crates/aeroelast-core/src/materials).
2. If they fit the variant `Composite` of `MaterialSpec`
   ([`assembler.rs`](../../crates/aeroelast-core/src/assembly/assembler.rs)), use it. Otherwise add a variant; the compiler then shows every place that must handle it.
3. Accept it from Python: `parse_material` in [`materials.rs`](../../crates/aeroelast-py/src/materials.rs), and the class in
   [`material.py`](../../src/aeroelast/core/material.py).
4. For YAML: `MaterialType` and `MaterialConfig` in `config.py`, `_create_material` in `runner.py`.
5. For stresses: `StressRecovery` evaluates the plies on its own. Without a change it knows only orthotropic plies.

A *failure criterion* is simpler: [`constitutive/failure.py`](../../src/aeroelast/constitutive/failure.py), and `materials/failure.rs` for the Rust version.

A nonlinear or history-dependent material is a much larger task: matrices are computed once, and no state is stored at integration points.

Tests: `tests/validation/element/test_material_suite.py`, `test_rust_composite.py`, and the laminate tests in `tests/validation/parity/`. Compare first with a
closed form of laminate theory, then with CalculiX.

## An element

1. Write the kernel in [`crates/aeroelast-core/src/elements/`](../../crates/aeroelast-core/src/elements): stiffness, mass, body force, and for a shell also
   internal force, tangent, geometric stiffness and membrane stress. [`mitc3.rs`](../../crates/aeroelast-core/src/elements/mitc3.rs) is the shorter model to follow.
2. Add it to `ElemType` in [`topology.rs`](../../crates/aeroelast-core/src/assembly/topology.rs) and to each `match` in `assembly/assembler.rs`.
3. Add the element to `ElementType` in [`entities.rs`](../../crates/aeroelast-mesh/src/entities.rs), and its code to `_build_py_mesh_assembler` in
   [`assembler.py`](../../src/aeroelast/core/assembler.py).
4. If its nodes do not have six unknowns, extend `_FAMILY_PROPERTIES` in the same file, and look for code that assumes six.
5. Describe where each equation comes from in [shell-elements.md](../formulations/shell-elements.md). A test compares that page with the code.

Tests, from cheap to expensive:

| Test | It finds |
|---|---|
| rigid motion gives no force; six zero eigenvalues | wrong strain operator |
| constant strain on a distorted mesh (patch test) | an element that does not converge |
| tangent against finite differences of the internal force | nonlinear terms |
| thin plate, several thicknesses | locking |
| published benchmarks on **coarse and fine** meshes | loss of accuracy that refinement hides |

The first four belong next to the kernel, as Rust tests. The benchmarks are in `tests/validation/benchmarks/`. Do not omit the coarse meshes: that is how
the weakness of our quadrilateral on curved shells was found ([chapter 1](../validation-report/01-elements.md)).

## A solver type

1. Write a subclass of `Solver` ([`solver.py`](../../src/aeroelast/solvers/solver.py)) with a method `solve`. For a coupled structure start from
   `LinearDynamicFSISolver` ([`linear_dynamic.py`](../../src/aeroelast/solvers/fsi/linear_dynamic.py)).
2. Add its name to `SolverType` in `config.py`, and a branch to `FSIRunner._create_solver`.
3. If it runs coupled, add the name also to the list `fsi_types` in `FSIRunner.__init__`. Only for these types is the time step taken from the preCICE file.
4. A time loop belongs in Rust: [`petsc/elasticity/`](../../crates/aeroelast-solvers/src/petsc/elasticity) without coupling, `petsc/fsi/` with it, and the
   binding in `aeroelast-py`.
5. Export the class in `solvers/__init__.py` and in `aeroelast/__init__.py`.

Refuse what the solver does not support: an imposed displacement or a load that is silently ignored is worse than an error.

Tests: `tests/software/test_structural_cases_from_file.py` runs small cases from a file; add yours. Then compare with a closed form, as in
`tests/validation/fsi_analytic/`.

## A twist estimator

*Another way to read the rotation of a section from the deformed shell.*

1. Write the calculation as a function of points and displacements in [`section_contour.py`](../../src/aeroelast/solvers/bem/section_contour.py). If it is linear in the
   displacement, return its weights once, like `flat_cut_rotation_operator`; a reading then costs one product.
2. In `fsi_participant.py`: add the name to `TWIST_ESTIMATORS`, prepare it on the undeformed mesh in `_init_twist_estimator`, evaluate it in
   `_strip_rotation`.
3. Decide what a strip does when the estimator cannot be evaluated there. The existing ones fall back to `ring`, name the strips in a warning, and record
   it in `bem_twist_estimator.json`. Keep it that way.

Tests, following `tests/validation/bem/test_twist_estimator_flat_cut.py`:

| Test | Expected |
|---|---|
| rigid rotation about the span | that rotation |
| rigid translation; pure bending of a **prebent** blade | zero |
| nose-up torsion | a smaller twist angle in the BEM, a larger angle of attack |
| twist under one fixed load on several meshes | convergence. This is where most candidates fail outboard |

Compare the final candidate with the others in a coupled run. [Known limits](../theory/limits.md#3-the-two-limits-partly-cancel) shows why a better estimator can move the
result away from the reference.

## An aerodynamic model

There are three ways, by increasing effort.

**A. As a separate program, through preCICE.** The structure does not know who computes the forces. Any program that reads `Displacement` and writes `Force`, in fixed axes and
in N per node, can take the place of the BEM. This is the way for a flow solver, and it needs no change here. The data are listed in
[Coupling](../theory/coupling.md#what-is-exchanged).

**B. A change of the BEM**, for example dynamic stall. The calculation is in [`engine.py`](../../src/aeroelast/solvers/bem/engine.py) (`BEMSolver.compute`), the loads go to the nodes in
[`force_projection.py`](../../src/aeroelast/solvers/bem/force_projection.py). Remember that preCICE repeats each time step: a model with memory must **save its state at the
start of a step and restore it when the step is repeated**. The present BEM has no memory and saves only its last force.

**C. Another method that gives loads along the blade.** The package `solvers/aero/` defines a common interface (`RotorAerodynamicBackend`) and a list of methods
(`SUPPORTED_AERO_FSI_BACKENDS` in [`participant.py`](../../src/aeroelast/solvers/aero/participant.py)). It is experimental and not validated; the validated
coupled runs do not use it.

Tests: rigid rotor against AeroDyn first (`tests/validation/bem/test_bem_openfast_parity.py`). Then the transfer to the nodes: sum of forces, moments and the sign of
the torque (`test_production_load_conservation.py`, `test_torque_sense_vs_openfast.py`). Couple only after that.
