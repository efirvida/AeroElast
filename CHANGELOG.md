# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). There has been no release yet: the package has carried the version 0.1.0 from the start,
so name the commit you used when you report a result. This file begins with the changes of late December 2026; for earlier ones see the Git history.

## [Unreleased]

### Changed: results of an old case file can differ

**The section twist is now read from the box between the shear webs** (`box_cut`, 31 December 2026). On the IEA 15 MW rotor at rated wind this raises thrust by 2 %, power by 1 % and the tip flap
deflection by 5 %. The results are further from OpenFAST than before; [Known limits](docs/theory/limits.md#3-what-this-does-to-the-rotor) says why we prefer them. For a few days in December the default was `flat_cut`.

The options used in the validated coupled runs are now the defaults. **To keep the previous behaviour, write the old value into the file:**

| Key | File | Before | Now | To keep the old behaviour |
|---|---|---|---|---|
| `bem.twist_estimator` | aerodynamics | `ring`, then `flat_cut` | `box_cut`: the section rotation is read from the box between the webs | `twist_estimator: ring` or `flat_cut` |
| `bem.deformed_precurve` | aerodynamics | `false` | `true`: the BEM sees the flapwise deflection | `deformed_precurve: false` |
| `bem.cone_structure` | both | `false` | `true`: the blade mesh is coned by `bem.precone`. No effect without precone | `cone_structure: false`, in **both** files |
| `skin_reference` of the blade mesh | aerodynamics | `oml`, the outer surface | `mid`, the mid-surface, as in the structure file | `skin_reference: oml` |
| `web_min_thickness` of the blade mesh | both | off | `0.001` m, the least laminate thickness at the ends of a shear web | `web_min_thickness: null` |
| `elements.family` | structure | `PLANE` | `SHELL` for every mesh | not possible, see below |

The Python class `GmshBladeMesh` itself still has no web thickness floor; the new default belongs to case files.

### Changed: input that is now refused

- **`bem.wind_speed` is required.** It used to be 45 m/s when it was missing, without a message. To repeat such a run, write `wind_speed: 45.0`.
- **`elements.family: PLANE` is refused.** No solver had elements for it. Use `SHELL` with a thickness; a flat shell loaded in its plane is in plane stress.
- **Static analyses refuse a structure that can move as a rigid body**, instead of returning a meaningless displacement. Add supports.
- **An imposed displacement other than zero** is accepted by `LinearStatic` only; it used to be ignored. The other solvers stop with an error.
- **`TableOmega` and `FunctionOmega`** raise `NotImplementedError` in the coupled rotor solver. They used to run at their first value for the whole time. Use
  a constant speed, `omega_ramp_time`, or a speed computed from the torque.
- **Quadratic shell elements** are refused; they used to crash later.

### Changed: meaning of reported values

- **`Cp`, `Cq` and `Ct` in `rotor_performance.csv` are coefficients of the rotor.** They used to contain the load of one blade over the area of the whole rotor. Old values
  of a one-blade model are therefore too small, by a factor equal to the number of blades for the mean. The number of blades is written in the new column `Blade Count [-]`
  and set by `solver.rotor.n_blades`.
- **`moment_of_inertia: auto`** gives the inertia of the modelled blade from its nodal masses. It used to be too small: 45 % of the exact value for a plate. To
  repeat an old run, give the old value as a number.

### Added

- Options `bem.twist_estimator: flat_cut` and `box_cut`, and `bem.deformed_moment_axis`. The second lets the pitching moment follow the deformed blade; off by default.
- Warnings for input that has no effect: unknown keys in both files, solver options that nothing reads, rotor data that differ from the blade file, and
  `include_spin_softening: false`, which also removes the Coriolis term.
- `bem_unread_case_keys.json` and `bem_twist_estimator.json` record how the aerodynamics file was understood.
- `--template` prints the validated blade case, for the structure and for the aerodynamics.
- Two examples that run as they are: [`blade_static_modal`](examples/blade_static_modal/README.md) and
  [`rotor_bem_coupled`](examples/rotor_bem_coupled/README.md).

### Fixed

- **Triangular shell element with large rotations.** It produced a false force when it rotated, because only its membrane strain was written for large rotations. This affects nonlinear static analyses (`StaticNonlinearSolver`) of meshes
  that contain triangles; repeat them. Linear, modal and coupled results do not change: the stiffness and mass of the blade mesh are identical to the last bit.
- **Drilling stiffness of the triangular element.** It was proportional to the square of the thickness, so it depended on the unit of length. It is now 1 % of the in-plane shear stiffness. Coarse curved meshes
  of thick shells become up to 7 % more flexible and agree with the published element; the blade changes by less than 0.001 %.
- **Distorted meshes of the published benchmarks.** They were meshes of rectangles instead of the oblique ones of the paper. With the right meshes two comparisons fail;
  [chapter 1](docs/validation-report/01-elements.md) explains them.
- **Restart:** the deformation at the restart time was counted twice.
- **`LinearDynamic`** ignored the loads. It now applies them, and has no damping unless the case asks for it.
- **Supports:** a support that holds only some components was not respected.
- **Blade mesh:** a strip of the outer skin near the trailing edge, at about 78 % to 82 % of the span, was only about 1 mm thick because layers of the laminate were missing.
  It changed the local twist by 0.16 deg at 80 % of the radius. Twist beyond about 75 % of the radius computed before this fix should not be used.
- **Blade file:** a blade with a leading- or trailing-edge reinforcement of zero thickness could not be read.
- `solver.rotor.n_blades` reaches the solver.
- `NonlinearStatic` runs from a case file without `continuation_steps`.
- A `RotorMesh` is no longer coned as if it were one blade.
- `BEMStandalone`, `compute_stresses`, `write_results` after a static analysis, writing a configuration without material, and a second `BoxSurfaceMesh` in one program no longer crash.
- The template of the aerodynamics file can be parsed, and gives the rotor speed in rad/s with the block that a spinning rotor needs.

### Documentation

- New: [installation](docs/getting-started/installation.md), [user guide](docs/user-guide/README.md), [reference](docs/reference/configuration.md),
  [theory](docs/theory/README.md) with [known limits](docs/theory/limits.md), [validation report](docs/validation-report/README.md) and
  [developer guide](docs/developer/README.md).
- The validation report has a chapter on the [coupled rotor in wind shear](docs/validation-report/07-wind-shear.md). **The comparison fails:** on two meshes the oscillation of
  thrust and flap deflection is 14 % and 25 % too large against OpenFAST, so periodic loads and fatigue are not validated. See also
  [known limits](docs/theory/limits.md#5-periodic-loads-on-the-flexible-blade).
- Earlier reports, superseded pages and working notes moved to [`docs/records/`](docs/records/README.md).

[Unreleased]: https://github.com/efirvida/AeroElast/commits/main
