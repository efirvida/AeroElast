# Documentation

## I want to run it

| Page | Content |
|---|---|
| [Installation](getting-started/installation.md) | conda, Makefiles, CCBlade, checks, common problems |
| [First run](user-guide/01-first-run.md) | frequencies and deflection of a blade in two commands |
| [User guide](user-guide/README.md) | meshes, structural analyses, the coupled rotor, outputs, troubleshooting |
| [Examples](../examples/README.md) | two cases that run as they are |
| [Configuration](reference/configuration.md) | every input key with its default |
| [Commands](reference/command-line.md) | every command and option |
| [Python API](reference/python-api.md) | the same from Python |
| [Units, axes and signs](reference/units-and-frames.md) | what is positive, and in which axes |

## I want to know whether to trust it

| Page | Content |
|---|---|
| [Known limits](theory/limits.md) | where the model stops being valid, with numbers, and a checklist. **If you read one page, read this one** |
| [Validation report](validation-report/README.md) | comparisons with closed forms, published results and other codes, failures included |
| [Theory](theory/README.md) | the equations that are solved, and their assumptions: [shells](theory/shells.md), [rotating frame](theory/rotating-frame.md), [aerodynamics](theory/aerodynamics.md), [coupling](theory/coupling.md) |
| [Changelog](../CHANGELOG.md) | what changed, and how to keep the previous behaviour |

## I want to change it

| Page | Content |
|---|---|
| [Developer guide](developer/README.md) | how the code is organised; what runs where during a coupled step |
| [Building](developer/building.md) | when and how to rebuild the extension |
| [Conventions](developer/conventions.md) | stiffness and stress units, component order, degrees of freedom, frames |
| [Extending](developer/extending.md) | a new material, element, solver, twist estimator or aerodynamic model |
| [Testing](developer/testing.md) | the test tree, and what each check says |
| [Adding a validation](developer/adding-validation.md) | how a comparison becomes evidence |
| [Contributing](../CONTRIBUTING.md) | terms, and the rules for tests |

Derivations that follow the code equation by equation: [shell elements](formulations/shell-elements.md),
[materials](formulations/materials.md), [solvers](formulations/solvers.md).

## Project records

Working papers and data. They are kept because the code, the tests and the reports refer to them, and are not needed to use the
program. For current numbers use the [validation report](validation-report/README.md).

| Place | Content |
|---|---|
| [records/](records/README.md) | dated investigations and earlier reports, many superseded or in Spanish |
| [validation/](validation/) | the evidence store: one entry per comparison, the [bibliography](validation/references.yaml), and the [list of quantities that are not validated](validation/gaps.yaml). See [Adding a validation](developer/adding-validation.md#the-evidence-store) |
| [validation-policy.md](validation-policy.md), [reading-sources.md](reading-sources.md) | detailed rules of the store: what counts as evidence, how a published value is read |
| [validation_cross_model.md](validation_cross_model.md) | the study of three blades behind chapter 3 of the report |
| [formulations/mitc4plus-2017-extract.md](formulations/mitc4plus-2017-extract.md), [formulations/mitc4plusd-2025-extract.md](formulations/mitc4plusd-2025-extract.md) | equations and table values taken from the two element papers; tests read them |
| [aero-fsi-report-schema.md](aero-fsi-report-schema.md) | files written by the experimental command `fem-shell-aero-fsi` |
| [validation_theory/](validation_theory/) | earlier theory notes, in Spanish; replaced by [theory/](theory/README.md) |
| [validation_data/](validation_data/), [validation_plots/](validation_plots/), [figures/](figures/) | data, scripts and figures of the earlier reports; tests read some of the data |
