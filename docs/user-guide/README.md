# User guide

AeroElast computes how a composite blade bends, twists and vibrates, alone or in a rotor turning in the wind. You describe a case in
a YAML file and run it with one command.

| Page | Read it to |
|---|---|
| [1. First run](01-first-run.md) | run a blade analysis and understand its input and output |
| [2. Meshes](02-meshes.md) | mesh a blade, choose the size, show that the result has converged |
| [3. Structural analyses](03-structural-analyses.md) | set up statics and frequencies, supports, loads and materials |
| [4. Rotor with BEM](04-rotor-with-bem.md) | couple the rotating blade to the aerodynamics |
| [5. Outputs](05-outputs.md) | find a quantity, its unit and its meaning; restart a run |
| [6. Troubleshooting](06-troubleshooting.md) | solve a problem |

If you are new, read page 1 and run its example. Page 4 assumes pages 1 and 2.

**Look things up**: [every input key](../reference/configuration.md), [every command](../reference/command-line.md),
[the Python API](../reference/python-api.md), [units and signs](../reference/units-and-frames.md).

**Understand the model**: [theory](../theory/README.md). **Install**: [installation](../getting-started/installation.md).

## What you can rely on

| Feature | Status |
|---|---|
| Shell elements, laminates, linear statics, frequencies | validated; the exceptions are listed in the report |
| Statics with large rotations | validated on strips and beams; not practical on a whole blade yet |
| BEM loads of the rigid rotor | validated against OpenFAST |
| Rotor with BEM, two-way, steady rated wind | mean loads and deflections compared with OpenFAST; read the [known limits](../theory/limits.md) first |
| Rotor with BEM in wind shear | **not valid for periodic loads or fatigue.** On two meshes the thrust oscillates 14 % and the flap deflection 25 % too much against OpenFAST; see [wind shear](../validation-report/07-wind-shear.md) |
| Rotor with BEM in other winds, during transients | available, not validated |
| `LinearDynamicFSI`, `StressStiffenedDynamicFSI`: non-rotating structures | available, not validated |
| Coupling with OpenFOAM or another CFD code | available, not validated |
| `AeroFSI` with a vortex lattice method | experimental, not validated |
| `LinearDynamic`: transient without coupling, constant loads | checked on a cantilever, not on a blade; see [page 3](03-structural-analyses.md#transient-analysis) |

The numbers are in the [validation report](../validation-report/README.md).
