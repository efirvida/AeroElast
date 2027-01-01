# AeroElast

AeroElast computes how a long, flexible wind turbine blade bends and twists in the wind, and what that does to the loads on the
rotor. The blade is modelled with composite **shell** finite elements, wall by wall, instead of the usual beam; the loads come from a
**blade element momentum** (BEM) model of the rotor. The two are coupled in both directions with [preCICE](https://precice.org),
the numerical core is written in Rust, and you use it from the command line or from Python.

It is research software. It has been compared in detail with OpenFAST, CalculiX and published benchmarks, and this page says
where the comparisons fail as well as where they pass.

![Worst error of each group of comparisons divided by its tolerance](docs/validation-report/figures/overview.png)

*Each line is a group of comparisons and shows its worst error divided by the accepted tolerance. A circle left of 1: every comparison
passes. A cross: at least one fails. The solver, the rigid-rotor aerodynamics and the analytic coupled cases pass, and the elements all but two of 159. Coarse
meshes of curved shells and several comparisons between the shell blade and beam models of the same blade do not. The
[validation report](docs/validation-report/README.md) explains each one.*

## What it can and cannot do

| | Feature |
|---|---|
| **Validated** | Shell elements (triangle and quadrilateral), isotropic and composite, on meshes that are fine enough |
| | Linear statics and natural frequencies of plates, shells and closed sections |
| | Statics with large rotations, for strips and beams |
| | BEM loads of a rigid rotor, against OpenFAST AeroDyn |
| | Mean loads and deflections of the flexible IEA 15 MW rotor at rated wind, two-way coupled, within the [known limits](docs/theory/limits.md) |
| **Validated in part** | Blade structure: agrees with a second shell code; against beam models, torsion and several deflections, frequencies and section stiffnesses are outside the tolerance |
| **Compared, not validated** | Periodic loads of the flexible rotor in wind shear: the oscillation of thrust and flap deflection is 14 % and 25 % too large, on two meshes |
| **Available, not validated** | The coupled rotor at other wind speeds and during transients |
| | Statics with large rotations on a whole blade: [studied on the IEA 15 MW blade](docs/validation-report/08-nonlinear-blade.md) with a research script, not available from a case file |
| | Coupling with OpenFOAM or another flow solver through preCICE |
| | Coupled solvers for structures that do not rotate; transient analysis without coupling (checked on a cantilever only) |
| | A vortex lattice model of the aerodynamics (experimental) |
| **Not modelled** | Geometric nonlinearity of the coupled blade |
| | Dynamic stall, dynamic inflow, skewed-wake correction |
| | Turbulence, gusts, tower shadow |
| | Tower, drivetrain, controller; only one blade is modelled with shells |

If you need a certified load calculation, or a whole turbine with its controller, use an established aeroelastic code. AeroElast is
for questions about the blade that a beam cannot answer, and for studying the method itself.

## Quick start

**Install** with conda (Linux). The extension is compiled on your machine and needs a [Rust toolchain](https://rustup.rs):

```bash
git clone https://github.com/efirvida/AeroElast.git
cd AeroElast
conda create -n aeroelast-dev -c conda-forge \
    python=3.12 petsc slepc petsc4py slepc4py openmpi "precice=3.4" pyprecice hdf5=1.14 \
    pkg-config c-compiler cxx-compiler fortran-compiler
conda activate aeroelast-dev
export HDF5_DIR="$CONDA_PREFIX"
export PKG_CONFIG_PATH="$CONDA_PREFIX/lib/pkgconfig:$CONDA_PREFIX/share/pkgconfig"
pip install -e .
```

The [installation guide](docs/getting-started/installation.md) covers other systems, the BEM library and the usual problems.

**Run** the natural frequencies of the 117 m blade of the IEA 15 MW turbine. This needs no knowledge of preCICE and takes about a minute:

```bash
cd examples/blade_static_modal
aeroelast modal.yaml --validate     # reads the file and reports mistakes
aeroelast modal.yaml
```

```text
  Mode   Freq [Hz]
     1      0.5162     first flapwise
     2      0.6842     first edgewise
     3      1.4756     second flapwise
     4      2.0740     second edgewise
```

(shortened; the program prints six modes and more columns.) The mode shapes are in `modal_results/`, for
[ParaView](https://www.paraview.org). [First run](docs/user-guide/01-first-run.md) explains the input file line by line and applies a
load next.

## The coupled rotor

The second example turns the same blade at 7.56 rpm in a wind of 10.59 m/s and exchanges loads and displacements with the BEM until both
sides agree, 20 time steps in about three minutes. It also needs CCBlade, which is
[built by hand](docs/getting-started/installation.md#ccblade-built-by-hand).

```bash
cd examples/rotor_bem_coupled       # from the root of the repository
aeroelast-fsi solid.yaml --validate # checks the structure file, also against the preCICE file
./run.sh                            # starts the structure and the aerodynamics
```

Both examples use a coarse mesh, meant for learning. [Their page](examples/rotor_bem_coupled/README.md) gives the numbers to expect
and the two settings that lead to the validated run, which takes hours on a cluster node.

| Command | |
|---|---|
| `aeroelast` | structural analyses; `aeroelast mesh` writes blade and turbine meshes |
| `aeroelast-fsi`, `aeroelast-bem-fsi` | the two sides of a coupled run |
| `aeroelast-monitor` | watch a coupled run in the terminal |
| `aeroelast-reconstruct-csv` | repair a rotor report from its checkpoints |

The package used to be called `fem-shell`. The commands `fem-shell-fsi`, `fem-shell-bem-fsi`, `fem-shell-monitor` and
`fem-shell-reconstruct-csv` still work as deprecated aliases; in new scripts use the names above. All options are in the
[command-line reference](docs/reference/command-line.md).

## Validation at a glance

The evidence is built in levels, each resting on the one before. A comparison passes when its error is within 5 %, unless a tighter
tolerance is stated. Where the answer is known (elements, solver, analytic cases) this is a strict limit. For the blade and the rotor, where two different models are compared, it is
only a mark of closeness; what counts there is that each difference has a cause and that both models move the same way ([other studies](docs/validation-report/09-other-studies.md)).

| Level | Compared with | Comparisons | Worst error | Outside the tolerance |
|---|---|---:|---:|---|
| Shell elements | published benchmarks, closed forms | 159 | 52 % | 2, both very thin and doubly curved on a distorted mesh; [explained](docs/validation-report/01-elements.md#why-the-quadrilateral-starts-so-stiff) |
| Curved shells on coarse meshes | published element | 4 | 26 % | all 4; the error vanishes with refinement |
| Linear solver, laminates | closed forms, CalculiX | 140 | 3.7 % | none |
| Three reference blades | CalculiX, same mesh | 36 | 1.2 % | 1, against a tolerance of 1 % |
| IEA 15 MW blade: sections, deflections, frequencies | BeamDyn | 22 | 12 % | 7, and one mode not identified |
| Torsion under a tip moment, three blades | BeamDyn | 3 | 77 % | all 3; 18 % on the 15 MW blade |
| IEA 22 MW and 3.4 MW blades: mass, modes, deflections | BeamDyn | 18 | 31 % | 7 |
| Deflections of the three blades | BeamDyn, recomputed sections | 24 | 32 % | 10 |
| Rigid rotor, thrust and torque | OpenFAST AeroDyn | 22 | 1.2 % | none, tolerance 1.5 % |
| Rotating beam; torsional divergence | closed forms | 8 | 4.4 % | none, tolerance 2 to 10 % |

**These are comparisons with exact solutions and with other codes, not with experiments**, except for four small glass beams [tested in a laboratory](docs/validation-report/01-elements.md#beams-tested-in-a-laboratory). The turbines are reference designs, known as data files. We have no test of them, so we cannot say which code is closer to a real one. "Validated" on this
page means agreement within a tolerance fixed beforehand; [the report](docs/validation-report/README.md#what-this-evidence-is-and-what-it-is-not) says what that can and cannot show. Data, figures and the scripts that make them are in the
[validation report](docs/validation-report/README.md).

**The coupled rotor.** IEA 15 MW at rated wind, steady and uniform, against OpenFAST 5.0 with BeamDyn and AeroDyn; mean over the
last revolution, two meshes:

| Quantity | Difference |
|---|---:|
| Power, torque | +1.1 % |
| Thrust | +4.9 % |
| Flapwise tip deflection | **+9.7 %**, outside the 5 % |
| Edgewise tip deflection | +2.9 % |
| Section twist at 60 % and 80 % of the radius | 0.5 and 0.8 deg less nose-down |

> **Read these numbers with care.** The shell is linear and misses a nose-down twist that appears at large deflection, so the blade keeps too much load and bends too far. The twist
> distribution is *not* validated. An earlier default read the twist from the whole skin and gave 4.4 % in flap, but only because the unrealistic bending of the thin trailing panel, which it counted as twist, made up for part of
> what is missing. The present default reads the box between the shear webs. [Known limits](docs/theory/limits.md) gives the
> size of each effect and a checklist to go through before you trust a result.

**The same rotor in wind shear: outside the criterion.** With a power-law wind profile (exponent 0.2) the loads of a blade oscillate once per
revolution. The part of this oscillation caused by the shear, against OpenFAST with unsteady airfoils:

| Quantity, one blade | Amplitude | Phase | Within 5 % and 2.9 deg |
|---|---:|---:|---|
| Thrust | +14 % | -2.3 deg | **no** |
| Flap deflection near the tip | +25 % | -5.8 deg | **no** |
| Torque | -2.6 % | +0.7 deg | yes, but partly because two differences cancel |

A finer mesh does not help: the two meshes differ by 0.24 % at most. When the load rises, the sections of the linear shell
turn nose-up, while those of the nonlinear beam hardly turn. This twist, and the larger flapwise motion, explain the gap in the loads. A half to two thirds of the difference in
twist is missing geometric nonlinearity; the rest is only partly explained
([wind shear in the validation report](docs/validation-report/07-wind-shear.md)). Do not use the coupled model for fatigue loads.

## Documentation

| I want to | Start here |
|---|---|
| install it | [Installation](docs/getting-started/installation.md) |
| run a case | [User guide](docs/user-guide/README.md), [examples](examples/README.md) |
| look up a key, a command, a unit | [Configuration](docs/reference/configuration.md), [commands](docs/reference/command-line.md), [Python API](docs/reference/python-api.md), [units and signs](docs/reference/units-and-frames.md) |
| understand the model | [Theory](docs/theory/README.md) |
| know whether to trust it | [Known limits](docs/theory/limits.md), [validation report](docs/validation-report/README.md) |
| change the code | [Developer guide](docs/developer/README.md), [contributing](CONTRIBUTING.md) |
| see what changed | [Changelog](CHANGELOG.md) |

The complete index is in [docs/README.md](docs/README.md).

## How to cite

Use the entry in [`CITATION.cff`](CITATION.cff); on GitHub, *Cite this repository* converts it to BibTeX. There is no DOI yet,
so name the commit you used: results depend on it. Please cite the methods as well. The sources of the elements, the
coupling and the BEM are listed at the end of each [theory chapter](docs/theory/README.md) and in the
[bibliography](docs/validation/references.yaml).

## License

AeroElast is distributed under its own research license; see [LICENSE](LICENSE). **It is not an open-source license.** You may use,
copy, modify and distribute the software for non-commercial research, academic, educational or evaluation purposes, if you keep the
license text and identify your substantial modifications. Commercial use, including internal commercial research and
development, needs prior written permission from the copyright holder. This paragraph is a summary; the license text decides.

The blade reader contains modified code from [pyNuMAD](https://github.com/sandialabs/pyNuMAD) (Sandia National Laboratories, BSD
3-Clause; [license](src/aeroelast/models/blade/numad/LICENSE), [notice](src/aeroelast/models/blade/numad/NOTICE)). PETSc,
SLEPc, preCICE, Gmsh, CCBlade and the other dependencies keep their own licenses.

## Contact

Questions, problems and requests: [open an issue](https://github.com/efirvida/AeroElast/issues). For a wrong result, attach the
input files and say what you compare with.
