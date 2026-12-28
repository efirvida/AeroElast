# Installation

AeroElast is a Python package (`aeroelast`) on top of a compiled Rust extension (`_aeroelast`). The extension
links against PETSc, SLEPc, HDF5 and preCICE, so most of the work of installing AeroElast is getting those
libraries, in compatible versions, into one environment. If you have no strong reason to do otherwise, use the
[conda route](#route-1-conda).

- [What you need and why](#what-you-need-and-why)
- [Route 1: conda](#route-1-conda)
- [Route 2: from source with the Makefiles](#route-2-from-source-with-the-makefiles)
- [Building and rebuilding the Rust extension](#building-and-rebuilding-the-rust-extension)
- [CCBlade, built by hand](#ccblade-built-by-hand)
- [What works without the optional parts](#what-works-without-the-optional-parts)
- [Check the installation](#check-the-installation)
- [Troubleshooting](#troubleshooting)

## What you need and why

| Component | Version | Used for | Needed |
|---|---|---|---|
| Python | 3.12 or newer | the package itself | always |
| Rust toolchain (`cargo`) | stable | compiling the extension; get it from [rustup.rs](https://rustup.rs) | to build |
| C and C++17 compiler, `pkg-config` | any recent GCC or Clang | the C++ bridge of the preCICE binding; locating libraries | to build |
| [maturin](https://www.maturin.rs) | 1.15 or newer ([`pyproject.toml`](../../pyproject.toml)) | drives the Rust build from Python | to build |
| MPI | one implementation for everything | PETSc, `mpi4py`, preCICE | always |
| PETSc and SLEPc | with `petsc4py`, `slepc4py` of the same release | sparse matrices, linear solves, eigenvalues | always |
| HDF5 | 1.14 | reading and writing meshes from Rust | always |
| preCICE | **3.4.x** | coupling with a fluid solver; linked into the extension | always, to build |
| `pyprecice` | matching preCICE | the Python side of a coupled run | coupled runs |
| Gmsh | 4.15.2 or newer, installed by pip | blade meshing | blade meshes |
| CCBlade | built by hand | blade element momentum aerodynamics | BEM runs |
| NeuralFoil | the `bem` extra | airfoil polars, only when the blade file has none | sometimes |
| gfortran | any recent | compiling CCBlade | BEM runs |

Two of these versions deserve attention.

**preCICE must be 3.4.x.** The Rust binding locked in [`crates/Cargo.lock`](../../crates/Cargo.lock) is version
3.4.0, and its build script accepts only a `libprecice` with the same major and minor version.

**HDF5 is pinned to 1.14.** That is the series the project is built with. The locked binding also lists HDF5 2.0
and 2.1 as known versions, but that combination has not been tried here.

## Route 1: conda

```bash
git clone https://github.com/efirvida/AeroElast.git
cd AeroElast

conda create -n aeroelast-dev -c conda-forge \
    python=3.12 petsc slepc petsc4py slepc4py openmpi "precice=3.4" pyprecice hdf5=1.14 \
    pkg-config c-compiler cxx-compiler fortran-compiler
conda activate aeroelast-dev

# Rust, if `cargo --version` fails
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh

export HDF5_DIR="$CONDA_PREFIX"
export PKG_CONFIG_PATH="$CONDA_PREFIX/lib/pkgconfig:$CONDA_PREFIX/share/pkgconfig"

pip install -e .
```

`pip install -e .` compiles the extension with maturin and registers the command-line tools. The two `export` lines
are needed at build time only: `HDF5_DIR` is read by the HDF5 binding, and `PKG_CONFIG_PATH` lets `pkg-config` find
preCICE, PETSc and SLEPc.

Optional extras:

```bash
pip install -e ".[dev]"    # pytest, ruff
pip install -e ".[mesh]"   # Triangle (Python older than 3.14)
pip install -e ".[bem]"    # NeuralFoil and CCBlade's build tools, NOT CCBlade itself
```

For BEM aerodynamics continue with [CCBlade, built by hand](#ccblade-built-by-hand).

> This command list has not been run from an empty machine for this guide. It is the project's documented conda
> environment with the preCICE version pinned and the compilers added.

## Route 2: from source with the Makefiles

Three Makefiles build the native stack from source.

> **Read this before typing `make`.**
> - They compile PETSc, with MUMPS, SuperLU_DIST, hypre and others, then SLEPc and preCICE. Expect **hours**.
> - `make -f Makefile.fedora` *without a target* runs `all`, and the same holds for the WSL file. Use
>   `make -f Makefile.fedora help` to look around.
> - On Fedora and WSL they use `sudo`, install into `/usr/local`, change the owner of directories below it to your
>   user, and append to `~/.bashrc`. Set `INSTALL_PREFIX` to install elsewhere.
> - The messages they print are in Spanish.

### Fedora and Ubuntu 24.04 (WSL)

[`Makefile.fedora`](../../Makefile.fedora) and [`Makefile.wsl`](../../Makefile.wsl) have the same targets:

| Target | What it does |
|---|---|
| `deps` | system packages with `dnf` or `apt-get`: compilers, OpenMPI, BLAS/LAPACK, Boost, Eigen, graphics libraries |
| `openfoam` | the packaged OpenFOAM, for CFD coupling only |
| `petsc` | downloads and compiles PETSc, then SLEPc (`release` branches) |
| `precice` | compiles preCICE; builds `petsc` first |
| `adapter` | compiles the OpenFOAM-preCICE adapter, for CFD coupling only |
| `python-deps` | installs the Python packages, including `petsc4py`, `slepc4py` and `pyprecice` |
| `aeroelast` | `pip install --no-deps -e .` |
| `env-setup` | writes `~/.aeroelast-env` and loads it from `~/.bashrc` |
| `verify` | reports which components it finds |
| `fix-libs` (Fedora only) | registers the library paths with `ldconfig` |
| `clean` | deletes the build directory |
| `clean-all`, `clean-all-force` | also uninstall PETSc, SLEPc, preCICE and Python packages; the second does not ask |
| `rebuild-<component>` | forces one component to be built again |
| `all` | every step above, OpenFOAM included |

The files leave some gaps, which the following sequence fills. It skips OpenFOAM, which you need only for CFD
coupling:

```bash
F=Makefile.fedora                              # or Makefile.wsl
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh   # the Makefiles do not install Rust
make -f $F deps
make -f $F petsc
make -f $F precice PRECICE_VERSION=3.4.1       # their default, 3.3.0, is too old for the Rust binding
make -f $F python-deps PRECICE_VERSION=3.4.1
make -f $F env-setup && source ~/.bashrc
export HDF5_DIR=/usr/local                     # the HDF5 that PETSc downloaded and installed
export PKG_CONFIG_PATH=/usr/local/lib/pkgconfig:/usr/local/lib64/pkgconfig
python3.12 -m pip install --user -e .          # with dependencies; on Ubuntu add --break-system-packages
```

The last line replaces the `aeroelast` target. That target passes `--no-deps`, and `python-deps` does not install
`rich`, `textual`, `textual-plotext`, `lxml` or `openpyxl`; the runner imports `rich` and the monitor imports
`textual`.

The `verify` target always marks the Python packages as missing, because it imports `pyprecice` while the module is
called `precice`. Use the [checks below](#check-the-installation) instead.

PETSc chooses the HDF5 version it downloads, so check it before the last step: `h5cc -showconfig | grep Version` should
report 1.14.

> This sequence was derived by reading the Makefiles. It has not been run for this guide.

### The SDumont cluster

[`Makefile.sdumont`](../../Makefile.sdumont) is specific to the SDumont supercomputer: it loads that machine's
environment modules and refers to its installed OpenMPI and GCC. It installs everything into a virtual environment at
`$SCRATCH/venv`. Elsewhere it is useful only as a recipe.

| Target | What it does |
|---|---|
| `download_sources` | fetches the source archives |
| `python` | compiles Python 3.12 into the virtual environment |
| `petsc`, `slepc` | compile PETSc (with Boost) and SLEPc |
| `precice` | compiles preCICE 3.4.1 with Eigen and libxml2 |
| `python_env` | builds `mpi4py`, `petsc4py`, `slepc4py` from source, then the package and its Rust extension |
| `ccblade` | clones and compiles CCBlade |
| `openfoam` | compiles the OpenFOAM-preCICE adapter against the cluster's OpenFOAM |
| `sharpy` | the legacy SHARPy backend; not needed |
| `calculix` | CalculiX with its preCICE adapter; not part of `all` |
| `clean` | deletes the virtual environment |
| `all` | Python, SLEPc, preCICE, the Python environment, CCBlade, SHARPy and OpenFOAM |

## Building and rebuilding the Rust extension

After you change or pull anything under `crates/`, rebuild:

```bash
cd crates/aeroelast-py
maturin develop --release
```

`maturin` needs an active virtual or conda environment, and `HDF5_DIR` and `PKG_CONFIG_PATH` set as during
installation.

**An editable install does not do this for you.** `pip install -e .` makes changes in *Python* files visible at once,
but the compiled extension stays as it was built. A stale extension usually raises no error: it answers with the old
code. When a change in Rust seems to have no effect, rebuild before looking for another explanation.

Keep `--release`. A debug build runs the same code far more slowly.

## CCBlade, built by hand

CCBlade contains a Fortran extension that `pip` cannot build reliably by itself. Compile it in place, then register
the directory:

```bash
pip install meson ninja meson-python setuptools numpy
git clone --depth=1 https://github.com/WISDEM/CCBlade.git ~/src/CCBlade
cd ~/src/CCBlade
python setup.py build_ext --inplace
pip install -e . --no-build-isolation --no-deps
```

The install is editable, so **the clone is the installation**: do not put it in `/tmp` or delete it afterwards.
On SDumont, `make -f Makefile.sdumont ccblade` does the same.

## What works without the optional parts

There are two separate questions: what the *extension* needs in order to be built and loaded, and what the *Python
package* tolerates at import.

**The extension is not optional.** Without `_aeroelast`, `import aeroelast` fails. The extension is linked against
PETSc, SLEPc, HDF5 and preCICE, so those four *libraries* must be present to build it and to load it, even for a purely
structural analysis.

**The Python bindings are optional.** The package guards their imports
([`src/aeroelast/__init__.py`](../../src/aeroelast/__init__.py)) and leaves out what it cannot offer. We blocked each
module in turn and looked at what `import aeroelast` still provides:

| Missing Python module | Still available | Not available |
|---|---|---|
| `precice` | meshes, materials, static, dynamic and modal solvers, stress recovery, the BEM engine | `FSIRunner`, `run_from_yaml`, the coupled solvers |
| `petsc4py` | meshes, materials, elements, stress recovery, the BEM engine | every structural and coupled solver, the boundary-condition helpers |
| `slepc4py` | the same, plus the boundary-condition helpers | every structural and coupled solver: the static and dynamic solvers are imported together with the modal one |
| `ccblade` | everything except a BEM evaluation, which fails when it starts | BEM loads |
| `neuralfoil` | everything, for a blade file that contains polars | polars computed from airfoil shapes |

A missing piece is silent: the name is simply absent from `aeroelast`. If `from aeroelast import FSIRunner` fails, run
`python -c "import precice"` to see the real error.

**Can I build without preCICE?** Not as the crates are configured today. The binding crate declares a feature called
`fsi`, but switching it off with `--no-default-features` still pulls in the preCICE binding, because the solver crate
it depends on enables the same feature by default (see
[`crates/aeroelast-py/Cargo.toml`](../../crates/aeroelast-py/Cargo.toml) and
[`crates/aeroelast-solvers/Cargo.toml`](../../crates/aeroelast-solvers/Cargo.toml)).

## Check the installation

**1. The package and its solvers load:**

```bash
python - <<'EOF'
import aeroelast, _aeroelast
print("aeroelast", aeroelast.__version__)
print("structural solvers:", hasattr(aeroelast, "ModalSolver"))
print("coupled solvers:   ", hasattr(aeroelast, "FSIRunner"))
print("rotor loop:        ", hasattr(_aeroelast, "run_rotor_fsi_solver"))
EOF
```

Expect `True` three times.

**2. The command-line tools answer:**

```bash
aeroelast --help
aeroelast-fsi --template | head
aeroelast-bem-fsi --help
```

**3. The BEM engine gives a known answer** (needs CCBlade; run it from the repository root). This is the rigid
IEA 15 MW rotor at its rated point:

```bash
python - <<'EOF'
from aeroelast.models.blade.aerodynamics import load_blade_aero
from aeroelast.solvers.bem.engine import BEMSolver

blade = load_blade_aero("tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml")
rotor = BEMSolver(blade, precone=-4.0, tilt=-6.0, shear_exp=0.0)
out = rotor.compute(v_inf=10.59, omega=7.56, pitch=0.0)   # m/s, rpm, deg
print(f"thrust {out.thrust/1e6:.3f} MN, torque {out.torque/1e6:.2f} MN m, power {out.power/1e6:.2f} MW")
EOF
```

```text
thrust 2.489 MN, torque 20.00 MN m, power 15.83 MW
```

**4. The Rust element kernels pass their own tests.** They need neither PETSc nor preCICE:

```bash
cargo test --manifest-path crates/Cargo.toml -p aeroelast-core
```

Checks 1 to 3 were run on an existing Linux installation while writing this page. Check 4 is the command the project's
continuous integration uses; it was not run for this page.

## Troubleshooting

### `CXXABI_1.3.15 not found` or `GLIBCXX_3.4.32 not found`

The extension, or preCICE, was compiled with a newer GCC than the `libstdc++` the loader finds first. This is common on
clusters, where the compiler comes from a module and the system library is old. Put the library of the compiler you
built with first:

```bash
export LD_LIBRARY_PATH="$(dirname "$(gcc -print-file-name=libstdc++.so.6)"):$LD_LIBRARY_PATH"
```

Do this in every new shell and in every job script. On SDumont, [`scripts/aeroenv.sh`](../../scripts/aeroenv.sh) does
it for one command: `scripts/aeroenv.sh python my_script.py`. In a conda environment, check that
`$CONDA_PREFIX/lib` is not hidden behind a system path in `LD_LIBRARY_PATH`.

### A Rust change has no effect, or `AttributeError: ... has no attribute ...`

The extension is stale. [Rebuild it](#building-and-rebuilding-the-rust-extension). If that does not help, look for a
second copy:

```bash
python -c "import _aeroelast; print(_aeroelast.__file__)"
ls "$(python -c 'import site; print(site.getsitepackages()[0])')" | grep _aeroelast
```

The current layout is a *directory* `_aeroelast/` that contains the shared library. A file `_aeroelast*.so` lying
directly in `site-packages` comes from an older layout and can shadow the new one: remove it.

### `Couldn't find a suitable preCICE installation with pkg-config`

Either preCICE is missing, it is not version 3.4.x, or `pkg-config` cannot see it:

```bash
pkg-config --modversion libprecice      # must print 3.4.something
```

If this fails although preCICE is installed, add the directory that contains `libprecice.pc` to `PKG_CONFIG_PATH`.
Setting `PRECICE_LIB_DIR` alone is not enough: this project's build script reads it, but the binding's own build script
relies on `pkg-config`.

A *warning* that preCICE was not found, in a build that then succeeds, is harmless. The project's script searches for
the name `precice` and the binding's script for `libprecice`, which is the name preCICE installs.

### `PETSc was not found via pkg-config`

The same remedy: `pkg-config --modversion PETSc SLEPc` must work in the shell where you build.

### The HDF5 build script stops

Set `HDF5_DIR` to the prefix that contains `include/hdf5.h` and `lib/libhdf5.so`. If the message mentions an invalid
version, your environment probably resolved to another HDF5 series: `conda install -c conda-forge hdf5=1.14`. If it
says that the runtime version does not match the headers, two HDF5 installations are mixed.

### `import aeroelast` works, but `FSIRunner` is missing

The Python binding of preCICE is missing or cannot be loaded. Run `python -c "import precice"`, then see
[above](#what-works-without-the-optional-parts).

### `libGLU.so.1: cannot open shared object file`

Gmsh needs the OpenGL utility library even without a display. Install `mesa-libGLU` (Fedora), `libglu1-mesa` (Ubuntu)
or `libglu` (conda-forge).

## Next step

The [theory chapters](../theory/README.md) explain what the coupled model computes and what it leaves out.
