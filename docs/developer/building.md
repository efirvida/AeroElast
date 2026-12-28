# Building

Install as described in the [installation guide](../getting-started/installation.md), with the development tools:

```bash
pip install -e ".[dev]"
```

## The rebuild rule

**After any change under `crates/`, your own or pulled, rebuild:**

```bash
cd crates/aeroelast-py
maturin develop --release
```

| You changed | Do |
|---|---|
| Python files | nothing: the installation is editable |
| Rust files | `maturin develop --release` |
| `pyproject.toml`: commands or dependencies | `pip install -e .`, which also compiles the Rust code |

A forgotten rebuild raises no error. The program runs with the old code and gives the old numbers, which look plausible. When a change in
Rust has no effect, or a result differs from a colleague's, rebuild first. Details and other causes are in the
[installation guide](../getting-started/installation.md#a-rust-change-has-no-effect-or-attributeerror--has-no-attribute-).

`HDF5_DIR` and `PKG_CONFIG_PATH` must be set as during the installation. Keep `--release`: a debug build is far slower.

## Rust without the libraries

```bash
cargo test --manifest-path crates/Cargo.toml -p aeroelast-core
```

This needs neither PETSc nor preCICE nor HDF5, and is the quickest way to work on elements and laminates. The other crates need the libraries.

## Compiler runtime

If the extension was compiled with a newer GCC than the system's, the matching `libstdc++` must be found first at run time; otherwise the
import fails with `CXXABI_... not found`. See
[Troubleshooting](../getting-started/installation.md#cxxabi_1315-not-found-or-glibcxx_3432-not-found).
[`scripts/aeroenv.sh`](../../scripts/aeroenv.sh) sets this up for one command on the cluster where the project is developed:

```bash
scripts/aeroenv.sh python my_script.py
```

## Style

```bash
ruff check src tests
ruff format path/to/the/file/you/changed.py
```

The settings are in [`pyproject.toml`](../../pyproject.toml). Format only the files you change, so that the difference stays readable.
