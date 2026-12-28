# Testing

There are two kinds of test. **Software tests** ask whether the program does what it says: a key is read, a file is written, a wrong input is refused.
**Validation tests** compare a physical quantity with an independent reference. A change can pass all the first and still give wrong physics.

## Where tests are

| Directory | Content |
|---|---|
| `tests/validation/element/`, `benchmarks/` | elements, laminates, published benchmarks |
| `tests/validation/parity/` | assembled structures against CalculiX and closed forms |
| `tests/validation/blade/` | the real blades |
| `tests/validation/bem/` | rotor aerodynamics, loads to nodes, twist estimators |
| `tests/validation/fsi_analytic/` | coupled cases with an exact answer |
| `tests/validation/rotor/` | the rotating frame |
| `tests/software/`, `tests/bem/` | software tests |
| `tests/support/` | helpers shared by the tests: the comparison functions, the cached blade mesh, readers for other codes |
| `tests/test_*.py` | older tests of both kinds; new ones go into the directories above |
| `tools/tests/` | tests of the scripts in `tools/` |
| `crates/*/src/**` | Rust unit tests, next to the code |

## Run some tests

```bash
python -m pytest tests/software/test_examples.py          # one file, seconds
python -m pytest tests/validation/element -m "not slow"   # one topic
cargo test --manifest-path crates/Cargo.toml -p aeroelast-core
```

Add `-s` to see the numbers that a validation test compares. Without it you only learn that it passed.

| Marker | Meaning |
|---|---|
| `slow` | minutes, or much memory. Leave out with `-m "not slow"` |
| `benchmark` | published benchmark problems |
| `composite` | laminates |
| `integration` | reads the output of a finished coupled run |

**Missing tools.** Tests that need CalculiX, OpenFAST, CCBlade or NeuralFoil are *skipped* when the tool is absent. Give the location of a program with
`CCX_BIN` or `OPENFAST_BIN`. **A skipped test says nothing**: look at the number of skips before you call a run good. A few
comparisons need reference files that are not distributed with the repository (a directory `.sources/`), and are skipped or fail without them.

**The mesh of the blade tests.** The blade tests build their own mesh, and its size is set from outside. For the values of the report use

```bash
export V2_BLADE_CHORD_DIVISIONS=20 SCRATCH=/path/to/a/large/directory
```

A blade mesh takes minutes to build and is kept in `$SCRATCH` for the next run.

## One level at a time

The validation is ordered in [levels](../validation-report/README.md): elements, solver, blade, aerodynamics, analytic coupled cases. Each chapter of the
report ends with the commands that repeat it:

| Level | Commands | Also needs |
|---|---|---|
| 1. Elements | [chapter 1](../validation-report/01-elements.md#reproduce) | |
| 2. Linear solver and laminates | [chapter 2](../validation-report/02-linear-solver-and-composites.md#reproduce) | CalculiX |
| 3. Blade structure | [chapter 3](../validation-report/03-blade-structure.md#reproduce) | CalculiX, several GB of memory |
| 4. Rigid-rotor aerodynamics | [chapter 4](../validation-report/04-rigid-rotor-aerodynamics.md#reproduce) | CCBlade, OpenFAST 5.0.0 |
| 5. Analytic coupled cases | [chapter 5](../validation-report/05-analytic-aeroelastic-cases.md#reproduce) | |

If you change something at one level, repeat that level and think about those above it, which rest on it.

## Which tests for which change

| You changed | Run at least |
|---|---|
| Documentation, messages | the quick check below |
| A default or an input key | `tests/software/`, `tests/bem/`. Update the [configuration reference](../reference/configuration.md) |
| An element, a laminate | the Rust tests, levels 1 and 2 |
| Supports, assembly, degrees of freedom | levels 1 and 2 |
| The blade mesh or its laminates | level 3 |
| BEM, twist estimator, loads to nodes | `tests/validation/bem/`, level 5 |
| The rotating frame, time integration | `tests/validation/rotor/`, level 5 |
| Anything under `crates/` | [rebuild](building.md#the-rebuild-rule), then the full check |

For a change of the formulation, report the number before and after with the same mesh and the same command. "The tests pass" is not enough.

## The check script

[`scripts/check.sh`](../../scripts/check.sh) runs a selection of tests and compares the outcome with what is known.

| Command | What it does | What a success means |
|---|---|---|
| `scripts/check.sh quick` | `ruff` on the changed files, a scan for coarse blade meshes, about 75 fast tests; one to two minutes | nothing obvious is broken. **It says nothing about the physics** |
| `scripts/check.sh full` | everything in `tests/` and `tools/tests/`; hours | no failure and no skip that was not known before |
| `scripts/check.sh full --only FILE` | one file or test, judged like the full check; repeat `--only` for more | the same, for these tests |
| `scripts/check.sh --list` | nothing; prints the quick selection and the known failures | |

It ends with status 0 when nothing new is wrong, 1 when something is, and 2 when it could not run. The full log is in `logs/check/`.

The script is written for the cluster where the project is developed: it loads the environment with `scripts/aeroenv.sh`, and the full check insists on
`.sources/`. Elsewhere call `pytest` directly and compare failures with the list described next.

## Known failures

Some validation tests fail today, and we leave them red. They state a tolerance that the model does not meet, for example the torsion of the blade against
a beam. Widening the tolerance until the test passes would hide the finding; deleting the test would lose it.

They are listed in [`scripts/known-red-full.txt`](../../scripts/known-red-full.txt), and tests known to be skipped in
[`scripts/known-skip-full.txt`](../../scripts/known-skip-full.txt). The check script uses the lists like this:

| Printed | Meaning | What to do |
|---|---|---|
| `KNOWN-RED` | fails, as before | nothing |
| `NEW-FAIL` | fails and is not in the list | your change, or your environment. Find out which |
| `NEW-SKIP` | was run before and is skipped now | a tool or a file is missing |
| `ERROR` | could not start | usually a missing file; not a physical failure |
| `now-passes` | is in the list and passes | good, but understand why before you update the list |

Update a list with `--record`, never by hand: `scripts/check.sh full --only FILE --record` rewrites only the entries of that file.

The physics behind the failures of the blade is in [chapter 3 of the report](../validation-report/03-blade-structure.md). Not every entry is
such a finding: a few are tests that no longer fit the code and wait for a repair.
