# Adding a validation

A validation test compares one physical quantity with one **independent** reference and fails when they differ by more than a tolerance that was fixed in
advance. This page shows how to write one and how to put its result into the evidence store, from which the
[validation report](../validation-report/README.md) takes its numbers.

If you cannot name the quantity and the reference, it is a software test: put it in `tests/software/`, and stop here.

## 1. Choose the reference

| Kind | In the code | Example |
|---|---|---|
| Closed form | `analytical` | rotating beam equation |
| Published value | `paper` | a table of the element paper |
| Another program | `code` | CalculiX on the same mesh, AeroDyn |
| Our own code in another way | `self` | a mesh refinement, a conservation check |

The first three are independent. A `self` comparison shows consistency and is never counted as validation. The same formula written again inside the
test is not a reference at all.

Read a published value from the page itself, not from extracted text, and note page and table. Check how the paper normalises it: tables often
print the ratio to a reference, not the quantity. The work must be in the [bibliography](../validation/references.yaml).

## 2. Fix the tolerance before you run

- At most **5 %** for a comparison with a reference. More needs a written reason next to the number.
- It comes from the scatter of the reference or from an error estimate, **never from the result you got**.
- If the result misses it, the test stays red and the miss is the finding. Do not widen the tolerance.
- If a value cannot be compared yet, assert what the physics does fix: a sign, a symmetry, an order.

**Show that the mesh is fine enough for this quantity.** A mesh that is converged for the tip deflection need not be converged for the twist.
Numbers that are compared with each other must come from the same mesh.

## 3. Write the test

Use one of the two functions in [`tests/support/assertions.py`](../../tests/support/assertions.py), and call it **in the body of the test**. They
print the comparison in a form that the store can read.

```python
from tests.support.assertions import assert_relative_error, assert_residual_below

TOL = 0.05          # fraction; fixed before the first run

def test_tip_deflection():
    load, length, stiffness = 28.0, 1.0, 14.0
    ours = solve_cantilever(load, length, stiffness)       # your model
    exact = load * length**3 / (3 * stiffness)
    assert_relative_error(
        ours, exact, tol=TOL,
        kind="analytical", reference_name="Euler-Bernoulli cantilever", what="tip deflection",
    )
```

| Function | When |
|---|---|
| `assert_relative_error(value, reference, tol=…)` | you have two values, and the reference is not zero |
| `assert_residual_below(residual, tol=…)` | you have computed a relative difference, for example a maximum along the span |
| `assert_residual_below(residual, atol=…, unit="deg")` | the difference has a unit |

Name the reference so that a reader can find it: "Ko et al. 2017, Table 6", not "paper". Use one call per reference. Other properties, such
as symmetry or a setup value, stay ordinary `assert` statements; the store ignores them.

Put the file into the matching directory under `tests/validation/`. Then break the model on purpose, for example with a wrong thickness, and check that the
test fails.

## The evidence store

The store in [`docs/validation/`](../validation/) holds every comparison with its reference, tolerance, measured error, date and revision.

| File | Content |
|---|---|
| `groups.yaml` | one *group* per test file |
| `rows/*.yaml` | the comparisons, one file per group. Written by the tool |
| `references.yaml` | bibliography |
| `levels.yaml` | which group belongs to which level |
| `gaps.yaml` | what is **not** validated, and open defects. Read it before you quote a result |
| `residual-patterns.json` | how to read the printed line of each group |

It is handled by one tool:

```bash
python tools/validation_matrix.py --help
```

## 4. Enter the result

1. **Declare the group** in `groups.yaml`: `id`, `title`, `slug`, `source_files`, `provenance_note`. Copy a neighbouring entry.
   For published values give the `citation`, a key of the bibliography. Assign the group to a level in `levels.yaml`.
2. **Give the pattern** in `residual-patterns.json`. If you use the two functions above, copy the entry of group 74.
3. **Look at what the tool reads**, without writing:

   ```bash
   python tools/validation_matrix.py extract --group 80 --scope tests/validation/element/test_mine.py
   ```

   A comparison that is missing here is usually hidden in a helper function, or its tolerance is not a constant.
4. **Write the rows.** This replaces the file of the group; look at the difference afterwards, because text added by hand is lost.

   ```bash
   python tools/validation_matrix.py extract --group 80 --scope tests/validation/element/test_mine.py --write
   ```

5. **Measure.** This runs the test and stores the errors it prints:

   ```bash
   python tools/validation_matrix.py regression --group 80 --write
   ```

6. **Check**:

   ```bash
   python tools/validation_matrix.py check                 # the store is consistent
   python tools/validation_matrix.py coherence --group 80  # the rows still describe the test
   ```

`check` needs only Python and PyYAML and runs for every pull request. **It reads the store and runs no test**: it can pass while the physics fails, and the other
way round.

## Useful questions to the store

| Question | Command (`python tools/validation_matrix.py …`) |
|---|---|
| What is not validated? | `gaps` |
| Which comparisons are closest to their limit? | `list --unit comparison --sort slack --near` |
| Which tolerances are above 5 %? | `list --gt5` |
| What is known about one comparison? | `find TEXT`, then `get ID` |
| Which tests of this file fail, and by how much? | `triage --scope FILE` |
| Did any number move since it was stored? | `regression --group N` |

## When a number looks wrong

Check these first, in this order. Each of them has happened here.

1. **Unit, sign, frame.** See [Conventions](conventions.md).
2. **A stale extension.** [Rebuild](building.md#the-rebuild-rule).
3. **The mesh.** Which size did the test really build?
4. **The reference.** Right table, row and mesh? Normalised or absolute? Same load and same axes?
5. **Two different quantities.** One node against a mean, one blade against the rotor, a local maximum at a corner that never converges.
6. **The version of the other program.** CalculiX and OpenFAST change results between versions. The report uses OpenFAST 5.0.0.

A good result deserves the same questions. An error of exactly zero usually means that both sides come from the same formula.

The complete rules of the store are in [validation-policy.md](../validation-policy.md), and those for reading a published value in
[reading-sources.md](../reading-sources.md).
