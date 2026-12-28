# Contributing to AeroElast

Contributions are welcome: problem reports, corrections of the documentation, tests, reproducible cases, fixes, new features. AeroElast is distributed under a
[research license](LICENSE) that is not an open-source license, so please read the [terms](#terms) first.

## Report a problem

[Open an issue](https://github.com/efirvida/AeroElast/issues) with

- the commit (`git rev-parse HEAD`), the operating system and how you installed it;
- the input files, as small as possible, and the command;
- what you got and what you expected. For a wrong number, name the reference, the load and the mesh.

[Troubleshooting](docs/user-guide/06-troubleshooting.md) and [Known limits](docs/theory/limits.md) may already have the answer.

## Change the code

1. [Install](docs/getting-started/installation.md) with the development tools and read the [developer guide](docs/developer/README.md).
2. For a new feature, open an issue first and describe the question it answers. A new dependency needs a good reason.
3. Make one change per pull request.
4. Add a test. For a fix, it must fail before your change.
5. Run the tests that belong to [the kind of change](docs/developer/testing.md#which-tests-for-which-change). After a change under `crates/`,
   [rebuild](docs/developer/building.md#the-rebuild-rule) first.
6. If a default or a result changes, say so in the pull request, with the numbers before and after, and add it to the [changelog](CHANGELOG.md).
7. Update the documentation. Input keys are described in the [configuration reference](docs/reference/configuration.md).

Write comments and documentation in English, for a reader who knows the methods and not the project.

## Rules for tests

A test that cannot fail is worse than no test, because it certifies something nobody measured.

1. **The tolerance is at most 5 %** for a comparison with a reference, unless the scatter of the reference itself justifies more. The reason is then written next to it.
2. **The tolerance is chosen before the run**, never to fit the result. If a comparison misses it, report the miss. Do not widen the tolerance.
3. **A test is as strict as the physics allows.** If a magnitude cannot be compared yet, assert what is certain: a sign, an invariant, an order. Report the
   magnitude, and add a check that fails when it comes within the tolerance, so that it is then asserted.
4. **A sign needs no tolerance.** "The blade twists nose-down at rated wind" is true or false.
5. **The reference is independent of the code under test**: another program, a published table, a closed form. The same formula repeated in the test is not a reference.
6. **Every physical comparison is in the evidence store**, `docs/validation/`, with its reference, tolerance and measured error. The number of entries must match
   the tests that pytest collects.
7. **A published value is read on the page, by eye**, and recorded with its source, page and table or equation. Text extracted from a PDF is not reliable enough. See
   [reading-sources.md](docs/reading-sources.md).
8. **The directory says what a test is.** `tests/validation/<topic>/` for a physical quantity against an independent reference, `tests/software/<topic>/` for everything
   else, `tests/support/` for shared helpers.

[Adding a validation](docs/developer/adding-validation.md) shows how to follow them. Some tests fail today and are
[left failing on purpose](docs/developer/testing.md#known-failures).

## Terms

- The license allows non-commercial research, academic, educational and evaluation use. Contributing does not give you commercial rights to the project.
- Submit only code, data and text that you have the right to contribute.

By submitting a contribution you agree that

- it may be reviewed, modified, rejected or merged by the maintainer;
- if it is accepted, it becomes part of the project and may be used, distributed, relicensed or sublicensed by the maintainer under the licensing model of the project;
- public versions of it will normally be distributed under the license of the repository, unless agreed otherwise in writing.

Commercial use of the software requires a separate written agreement.
