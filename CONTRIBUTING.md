# Contributing

Thank you for your interest in `MultiphaseReactors.jl`.

## External contributions are not accepted for now

The project is dual-licensed (AGPL-3.0-only and commercial, see
[`COMMERCIAL.md`](COMMERCIAL.md)). To keep this possible, every external contribution
must be covered by a contributor agreement that grants the copyright holder the right to
distribute the contribution under both licenses.

This agreement is not in place yet. Until it is:

- pull requests from external contributors will not be merged;
- please do not open a pull request containing code.

## What is welcome

- Bug reports, with a minimal reproducing example.
- Questions and suggestions about the model, the numerical methods or the data.
- Reports of errors in the documentation.

Use the GitHub issue tracker for all of these.

## Development conventions

For reference, the repository follows these rules:

- Everything is written in English: code, comments, docstrings, documentation, commits.
- Every source file starts with the SPDX header:

  ```julia
  # SPDX-License-Identifier: AGPL-3.0-only
  # Copyright (c) 2026 Younes AJEDDIG
  ```

- No species or reaction is hard-coded: the chemistry comes from the database and from
  YAML files.
- Every module comes with its tests. Nothing is merged if the tests fail (see
  [Tests](#tests)).
- Small atomic commits, with messages of the form `type: description`
  (`feat`, `fix`, `test`, `docs`, `chore`).
- Never committed: Fortran sources, article PDFs, unpublished data.

## Tests

The suite has two levels, chosen by the environment variable `MR_TEST_LEVEL`.

| Level | What it runs | Duration (one thread) |
|---|---|---|
| `fast` (default) | Everything but the calibrations, the likelihood profiles, the sensitivity analyses and the complete run of examples 3 to 6. For these four examples it reads every configuration and campaign file and simulates one model over a short time | about 3 min with `--optimize=1` |
| `full` | The whole suite | about 10 min |

```
julia --project=. -O1 -e 'using Pkg; Pkg.test()'                        # fast
MR_TEST_LEVEL=full julia --project=. -e 'using Pkg; Pkg.test()'         # full
```

- The level is printed at the start of the run. In the fast level, each test set left to
  the full level is recorded as skipped ("Broken" in the summary), and their names are
  listed at the end.
- Before the tests, the package is precompiled when it has changed: about one minute,
  during which a small model is simulated so that the solver is compiled once for all the
  models (`src/precompile/workload.jl`). The durations above do not count it.
- `-O1` (optimisation level 1) compiles faster what is still compiled during the tests; it
  is what the fast level uses on continuous integration. The full level keeps the default
  optimisation, that of a user.
- The tests print nothing but what is unexpected. The tables that some of them can show (a
  comparison with a reference, a count of steps) are printed with `MR_TEST_VERBOSE=true`.
- Continuous integration runs the fast level on Julia 1.10 on every push to `main` and
  every pull request, and the full level on Julia 1.10 and on the latest release on a
  version tag, once a week, and on a manual run that asks for it.
- The weekly run, on the public repository, imposes a kernel of the linear algebra library
  that is not the native one of the machine (`OPENBLAS_CORETYPE=Prescott`): the last
  digits of a simulation depend on that kernel, so on the processor, and a test that
  passes on one machine only is found within the week. A manual run can ask for the same
  kernel. Locally: `OPENBLAS_CORETYPE=Prescott MR_TEST_LEVEL=full julia --project=. -e
  'using Pkg; Pkg.test()'`.
- A test of a simulation never asserts a number of steps, nor a number of points chosen
  by the step control, nor a strict equality between two computations that do not take
  the same steps: all depend on the machine. The points fixed by the user or by the model
  (`saveat`, imposed times, times of events) can be counted. A test compares physical
  quantities, with a criterion tied to the tolerance of the solver (ten times the
  relative tolerance, in the existing tests) and written next to it.

**Before a pull request that touches the package or the examples**, the full level is run
locally and its result is written in the body of the pull request.

### Stored results of the examples

The full level compares the objectives of the stored calibrations of the examples with
their recomputed values at 1e-4 in relative. A closer comparison, to 13 digits, only
holds on one machine with one kernel of the linear algebra library: from one kernel of
OpenBLAS to another, the objectives differ in their sixth digit. To check that a change
moves no result, run before and after it, with the kernel fixed and at the default
optimisation level of Julia (no `-O1`: the optimisation level changes the last digits
too):

```
OPENBLAS_CORETYPE=HASWELL julia --project=. tools/regression/objectives.jl > before.txt
OPENBLAS_CORETYPE=HASWELL julia --project=. tools/regression/objectives.jl > after.txt
diff before.txt after.txt
```

Any kernel that the processor supports will do (`HASWELL`, `SKYLAKEX`, `ZEN`, `PRESCOTT`,
...), provided it is the same for both runs.
