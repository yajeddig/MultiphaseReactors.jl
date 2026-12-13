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
- Every module comes with its tests. Nothing is merged if the tests fail.
- Small atomic commits, with messages of the form `type: description`
  (`feat`, `fix`, `test`, `docs`, `chore`).
- Never committed: Fortran sources, article PDFs, unpublished data.
