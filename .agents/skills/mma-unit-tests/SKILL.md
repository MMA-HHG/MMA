---
name: mma-unit-tests
description: "Run, interpret and write the pytest tests of MMA's core modules (CUPRAD, CTDSE, Hankel), including the reference datasets managed with git-annex. Use after building MMA or changing a core module, when tests fail or are skipped, when new numerical functionality or a bug fix needs a test, and whenever someone asks how to test MMA, even if pytest is not mentioned."
metadata:
  mma-status: maintained
  mma-track: core
  mma-owner: maintainers
---

# Run and write MMA's tests

## Authoritative sources

- Running the tests, their options and markers, and the reference datasets: [README.md, Running unit tests](../../../README.md#running-unit-tests).
- The tests themselves: `CUPRAD/tests/`, `1DTDSE/tests/` and `Hankel/tests/`, with the shared fixtures in `conftest.py` and the configuration in `pytest.ini` at the repository root.

## Running tests

1. Choose the scope. While working on a module, run its tests; before a pull request, run the whole suite: `mma-test` in the Docker container, `pytest -v` from the repository root elsewhere.
2. Check that the builds the tests need exist: the CUPRAD executables and the CTDSE dynamic library. Point the tests to builds elsewhere with the options in the README.
3. By default, missing reference datasets are fetched with `git annex get`. Without network access, use `--datasets=local`; tests whose datasets are absent are then skipped.
4. Read the summary line. A skipped test has not passed: report every skip with its reason, such as a missing build, MPI or dataset.

## Writing tests

1. Add a test for new numerical functionality and for every bug fix, in the module's tests directory. Follow the existing tests and reuse their fixtures.
2. Test the actual computation: compare it with a reference dataset or an analytic result, with a stated tolerance. Do not replace numerical code with mocks; a mocked computation proves nothing about the physics.
3. Mark tests that need a reference dataset with `@pytest.mark.dataset`, and tests that need MPI or run long with `mpi` or `slow`; the markers are defined in `pytest.ini`.
4. The README explains how to fetch datasets, not how to publish new ones. Before a test depends on a new dataset, ask the maintainers how it will be published.

## Pitfalls

- Reference data and test tolerances change only in their own commit, with a justification, and never just to make a failing test pass (`AGENTS.md`, Repository rules).
- The default test run covers the core modules only; the tests of the AI support run with `pytest ai -v`.

## Report

The commands run; the numbers of passed, failed and skipped tests, with the reason for every failure and skip; the tests added or changed; and what could not be run.
