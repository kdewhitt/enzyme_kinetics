---
name: tidy-tests
description: Update one test package under tests/ and its README.md so both match the current code in src/enzyme_kinetics, removing legacy, shim, snapshot, and dead tests and helpers. Use when asked to "update tests/<package>", "clean up the tests for <package>", "remove legacy or shim tests", "remove stale tests", "refresh tests/<package>/README.md", or "is the test README current", even when only the README or only the legacy tests are named. Not for writing new tests to raise coverage (pytest-suite) or for refactoring source modules (refactor-module).
---

# Tidy a test package

The goal is a test package that tests only what `src/enzyme_kinetics/<package>` does now,
and a README that a reader can trust without opening the tests. Removing a test loses
coverage for good, so remove only what you can name a reason for, and keep everything else.

Test packages mirror the source packages: `tests/analysis`, `tests/calibration`,
`tests/cli`, `tests/core`, and `tests/forks`. The project has no test suite yet (docs/PROJECT_OVERVIEW.md
"Known Gaps"); if `tests/<package>` does not exist, say so and stop, and offer the
`pytest-suite` skill instead. Until a package has a tidied README, step 4 gives its
structure.

## 1. Take a baseline

- Read the docs/PROJECT_OVERVIEW.md sections on `<package>`, the package's `__init__.py`, and
  `tests/<package>/README.md`.
- Run `uv run pytest tests/<package> -q` and `uv run ruff check tests/<package>`. Note
  what already fails, so failures from before are not taken for damage done here.
- Run `git status -- src/enzyme_kinetics/<package> tests/<package>`. The working tree often holds
  uncommitted work. Never revert or stage it.

## 2. Find the candidates

Survey the package before judging any single test:

```bash
grep -nE "^def |^class |^__all__|^    def [a-z]" src/enzyme_kinetics/<package>/*.py
grep -rhoE "^from enzyme_kinetics[^ ]* import .*|^import enzyme_kinetics.*" tests/<package> | sort | uniq -c
grep -rniE "legacy|shim|deprecat|compat|alias|backward|former|renamed|DeprecationWarning" tests/<package>
uv run python .claude/skills/tidy-tests/scripts/unused_helpers.py tests/<package>
```

To find names that have been removed or renamed, compare the tests at HEAD with the
working tree: `git show HEAD:tests/<package>/<file>`, and `git log --oneline -5 -- <paths>`.

Sort each candidate into one of these groups:

| Remove | Keep |
| --- | --- |
| A test of an old import path, alias, re-export shim, or deprecated name kept for compatibility, such as `enzyme_kinetics.core.calibration` (moved to `excluded/fitting.py`) | A test that calls a private name because the public one wraps it, such as `_select_and_fit` under `KineticAnalyzer.fit()` |
| A test that only checks a constant's value or a dataclass's field list or repr, when a behavior test already uses that constant | A test that patches a private setting to simulate a platform, such as `_WINDOWS_RESERVED` or `_MAX_VERSION` in `forks.filenames` |
| A helper, fixture, or corpus that nothing uses (the script lists them) | A test that checks a documented platform split, even through a private constant |
| A skip or xfail for a bug or a missing file that no longer exists | A skip that depends on the machine, such as an optional engine or a case-insensitive filesystem |
| A duplicate of another test with no new input | A metamorphic or round-trip test of a documented property |

A test that fails only because a name was renamed is not legacy: fix the name and keep
the test. When there are no legacy or shim tests, say so plainly. Do not remove
legitimate tests just to have something to show.

## 3. Remove

- Remove each candidate with Edit, along with any imports and helpers it was the only user
  of. Then run the script again, because a removal can leave a helper unused.
- Never delete a whole test file without asking. Tell the user what it covers and whether
  another file covers that too.

## 4. Rewrite the README

Check every claim in the old README against the code and the tests, and drop what is not
true now. Claims that often go stale:

- Features the source no longer has, such as callbacks or a removed function.
- Test counts and pass/fail totals. Leave counts out of the README: they go stale on the
  next change.
- Platform markers, skips, and fixtures that no test uses any more.
- A history of earlier reviews ("moved", "was removed", "now asserts"). The README says
  what the tests do, not how they got that way.

Give the README these sections:

1. A one-paragraph scope: what the tests target and which inputs they use.
2. A map: `| Source | Test files | Responsibilities |`, one row per test file, in the order
   of the source modules.
3. Integration tests: what they read, write, and check, and their marker.
4. Shared helpers: each support module and conftest fixture, and what uses it.
5. Conventions: deliberate choices a reader might question, such as private access,
   synthetic data generated from a known Michaelis-Menten curve, or fit tolerances.
6. Optional and platform-dependent coverage: each skip and its condition.
7. The command to run the suite.

Use the vocabulary in docs/PROJECT_OVERVIEW.md. Name a skip only after grepping for
it (`grep -rn "skip\|skipif\|importorskip" tests/<package>`).

## 5. Check

```bash
uv run pytest tests/<package> -q
uv run ruff check <edited files>
uv run ruff format --check <edited files>
```

The pass count should fall only by the number of tests you removed, and nothing should
newly fail. Fix lint only in the files you edited. Lint that was already in other files
belongs in the report, not in this change.

## 6. Report

- The tests and helpers you removed, each with its reason, or a plain statement that there
  were no legacy or shim tests.
- The README claims that were wrong, in a short list.
- Test results compared with the baseline.
- Problems you found and left alone, such as earlier lint in files you did not edit. End
  with one question offering to fix them.

Never commit. The user approves each commit.
