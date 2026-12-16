---
name: name-modules
description: Suggest new names for the Python modules (files) of a package in src/enzyme_kinetics, say which are worth renaming, and carry out the renames the user picks, updating callers, docs, and tests. Use when asked to "suggest alternative names for each module in enzyme_kinetics/core/", "what should I call derive.py", "is this module well named", or to rename or move a .py module, even if the user only names a package or a file. For names of functions, parameters, or fields inside a module, use name-identifiers instead.
---

# Name modules

A module name is a promise about what a reader will find in the file. Most names in a
settled package already keep it, so the useful answer says which few don't, and what a
rename would cost. A table of alternatives with no verdict leaves the user to do that work.

Suggesting is read-only. Rename only the modules the user names or approves.

## 1. Survey

```bash
uv run python .claude/skills/name-modules/scripts/survey.py src/enzyme_kinetics/<package>
```

It prints, for each module in the package and its subpackages: size, docstring summary,
public names, and who imports it. Then names used more than once under `src` (today
`analyze`, `arguments`, and `calibration`), and any mismatch in a lazy `_EXPORTS` table if a
package adds one. A mismatch is a bug whatever happens to the names, so report it.

To name modules across the whole project, start with one line per module, which shows
clashes that surveying one package at a time misses, then survey the packages in question:

```bash
uv run python .claude/skills/name-modules/scripts/survey.py src/enzyme_kinetics --brief
```

The summary is enough for most modules. Read the file itself when its docstring is
missing or vague, or disagrees with its public names.

Also read:

- `references/conventions.md`, the naming rules and the decisions already made.
- docs/PROJECT_OVERVIEW.md, the "Module Map" and "Import dependencies"
  sections, for the package vocabulary and what each module holds. A name should use its
  terms. Read it before proposing anything.
- `git log --follow` on the module, and `CHANGELOG.md` if the project has one, for earlier
  renames (`core/calibration.py` moved to `excluded/fitting.py`, for example).
- Suggestions made earlier in this conversation for other packages, so that two packages
  don't end up with the same new name.

## 2. Judge each name

A name is worth changing when one of these holds:

| Problem | Example from enzyme_kinetics |
|---|---|
| Says nothing about the contents | a module named `utils` or `helpers` |
| Reads as a different module or stage | `cli/calibration.py` runs the calibrate pipeline while `calibration/calibrate.py` fits the curve, so the two read as swapped |
| Easy to confuse with a sibling | `analysis/analyze.py` beside `cli/analyze.py` in a traceback |
| Contradicts the package vocabulary or the docs | `core/derive.py` holds `derive_constants` and `KineticConstants`, while docs/PROJECT_OVERVIEW.md calls the step "derived constants" |

A name that is only less precise than it could be is not enough. Conventions such as
`arguments`, `models`, `main`, and `__main__` carry meaning across projects.

Good alternatives:

- name the main thing the module holds or does, in the package vocabulary;
- follow the siblings' form (plural nouns for model and helper modules, a common suffix
  for modules of one role such as stages);
- don't collide with a module in another package that a reader would confuse it with,
  with a name the package exports, or with the standard library;
- keep the leading underscore of a private module.

## 3. Report

One table with a row for every module except `__init__.py`:

| Module | Contents | Alternatives (best first) | Rename? | Preference |
|---|---|---|---|---|

- **Alternatives:** 3 to 5, even for a module that should keep its name.
- **Rename?:** `Yes`, `Optional`, or `No`.
- **Preference:** the new name, or "keep".

Order rows by verdict, `Yes` first. After the table give:

- **Why:** one bullet for each `Yes` and `Optional`, with the drawback if there is one.
- **Cost:** what a rename touches, from the survey's importers. Say if code outside the
  package imports the module by path, since that makes the rename breaking.
- **Found along the way:** export mismatches or stale docs, if any.

End by asking which renames to make. When the user declines one, record it in
`references/conventions.md`.

## 4. Rename

Do this only for the modules the user chose, using your preferred name unless they gave
one.

**Baseline.** The working tree often holds uncommitted work and failing tests, so record
the result of the whole suite before touching anything (if `tests/` does not exist yet,
record `uv run python -c "import enzyme_kinetics.<package>.<old>"` instead):

```bash
uv run pytest -q -p no:logging --continue-on-collection-errors > <scratchpad>/before.txt 2>&1
```

**Preview.** Point the script at the package that directly holds the module:

```bash
uv run python .claude/skills/name-modules/scripts/survey.py src/enzyme_kinetics/<package> --rename <old> <new>
```

It lists the files it would move with `git mv` (the module, and its test file when that is
unambiguous), the edits it can make safely, and the lines to review by hand. Read both
lists. Then run the same command with `--apply`.

**Review by hand.** The script leaves a bare name alone because it may mean something
else: `calibration` is a package, a CLI module, and the word for the fit itself. Edit the
lines that mean the module, in particular the "Module Map", "Import dependencies", and
"Data Flow" sections of docs/PROJECT_OVERVIEW.md and the module references in README.md. Prose
such as "the derived constants" describes the result; leave it.

Leave records of the past as they are: older changelog entries, `excluded/`, and review
reports. If the project has a `CHANGELOG.md`, add the rename to its `[Unreleased]` section.
Add a row to `references/conventions.md`.

**Verify.**

```bash
uv run ruff check --select I --fix <changed .py files>
uv run ruff check <changed .py files>
uv run ruff format --check <changed .py files>
uv run pytest -q -p no:logging --continue-on-collection-errors > <scratchpad>/after.txt 2>&1
```

New names change import sort order, hence the first command. Compare the sets of
`FAILED` and `ERROR` lines, not only the totals. Then search for the old names once more;
only records of the past and lines you chose to keep should remain:

```bash
uv run python .claude/skills/name-modules/scripts/survey.py src/enzyme_kinetics/<package> --refs <old>
```

Don't commit. Report what moved, what was updated, the test comparison, and that `git mv`
left the renames staged while the content edits are not.
