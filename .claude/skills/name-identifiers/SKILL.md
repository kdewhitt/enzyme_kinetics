---
name: name-identifiers
description: Suggest clearer names for the functions, parameters, result fields, constants, and module-level tables of one Python module in src/enzyme_kinetics, priced by how many places outside the package use each name, with the names that look wrong but should stay. Use when asked to "suggest better names" for what is inside a module, "is this function well named", "what should this parameter be called", or to check identifiers against the package vocabulary, even if the user names only one function. refactor-module calls it for its names step. Read-only unless the user picks renames. Not for naming the module files themselves (name-modules).
---

# Name identifiers

A good report names the few identifiers worth changing, says what each rename would cost,
and lists the names that look wrong but should stay. Rename nothing unless the user asks.

## 1. Gather

When refactor-module calls this skill, it has already read the module, the vocabulary in
docs/PROJECT_OVERVIEW.md, and searched for callers: reuse that, and skip to step 2.

Otherwise:

- **The module:** read the whole thing.
- **Vocabulary:** read the sections of docs/PROJECT_OVERVIEW.md that cover the
  module: "Module Map", "Units of Measure", "Key Design Decisions", and "Kinetic Models". It
  fixes the terms (peak ID, compound, velocity, calibration, Vmax, Km, k_half, kcat) and the
  unit of each name.
- **Callers:** grep `src/`, `tests/`, README.md, and docs/PROJECT_OVERVIEW.md for every public
  name. Also check the re-exports in `src/enzyme_kinetics/<package>/__init__.py` (`calibration`
  and `forks` re-export their public names) and the `[project.scripts]` targets in
  pyproject.toml.

## 2. Suggest names

Give a table covering functions, their parameters, result fields, and the constants and module-level tables they use. Include a private helper or local variable when its name misleads. Rename nothing unless the user asks.

| Current | Suggested | Why | Uses outside |
|---|---|---|---|

- **Uses outside:** the number of lines in `src/`, `tests/`, README.md, and docs/PROJECT_OVERVIEW.md outside the module's package that use the name, from the caller search in step 1, or 0. It prices the rename: a private name costs nothing, while a name in the package's `__all__` reaches the CLI and docs, and a `KineticConstants.to_dict()` key or CLI flag reaches files and scripts users already have.
- **Order:** most serious first. Names that contradict the vocabulary or mislead come first, then names out of step with their neighbors, then minor ones.

A good name:

- uses the package vocabulary, for example the verbs fit, derive, canonicalize, and extract, and the model names `mm`, `hill`, `tmm`, `si`, `lb`;
- carries its unit when the unit is ambiguous, as `enzyme_conc_um` and `reaction_time_seconds` do;
- matches the names of neighboring functions, and of sibling parameters (if the others are named after their option group, `options` is the odd one out);
- says what the thing returns or does.

A caller or test that already uses a different name is evidence: say which side should change. Keeping a current name is a valid row when the other side is the one that's wrong.

Flag vague names such as `data`, `df`, `builder`, `computed`, `process`, and `handle`. Also flag where docs/PROJECT_OVERVIEW.md no longer matches the code.

These problems don't show in a list of names. Check for each:

| Problem | Example from enzyme_kinetics |
|---|---|
| Means a different unit under the same name. Check every identifier, private ones and locals included, against "Units of Measure" in docs/PROJECT_OVERVIEW.md | `rxn_time` is minutes in `KineticArgs` (`--rxn-time`) but seconds in `core.preprocess.prepare_velocity` and `extract_peak_data` |
| Reuses a package term for something else in the same scope | `calibration` names the package, the `cli/calibration.py` module, and the `Calibration` result, while `calibrate.py` holds the fitting code |
| Says something the contents don't | `is_calibrated` in `KineticAnalyzer.plot` changes only labels and point conversion; no calculation depends on it |
| A mapping and its reverse, or two tables over the same keys, named on different patterns | `_COMPOUND_ALIASES` (member to aliases) sits next to `_COMPOUNDS_LOOKUP` (normalized label to member) |
| Breaks a pattern its siblings keep | `save_calibration(nice=...)` for the option the CLI calls `pretty`; `kcat_km_M` and `kcat_km_std_M` carry a capital unit suffix where every other field is lower snake_case |

For a constant whose value is written to files or used as a column name, suggest renaming the constant, not the value: a new value breaks the files already written. Also grep for the value as a string literal. A module that spells out the value instead of importing the constant, such as `"substrate_conc"` and `"peak_id"` in `cli/analyze.py` instead of `core.preprocess.SUBSTRATE_CONC` and `PEAK_ID`, would be missed by a rename. List each one under the names table.

Under the names table, also list the names that look wrong but should stay, each with the reason, so they aren't raised again. A name that mirrors an outside source stays, such as a column constant named after a PeakAnalyzer output column (`MEAN` for `mean`), `STD` for pandas' `std`, or `popt`, `pcov`, and `perr` from `scipy.optimize.curve_fit`.

## 3. Report

When called from refactor-module, hand back these three parts for its report. Otherwise
give them as the answer:

```markdown
**Suggested names**: the table.
**String literals**: each place that spells out a constant's value instead of importing it.
**Names left as they are**: each, with the reason.
```

When answering on its own, end with a single question: which renames to apply.

## 4. Apply the renames the user picks

Rename only the names the user picks. Update every use found in step 1, the package
`__init__.py` re-exports and `__all__`, README.md, docs/PROJECT_OVERVIEW.md, and tests; then run ruff on the changed files and the tests of every
package that uses the name.
