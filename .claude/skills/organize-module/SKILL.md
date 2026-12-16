---
name: organize-module
description: Reorder the functions and classes of a Python module in src/enzyme_kinetics and add section headings so the flow is scannable, without changing behavior. Use when asked to "organize methods in <file>", "organize <file>", "reorder functions", "group these functions", "add section headings", or to make a module easier to navigate, even when no heading style is mentioned. Moves code only; it does not rewrite, rename, or split it.
---

# Organize a module

The goal is a file a reader can scan top to bottom: headings that name the steps of the
work, in the order the work happens. Only the position of code changes, so the diff can be
trusted without rereading every function.

src/enzyme_kinetics/forks/clean.py is the model for the heading style: a title line between
two banner lines of `# ` and 75 dashes, 77 characters wide. The older 71-character banners in
analysis/analyze.py and calibration/calibrate.py are a different style: when organizing
those modules, delete them as the script reports them (step 3).

## 1. Read and take a baseline

- Read the whole module, forks/clean.py, and any module the user names as a model.
- Copy the module to the scratchpad directory, to compare against afterwards. The working
  tree often holds uncommitted work, so git cannot stand in for this copy.
- Run `uv run pytest tests/<package>` and note what already fails. Without this, a failure
  that was there before looks like damage from the move. The project has no test suite yet;
  if `tests/<package>` does not exist, say so and rely on the import check and the script's
  own comparison in step 3.
- A test file for the module that already fails to import, for example on a name that has
  since been removed, checks nothing. When the fix is obvious, copy it to
  `tests/<package>/test_tmp_<module>.py`, fix only the broken names in the copy, and run
  the copy now and again after the move. Then delete the copy and leave the original as it
  is. When there is no obvious fix, skip this and say so in the report.

## 2. Choose the sections

Find the main entry point and read what it calls, in order. Those steps are the sections.

1. Header, left as it is: module docstring, imports, `__all__`, constants, type aliases.
2. Result and option types.
3. One section per step, in call order.
4. The stage function and public entry points, last.

- Put a private helper just above the first function that uses it, in the same section.
- A helper belongs with its subject, not with its caller: a function that computes the
  kcat/Km covariance goes under derived constants, not under the fit that calls it.
- Title each section with a short noun phrase for what it does, such as "Model equations"
  or "Peak ID canonicalization". Titles such as "Helpers" or "Private functions" tell a reader nothing about
  the flow.
- A section with one function is fine when that function is a step of its own.
- A module with no entry point, such as a set of utilities, is grouped by subject, with
  the basic ones first.

## 3. Move the code

Use the bundled script rather than retyping functions, which risks silent edits in a long
file. Write the layout as JSON in the scratchpad directory:

```json
[
  ["Result types", ["FitResult"]],
  ["Model equations", ["michaelis_menten", "hill_equation"]]
]
```

```bash
uv run python .claude/skills/organize-module/scripts/reorder.py <module.py> <layout.json>
```

The layout must name every top-level function and class once, and every statement that
sits between definitions. The script writes the headings, replaces any it wrote before,
and checks that no definition or comment changed. Comments move with the definition below
them and keep their spacing, so leave commented-out code and TODO notes as they are. The
script prints each standalone comment it carried; if one is an old heading in another
style, delete it.

A statement between definitions that binds one name, such as a constant, a module
variable, or a `type` alias, is named in the layout like a definition. Place it below
every definition it is built from: a lookup table built from an enum goes right after the
enum, in the same section. A docstring string right under such a statement moves with it.
A statement that uses no definition can go in the header instead; move it there by hand.
The script stops without writing on a statement that binds no single name, such as a bare
call or an `if` block. Move that to the header by hand, then run it again.

Methods inside a class are not handled by the script. Move those with Edit.

## 4. Check

```bash
uv run ruff format <module.py>
uv run ruff check <module.py>
uv run python -c "import enzyme_kinetics.<package>.<module>"
uv run pytest tests/<package>
```

The import matters because default values, decorators, and base classes are evaluated
when the module loads, so moving a definition below one of those uses breaks it.

Compare the test result with the baseline. If tests could not run, say that the move is
not verified by tests and why; leave unrelated failures unfixed.

## 5. Report

- The sections and what each holds, as a short table.
- Any function that changed groups in a way the user may not expect.
- What was checked, and what was already failing.
- Stale text the move exposed, such as a module docstring that lists a function that no
  longer exists or lists them in the old order. Report it and ask. If the user agrees,
  use the `docstrings` skill.
