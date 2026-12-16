---
name: error-messages
description: Audit and revise the messages of raised exceptions in src/enzyme_kinetics so each says what went wrong, shows the offending value, and tells the user how to fix the input. Use when asked to "audit error messages", "improve the errors in <package>", "make this error clearer", "what does this ValueError mean to a user", "check raise messages", or when an error message is vague, has no value in it, or gives no fix, even if the user names only one file or one exception. Changes message text only, never exception types or control flow. Not for logging calls (loguru warnings) or docstrings (docstrings skill).
---

# Audit and revise error messages

A user of enzyme_kinetics sees an error message when an input CSV, option, or table is wrong,
usually from the `pipeline`, `analyze`, or `calibrate` command line and with no wish to read the
code. A good message lets them fix the input on the next try. Many messages in
src/enzyme_kinetics state the problem and the value but give no fix, so the job is to find the
ones that fall short and change only those. Rewriting good messages makes the diff noisy and can
break tests that match message text.

## The bar

A message for user input has three parts, usually as two or three sentences:

1. **Problem**: what is wrong, in the user's terms (a file, a column, an option, a peak ID,
   a compound label), not the code's.
2. **Value**: the offending value with `!r`, and, when it helps the user choose, what is
   available instead: the table's columns, the fitted peak IDs, the known compounds.
3. **Fix**: an imperative sentence naming something the user can actually do: "Call fit()
   first", "Use one of the known compounds: [...]". A semicolon clause also works ("...; drop
   or rename one."). Explain the why in a clause when the rule is not obvious, such as why a
   calibration needs two valid standards.

End every sentence with a period. Prefix the file path when the message comes from reading one
of several input files (the assay CSV versus the `--calibration-path` standards CSV):
`f"{path}: ..."`.

Good:

```python
raise ValueError(
    f"version_floor must fall between 1 and {_MAX_VERSION}, got {self.version_floor}.",
)
```

Weak, and its revision:

```python
raise KeyError(f"Missing required columns: {sorted(missing)}")
# becomes
raise KeyError(
    f"{path}: missing required columns {sorted(missing)}; found {list(df.columns)}. "
    "Export the PeakAnalyzer analysis CSV with substrate_conc, peak_id, mean, std, and "
    "count columns.",
)
```

Not every raise needs all three parts. Use judgment by audience:

- **User input** (assay and standards CSVs, CLI options, peak IDs, compound labels): all
  three parts.
- **Internal invariants** (the alias collision check in `core.compounds` run at import, a
  `FitResult` property asked for the wrong `model_type`, an unreachable `case _:` branch):
  problem and value are enough. A fix is welcome but low
  priority; the reader is a developer. An unreachable branch can still name its choices
  cheaply from the same constant the earlier check uses.
- **A value with nothing to show** ("At least two valid calibration points are required."):
  no value is needed; the fix still is.

Leave these alone: bare `raise` and `raise exc` re-raises, `raise ... from exc` wrappers whose
own text is already good, `SystemExit`, and the `AttributeError` of a module-level
`__getattr__`, which uses Python's standard wording.

## 1. Read the rules and take a baseline

- Read the docs/PROJECT_OVERVIEW.md sections on the modules in scope. Its vocabulary applies to
  message text too: "peak ID", "compound", "standards CSV", "calibration", and the column names
  `substrate_conc`, `peak_id`, `mean`, `std`, `count` as defined in `core.preprocess`.
- Library code names keywords; only `cli` names command-line flags. When a library message
  needs to point a command-line user to the flag, add it in parentheses after the keyword:
  `Add the prefix to peak_prefixes (--peak-prefixes on the command line).`
- Run `uv run pytest tests/<package>` for each package in scope, if tests exist, and note what
  already fails.
  The working tree often holds uncommitted work with failures of its own; without a baseline
  they look like damage from your edits. Do the same for `uv run ruff check <files>`. If ruff
  reports long lines all through files you have not touched, the configured line length may
  not match the code; check `[tool.ruff]` in pyproject.toml and judge your edits by the width
  the code uses, and say so in the report.

## 2. List the raises

```bash
uv run python .claude/skills/error-messages/scripts/list_raises.py [ROOT ...] --weak
```

ROOT defaults to src/enzyme_kinetics and may be a package or a file. Without `--weak` it prints every
raise; with it, only flagged ones. The flags are hints, not verdicts:

- `indirect`: the text is built elsewhere: a helper call, a message variable, or an exception
  class with its own `__str__`. Read the builder once; if it is good, every raise through it
  is good.
- `no-value`: no interpolated value. Often fine ("At least two valid calibration points are
  required.").
- `no-fix`: one sentence or clause. Check whether the sentence itself already says what to do.
- `no-period`: missing final period. Fix it only when you are editing the message anyway or
  the user asked for consistency; alone it is the smallest problem.

Then read the unflagged list quickly too. A message can pass every heuristic and still give a
vague fix, such as "check the input".

## 3. Check each candidate before rewriting

- **Find the real fix.** Read the caller to see where the bad value comes from and which
  option or keyword controls it. Suggest only what exists: before writing "or pass
  --peak-prefixes", confirm the command exposes that flag. A fix the user cannot apply is worse
  than none.
- **Find what matches the text.** Search tests, docs, and src (Grep) for a distinctive phrase
  of the old wording. `pytest.raises(..., match=...)` patterns are regular expressions matched with `re.search`.
  Keep a matched phrase in the new text when it reads naturally; otherwise update the pattern
  in the test. Docstring `Raises:` sections, README.md, and docs/PROJECT_OVERVIEW.md sometimes describe a message ("The
  message starts with the file path"); keep them true.

## 4. Revise

- Change message text only. A different exception type, a new check, or a moved raise changes
  behavior; if one seems needed, propose it in the report instead.
- Keep the f-string style the file uses (`{value!r}`, `{list(columns)!r}`), and the line width
  the surrounding code uses.
- Reuse the constants the code already has for choices (`Compounds.values()`,
  `COMPOUND_PREFIXES`, `_MAX_VERSION`), so the message cannot drift from the check.
- Fix wording slips while there (for example "between 0 - 10 µM" becomes "between 0 and 10
  µM").

## 5. Check

```bash
uv run ruff check <changed files>
uv run ruff format --check <changed files>
uv run pytest tests/<package>
```

Compare with the baseline. A new failure in a test that matches message text means a pattern
needs updating or the phrase should be kept; any other new failure means something besides
text changed, so look again.

## 6. Report

- Each revised message: file:line and old text, then new text, with one line on what was
  missing (value, fix, or why).
- Tests or docs updated to match.
- What was reviewed and left alone, grouped by reason (already good, builder is good,
  conventional), so the user can see the audit covered everything.
- Proposed changes beyond text (a different exception type, a missing check, a fix that needs
  a new option), for the user to decide.
- What was checked, what already failed before the edits, and any tool config mismatch.

When the user asks only to check, audit, or review without "fix" or "revise", report the
candidates with proposed wording and change no files.
