---
name: refactor-module
description: Refactor one Python module in src/enzyme_kinetics for performance and readability while keeping its behavior. Write pytest characterization tests first, simplify overengineered code, settle its TODO comments, suggest clearer names, and end with a menu of further options for maintainability, extensibility, and efficiency. Use when asked to "refactor plots.py", "clean up" or "simplify" a module, make a module faster or more readable, "address the TODOs" in a file, or when the user says a module is overengineered, even if they don't mention tests or options. Not for moving code only (organize-module), docstring-only work (docstrings), naming only the functions, parameters, or fields in a module (name-identifiers), or naming the module files themselves (name-modules).
---

# Refactor a module

A finished refactor leaves three things:

- **Code:** smaller and plainer, with the same behavior. The only exception is a bug you report.
- **Tests:** they pin that behavior, so the next change is safe.
- **A report:** it lets the user choose the next step. Renames and larger restructurings usually reach the CLI, docs, and other packages, so suggest them instead of applying them.

Don't hand off to the `refactor` or `kgd-refactor` skills; this skill is the whole process.

If the user names a focus (performance, readability, maintainability, extensibility, efficiency), weight the work and the options toward it. Otherwise aim for readability and the removal of overengineering, and measure any performance claim.

## 1. Read before changing anything

- **The module:** read the whole thing, and list its TODO comments.
- **Project rules:**
  - docs/PROJECT_OVERVIEW.md: "Module Map" and "Units of Measure" for the vocabulary and units, "Import dependencies" for where the module sits in the layering (`core` imports nothing from `analysis`, `calibration`, `cli`, or `forks`), and "Key Design Decisions" and "Known Gaps and Inconsistencies" for the invariants and known issues.
  - README.md, for the user-facing options and output files.
  - The code-style models in src/enzyme_kinetics/core/derive.py and src/enzyme_kinetics/forks/clean.py.
- **Callers:** grep `src/`, `tests/`, README.md, and docs/PROJECT_OVERVIEW.md for every public name. Also check the re-exports in `src/enzyme_kinetics/<package>/__init__.py` (`calibration` and `forks` re-export their public names) and the `[project.scripts]` targets in pyproject.toml.
- **Result attributes:** for each type the module returns, check that every attribute callers and tests read still exists on it. A grep for the function name doesn't show `KineticPlots` reading `analyzer.calibrations` or a `FitResult` property that raises `AttributeError` for the wrong `model_type`.
- **Indirect tests:** grep `tests/` for the module's log messages, output file suffixes (`_kinetics.csv`, `_lineweaver_burk.png`), and `KineticConstants.to_dict()` keys. Tests elsewhere often assert on these. The project has no test suite yet, so when `tests/` is missing, say so and rely on the snapshot and old-against-new checks.
- **Collaborators:** check what the functions it calls actually return by running a few lines of code. Don't rely on their docstrings. A docstring that says a function keeps the input's column names can be wrong, and tests built on it fail for the wrong reason.

## 2. Take a baseline

The working tree often holds uncommitted work, so git can't stand in for the baseline. Keep it in the scratchpad directory:

```bash
cp src/enzyme_kinetics/<package>/<module>.py <scratchpad>/<module>.orig.py
uv run pytest tests/<package> -q > <scratchpad>/baseline.txt 2>&1   # note what already fails
uv run python .claude/skills/refactor-module/scripts/public_api.py enzyme_kinetics.<package>.<module> --private > <scratchpad>/api.before.txt
```

Record why each test fails, not just how many do. DEBUG records bury the causes, so pull them out:

```bash
uv run pytest tests/<package> -q -p no:logging 2>&1 | grep -E "^E " | sort | uniq -c
```

A failure that stops a run partway, such as an error in a later step, also hides every line after it. Note which branches of the module no passing test reaches.

For a function that writes files or logs (a pipeline runner, `export_csv`, `plot`, `save_calibration`), also take a golden snapshot:

1. Copy `scripts/snapshot_template.py` to the scratchpad.
2. Fill in its `exercise()` with two or three calls that cover the main branches.
3. Run it into `snap/before`.

It records the files written (name, rows, columns, content hash) and the log records (level, message, function). Pure functions don't need it, because the tests cover them.

## 3. Write characterization tests first

Put them in `tests/<package>/test_<module>.py`, and extend that file if it already exists. They must pass on the original code before you change anything. They're the proof that the refactor kept behavior.

- **Data builder:** put a small one at the top of the test file, in the input's naming style (the PeakAnalyzer columns `substrate_conc`, `peak_id`, `mean`, `std`, `count`). Choose numbers that make a mistake visible. For example, generate `mean` from a known Michaelis-Menten curve (Vmax 10, Km 50 µM) so a fit that drifts shows in the result, and give two peaks different scales so mixing them shows.
- **Coverage:** test through the public functions, not private helpers, so the tests outlive the refactor. Cover each public function and its edge branches:
  - empty input, a missing column, and `None` options;
  - each error, with `pytest.raises(..., match=...)` (ruff's PT011 needs the `match`);
  - files written under `tmp_path`, with `PathBuilder` versioning (`_v2`) and `--overwrite`;
  - the log records and their messages;
  - calibrated and uncalibrated paths, since units change between them.
- **Log records:** the package calls `logger.disable("enzyme_kinetics")` on import, so enable it in the fixture and capture records with a sink at DEBUG. With no sink attached, a log call with a bad placeholder never formats, so tests can't catch it:

  ```python
  @pytest.fixture
  def records():
      captured: list[dict] = []
      logger.enable("enzyme_kinetics")
      sink = logger.add(lambda m: captured.append(m.record), level="DEBUG")
      yield captured
      logger.remove(sink)
      logger.disable("enzyme_kinetics")
  ```

- **A test that exposes a bug:** don't write the bug into the test. If the fix is small and plainly right, fix it and say so in the report. Otherwise mark the test `xfail` with a reason, and report it.
- **The tests can fail:** once they pass, break one line of the module on purpose, confirm a test fails, and restore the line. If none fails, strengthen the tests before refactoring.

## 4. Refactor

Work in small steps, and run the new tests after each one.

A small diff is a valid result for a module that is already clean. Revert an edit that only moves code around, and say in the report if you delete commented-out code, which may be parked work.

**Signs of overengineering, and what to do about them:**

| Sign | Move |
|---|---|
| Methods, properties, or parameters nothing uses, or a parameter every caller passes the same value | Delete them (grep `src`, `tests`, `docs`, and the CLI first) |
| Hidden fields filled in `__post_init__` that repeat another field | Derive them with a property from the source field |
| A public function that only forwards to a private one | Merge the two |
| A helper class or dataclass that carries values used once | Inline it |
| `groupby().apply()` or loops used to split a frame into a few parts | Boolean masks, or one vectorized expression |
| `.copy()` calls nothing needs, or recomputing what an earlier line had | Compute once and pass it on |
| Two objects built separately from the same options, such as reading and canonicalizing the standards CSV in both `cli/analyze.py` and `cli/calibration.py` | Build one and use it for both |
| A result object built early, then read back through it | Use the local values, and build the result at the `return` |
| Nested conditions | Early returns |
| Logic that branches on a type or kind in several places | One mapping, but only with three or more cases (see references/options.md) |

**Keep:**

- the log messages and their levels (a failed fit is a warning, not an error);
- the written file names and suffixes, and the `KineticConstants.to_dict()` column names and order;
- column cleaning at the boundary through `forks.clean.read_clean_csv` and the column constants in `core.preprocess`;
- the units of every value (docs/PROJECT_OVERVIEW.md "Units of Measure"), including the minutes-to-seconds conversion of `rxn_time`;
- the layering;
- the project conventions: Python 3.14 syntax and PEP 695 generics, Google docstrings, numbered step comments in runners, and loguru `{}` positional placeholders.

**Traps found in earlier refactors:**

- **Options copied field by field** into another call or object can drop one, which then silently takes its default. Compare the copied fields with the `*Args` model. `CalibrationArgs.overwrite` is accepted but never used, for example. Fixing such a gap changes behavior, so report it under Bugs found.
- **Sigma and covariance:** `effective_sigma` decides whether `absolute_sigma` is set, and `pcov` feeds the kcat/Km error. A cleanup that passes `sigma=None`, drops a row, or reorders `popt` changes every reported uncertainty, not just the fit.
- **Every `{}` in a loguru message** needs a matching positional argument. A mismatch raises only when a sink at that level is attached, so it slips past tests and crashes the CLI.
- **pandas won't put a string into a float column** when a test builds a broken input. Make the input broken some other way.
- **Cleanups that change behavior:**
  - `if x:` is not `if x is not None:` (0, `""`, empty containers);
  - adding or dropping a copy changes whether the caller's object is mutated;
  - swapping a list and a generator changes reuse and when errors are raised;
  - replacing `try`/`except` with a pre-check, or the reverse, changes which exception escapes;
  - column order, index, dtypes, row order, and NaN vs `None` are all output;
  - `frozen=True` or `slots=True` on a dataclass breaks attribute assignment that used to work.
- **Don't rename public names** in this pass. Suggest them in step 6. Renaming private names inside the module is fine when it helps.

**Performance:** measure, don't assume.

1. Time the old and new functions with `timeit` in the scratchpad, on data of realistic size (for example 8 peaks × 12 substrate concentrations, and a few hundred rows for CSV cleaning).
2. Profile with `uv run python -m cProfile -s cumtime` when you can't tell where the time goes.
3. Report a speed-up only if you measured it. Otherwise call the change structural and unmeasured.

Alternate old and new over several repeats and compare the minimums; treat a difference under about 5% as noise. Time any change to a per-row or per-line path, even when speed wasn't the goal.

In a module that only coordinates steps (the CLI runners), the cost is rarely in its own statements. Look for a table that two steps each build, for fits repeated on the same data, and for files written that nothing reads. Changing either usually reaches other modules, so offer it in step 7.

**TODOs:** settle each one by doing it, dropping it, or rewording it, and give the reason. When a TODO asks a design question, such as running two steps per group or running all of step one and then all of step two, weigh the options against the code:

- What work does each do, and is it different?
- What can the called functions accept? For example, does a function group by `peak_id`, or must it be called once per peak?
- What memory does each hold?
- What happens on failure? Does one failed fit drop only its peak, or stop the run? Can a later error leave some files written?
- What does each log?

Write the conclusion next to the code as a short comment that explains why, and put it in the report.

**Docstrings:** fix any docstring your change makes false, and any false statement already in the docstring of a function you edit. Check the functions it says it calls, the stated units, the stated defaults against the signature and the `*Args` model, duplicate or missing `Args:` entries, and the parameter names under `Raises:`. For anything broader, such as the module docstring's wording, offer the `docstrings` skill in the report.

## 5. Verify

```bash
uv run ruff format <changed files>
uv run ruff check <changed files>
uv run python -c "import enzyme_kinetics.<package>.<module>"
uv run pytest tests/<package> <other test files that reference the module> -q
uv run python .claude/skills/refactor-module/scripts/public_api.py enzyme_kinetics.<package>.<module> --private > <scratchpad>/api.after.txt
diff <scratchpad>/api.before.txt <scratchpad>/api.after.txt
```

- **Linting:** run ruff only on the files you changed, unless the user asked for a wider check.
- **Tests:** compare the run with `baseline.txt`, by the cause of each failure as well as the count. A failure that was there before isn't yours: list it with its cause and leave it. Say which changed lines it leaves unverified.
- **Public API diff:** every difference must be intended and reported.
- **Old against new:** if you rewrote logic (vectorized a loop, replaced a `groupby`) and the tests cover it thinly, run `<module>.orig.py` and the new module on the same edge inputs from a scratchpad script. Compare results (`assert_frame_equal` for frames), exception type and message, and whether the inputs were mutated.
- **Golden snapshot:** if you took one, run it into `snap/after`, diff the two, and explain every difference.
- **Call sites:** update those the change breaks inside the module's package and its tests. For call sites elsewhere, or a fix that isn't mechanical, ask first.

## 6. Suggest names

Invoke the `name-identifiers` skill on the module. It reuses what you gathered in step 1 (the module, the package vocabulary, and the caller search), so pass that on rather than searching again. Rename nothing in this pass; put the three parts it hands back in the report.

## 7. Offer further options

Read references/options.md. Pick three to six options that fit this module, and group them under Maintainability, Extensibility, and Efficiency (add Readability or Testability when it fits). If the user named a focus, lead with it. For each option give:

- what to change, naming the functions and files;
- what it improves;
- what it costs or risks;
- what it touches outside the module.

Mention an option you advise against only when the user is likely to expect it, such as a registry or plugin layer, and say why not (for example, one implementation doesn't need an interface).

## 8. Report

```markdown
<One or two lines: what changed, the number of tests, and whether they pass.>

**Changes**: one bullet per change, with why.
**Behavior changes**: each one, including changed log or error text, or "None".
**TODOs**: each, with the decision and the reason.
**Bugs found**: what, where, and whether fixed.
**Verification**: ruff, the tests compared with the baseline, the failures that were already there with their causes, and what stays unverified.
**Suggested names**: from `name-identifiers`: the table, the string literals that spell out a constant, and the names left as they are.
**Further options**: grouped, as in step 7.
```

End with a single question: which names or options to apply.
