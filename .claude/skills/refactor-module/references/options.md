# Refactoring options

A catalog to choose from in step 7. Offer only the options whose sign shows up in the module at hand, and name its functions in what you offer. Each entry has three parts:

- **Sign:** what in the code calls for it.
- **Move:** the change.
- **Cost:** what it risks or touches.

Contents: Maintainability · Extensibility · Efficiency · Readability · Testability · When not to

## Maintainability

- **One source of truth**
  - Sign: a value is stored in two places (a hidden field next to the field it comes from, a count kept beside a list, a column name spelled as a string literal).
  - Move: derive it with a property, use `len()`, or take it from the column constants in `core.preprocess`.
  - Cost: low. A derived property may be slower when called in a hot loop.
- **Narrow the public surface**
  - Sign: helpers without a leading underscore, an `__all__` that lists internals, or callers that reach into private names.
  - Move: rename them with a leading underscore and trim `__all__` and the package `__init__.py` re-exports.
  - Cost: it breaks outside callers, so grep first and treat it as a rename for the user to approve.
- **One vocabulary**
  - Sign: the same thing has two names in the module (`nice` vs `pretty`, `data` vs `df`, `rxn_time` in minutes vs seconds), or a name disagrees with docs/PROJECT_OVERVIEW.md.
  - Move: bring the names in line, or update docs/PROJECT_OVERVIEW.md where the code is the better source.
  - Cost: renames reach docs, log messages, and the CLI.
- **Split a module by step**
  - Sign: more than about 400 lines, with two or more steps that don't share helpers.
  - Move: one module per step, with re-exports kept in the package `__init__`.
  - Cost: import churn, and the layering in docs/PROJECT_OVERVIEW.md "Import dependencies" must still hold (`core` imports nothing from the other packages).
- **Results instead of side channels**
  - Sign: a function returns a tuple whose positions callers must remember (`extract_peak_data` returns four arrays), or mutates its input (`df.sort_values(..., inplace=True)` in the CLI runners).
  - Move: return a frozen dataclass, and return a new frame.
  - Cost: callers change.
- **Tests at the public boundary**
  - Sign: tests import private helpers and break on every refactor.
  - Move: rewrite them against the public function with small built inputs.
  - Cost: the effort of the rewrite.

## Extensibility

- **Data over code**
  - Sign: assay facts (compounds, aliases, chain-length prefixes, display labels, the `OLV` exclusion in the efficiency plot) are written inline.
  - Move: take them from `core.compounds` (`Compounds`, `_COMPOUND_ALIASES`, `COMPOUND_PREFIXES`) or an option on the `*Args` model.
  - Cost: low to medium. A missing value must fail clearly.
- **An options dataclass**
  - Sign: five or more related keyword arguments are passed together through several layers.
  - Move: a frozen options dataclass or Pydantic model, like `KineticArgs` or `CleaningOptions`.
  - Cost: callers change. Keep the defaults identical.
- **Push a loop key into the callee**
  - Sign: the caller loops over a key (`peak_id`) only because the callee can't group by it.
  - Move: make the key a grouping column in the callee (for example, fitting calibrations per `peak_id` inside `calibration` rather than in each CLI runner).
  - Cost: medium to high. It changes another package's results and tests, so it's usually a follow-up.
- **A mapping instead of branches**
  - Sign: the same `if kind == ...` chain appears in two or more places with three or more cases, such as dispatch on `model_type` (`mm`, `hill`, `tmm`, `si`).
  - Move: one dict from kind to function or settings.
  - Cost: low. Not worth it below three cases.
- **Inject the collaborator**
  - Sign: a function builds its own writer, path builder, or clock, and a test or second caller needs another one.
  - Move: take it as a parameter with the current one as the default.
  - Cost: low. Add a `Protocol` only when a second implementation exists.

## Efficiency

Measure before and after: use `timeit` on data of realistic size, and `python -m cProfile -s cumtime` to find where the time goes.

- **Vectorize**
  - Sign: `iterrows`, `apply(axis=1)`, or Python loops over rows.
  - Move: column expressions, `np.where`, `map` with a dict, or `merge`.
  - Cost: low. Watch NaN handling and dtypes.
- **Masks instead of groupby to split**
  - Sign: `groupby(...).apply` or `for key, part in groupby` used only to split a frame into a few parts.
  - Move: boolean masks per key.
  - Cost: low. Keep the order of the keys.
- **Filter early**
  - Sign: rows or columns are dropped after an expensive step.
  - Move: drop them before it.
  - Cost: check that the step didn't need them, such as placeholders or counts.
- **Compute once**
  - Sign: `unique()`, a sort, or a parse repeated across calls or inside a loop.
  - Move: compute it once and pass it on.
  - Cost: low.
- **Copies nothing needs**
  - Sign: `.copy()` before a read-only use, or `copy()` followed by `assign`.
  - Move: drop the copy. Keep it where the input would otherwise be changed.
  - Cost: low. No function may modify its input.
- **Categorical dtype**
  - Sign: long frames with repeated text (peak ID, substrate) that are grouped or compared often.
  - Move: `astype("category")` at the boundary, as `canonicalize_peak_ids` already does for `peak_id`.
  - Cost: medium. Categories change sorting and concatenation, so test the output order.
- **Lazy heavy imports**
  - Sign: matplotlib, scipy, or a large submodule imported at module level on a path that `--help` loads.
  - Move: import inside the function, as `cli.main` already imports the runners lazily inside `main()`.
  - Cost: low. Keep `pipeline --help` fast; `cli.main` imports only the two `*Args` models at module level.
- **Build everything, then write**
  - Sign: files are written one by one while later steps can still fail.
  - Move: build every table or figure first, then write them all. This is faster to fail, and a failure leaves no partial output.
  - Cost: it holds all the outputs in memory, which is fine at enzyme_kinetics' sizes (a few peaks, a dozen concentrations).

## Readability

- **Early returns** instead of nested `if`/`else`.
- **Name intermediate frames** for what they hold (`standards`, `peak_rows`), not `sub_df`, `df2`, or `tmp`.
- **One level of abstraction per function**: a runner reads as a list of numbered steps, and the steps hold the pandas and scipy.
- **Comments say why**, for example why calibration refits from raw areas rather than scaling velocities. What the code does belongs in names.
- **Section headings in call order**: offer the `organize-module` skill.

## Testability

- **A pure core with an I/O shell**: compute in functions that take and return frames or arrays, and write files in one thin function.
- **Deterministic order**: sort by a key (`peak_id`, then `substrate_conc`), not by file or row order.
- **Synthetic data with known answers**: build inputs from a known Michaelis-Menten curve so tests can assert Vmax and Km within a tolerance.
- **Logs as a contract**: warning messages for failed fits and skipped peaks that tests assert are an interface. List them in docs/PROJECT_OVERVIEW.md.

## When not to

Say no, with the reason, when the only motive is generality nobody needs yet:

- an abstract base class or `Protocol` with one implementation;
- a registry or plugin system for two or three fixed kinds;
- a config file for values that never change between assays;
- a class wrapping functions that share no state;
- caching a function that runs once per pipeline call.
