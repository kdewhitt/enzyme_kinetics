---
name: docstrings
description: Update, add, audit, or fix docstrings in src/enzyme_kinetics. Use when asked to "update docstrings in <files>", "add docstrings", "audit docstrings", "fix docstrings", or to document a module, class, or function. Applies the kgd-docstring skill with the enzyme_kinetics rules below.
---

# Docstrings in enzyme_kinetics

Follow the `docstring` skill for the process and all general rules. This file adds
only what is specific to `src/enzyme_kinetics` or differs from the skill; where the two
disagree, this file wins.

The package vocabulary, units, and data flow are in docs/PROJECT_OVERVIEW.md;
user-facing options and output formats are in README.md. Read the sections of
docs/PROJECT_OVERVIEW.md that cover the module you are documenting ("Module Map", "Data Flow",
"Units of Measure", "Key Design Decisions") before writing.

## Scope of an "update docstrings" request

- Apply the skill and this file to every module, class, function, and method in the
  named files, and do nothing else.
- Change docstrings only: no code, names, signatures, comments, or imports. If a
  docstring cannot be made true without a code change, leave a note in the reply.
- Leave commented-out code, `# TODO` lines, and `# FIX n` tags as they are.
- Tests (`tests/`) are exempt from docstring rules (ruff ignores `D` there).
- When done, run the check below and report anything left over.

## Read the callers when unsure

If the body and its helpers leave the purpose, an argument's accepted values, the return
shape, or the error cases unclear, search `src/` and `tests/` for the name: the runners in
`cli/analyze.py` and `cli/calibration.py` show how library functions are wired, and tests
(when present) show the expected inputs and outputs. If it is still unclear, write only
what you can confirm and say so in the reply.

## Where this standard differs from the skill

- **Style.** Google style (`[tool.ruff.lint.pydocstyle] convention = "google"`).
  Public functions and classes have `Args`, `Returns`, and `Raises` sections; dataclasses
  and Pydantic models have `Attributes`.
- **Line width.** Wrap docstring lines at 99 characters, ruff's `line-length`, counted from
  the start of the line, so indentation and quotes count. Rewrap a whole paragraph you
  edit rather than leave one long or short line in it.
- **Typical usage.** Most modules carry a `Typical usage:` example in the module
  docstring. Keep it, and keep it runnable against the current signatures.
- **Workflow list.** A numbered `Workflow:` list in the description is fine for
  multi-step entry points such as the pipeline runners.
- **Examples.** Keep existing examples. Add a short `>>>` example to a public entry point
  only when its use is not obvious from the signature.
- **Classes and enums** skip a separate `__init__` docstring; `Attributes:` covers the
  arguments. Members of `Compounds` give the full compound name.

## Domain language

### Rules

- Use standard enzyme-kinetics terms: Michaelis-Menten, Vmax, Km, kcat, kcat/Km
  (catalytic efficiency), Hill coefficient (`hill_n`), half-saturation constant (`k_half`),
  substrate inhibition constant (`Ki`), Lineweaver-Burk (double-reciprocal) plot.
- Lineweaver-Burk fits are a cross-check only: say so wherever they appear, and never
  describe them as a source of kcat or kcat/Km.
- `peak` / `peak_id` means one chromatographic peak from the PeakAnalyzer output, keyed by
  its canonical compound label; `compound` means a member of `Compounds` (HTAL, PDAL, OA,
  OLV), possibly with a chain-length prefix (`C3`–`C7`).
- `substrate` is the varied reactant whose concentration is `substrate_conc`; `enzyme` is
  the catalyst at `enzyme_conc_um`.
- `velocity` (`v`) is `mean / reaction time`; say whether it is raw (area/s) or calibrated
  (µM/s). Derived constants are physical only after calibration: say so for `kcat` and
  `kcat_km_M`.
- `calibration` means the per-peak linear fit of peak area against standard concentration
  (`Calibration`, `fit_calibration`), not instrument calibration.
- Keep column names verbatim: `substrate_conc`, `peak_id`, `mean`, `std`, `count`, as
  defined in `core.preprocess`. Distinguish the raw input CSV from the cleaned table
  (`read_clean_csv` snake_cases labels).
- Say "table" for a DataFrame the package builds and "output CSV file" for the file it
  writes.
- State units each time, as in docs/PROJECT_OVERVIEW.md "Units of Measure": µM (concentrations,
  Km, Ki), area (peak area, instrument counts), area/s or µM/s (velocity), s⁻¹ (kcat),
  s⁻¹·M⁻¹ (kcat/Km), minutes for `--rxn-time` but seconds for `reaction_time_seconds`.
- `std` is the replicate standard deviation used as the fit sigma; never call it SEM.
- Leave personal names out of library docstrings.
- Assume the reader knows enzyme kinetics and HPLC basics.

## Check

```bash
uv run ruff check --select D,E501 --ignore D105,D107 <files>
```

Also confirm that every field of a `*Args` Pydantic model (`KineticArgs`, `CalibrationArgs`)
is listed in the class's `Attributes:` section with its default, and that its `Required
columns:` section matches the column check in the runner, since ruff does not check those.
