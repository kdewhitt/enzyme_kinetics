# Project: enzyme-kinetics

## What This Is

A Python CLI and library that fits Michaelis-Menten kinetics (Km, Vmax, kcat, kcat/Km) to
pre-aggregated HPLC peak-area CSVs from PeakAnalyzer. An optional per-peak linear calibration
converts areas to µM so velocities and constants carry physical units. Status: alpha.

## Tech Stack

- Python ≥ 3.14 (PEP 695 generics, `type` aliases, `typing.Self`), built with `uv_build`
- numpy, pandas, scipy (`curve_fit`), matplotlib/seaborn, pydantic, tyro (CLI), loguru, rich
- Tooling: uv, ruff, ty, pytest + coverage, pre-commit

## Code Conventions

- Layering: `cli → analysis → calibration → core`; `core` imports nothing from `analysis`,
  `calibration`, `cli`, or `forks`. `forks/` holds vendored general-purpose utilities.
- Import matplotlib and seaborn inside functions (ruff TID253 bans them at module level).
- Render output (print, rich) only in `cli/`; elsewhere log through loguru with `{}` placeholders.
  The package disables its logger on import; `cli.main.configure_logging` re-enables it.
- Concentrations are µM, `--rxn-time` is minutes, internal reaction times are seconds. State the
  unit wherever a physical quantity appears (names, docstrings, plot labels).
- Google-style docstrings: `Args`/`Returns`/`Raises` on public callables, `Attributes` on
  dataclasses and Pydantic models, a `Typical usage:` example per module.
- Type hints in Python 3.14 style: `X | None`, builtin generics, `npt.NDArray[np.float64]`.
- Code lines ≤ 96 chars; docstrings and comments ≤ 88 (W505).
- Error messages say what went wrong, show the offending value, and say how to fix the input.

## Output Preferences

- Lead with the change and its effect on results; flag anything that alters fitted numbers.
- When code and `docs/PROJECT_OVERVIEW.md` or `README.md` disagree, report the drift.

## Boundaries

- Treat `excluded/` as read-only archive: it is not packaged or imported.
- Keep `logs/`, `dist/`, `uv.lock` untouched unless the task is about them.
- After editing Python, run:
  - `uv run ruff check --fix src/` and `uv run ruff format src/`
  - `uv run ty check` (warnings fail the check)
  - `uv run pytest` once `tests/` exists (warnings are errors, coverage floor 85%)
- Update `README.md` when a CLI flag, output file, or results column changes.

## Quick Reference

- Entry points: `pipeline` (`cli/main.py`, catches errors, exit codes 0/1/2/130),
  `analyze` (`cli/analyze.py`), `calibrate` (`cli/calibration.py`); `python -m enzyme_kinetics`
- Fitting and derived constants: `core/models.py`, `core/derive.py`
- Peak IDs and aliases (HTAL, PDAL, OA, OLV): `core/compounds.py`
- Module map, data flow, units, design decisions: `docs/PROJECT_OVERVIEW.md` — read it before
  changing fitting, calibration, or error propagation.
- CLI options, input format, output files: `README.md`
- Backlog: `_FUTURE.md`, `ISSUES.md`
- Project skills for docstrings, naming, refactors, error messages, tests: `.claude/skills/`
