# Contributing to enzyme-kinetics

Thanks for helping. enzyme-kinetics is alpha software maintained by one person, so small, focused
changes with a clear reason are the easiest to review and merge.

## Ways to Contribute

- **Bugs:** open a [GitHub issue](https://github.com/kdewhitt/enzyme_kinetics/issues) with the
  command you ran, the version (`uv pip show enzyme-kinetics`), the full error or log output, and
  a minimal input CSV that reproduces it. Remove any unpublished lab data first.
- **Wrong numbers:** if a fit or derived constant looks scientifically wrong, say what you
  expected and why (a reference value, a hand calculation, or another tool's result).
- **Features:** open an issue before writing code so we can agree on the approach. The current
  backlog is in `_FUTURE.md` and `ISSUES.md`.
- **Security problems:** follow [SECURITY.md](SECURITY.md) instead of opening a public issue.

## Development Setup

You need Python 3.14 and [uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/kdewhitt/enzyme_kinetics.git
cd enzyme_kinetics
uv sync --group dev
uv run pre-commit install
uv run pipeline --help
```

Pre-commit then runs on every commit: `uv sync`, file hygiene checks, `pyproject-fmt`,
`ruff check --fix`, `ruff format`, and `ty check`. A commit fails if any of them fail or change
files; re-stage the fixes and commit again.

## Before You Open a Pull Request

Run the same checks pre-commit runs:

```bash
uv run ruff check --fix src/
uv run ruff format src/
uv run ty check
```

`ty` treats warnings as errors. There is no test suite yet; when `tests/` exists, also run
`uv run pytest`. Pytest turns warnings into errors and coverage must stay at or above 85%. New
fitting, calibration, or parsing logic should come with tests.

## Code Conventions

The settings in `pyproject.toml` are the source of truth. In short:

- **Layering:** `cli → analysis → calibration → core`. `core` imports nothing from `analysis`,
  `calibration`, `cli`, or `forks`. `forks/` holds general-purpose utilities.
- **Output:** only `cli/` prints or renders with rich. Everything else logs through loguru with
  `{}` placeholders.
- **Plotting imports:** import matplotlib and seaborn inside functions, not at module level.
- **Units:** concentrations are µM, `--rxn-time` is minutes, and internal reaction times are
  seconds. State the unit wherever a physical quantity appears: names, docstrings, plot labels.
- **Docstrings:** Google style. Public functions and classes have `Args`, `Returns`, and `Raises`;
  dataclasses and Pydantic models have `Attributes`; modules include a `Typical usage:` example.
- **Types:** Python 3.14 syntax (`X | None`, builtin generics, PEP 695 type parameters) and
  `npt.NDArray[np.float64]` for float arrays.
- **Line length:** 96 characters for code, 88 for docstrings and comments.
- **Errors:** messages say what went wrong, show the offending value, and say how to fix the
  input.

Read [docs/PROJECT_OVERVIEW.md](docs/PROJECT_OVERVIEW.md) before changing fitting, calibration,
or error propagation. It explains the data flow, units, and design decisions behind them.

## Pull Requests

- Branch from `master` and keep one change per pull request.
- Write commit subjects in the imperative mood, under 72 characters (`Fix Km unit in efficiency
  plot`), with a body explaining why when the diff doesn't make it obvious.
- In the description, say what changed and why, and flag anything that changes fitted values,
  output files, or results columns.
- Update [README.md](README.md) when you add or change a CLI flag, an output file, or a results
  column, and `docs/PROJECT_OVERVIEW.md` when you change module structure or data flow.

## License

By contributing, you agree that your contributions are licensed under the [MIT License](LICENSE).
