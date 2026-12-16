---
name: type-annotations
description: Check, audit, inspect, and fix type annotations in src/enzyme_kinetics so they follow one house style and say what the code really takes and returns. Covers NumPy (`import numpy.typing as npt`, `npt.NDArray[np.float64]` rather than `np.ndarray`), pandas (`pd.DataFrame`), Python 3.14 syntax (`X | None`, builtin generics, `collections.abc`, `type` aliases, PEP 695 type parameters, no quoted annotations), `Any`, `cast`, and `# type: ignore`, and the ty errors behind them. Use when asked to "check the type hints", "audit annotations in <package>", "fix the typing", "make the numpy annotations consistent", "use npt everywhere", "why does ty complain about this", or when an annotation looks wrong, loose, or out of style, even if the user names only one file or one function. Changes annotations and typing imports only, never runtime behavior. Not for docstrings (docstrings skill) or renames (name-identifiers).
---

# Check and fix type annotations

Annotations in enzyme_kinetics are read by three audiences: ty (in the `typing` dependency
group, run with its default rules since pyproject.toml has no `[tool.ty]` section, and with
pandas-stubs and scipy-stubs), a reader skimming a signature to learn what goes in and comes
out, and, in two places, the runtime itself (tyro and pydantic). Much of src/enzyme_kinetics
predates the house style: `np.ndarray` annotations and ``
are common, while `forks/` mostly follows it. So the job is to find the annotations that are
out of style or do not match what the code does, and to change only those, a package at a
time when the user asks for a sweep.

## House style

### NumPy

```python
import numpy as np
import numpy.typing as npt


def michaelis_menten(s: npt.NDArray[np.float64], vmax: float, km: float) -> npt.NDArray[np.float64]: ...
```

- Import both module aliases: `import numpy as np` and `import numpy.typing as npt`. Never
  `from numpy.typing import NDArray`, `np.typing.NDArray`, or `from numpy import ndarray`.
- Annotate arrays as `npt.NDArray[<scalar type>]` with the concrete scalar type the code
  produces: `np.float64` for concentrations, velocities, areas, and fit parameters
  (`popt`, `pcov`); `np.intp` for positions from
  `argsort`, `argmax`, `nonzero`, `searchsorted`; `np.bool_` for masks; `np.object_` for
  arrays of strings or labels; `np.int64` only when the values are counts or data, not
  positions. Check the dtype by reading the code that builds the array (`dtype=`, the
  function that made it), not by guessing from the name.
- `np.ndarray` belongs only in runtime checks such as `isinstance(value, np.ndarray)`, never
  in an annotation.
- No bare `npt.NDArray` and no `npt.NDArray[Any]`. When the scalar type truly follows the
  input, use a PEP 695 type parameter, as `_make_unique` in `src/enzyme_kinetics/forks/clean.py`
  does for labels: `def as_float[ScalarType: np.generic](array: npt.NDArray[ScalarType]) -> npt.NDArray[ScalarType]`.
- `npt.ArrayLike` is for parameters that accept lists as well as arrays, and only when the
  body converts with `np.asarray`/`np.array`, as `fit_calibration` in
  `src/enzyme_kinetics/calibration/calibrate.py` does with its pandas or array input. Return
  types are always `npt.NDArray[...]`.
- When one array type repeats in a module, add a private alias at the top, such as
  `type _FloatArray = npt.NDArray[np.float64]` in `core/models.py`, following the `type`
  aliases in `forks/filenames.py` and `forks/clean.py`.

### pandas

- Annotate with `pd.DataFrame`, `pd.Series`, `pd.Index` from `import pandas as pd`; do not
  import those names from pandas. `from pandas.api.types import is_numeric_dtype` and similar
  helpers are fine.
- Leave `pd.Series` unparameterized unless ty asks for a type argument; pandas-stubs
  accepts it bare.
- A function that returns `frame.loc[...]`, `frame[...]`, or `.squeeze()` may return a Series
  as well as a DataFrame. Fix the code path only if the user asks; otherwise propose it
  (ty reports these as `invalid-return-type`).

### Python 3.14

- `X | None` and `A | B`, never `Optional` or `Union`. Builtin generics: `list[str]`,
  `dict[str, float]`, `tuple[float, float]`, `tuple[str, ...]`, `type[X]`.
- `Callable`, `Sequence`, `Mapping`, `Iterable`, `Iterator`, `Collection`, `Hashable` come
  from `collections.abc`. `Literal`, `Final`, `Any`, `Annotated`, `Unpack`, `TypedDict`,
  `TYPE_CHECKING`, `cast`, `overload` come from `typing`.
- Aliases use the `type` statement: `type Label = str | tuple[str, ...]` in
  `forks/clean.py`. Closed sets of strings are `Literal` aliases, as `TagPosition` in
  `../../../src/enzyme_kinetics/forks/filenames.py`; `model_type` values (`"mm"`, `"hill"`, `"tmm"`,
  `"si"`, `"lb"`) are a candidate. Generics use PEP 695 type parameters, never `TypeVar`.
- No `` and no quoted annotations: annotations are
  evaluated lazily, so a name imported under `if TYPE_CHECKING:` can appear unquoted. A
  `cast("Name", value)` keeps its quotes, since the call runs.
- Parameters take the loosest type the body needs (`Sequence[str]`, `Mapping[str, float]`,
  `Iterable[...]`); returns give the concrete type built (`list[str]`, `dict[...]`).
- Every parameter and return is annotated, `-> None` included; `self` and `cls` are not.

### Any, cast, and type: ignore

- `Any` is fine for keyword pass-through to matplotlib or `scipy.optimize.curve_fit`
  (`Mapping[str, Any]`, `**kwargs: Any`) and for a pydantic validator's raw input. Elsewhere prefer the real type,
  or `object` when anything is accepted and nothing is assumed about it.
- `cast` and `# type: ignore` are last resorts. Write an ignore as
  `# ty: ignore[<rule>]` with ty's rule name, never a blanket ignore, and, when the reason is
  not obvious, say why after a second `#`, as
  `popt, pcov = curve_fit(...)  # ty: ignore[invalid-argument-type]  # stubs miss the overload.`
  Remove an ignore or cast that ty no longer needs.

## Where annotations change behavior

Changing an annotation is usually safe, but not everywhere:

- **tyro (`src/enzyme_kinetics/cli/`, and the `*Args` models it reads)**: the annotations of
  `KineticArgs` and `CalibrationArgs` become the command line: types, choices, defaults,
  help. Changing `Literal[...]`, `X | None`, or a
  `tyro.conf` `Annotated` changes the CLI. The names they use must import at run time, so
  never move them under `if TYPE_CHECKING:`.
- **pydantic (`src/enzyme_kinetics/analysis/arguments.py`,
  `src/enzyme_kinetics/calibration/arguments.py`, and `FlexPeakPrefixes` in
  `src/enzyme_kinetics/core/compounds.py`)**: field annotations drive validation and
  coercion. Same rule: real imports only, and treat a change as a behavior change. These
  modules use ``; removing it is safe only after checking
  that pydantic and tyro still resolve every field (import the model and run `--help`).
- **Layering**: imports made only for annotations still count. `core` never imports
  `analysis`, `calibration`, `cli`, or `forks`, not even under `TYPE_CHECKING`
  (docs/PROJECT_OVERVIEW.md "Import dependencies").
- **Light imports**: `pipeline --help` must import quickly; `cli.main` imports only the two
  `*Args` models at module level. A matplotlib type in a signature outside
  `analysis/plots.py` and `calibration/calibrate.py` goes under `if TYPE_CHECKING:`.

In these places, change an annotation only when it is wrong, run the package's tests, and
say in the report that the change reaches the CLI or validation.

## 1. Read the rules and take a baseline

- Read the docs/PROJECT_OVERVIEW.md sections on the packages in scope, and "Tooling and
  Conventions".
- Run and keep the output of:

  ```bash
  uv run ty check src        # default rules; pyproject.toml has no [tool.ty] section
  uv run ruff check <files>
  uv run pytest tests/<package>
  ```

  The working tree often holds uncommitted work with failures of its own. Note the ty
  diagnostic count and the errors in files in scope; without a baseline they look like damage
  from your edits. Check `src` only, so tests are style-checked but not type-checked. ty does
  not report missing annotations; `list_annotations.py --missing` does.

## 2. List the candidates

```bash
uv run python .claude/skills/type-annotations/scripts/list_annotations.py [ROOT ...] [--only FLAG,...] [--missing]
```

ROOT defaults to src/enzyme_kinetics and may be a package, a file, or `tests/...`. It reads only
annotations and imports, so runtime `isinstance(x, np.ndarray)` is not reported. The flags
are `np-ndarray`, `npt-import`, `bare-ndarray`, `ndarray-any`, `legacy-typing`,
`typing-abc`, `quoted`, `future-annotations`, `pandas-import`, and, with `--missing`,
`missing`; the script's docstring says what each means. They are hints, not verdicts.

The script finds style. It cannot find an annotation that is in style but wrong, so also:

- Read the ty errors in scope; each is a candidate.
- Read the signatures in scope. Is a parameter that is only iterated annotated `list[...]`?
  Is a `float` parameter ever `None`? Does a `-> pd.DataFrame` function ever return a
  Series? Is `npt.NDArray[np.float64]` really float64 at every return? Is a
  `float | None` such as `kcat_km_M` documented with its unit?
- Find arrays annotated by prose alone: a docstring that says "array of indices" over a
  return annotated `npt.NDArray[np.float64]`, or an `object` that is always a `Path`.

## 3. Check each candidate before fixing

- **Find the real type.** Read the body and the callers (Grep for the function name). The
  annotation must describe every value that reaches it, not the common case. If callers pass
  a tuple, a `list[...]` parameter is wrong even when the body would accept it.
- **Decide whether the code or the annotation is wrong.** When the annotation says what the
  function should do and the code does something else (a stray Series, an int where a float
  is promised), do not widen the annotation to fit a bug. Report it and propose the code fix.
- **Check the docstring.** Docstrings in enzyme_kinetics carry no types, but their prose
  often names dtypes and units ("substrate concentrations in µM", "velocities in area/s").
  Keep it true.

## 4. Fix

- Change annotations and the imports they need, nothing else. A new check, a conversion, or
  a changed return path is a behavior change; propose it in the report.
- Add `import numpy.typing as npt` beside `import numpy as np`, in isort order, and remove
  imports the change leaves unused (`typing.Optional`, `from numpy.typing import ...`).
- When annotation-only imports would be heavy or circular, put them under
  `if TYPE_CHECKING:`, except in tyro and pydantic code.
- Use the line width the code uses (99, `[tool.ruff] line-length`); wrap a long signature
  one parameter per line with a trailing comma, as ruff format does.

## 5. Check

```bash
uv run ty check src
uv run ruff check <changed files>
uv run ruff format --check <changed files>
uv run pytest tests/<package>
uv run python .claude/skills/type-annotations/scripts/list_annotations.py <changed files>
```

Compare with the baseline. The ty count must not grow, and no new error may appear in a
changed file. A fix often surfaces a hidden error elsewhere (a caller passing the wrong
type); that is a finding, not a reason to loosen the annotation back. A new test failure
means behavior changed, most likely through tyro or pydantic; look again.

## 6. Report

- Each change: file:line, old annotation, new annotation, and one line on why (style, wrong
  dtype, too narrow, too loose).
- Changes that reach the CLI or validation (tyro, pydantic), called out on their own.
- Code bugs the annotations exposed, with the proposed fix, for the user to decide.
- What was reviewed and left alone, grouped by reason (already in style, `Any` justified,
  runtime-evaluated), so the user can see the audit covered everything.
- ty before and after (count and the errors in scope), ruff, pytest, and what already
  failed before the edits.

When the user asks only to check, audit, inspect, or review without "fix", report the
candidates with the proposed annotation and change no files.
