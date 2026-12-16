"""List type annotations under a source tree that break the enzyme_kinetics annotation conventions.

Usage:
    uv run python .claude/skills/type-annotations/scripts/list_annotations.py [ROOT ...]
        [--only FLAG[,FLAG...]] [--missing]

ROOT defaults to src/enzyme_kinetics and may be a package directory or a single .py file. Each finding
is printed as a `## path:line [flag]` heading followed by the source line. A summary of the
counts per flag goes to stderr.

Only annotation positions are inspected (parameters, returns, annotated assignments, `type`
aliases, type-parameter bounds) plus imports, so a runtime `isinstance(x, np.ndarray)` is
not reported. Flags are hints for triage, not verdicts:

- np-ndarray: `np.ndarray` in an annotation; use `npt.NDArray[<scalar type>]`.
- npt-import: NumPy typing imported other than as `import numpy.typing as npt`
  (`from numpy.typing import NDArray`, `np.typing.NDArray`, `from numpy import ndarray`).
- bare-ndarray: `npt.NDArray` with no scalar type; give one, such as `np.float64`.
- ndarray-any: `npt.NDArray[Any]`; name the scalar type, or use a `[S: np.generic]` type
  parameter when it truly varies.
- legacy-typing: `Optional`, `Union`, `List`, `Dict`, `Tuple`, `Set`, `FrozenSet`, `Type`,
  or `TypeVar`; use `X | None`, builtin generics, and PEP 695 type parameters.
- typing-abc: `Callable`, `Sequence`, `Mapping`, `Iterable`, `Iterator` and the like imported
  from `typing`; import them from `collections.abc`.
- quoted: a string annotation; Python 3.14 evaluates annotations lazily, so quotes are not
  needed (`cast("Name", ...)` is a call, not an annotation, and is not reported).
- future-annotations: ``; remove it.
- pandas-import: `DataFrame`, `Series`, or `Index` imported from pandas by name; annotate
  with `pd.DataFrame`, `pd.Series`, `pd.Index`.
- missing (with --missing): a parameter other than self/cls, or a return, with no
  annotation. ty does not report these, so this flag is the check.
"""

import argparse
import ast
import sys
from collections import Counter
from collections.abc import Iterator
from pathlib import Path

LEGACY_TYPING = {"Optional", "Union", "List", "Dict", "Tuple", "Set", "FrozenSet", "Type"}
ABC_NAMES = {
    "AsyncIterator",
    "Awaitable",
    "Callable",
    "Collection",
    "Container",
    "Generator",
    "Hashable",
    "ItemsView",
    "Iterable",
    "Iterator",
    "KeysView",
    "Mapping",
    "MutableMapping",
    "MutableSequence",
    "MutableSet",
    "Sequence",
    "Sized",
    "ValuesView",
}
PANDAS_NAMES = {"DataFrame", "Series", "Index"}

type Finding = tuple[int, str]


def _iter_files(roots: list[Path]) -> Iterator[Path]:
    """Yield the .py files under each root, in sorted order."""
    for root in roots:
        if root.is_file():
            yield root
        else:
            yield from sorted(p for p in root.rglob("*.py") if "__pycache__" not in p.parts)


def _dotted(node: ast.expr) -> str | None:
    """Return `a.b.c` for a Name or Attribute chain, or None for anything else."""
    parts: list[str] = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        parts.append(node.id)
        return ".".join(reversed(parts))
    return None


def _check_annotation(annotation: ast.expr) -> Iterator[Finding]:
    """Yield the findings inside one annotation expression."""
    if isinstance(annotation, ast.Constant) and isinstance(annotation.value, str):
        yield annotation.lineno, "quoted"
        return
    subscripted: set[int] = set()
    for node in ast.walk(annotation):
        if isinstance(node, ast.Subscript):
            subscripted.add(id(node.value))
            name = _dotted(node.value)
            if name in {"npt.NDArray", "NDArray"}:
                inner = node.slice
                if _dotted(inner) in {"Any", "typing.Any"}:
                    yield node.lineno, "ndarray-any"
    for node in ast.walk(annotation):
        name = _dotted(node) if isinstance(node, (ast.Name, ast.Attribute)) else None
        if name is None:
            continue
        if name in {"np.ndarray", "numpy.ndarray", "ndarray"}:
            yield node.lineno, "np-ndarray"
        elif name.startswith(("np.typing.", "numpy.typing.")) or name in {
            "NDArray",
            "ArrayLike",
            "DTypeLike",
        }:
            yield node.lineno, "npt-import"
        elif name == "npt.NDArray" and id(node) not in subscripted:
            yield node.lineno, "bare-ndarray"
        elif name in LEGACY_TYPING or name in {f"typing.{n}" for n in LEGACY_TYPING}:
            yield node.lineno, "legacy-typing"


def _annotations(tree: ast.Module) -> Iterator[ast.expr]:
    """Yield every annotation expression in a module."""
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            args = node.args
            for arg in [*args.posonlyargs, *args.args, *args.kwonlyargs]:
                if arg.annotation is not None:
                    yield arg.annotation
            for arg in (args.vararg, args.kwarg):
                if arg is not None and arg.annotation is not None:
                    yield arg.annotation
            if node.returns is not None:
                yield node.returns
        elif isinstance(node, ast.AnnAssign):
            yield node.annotation
        elif isinstance(node, ast.TypeAlias):
            yield node.value
        if isinstance(
            node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.TypeAlias)
        ):
            for param in node.type_params:
                bound = getattr(param, "bound", None)
                if bound is not None:
                    yield bound


def _check_imports(tree: ast.Module) -> Iterator[Finding]:
    """Yield the findings in import statements."""
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            names = {alias.name for alias in node.names}
            if node.module == "__future__" and "annotations" in names:
                yield node.lineno, "future-annotations"
            elif node.module == "numpy.typing" or (
                node.module == "numpy" and names & {"ndarray", "typing"}
            ):
                yield node.lineno, "npt-import"
            elif node.module == "typing":
                if names & (LEGACY_TYPING | {"TypeVar"}):
                    yield node.lineno, "legacy-typing"
                if names & ABC_NAMES:
                    yield node.lineno, "typing-abc"
            elif node.module == "pandas" and names & PANDAS_NAMES:
                yield node.lineno, "pandas-import"
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "numpy.typing" and alias.asname != "npt":
                    yield node.lineno, "npt-import"


def _check_missing(tree: ast.Module) -> Iterator[Finding]:
    """Yield a finding for each unannotated parameter or return."""
    for node in ast.walk(tree):
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        args = node.args
        positional = [*args.posonlyargs, *args.args]
        for index, arg in enumerate([*positional, *args.kwonlyargs]):
            if index == 0 and arg.arg in {"self", "cls"}:
                continue
            if arg.annotation is None:
                yield arg.lineno, "missing"
        for arg in (args.vararg, args.kwarg):
            if arg is not None and arg.annotation is None:
                yield arg.lineno, "missing"
        if node.returns is None:
            yield node.lineno, "missing"


def scan(path: Path, *, missing: bool) -> list[Finding]:
    """Return the sorted, de-duplicated findings for one file."""
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    findings: set[Finding] = set(_check_imports(tree))
    for annotation in _annotations(tree):
        findings.update(_check_annotation(annotation))
    if missing:
        findings.update(_check_missing(tree))
    return sorted(findings)


def main() -> int:
    """Print the findings for each root and a summary of counts."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("roots", nargs="*", type=Path, default=[Path("src/enzyme_kinetics")])
    parser.add_argument("--only", help="comma-separated flags to report")
    parser.add_argument(
        "--missing", action="store_true", help="also report missing annotations"
    )
    options = parser.parse_args()
    only = set(options.only.split(",")) if options.only else None

    counts: Counter[str] = Counter()
    for path in _iter_files(options.roots):
        lines = path.read_text(encoding="utf-8").splitlines()
        for lineno, flag in scan(path, missing=options.missing):
            if only is not None and flag not in only:
                continue
            counts[flag] += 1
            print(f"## {path.as_posix()}:{lineno} [{flag}]")
            print(lines[lineno - 1].rstrip())
            print()
    summary = ", ".join(f"{flag}: {n}" for flag, n in counts.most_common()) or "none"
    print(f"{sum(counts.values())} findings ({summary})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
