"""List comprehensions and loops under a source tree that might read better as filter().

Usage:
    uv run python .claude/skills/use-filter/scripts/list_filter_candidates.py [ROOT ...]
        [--only KIND[,KIND...]]

ROOT defaults to src/enzyme_kinetics and may be a package directory or a single .py file. Each finding
is printed as a `## path:line [kind]` heading, the source line, and a suggested rewrite. A
summary of the counts per kind goes to stderr. Commented-out code is never reported.

Only shapes that keep each item unchanged are reported: `[x for x in xs if COND]`, the same
as a set comprehension or generator expression, and a loop whose body is only
`if COND: out.append(x)`. Kinds are hints for triage, not verdicts:

- truthy: `if x`; becomes `filter(None, xs)`, which keeps the same items.
- callable: `if f(x)` with f a name or attribute that does not mention x (a function, a
  bound method such as `self.matches_trace`, a local lambda); becomes `filter(f, xs)`.
- method: `if x.m()`; becomes `filter(Type.m, xs)` only when every item is a `Type`
  (`str.isalnum`, `Path.is_file`). Check the element type before rewriting.
- not-none: `if x is not None`; `filter(None, xs)` also drops 0, "", and empty containers,
  so it is equivalent only when no item can be falsy. Usually skip.
- negated: `if not ...`; the builtin filter() has no negated form. Skip unless the user
  allows `itertools.filterfalse`.

Comprehensions that transform the item, test membership (`if c in frame.columns`), or join
conditions with and/or are not reported: a lambda would read worse than the comprehension.
"""

import argparse
import ast
import sys
from collections import Counter
from collections.abc import Iterator
from pathlib import Path

KINDS = ("truthy", "callable", "method", "not-none", "negated")

# Consumers that take any iterable, so a generator or filter object can be passed directly.
ITERABLE_CONSUMERS = {
    "all",
    "any",
    "frozenset",
    "join",
    "list",
    "max",
    "min",
    "set",
    "sorted",
    "sum",
    "tuple",
}

type Finding = tuple[int, str, str]


def _iter_files(roots: list[Path]) -> Iterator[Path]:
    """Yield every .py file under the roots, in sorted order."""
    for root in roots:
        if root.is_file():
            yield root
        else:
            yield from sorted(root.rglob("*.py"))


def _mentions(node: ast.AST, name: str) -> bool:
    """Return True if the expression reads the variable name anywhere."""
    return any(isinstance(sub, ast.Name) and sub.id == name for sub in ast.walk(node))


def _classify(cond: ast.expr, var: str) -> tuple[str, str] | None:
    """Return the kind of a filter condition on var and the predicate text, or None."""
    if isinstance(cond, ast.Name) and cond.id == var:
        return "truthy", "None"
    if isinstance(cond, ast.UnaryOp) and isinstance(cond.op, ast.Not):
        return "negated", f"<not {ast.unparse(cond.operand)}>"
    if (
        isinstance(cond, ast.Compare)
        and isinstance(cond.left, ast.Name)
        and cond.left.id == var
        and len(cond.ops) == 1
        and isinstance(cond.ops[0], ast.IsNot)
        and isinstance(cond.comparators[0], ast.Constant)
        and cond.comparators[0].value is None
    ):
        return "not-none", "None"
    if not isinstance(cond, ast.Call) or cond.keywords:
        return None
    func = cond.func
    if (
        len(cond.args) == 1
        and isinstance(cond.args[0], ast.Name)
        and cond.args[0].id == var
        and isinstance(func, ast.Name | ast.Attribute)
        and not _mentions(func, var)
    ):
        return "callable", ast.unparse(func)
    if (
        not cond.args
        and isinstance(func, ast.Attribute)
        and isinstance(func.value, ast.Name)
        and func.value.id == var
    ):
        return "method", f"<Type>.{func.attr}"
    return None


def _consumer(node: ast.AST, parents: dict[ast.AST, ast.AST]) -> str | None:
    """Return the name of the call that consumes node as its only argument, if any."""
    parent = parents.get(node)
    if not isinstance(parent, ast.Call) or parent.args != [node] or parent.keywords:
        return None
    func = parent.func
    name = func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", None)
    return name if name in ITERABLE_CONSUMERS else None


def _suggest(kind_pred: tuple[str, str], iterable: ast.expr, wrapper: str | None) -> str:
    """Return the suggested rewrite text for a candidate."""
    core = f"filter({kind_pred[1]}, {ast.unparse(iterable)})"
    return f"{wrapper}({core})" if wrapper else core


def scan(path: Path) -> list[Finding]:
    """Return (line, kind, suggestion) for each filter() candidate in one file."""
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    parents = {child: node for node in ast.walk(tree) for child in ast.iter_child_nodes(node)}
    findings: list[Finding] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ListComp | ast.SetComp | ast.GeneratorExp):
            if len(node.generators) != 1:
                continue
            gen = node.generators[0]
            if (
                gen.is_async
                or len(gen.ifs) != 1
                or not isinstance(gen.target, ast.Name)
                or not isinstance(node.elt, ast.Name)
                or node.elt.id != gen.target.id
            ):
                continue
            found = _classify(gen.ifs[0], gen.target.id)
            if found is None:
                continue
            # A generator and a filter object are both lazy, so neither needs a wrapper.
            if isinstance(node, ast.GeneratorExp):
                wrapper = None
            else:
                wrapper = "list" if isinstance(node, ast.ListComp) else "set"
            suggestion = _suggest(found, gen.iter, wrapper)
            if wrapper and (consumer := _consumer(node, parents)):
                suggestion += f"  (or drop {wrapper}(): {consumer}() takes any iterable)"
            findings.append((node.lineno, found[0], suggestion))
        elif isinstance(node, ast.For) and isinstance(node.target, ast.Name):
            if node.orelse or len(node.body) != 1:
                continue
            branch = node.body[0]
            if not isinstance(branch, ast.If) or branch.orelse or len(branch.body) != 1:
                continue
            stmt = branch.body[0]
            call = stmt.value if isinstance(stmt, ast.Expr) else None
            if not (
                isinstance(call, ast.Call)
                and isinstance(call.func, ast.Attribute)
                and call.func.attr == "append"
                and len(call.args) == 1
                and isinstance(call.args[0], ast.Name)
                and call.args[0].id == node.target.id
            ):
                continue
            found = _classify(branch.test, node.target.id)
            if found is None:
                continue
            out = ast.unparse(call.func.value)
            core = _suggest(found, node.iter, None)
            findings.append((node.lineno, f"{found[0]}", f"{out}.extend({core})"))
    return sorted(findings)


def main() -> int:
    """Print the filter() candidates under the given roots and a summary on stderr."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("roots", nargs="*", type=Path, default=[Path("src/enzyme_kinetics")])
    parser.add_argument("--only", help=f"comma-separated kinds out of {', '.join(KINDS)}")
    args = parser.parse_args()
    only = set(args.only.split(",")) if args.only else set(KINDS)
    if unknown := only - set(KINDS):
        parser.error(f"unknown kinds {sorted(unknown)}; choose from {', '.join(KINDS)}")

    counts: Counter[str] = Counter()
    report: list[str] = []
    for path in _iter_files(args.roots):
        findings = [f for f in scan(path) if f[1] in only]
        if not findings:
            continue
        lines = path.read_text(encoding="utf-8").splitlines()
        for lineno, kind, suggestion in findings:
            counts[kind] += 1
            report += [f"## {path.as_posix()}:{lineno} [{kind}]", lines[lineno - 1].rstrip()]
            report += [f"-> {suggestion}", ""]
    summary = ", ".join(f"{kind}={counts[kind]}" for kind in KINDS if counts[kind]) or "none"
    sys.stdout.write("\n".join(report))
    sys.stderr.write(f"{sum(counts.values())} findings ({summary})\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
