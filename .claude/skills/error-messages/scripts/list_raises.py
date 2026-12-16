"""List every raised exception under a source tree, flagging messages that may need work.

Usage:
    uv run python .claude/skills/error-messages/scripts/list_raises.py [ROOT ...] [--weak]

ROOT defaults to src/enzyme_kinetics and may be a package directory or a single .py file. Each raise is
printed as a `## path:line [flags]` heading followed by its source. With --weak, only the
raises with at least one flag are printed. A summary line on stderr gives the counts.

Flags are hints for triage, not verdicts; read each flagged message before changing it.

- indirect: the message is not written at the raise (a variable, a helper call such as
  _invalid(...), or an exception class with its own __str__). Read the builder.
- no-value: an f-string or literal with no interpolated value, so the offending input is
  not shown.
- no-fix: a single sentence or clause, so there is likely no part saying how to fix the
  input. Sentences and semicolon clauses both count.
- no-period: the message does not end with a period.

Skipped as conventional: bare `raise`, `raise name` re-raises, SystemExit, and the
AttributeError of a module-level __getattr__.
"""

import ast
import sys
from collections.abc import Iterator
from pathlib import Path


def _iter_files(roots: list[Path]) -> Iterator[Path]:
    """Yield the .py files under each root, in sorted order."""
    for root in roots:
        if root.is_file():
            yield root
        else:
            yield from sorted(root.rglob("*.py"))


def _message_parts(call: ast.Call) -> tuple[str, bool] | None:
    """Return the literal text of the first argument and whether it interpolates a value.

    Returns None when the first argument is not a string literal, f-string, or a
    concatenation of them.
    """
    if not call.args:
        return None
    node = call.args[0]
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value, False
    if isinstance(node, ast.JoinedStr):
        text = "".join(
            part.value if isinstance(part, ast.Constant) else "{}" for part in node.values
        )
        return text, any(isinstance(part, ast.FormattedValue) for part in node.values)
    return None


def _flags(node: ast.Raise, in_getattr: bool) -> list[str] | None:
    """Return the flags for one raise, or None when it is skipped."""
    exc = node.exc
    if exc is None or isinstance(exc, ast.Name):
        return None
    if not isinstance(exc, ast.Call):
        return ["indirect"]
    name = exc.func.id if isinstance(exc.func, ast.Name) else None
    if name == "SystemExit" or (name == "AttributeError" and in_getattr):
        return None
    parts = _message_parts(exc)
    if parts is None:
        return ["indirect"]
    text, has_value = parts
    text = text.strip()
    flags = []
    if not has_value:
        flags.append("no-value")
    # A fix often follows a semicolon ("...; drop or rename one."), so count clauses.
    clauses = text.replace("? ", ". ").replace("; ", ". ")
    sentences = [s for s in clauses.split(". ") if s.strip()]
    if len(sentences) < 2:
        flags.append("no-fix")
    if not text.endswith((".", ".)", "?")):
        flags.append("no-period")
    return flags


def _getattr_lines(tree: ast.Module) -> set[int]:
    """Return the line numbers inside a module-level __getattr__."""
    lines: set[int] = set()
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == "__getattr__":
            lines.update(range(node.lineno, (node.end_lineno or node.lineno) + 1))
    return lines


def main(argv: list[str]) -> int:
    """Print the raises under the roots in argv and return 0."""
    weak_only = "--weak" in argv
    roots = [Path(arg) for arg in argv if arg != "--weak"] or [Path("src/enzyme_kinetics")]
    total = flagged = 0
    for path in _iter_files(roots):
        source = path.read_text(encoding="utf-8")
        tree = ast.parse(source)
        getattr_lines = _getattr_lines(tree)
        raises = [n for n in ast.walk(tree) if isinstance(n, ast.Raise)]
        for node in sorted(raises, key=lambda n: n.lineno):
            flags = _flags(node, node.lineno in getattr_lines)
            if flags is None:
                continue
            total += 1
            flagged += bool(flags)
            if weak_only and not flags:
                continue
            label = f" [{', '.join(flags)}]" if flags else ""
            sys.stdout.write(f"## {path.as_posix()}:{node.lineno}{label}\n")
            sys.stdout.write(f"{ast.get_source_segment(source, node)}\n")
    sys.stderr.write(f"{total} raises, {flagged} flagged\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
