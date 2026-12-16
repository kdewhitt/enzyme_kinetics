"""Reorder a module's top-level definitions under section headings.

Usage: reorder.py <module.py> <layout.json>, where the layout is a list of
[title, [name, ...]] pairs. Definitions are moved as whole blocks of source lines. A
top-level statement between definitions that binds one name, such as a constant, a
module variable, or a `type` alias, moves the same way under that name, so it can stay
below the definitions it is built from. A comment standing apart between two blocks
moves with the one after it, keeping its spacing, and one after the last block stays at
the end of the file. The module is left untouched when anything other than blank lines
and earlier headings would be lost.
"""

import ast
import io
import json
import re
import sys
import tokenize
from collections import Counter
from pathlib import Path

RULE = "# " + "-" * 77  # 79 characters, the width of every banner in src/ and tests/
HEADING_RE = re.compile(r"^# -{20,}\n# [^\n]*\n# -{20,}\n", re.MULTILINE)
DEFINITIONS = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)


def _block_name(node: ast.stmt) -> str | None:
    """Return the name a top-level statement defines or binds, or None if not just one."""
    if isinstance(node, DEFINITIONS):
        return node.name
    if isinstance(node, ast.TypeAlias) and isinstance(node.name, ast.Name):
        return node.name.id
    if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
        return node.target.id
    if (
        isinstance(node, ast.Assign)
        and len(node.targets) == 1
        and isinstance(node.targets[0], ast.Name)
    ):
        return node.targets[0].id
    return None


def _is_attribute_docstring(node: ast.stmt, previous: ast.stmt | None) -> bool:
    """Return True if node is a bare string right under a named assignment or alias."""
    return (
        isinstance(node, ast.Expr)
        and isinstance(node.value, ast.Constant)
        and isinstance(node.value.value, str)
        and previous is not None
        and not isinstance(previous, DEFINITIONS)
        and _block_name(previous) is not None
    )


def _block_end(lines: list[str], node: ast.stmt) -> int:
    """Return the index of the line after node, its trailing blank lines, and comments.

    Indented comments under a body belong to it, not to the next definition.
    """
    end = node.end_lineno or node.lineno
    while end < len(lines) and (not lines[end].strip() or re.match(r"\s+#", lines[end])):
        end += 1
    return end


def _comments(source: str) -> Counter[str]:
    """Count the comments of source, leaving out section headings."""
    readline = io.StringIO(HEADING_RE.sub("", source)).readline
    return Counter(
        token.string
        for token in tokenize.generate_tokens(readline)
        if token.type == tokenize.COMMENT
    )


def _statements(source: str) -> list[str]:
    """Return the top-level statements of source as sorted AST dumps."""
    return sorted(ast.dump(node) for node in ast.parse(source).body)


def reorder(source: str, layout: list[tuple[str, list[str]]]) -> str:
    """Return source with its blocks in layout order, one heading per section."""
    stripped = HEADING_RE.sub("", source)
    lines = stripped.split("\n")
    body = ast.parse(stripped).body
    first = next((i for i, node in enumerate(body) if isinstance(node, DEFINITIONS)), None)
    if first is None:
        sys.exit("No functions or classes to reorder.")

    blocks: dict[str, str] = {}
    header = ""
    previous = 0
    last: ast.stmt | None = None
    last_name, start = "", 0
    for node in body[first:]:
        name = _block_name(node)
        if _is_attribute_docstring(node, last):
            # A string under an assignment documents it, so it moves with that block.
            name, begin = last_name, start
            end = _block_end(lines, node)
            blocks[name] = "\n".join(lines[begin:end]).strip("\n")
            previous, last = end, node
            continue
        if name is None:
            sys.exit(
                f"Line {node.lineno}: a statement between definitions binds no single "
                "name. Move it to the header by hand, then run again."
            )
        if name in blocks:
            sys.exit(f"Line {node.lineno}: {name!r} is defined twice.")
        decorators = getattr(node, "decorator_list", [])
        begin = min([node.lineno, *(d.lineno for d in decorators)]) - 1
        while begin and lines[begin - 1].startswith("#"):
            begin -= 1
        if not blocks:
            header, previous = "\n".join(lines[:begin]).rstrip(), begin
        elif note := next((line for line in lines[previous:begin] if line.strip()), None):
            sys.stdout.write(f"Standalone comment kept above {name}: {note}\n")
        end = _block_end(lines, node)
        blocks[name] = "\n".join(lines[previous:end]).strip("\n")
        last, last_name, start, previous = node, name, previous, end
    footer = "\n".join(lines[previous:]).strip("\n")

    named = Counter(name for _, names in layout for name in names)
    if named != Counter(blocks.keys()):
        sys.exit(
            f"Layout must name each definition and statement once. Missing: "
            f"{sorted(set(blocks) - set(named))}; unknown: "
            f"{sorted(set(named) - set(blocks))}; repeated: "
            f"{sorted(name for name, count in named.items() if count > 1)}."
        )

    parts = [header]
    for title, names in layout:
        parts.append(f"{RULE}\n# {title}\n{RULE}")
        parts.extend(blocks[name] for name in names)
    parts.append(footer)
    return "\n\n\n".join(part for part in parts if part) + "\n"


def main() -> None:
    """Reorder the module named on the command line and verify nothing changed."""
    if len(sys.argv) != 3:
        sys.exit("Usage: reorder.py <module.py> <layout.json>")
    path, layout_path = Path(sys.argv[1]), Path(sys.argv[2])
    raw = path.read_bytes().decode("utf-8")
    source = raw.replace("\r\n", "\n")
    result = reorder(source, json.loads(layout_path.read_text(encoding="utf-8")))

    if _statements(source) != _statements(result):
        sys.exit("Aborted: the definitions would change.")
    if _comments(source) != _comments(result):
        sys.exit("Aborted: comments would be lost or added.")

    if "\r\n" in raw:
        result = result.replace("\n", "\r\n")
    path.write_bytes(result.encode("utf-8"))
    sys.stdout.write(f"Reordered {path}\n")


if __name__ == "__main__":
    main()
