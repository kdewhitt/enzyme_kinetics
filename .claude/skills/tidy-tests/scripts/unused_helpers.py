"""List shared test helpers and fixtures that no test in the package uses.

Usage: python unused_helpers.py tests/<package>

Shared modules are conftest.py and any non-test_*.py module in the directory. A
top-level name defined there is reported when its name appears nowhere else in the
package's .py files (its own module included, outside its definition and imports).
Fixtures are matched by name, so a fixture requested as a test parameter counts as used.
Exits 1 when something is unused, 0 otherwise.
"""

import ast
import re
import sys
from pathlib import Path


def _defined_names(tree: ast.Module) -> dict[str, int]:
    """Top-level names a module defines, with the line of each definition."""
    names: dict[str, int] = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
            names[node.name] = node.lineno
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    names[target.id] = node.lineno
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            names[node.target.id] = node.lineno
    return names


def _uses(name: str, text: str) -> int:
    """Occurrences of `name` as a whole word, ignoring import lines."""
    pattern = re.compile(rf"(?<![\w.]){re.escape(name)}\b")
    return sum(
        len(pattern.findall(line))
        for line in text.splitlines()
        if not line.lstrip().startswith(("from ", "import "))
    )


def main(directory: Path) -> int:
    """Print each unused shared name in `directory` and return the exit status."""
    files = sorted(directory.rglob("*.py"))
    texts = {path: path.read_text(encoding="utf-8") for path in files}
    shared = [
        path
        for path in files
        if path.parent == directory
        and not path.name.startswith("test_")
        and path.name != "__init__.py"
    ]
    unused: list[str] = []
    for module in shared:
        for name, line in _defined_names(ast.parse(texts[module])).items():
            if name.startswith("__"):
                continue
            # One occurrence in the module itself is the definition.
            count = sum(_uses(name, text) for text in texts.values()) - 1
            if count <= 0:
                unused.append(f"{module.as_posix()}:{line}: {name}")
    sys.stdout.write("\n".join(unused) if unused else "No unused shared helpers.")
    sys.stdout.write("\n")
    return 1 if unused else 0


if __name__ == "__main__":
    if len(sys.argv) != 2 or not Path(sys.argv[1]).is_dir():
        sys.exit(__doc__)
    sys.exit(main(Path(sys.argv[1])))
