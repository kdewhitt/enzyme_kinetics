"""Survey, search, and rename the modules of a package.

By default prints each module's size, docstring summary, public names, and importers,
including subpackages, then names used more than once under `src` and mismatches in lazy
`_EXPORTS` tables. `--brief` prints one line per module, which suits the whole project.
`--refs` prints every line that refers to the named modules. `--rename` shows what a
rename would change, and changes it only with `--apply`.

Reads source only; imports nothing from the project.

Usage:

    python survey.py src/enzyme_kinetics/core
    python survey.py src/enzyme_kinetics --brief
    python survey.py src/enzyme_kinetics/core --refs derive preprocess
    python survey.py src/enzyme_kinetics/core --rename derive constants
    python survey.py src/enzyme_kinetics/core --rename derive constants --apply
"""

import argparse
import ast
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

SEARCH_DIRS = ("src", "tests", "docs", ".claude")
SEARCH_SUFFIXES = {".py", ".md", ".toml", ".mmd"}
# Records of the past: shown, but never to be edited.
HISTORY = ("CHANGELOG.md", "DUPLICATES.md", "audit/", "docs_old/")
SKIPPED = (".claude/worktrees/", ".claude/skills/name-modules/")


def emit(text: str) -> None:
    """Write one line of the report."""
    print(text)  # noqa: T201


# -- Reading source --


def parse(path: Path) -> ast.Module:
    """Return the syntax tree of a source file."""
    return ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path))


def dotted_name(path: Path, src: Path) -> str:
    """Return the import name of a file under `src`."""
    parts = path.relative_to(src).with_suffix("").parts
    return ".".join(parts[:-1] if parts[-1] == "__init__" else parts)


def first_line(node: ast.AsyncFunctionDef | ast.FunctionDef | ast.ClassDef | ast.Module) -> str:
    """Return the first line of a docstring."""
    return (ast.get_docstring(node) or "(no docstring)").split("\n")[0]


def imports_of(path: Path, package: str) -> set[str]:
    """Return the dotted names a file imports, resolving imports relative to `package`."""
    found: set[str] = set()
    for node in ast.walk(parse(path)):
        if isinstance(node, ast.Import):
            found.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            base = node.module or ""
            if node.level:
                parents = package.split(".")
                parents = parents[: len(parents) - node.level + 1]
                base = ".".join([*parents, base] if base else parents)
            found.add(base)
            found.update(f"{base}.{alias.name}" for alias in node.names)
    return found


# -- Lazy exports --


def defined_names(tree: ast.Module) -> set[str]:
    """Return every name a module defines, assigns, or imports."""
    names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
            names.add(node.name)
        elif isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            names.add(node.id)
        elif isinstance(node, ast.ImportFrom):
            names.update(alias.asname or alias.name for alias in node.names)
    return names


def literal_assignment(tree: ast.Module, name: str) -> object:
    """Return the literal value assigned to `name` at top level, or None."""
    for node in tree.body:
        if isinstance(node, ast.Assign):
            targets, value = node.targets, node.value
        elif isinstance(node, ast.AnnAssign):
            targets, value = [node.target], node.value
        else:
            continue
        if value and any(isinstance(t, ast.Name) and t.id == name for t in targets):
            try:
                return ast.literal_eval(value)
            except ValueError:
                return None
    return None


def check_exports(init: Path, src: Path) -> list[str] | None:
    """Return the problems of a package's `_EXPORTS` table, or None if it has none."""
    tree = parse(init)
    exports = literal_assignment(tree, "_EXPORTS")
    if not isinstance(exports, dict):
        return None
    problems: list[str] = []
    public = literal_assignment(tree, "__all__")
    if isinstance(public, list):
        missing, extra = set(public) - set(exports), set(exports) - set(public)
        problems += [f"in __all__ but not _EXPORTS: {n}" for n in sorted(missing)]
        problems += [f"in _EXPORTS but not __all__: {n}" for n in sorted(extra)]
    for name, module in sorted(exports.items()):
        base = init.parent if module.startswith(".") else src
        target = base.joinpath(*module.lstrip(".").split("."))
        path = target.with_suffix(".py")
        if not path.exists():
            path = target / "__init__.py"
        if not path.exists():
            problems.append(f"{name}: module {module} not found")
        elif name not in defined_names(parse(path)):
            problems.append(f"{name}: not defined in {module}")
    return problems


# -- Survey --


def modules_of(package_dir: Path) -> list[Path]:
    """Return the modules of a package and its subpackages, without dunder files."""
    return sorted(p for p in package_dir.rglob("*.py") if not p.stem.startswith("__"))


def shared_names(package_dir: Path, src: Path) -> dict[str, list[str]]:
    """Return the names of this package's modules that `src` uses more than once."""
    paths: defaultdict[str, list[str]] = defaultdict(list)
    for init in src.rglob("__init__.py"):
        paths[init.parent.name].append(f"{init.parent.relative_to(src).as_posix()}/")
    for module in modules_of(src):
        paths[module.stem].append(module.relative_to(src).as_posix())
    wanted = {p.stem for p in modules_of(package_dir)}
    wanted |= {p.parent.name for p in package_dir.rglob("__init__.py")}
    return {n: sorted(found) for n, found in sorted(paths.items()) if n in wanted and found[1:]}


def survey(package_dir: Path, root: Path, *, brief: bool) -> None:
    """Print each module's summary, shared names, and the export checks."""
    src = root / "src"
    imports = {
        path: imports_of(
            path,
            dotted_name(path.parent / "__init__.py", src) if path.is_relative_to(src) else "",
        )
        for path in [*src.rglob("*.py"), *(root / "tests").rglob("*.py")]
    }
    for module in modules_of(package_dir):
        tree = parse(module)
        relative = module.relative_to(package_dir).as_posix()
        name = dotted_name(module, src)
        users = sorted(
            p.relative_to(root).as_posix() for p, found in imports.items() if name in found
        )
        size = len(module.read_text(encoding="utf-8-sig").splitlines())
        if brief:
            emit(f"{relative} ({size} lines): {first_line(tree)}")
            continue
        emit(f"\n== {relative} ({size} lines)")
        emit(f"   {first_line(tree)}")
        for node in tree.body:
            is_definition = isinstance(
                node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef
            )
            if is_definition and not node.name.startswith("_"):
                emit(f"   - {node.name}: {first_line(node)}")
        own = module.parent.relative_to(root).as_posix() + "/"
        outside = [u for u in users if not u.startswith(("tests/", own))]
        emit(f"   imported by {len(users)} files")
        emit(f"   outside its package and tests: {outside or 'none'}")

    emit("\n== Names used more than once (a trailing / is a subpackage)")
    for name, paths in shared_names(package_dir, src).items():
        emit(f"   {name}: {', '.join(paths)}")

    emit("\n== Lazy exports")
    for init in sorted(package_dir.rglob("__init__.py")):
        problems = check_exports(init, src)
        if problems is None:
            continue
        label = init.parent.relative_to(src).as_posix()
        for problem in problems or ["consistent"]:
            emit(f"   {label}: {problem}")


# -- References --


def searched_files(root: Path) -> list[tuple[str, Path]]:
    """Return the text files that may name a module, with their paths from `root`."""
    files = [
        p for d in SEARCH_DIRS for p in (root / d).rglob("*") if p.suffix in SEARCH_SUFFIXES
    ]
    files += [*root.glob("*.md"), *root.glob("*.toml")]
    files += [p for d in ("audit", "docs_old") for p in (root / d).rglob("*.md")]
    named = sorted((p.relative_to(root).as_posix(), p) for p in set(files))
    return [(r, p) for r, p in named if "__pycache__" not in r and not r.startswith(SKIPPED)]


class Target:
    """Patterns that find the references to one module of one package."""

    def __init__(self, package_dir: Path, root: Path, old: str) -> None:
        """Build the patterns for `old`, a module directly inside `package_dir`."""
        self.package = dotted_name(package_dir / "__init__.py", root / "src")
        self.src_dir = package_dir.relative_to(root).as_posix() + "/"
        parts = self.package.split(".")[1:]
        self.top = parts[0] if parts else ""
        self.tail = "".join(f"{p}/" for p in parts)
        self.test_dirs = (f"tests/{self.tail}", f"tests/{self.top}/")
        self.local = (self.src_dir, *self.test_dirs, f"docs/overviews/{self.top}.md")
        word = re.escape(old)
        self.dotted = re.compile(rf"\b{re.escape(self.package)}\.{word}\b")
        # A path to the module, not preceded by another directory.
        self.path = re.compile(
            rf"(?<![\w/.\\])((?:src/)?(?:enzyme_kinetics/)?{re.escape(self.tail)}){word}\.py\b"
        )
        self.test_path = re.compile(rf"\b(tests/{re.escape(self.tail)})test_{word}\.py\b")
        self.test_name = re.compile(rf"(?<![\w/])test_{word}\.py\b")
        # Any other mention, in the files where the bare name likely means this module.
        patterns = [
            rf"""["'`]\.?{word}(\.py)?["'`]""",
            rf"from \.{word}\b",
            rf"\btest_{word}\b",
            rf"from (\.|{re.escape(self.package)}) import .*\b{word}\b",
        ]
        if len(parts) > 1:  # a subpackage, also written as core.axes or core/axes.py
            patterns.append(rf"(?<![\w.]){re.escape(parts[-1])}[./]{word}\b")
        self.bare = re.compile("|".join(patterns))

    def mentions(self, relative: str, line: str) -> bool:
        """Return True if a line of a file refers to the module."""
        if self.dotted.search(line) or self.path.search(line) or self.test_path.search(line):
            return True
        return relative.startswith(self.local) and bool(self.bare.search(line))


def references(package_dir: Path, root: Path, old_names: list[str]) -> None:
    """Print every line that refers to one of the old module names."""
    for old in old_names:
        target = Target(package_dir, root, old)
        emit(f"\n== {old}")
        for relative, path in searched_files(root):
            text = path.read_text(encoding="utf-8", errors="replace")
            for number, line in enumerate(text.splitlines(), 1):
                if target.mentions(relative, line):
                    tag = "history" if relative.startswith(HISTORY) else "update?"
                    emit(f"   [{tag}] {relative}:{number}: {line.strip()[:120]}")


# -- Rename --


def rewrite(target: Target, relative: str, line: str, old: str, new: str) -> str:
    """Return a line with the references that are safe to replace automatically."""
    line = target.dotted.sub(f"{target.package}.{new}", line)
    line = target.path.sub(rf"\g<1>{new}.py", line)
    line = target.test_path.sub(rf"\g<1>test_{new}.py", line)
    word = re.escape(old)
    if relative.startswith(target.local):
        line = target.test_name.sub(f"test_{new}.py", line)
    if relative.startswith(target.src_dir) and "/" not in relative[len(target.src_dir) :]:
        line = re.sub(rf"\bfrom \.{word}\b", f"from .{new}", line)
        if relative.endswith("__init__.py"):
            line = re.sub(rf"""(["'])\.{word}\1""", rf"\g<1>.{new}\g<1>", line)
    if relative.startswith(target.test_dirs):
        # The layer map of a structure test, and the module column of a test README.
        if relative.endswith(("test_structure.py", "test_layering.py")):
            line = re.sub(rf"""(["']){word}\1""", rf"\g<1>{new}\g<1>", line)
        if relative.endswith("README.md"):
            line = re.sub(rf"`{word}\.py`", f"`{new}.py`", line)
    return line


def planned_moves(package_dir: Path, root: Path, old: str, new: str) -> list[tuple[Path, Path]]:
    """Return the files to move, raising ValueError if the rename cannot be made."""
    module = package_dir / f"{old}.py"
    if not new.isidentifier():
        raise ValueError(f"{new!r} is not a valid module name")
    if not module.exists():
        raise ValueError(f"{module} does not exist; point at the module's own package")
    moves = [(module, package_dir / f"{new}.py")]
    target = Target(package_dir, root, old)
    top_package = root / "src" / "enzyme_kinetics" / target.top
    # A flat test directory serves every subpackage, so move only an unambiguous test.
    if len(list(top_package.rglob(f"{old}.py"))) == 1 or package_dir == top_package:
        for directory in dict.fromkeys(target.test_dirs):
            test = root / directory / f"test_{old}.py"
            if test.exists():
                moves.append((test, test.with_name(f"test_{new}.py")))
                break
    for _, destination in moves:
        if destination.exists() or destination.with_suffix("").is_dir():
            raise ValueError(f"{destination} already exists")
    return moves


def move(source: Path, destination: Path, root: Path) -> None:
    """Move a file with git, or plainly when git does not track it."""
    done = subprocess.run(
        ["git", "-C", str(root), "mv", str(source), str(destination)],
        capture_output=True,
        check=False,
    )
    if done.returncode:
        source.rename(destination)


def rename(package_dir: Path, root: Path, old: str, new: str, *, apply: bool) -> None:
    """Show, and with `apply` make, the changes that rename one module."""
    moves = planned_moves(package_dir, root, old, new)
    target = Target(package_dir, root, old)
    edits: dict[Path, bytes] = {}
    review: list[str] = []
    emit("== Moves")
    for source, destination in moves:
        emit(f"   {source.relative_to(root).as_posix()} -> {destination.name}")
    emit("\n== Automatic edits")
    for relative, path in searched_files(root):
        if relative.startswith(HISTORY):
            continue
        text = path.read_bytes().decode("utf-8", errors="surrogateescape")
        lines = text.splitlines(keepends=True)
        for number, line in enumerate(lines, 1):
            # Other skills' prompts quote old names on purpose: report them only.
            changed = (
                line
                if relative.startswith(".claude/")
                else rewrite(target, relative, line, old, new)
            )
            if changed != line:
                lines[number - 1] = changed
                emit(f"   {relative}:{number}: {changed.strip()[:120]}")
            if target.mentions(relative, changed):
                review.append(f"   {relative}:{number}: {changed.strip()[:120]}")
        if "".join(lines) != text:
            edits[path] = "".join(lines).encode("utf-8", errors="surrogateescape")

    emit("\n== Review by hand (may mean something else; left unchanged)")
    for item in review or ["   none"]:
        emit(item)
    emit("\n== Also by hand: CHANGELOG.md entry, ruff import sort, tests")
    if not apply:
        emit("\nDry run: nothing changed. Add --apply to make these changes.")
        return
    for path, content in edits.items():
        path.write_bytes(content)
    for source, destination in moves:
        move(source, destination, root)
    emit(f"\nApplied: {len(moves)} files moved, {len(edits)} files edited.")


# -- Command line --


def main() -> None:
    """Run the survey, the reference search, or a rename."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("package", type=Path, help="package directory under src/")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--brief", action="store_true", help="one line per module")
    mode.add_argument("--refs", nargs="+", metavar="MODULE", help="list references")
    mode.add_argument("--rename", nargs=2, metavar=("OLD", "NEW"), help="rename a module")
    parser.add_argument("--apply", action="store_true", help="make the --rename changes")
    args = parser.parse_args()
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    if args.apply and not args.rename:
        parser.error("--apply needs --rename")

    package_dir = args.package.resolve()
    if not (package_dir / "__init__.py").exists():
        parser.error(f"{args.package} is not a package directory")
    root = next((p.parent for p in package_dir.parents if p.name == "src"), None)
    if root is None:
        parser.error(f"{args.package} is not under a src/ directory")

    if args.refs:
        references(package_dir, root, args.refs)
    elif args.rename:
        try:
            rename(package_dir, root, *args.rename, apply=args.apply)
        except ValueError as error:
            parser.error(str(error))
    else:
        survey(package_dir, root, brief=args.brief)


if __name__ == "__main__":
    main()
