---
name: use-filter
description: Find list, set, and generator comprehensions and append loops in src/enzyme_kinetics that would be clearer and faster with Python's built-in filter(), and rewrite only those, proving each rewrite keeps the same items. Use when asked to "use filter() where it helps", "find loops that should be filter", "replace comprehensions with filter", "look for filter() opportunities in <package>", or to speed up a comprehension that only drops items, even if the user names only one file. Changes the filtering expression only, never what it returns or what the caller sees. Not for map() or general loop refactors (refactor-module) or for comprehensions that transform items.
---

# Rewrite filtering comprehensions with filter()

`filter(pred, items)` runs its loop in C, so when the predicate is already a callable, or
plain truthiness, it beats a comprehension that calls the same predicate from Python
bytecode: `"".join(filter(str.isalnum, s))` ran about twice as fast as
`"".join(ch for ch in s if ch.isalnum())`, and `tuple(filter(None, tags))` about 2.3 times
as fast as `tuple(t for t in tags if t)`. It also reads as what it is: keep these items.
Once a lambda is needed, the comprehension reads better and the speed gain goes away. The
job is to find the few comprehensions on the right side of that line and change only those.

## What qualifies

Rewrite only when all of these hold:

- The item is kept unchanged: `[x for x in xs if ...]`, not `[f(x) for x in xs if ...]`.
- One `for` and one condition, with no `and` or `or`.
- The condition is one of:
  - **truthiness**, `if x`: becomes `filter(None, xs)`. Same items, exactly.
  - **an existing callable**, `if f(x)`: a function (`_is_indexlike`), a bound method
    (`self._sanitize`), or a local predicate or lambda already bound to a name
    (`is_match`). Becomes `filter(f, xs)`.
  - **a no-argument method of the item**, `if x.m()`: becomes `filter(Type.m, xs)`, but
    only when every item is a `Type` (or a subclass). `str.isalnum` over the characters of a
    string and `Path.is_file` over `Path.glob` results are safe; `str.isalnum` over
    `frame.columns` is not, since pandas labels need not be strings and the unbound method
    raises `TypeError` on anything else.

Skip, and list in the report with the reason:

- **Transforms** (`f".{s}" for s in ...`, `str(part) for part in ...`).
- **Membership tests** (`if c in frame.columns`): `filter(frame.columns.__contains__, ...)`
  reads worse.
- **Negations** (`if not x.isspace()`): the builtin has no negated form. Mention
  `itertools.filterfalse` only if the user asks; it is not the builtin.
- **`is not None`**: `filter(None, ...)` also drops `0`, `""`, `0.0`, and empty containers.
  Rewrite only when the code shows no item can be falsy, and say how you know. A retention
  time or a percentage bound of `0` is valid, so numeric values almost always disqualify.
- **Compound or multi-`for` comprehensions**, and dict comprehensions.
- **Commented-out code.**

## Keep the result type

- A list comprehension becomes `list(filter(...))` when the caller needs a list: `len()`,
  indexing, returning it, a pydantic field, a value logged lazily.
- A generator expression passed to `join`, `tuple`, `sorted`, `set`, `any`, `all`, `min`,
  `max`, or `sum` takes `filter(...)` directly, with no extra wrapper.
- `filter(None, Iterable[T | None])` narrows to `T` for type checkers, so
  `list(filter(None, names))` with `names: Sequence[str | None]` is `list[str]`.

## 1. Read the rules and take a baseline

- Read the docs/PROJECT_OVERVIEW.md sections on the packages in scope, and its "Tooling and
  Conventions" section for which checks the project uses (ruff, ty). The project has no test
  suite yet; when `tests/` is missing, say so, skip the pytest comparison in step 5, and rely
  on the equivalence script in step 4.
- The working tree usually holds the user's uncommitted work, and some tests already fail
  or do not import. Copy the tree to the scratchpad before editing so there is a baseline:

  ```bash
  B="<scratchpad>/baseline"; rm -rf "$B"; mkdir -p "$B"; cp -r src pyproject.toml "$B"/
  ```

## 2. List the candidates

```bash
uv run python .claude/skills/use-filter/scripts/list_filter_candidates.py [ROOT ...] [--only KIND,...]
```

ROOT defaults to src/enzyme_kinetics. Kinds are `truthy`, `callable`, `method`, `not-none`, and
`negated`; the script's docstring says what each means, and each finding comes with a
suggested rewrite. It already leaves out transforms, membership tests, and compound
conditions. The kinds are hints: `not-none` and `negated` are usually skips, and `method`
needs the element type checked by hand. Read the code around each finding before deciding.

## 3. Rewrite

- Edit with the Edit tool, one expression at a time, and change nothing else on the line.
- Keep each file's line endings. With `core.autocrlf = true`, many files in the working
  tree are CRLF even though the repository stores LF, and git diff hides the difference.
  The Edit tool keeps them. If you script edits, read and write bytes; `Path.read_text`
  plus `write_text` turns CRLF into LF and rewrites every line of the file. Check before
  and after with:

  ```bash
  uv run python -c "import pathlib,sys; [print(f, (b:=pathlib.Path(f).read_bytes()).count(b'\r\n'), b.count(b'\n')) for f in sys.argv[1:]]" <changed files>
  ```

  The two counts must match for every file.
- Add `from pathlib import Path` or another import only if an unbound method needs it and
  it is not imported already.

## 4. Prove equivalence

Write a script in the scratchpad that, for each rewrite, runs the old and the new
expression on the same inputs and asserts equal results. Use inputs that probe the edge
the rewrite depends on: empty strings, `None`, `0`, non-ASCII letters and digits for
`str.isalnum`, directories mixed with files for `Path.is_file`. Time the rewrites in hot
paths (`timeit`, about 200 000 runs) so the report can give the speedup.

## 5. Check against the baseline

Undo the rewrites in the baseline copy (replace each new expression with the old one there),
then compare:

```bash
uv run ruff check <changed files>
uv run ruff format --check <changed files>
uv run pytest -q --continue-on-collection-errors -p no:cacheprovider 2>&1 | grep -E "^(FAILED|ERROR)" | sed 's/ - .*//' | sort > new_fail.txt
PYTHONPATH="$B/src" uv run pytest -q --continue-on-collection-errors -p no:cacheprovider 2>&1 | grep -E "^(FAILED|ERROR)" | sed 's/ - .*//' | sort > base_fail.txt
diff base_fail.txt new_fail.txt
```

`PYTHONPATH` makes the baseline copy shadow the editable install; confirm with
`PYTHONPATH="$B/src" uv run python -c "import enzyme_kinetics; print(enzyme_kinetics.__file__)"`. The failure
lists must be identical, and ruff must report no new error on a changed line (the files may
already have errors; compare counts against the baseline with `--stdin-filename` or by
running ruff inside `$B`).

## 6. Report

- A table of each change: file:line, before, after.
- The measured speedups for the hot paths.
- What was reviewed and left alone, grouped by reason (transform, membership, negation,
  `is not None` with possibly falsy values, compound condition), naming any close call.
- Checks: the equivalence script's absolute path, ruff before and after, and the test
  failures that exist with and without the change.
- Anything that went wrong and was put right, such as line endings.

Do not commit; ask first. When the user asks only to find or list, report the candidates
with the proposed rewrite and change no files.
