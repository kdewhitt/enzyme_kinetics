---
name: rewrite-docstrings
description: Rewrite the docstrings of named files in one src/enzyme_kinetics package, check every statement against the code, and report changes, domain-knowledge claims, suspected bugs, and stale project docs. Use when given a package NAME and a list of FILES, as in "/rewrite-docstrings core models.py derive.py" or "rewrite docstrings for FILES under NAME". For a quick fix or audit of a single docstring, use the docstrings skill instead.
---

# Rewrite docstrings for a package

## Inputs

- `NAME`: the package under src/enzyme_kinetics, for example `core`.
- `FILES`: file names inside src/enzyme_kinetics/`NAME`, for example `models.py derive.py`.

Read them from the arguments: the first word is `NAME`, the rest are `FILES`. Also accept
`NAME = ...` and `FILES = [...]` forms. If either is missing, or a file does not exist
under src/enzyme_kinetics/`NAME`, ask before starting. In the steps below, `PKG` means
src/enzyme_kinetics/`NAME`.

## 1. Load the rules

- Invoke the project `docstrings` skill (.claude/skills/docstrings/SKILL.md) and follow it,
  together with the general docstring skill it points to. It sets scope: change
  docstrings only, never code, names, signatures, comments, or imports.
- Follow Google style. Where the `docstrings` skill differs from Google style, the skill
  wins.

## 2. Gather context, trusting the code over the docs

Read, in this order:

1. Each file in `FILES`, in full.
2. The sections of docs/PROJECT_OVERVIEW.md that cover these files ("Module Map", "Data Flow",
   "Units of Measure", "Key Design Decisions", "Kinetic Models", "Analytes Tracked"), and
   the parts of README.md that describe their options and outputs. Both are only partly
   audited and may be stale. Confirm every statement in them against the code before
   following it, and note each one you find out of date (step 5).
3. Callers and tests of anything whose purpose, inputs, or outputs stay unclear (search
   `src/` and `tests/`).

Use your knowledge of enzyme kinetics (Michaelis-Menten, Hill, substrate inhibition,
Lineweaver-Burk, error propagation) and of HPLC peak-area quantification to fill gaps, but
the code is the authority on behavior. When the docs or domain knowledge disagree with the
code, describe what the code does and record the conflict for the report.

## 3. Verify before writing

- Check every statement against the code: public and private docstrings, module
  docstrings, and attribute docstrings alike.
- Test each claim about accepted input or edge cases by running it, not only by reading
  the code. Use short `uv run python -c` snippets or a script in the scratchpad
  directory; do not add files to the repo.
- Note any behavior that looks like a bug. Report it; do not fix it.

## 4. Rewrite

- Write concisely and professionally, in plain, precise words. Improve flow by tightening
  or restructuring awkward sentences, not by choosing fancier vocabulary.
- Use one term per concept across all `FILES`. Use "cell" only for table entries;
  otherwise say "value". State the unit of every physical quantity, and say whether a
  velocity or constant is raw (area-based) or calibrated.
- Leave docstrings that already conform and read well unchanged.

## 5. Check and report

Run the `docstrings` skill's check on `FILES` and fix what it reports:

```bash
uv run ruff check --select D,E501 --ignore D105,D107 <files>
```

Also confirm every `*Args` field is listed in its class's `Attributes:` section.

Then reply with the check result and, grouped by file:

- **Changes**: each change, with a one-line reason.
- **Domain knowledge only**: each claim that rests only on general enzyme-kinetics or
  HPLC knowledge, not on the code, README.md, or docs/PROJECT_OVERVIEW.md.
- **Possible bugs**: code behavior that looks wrong, with the input that shows it.
  Not fixed.
- **docs/PROJECT_OVERVIEW.md out of date**: each stale statement, and what the code does.
  Not edited.
- **README.md out of date**: each stale statement, and what the code does. Not edited.

Write "None" under a heading that has nothing to report, so the reader knows it was
checked.
