---
name: reword-phrase
description: Audit every use of one vague or overused word or phrase (such as "leave out", "handle", "deal with", "take care of") in src/enzyme_kinetics docstrings and comments, README.md, and docs/PROJECT_OVERVIEW.md, then replace each with the precise plain verb for what the code actually does there, consistent with each package's vocabulary. Use when asked to "audit the usage of <phrase>", "replace <phrase> in the docstrings", "suggest a better word for <phrase>", "elevate the writing", or "this phrase is overused", even if the user names only one package. Changes wording only, never code, names, or signatures. Not for rewriting whole docstrings (docstrings or rewrite-docstrings) or error-message text (error-messages).
---

# Reword one phrase across src/enzyme_kinetics

A phrase like "leave out" is clear but vague: it hides whether a row is dropped, a peak is
skipped, or a column is omitted. The goal is not fancier words. It is the precise verb for
each meaning. Avoid inflated choices ("elide", "forgo", "preclude", "utilize"); the
enzyme_kinetics docstring standard asks for plain prose.

## 1. Find every occurrence

Search all its forms (every tense and person), including phrases that wrap across lines in
a docstring. For a phrasal verb, allow one word between the parts ("leave the index out"):

```
Grep multiline=true, path=src/enzyme_kinetics, pattern:
(?i)\b(leave|leaves|leaving|left)\s+(\w+\s+)?out\b|\b(leave|leaves|leaving|left)\s*\n\s*(\w+\s+)?out\b
```

A single-line search misses the wrapped ones (`peaks left\n out of the plot`). Also
search `tests/` for the phrase: if a test checks help text or messages, it must change too.

## 2. Classify each by meaning and pick a replacement

Read enough context for each hit to say what actually happens, then group the hits by
meaning. Each meaning gets one verb, used the same way everywhere. Before choosing, read the
sections of docs/PROJECT_OVERVIEW.md on the modules in scope: its vocabulary wins where it already
names the concept. For example, a peak whose primary fit fails is **omitted from results**
with a warning, a standards peak with no raw fit is **skipped**, `fit_calibration`
**drops** rows with non-finite values, and the efficiency plot **excludes** `OLV`.

The mapping used for "leave out":

| Meaning in context | Replacement |
|---|---|
| Rows or values removed from data before a computation (non-finite standards, non-positive points in Lineweaver-Burk) | **excluded** (from X); **dropped** when a frame loses rows |
| A peak whose fit fails | **logged and omitted** from results |
| Peaks with too few points; standards peaks with no raw fit | **skipped** |
| A label, prefix, or string that lacks a part | **omits** / **omitting** |
| A column emitted only for some models (`hill_n`, `ki` in `to_dict()`) | **omitted** |
| `index=False` in `to_csv` keywords | "to **omit** the row index" |
| Compounds the user filters out with an `exclude` option | "compounds to **exclude**" (matches the parameter) |
| Index artifacts removed by `read_clean_csv` | **dropped** |
| Third-party behavior that does not carry something over | **skips** / **drops** / **does not copy** |

Watch for doubled words: `skipped: Peaks skipped because...` should become
`skipped: Peaks with fewer than three points...`.

In plan mode, put this table and the list of sites in the plan file and stop there.

## 3. Edit

- Use the Edit tool, one phrase at a time, and change nothing else on the line. Do not
  batch the edits through a script: in auto mode a bulk rewrite is likely to be refused,
  and the Edit tool keeps each file's CRLF or LF line endings.
- Use `replace_all` only when every occurrence in that file has the same meaning.
- Keep lines within 99 characters, ruff's `line-length`. If a replacement makes a line too
  long, move one word to the next line instead of rewrapping the whole paragraph.
- README.md and docs/PROJECT_OVERVIEW.md are in scope for consistency, but edit them only when
  the user's request covers them. Auto mode may refuse the edit otherwise. If it does,
  finish the `.py` files and list the remaining Markdown lines with the suggested wording.
- Code comments count as prose: change them; leave commented-out code alone.

## 4. Check

- Re-run the multiline search from step 1: no hits, except any kept on purpose.
- Check only the changed lines for length; the tree often has other ruff errors already:

  ```bash
  git diff -U0 -- 'src/enzyme_kinetics/*.py' | grep -E '^\+[^+]' | awk '{ if (length($0)-1 > 99) print length($0)-1": "$0 }'
  ```

- If `tests/` used the old phrase, run those tests.

## 5. Report

- The mapping table, with one example rewrite per row as `file:line` links.
- Any choice that follows a package vocabulary rather than the table, and why.
- What was not changed and why (a refused edit, a deliberate keep).
- Checks run, and that other ruff errors in the tree were already there.

Do not commit; ask first.
