---
name: add-issue
description: Add a feature request or bug report to a repository's ISSUES.md (or similar in-repo issue tracker file), checked against the code, in the file's own format and numbering. Use when asked to "add a feature request", "file a bug", "add an issue to ISSUES.md", "log this as a FEAT/BUG", "track this idea", or "note this problem for later", even if the user gives only a one-line idea. Also use to create, set up, or reformat an ISSUES.md, or to migrate a TODO.md or ROADMAP.md into one. Edits only the tracker file. Not for GitHub/Jira/Linear issues, CHANGELOG entries, or fixing the bug itself.
---

# Add an entry to ISSUES.md

The user hands over a rough idea ("add an option `--x` that does y", "a UI for
this package", "prune breaks on read-only folders"). Turn it into an entry a
future contributor can act on without the conversation: grounded in the real
code, honest about open design questions, and with a testable finish line.

## 1. Read the tracker as it is now

Read the whole file before editing, every time. The user edits between turns
and conversations get rewound, so entries you remember may be gone, and ones
you don't remember may be there. Never assume the file matches your memory.

Take from the file itself:

- **Conventions**: a "How to use this file" section, status and priority
  vocabularies, area names, and the entry template. Follow them exactly; they
  override anything below.
- **Next ID**: scan every section, including **Done** and **Declined**, for
  the highest number of that kind (`FEAT-n`, `BUG-n`), and use the next one.
  Gaps are fine (an ID may have moved or been dropped); never reuse a number.
- **Placement**: usually the end of the matching section, just before the next
  `##` heading.
- **House style**: line wrap width, backticks for code, how entries cite files,
  and how they refer to each other ("See FEAT-1", "BUG-5 is the same gap").

If there is no tracker file, create one first (see **Creating ISSUES.md**
below), then continue.

## 2. Check the idea against the code

Spend a few searches before writing. This is what makes the entry useful
rather than a restated wish.

- Grep the names the user mentions (flags, fields, functions, modules) and cite
  where they actually live. Correct a premise quietly in the entry when the
  code disagrees: if a flag exists on only one command, say so and turn that
  into a design question.
- Look for the existing pattern the feature should copy: an optional extra in
  `pyproject.toml`, a config file loader, a progress or event hook, a
  similar command.
- Read the project's instructions (CLAUDE.md, CONTRIBUTING, architecture docs)
  for invariants the feature must respect, such as layering rules, safety
  guarantees, or platform requirements, and name the ones it touches.
- Find related entries in the tracker and cross-reference them by ID.
- For a bug, find the code path responsible if you can, without fixing it.

Do not claim behavior you have not checked. If a fact matters but checking it
is expensive (reproducing on another OS), say it is untested.

## 3. Write the entry

Use the file's template. A common one:

```markdown
### FEAT-n: Short title

- **Status:** open | **Priority:** medium | **Area:** `cli`
- **Summary:** What is wanted or wrong, and why.
- **Notes:** Design questions, related code, edge cases.
- **Done when:** Observable outcome, including tests and docs.
```

Fill every field:

- **Title**: short, specific, with the flag or command in backticks.
- **Status**: `needs design` when the notes hold real open decisions; `open`
  when the path is clear; `planned` only if the user said so.
- **Priority**: by the file's scale. Reserve the top level for safety or data
  loss; a convenience feature is low.
- **Area**: the package(s) affected, using the file's names; a new package can
  be named as such ("new `gui` package").
- **Summary**: the user's idea in one to three sentences, plus why it is worth
  having. Keep the user's own examples (their flag names, their tools).
- **Notes**: the substance. Include, as they apply:
  - where the relevant code lives (`module.py`, `ClassName`, `function`);
  - each design decision as a question to settle, with the options and a
    leaning if one is clearly better;
  - which project invariants or existing behaviors it must not break;
  - alternatives worth weighing (a more general mechanism than the one asked
    for, a library with a friendlier license);
  - dependencies on, or overlaps with, other entries by ID.
- **Done when**: concrete and checkable: what a user can run and observe, the
  tests that cover it (name the test directory), and the docs that change
  (README section, help text, changelog).

For a **bug**, the Summary also states how it was reproduced (command, flags,
platform), what the user sees versus what happens, and what a dry run shows.
Notes end with a workaround when one exists ("Until fixed, use ..."). Never
include secrets, personal paths, or real user data in a reproduction.

Write plain, direct prose in the file's voice. Keep the user's suggestions as
suggestions ("Consider prototyping in Figma"), not as decided facts, unless
they stated them as requirements.

## 4. Insert and report

- Insert with one edit at the chosen place; leave every other entry as it is.
- Re-read the lines around the edit to confirm placement and heading level.
- A documentation-only change needs no test run; say that you skipped it
  rather than claiming tests passed.
- Report to the user: the ID and title with a link to the line, the field
  values, and a short plain summary of the design questions you recorded,
  especially any place the code differed from what they assumed. Do not
  commit unless asked.

## Creating ISSUES.md

Do this when the repository has no tracker file, or the user asks for one.

1. **Look for an existing tracker first.** Search the root and `docs/` for
   `ISSUES.md`, `TODO.md`, `ROADMAP.md`, `BACKLOG.md`, `_FUTURE.md`, or a
   `## TODO` section in the README. If one exists, ask whether to add to it,
   rename it, or migrate it into a new `ISSUES.md`; do not create a second
   tracker silently.
2. **Start from the template.** Copy `references/issues-template.md` to
   `ISSUES.md` at the repository root and replace its placeholders:
   - `PROJECT`: the project name from `pyproject.toml`, `package.json`, or
     the README title.
   - `AREAS`: the top-level packages or components, in backticks, comma
     separated, with the location they live under (for example "the
     `src/pkg` package affected (`cli`, `core`, `io`)"). List directories,
     not guesses.
   - `AREA` in the template: one real area from that list.
   - `SOURCE_NOTE`: delete it, or say where migrated entries came from and
     that they were checked against the code ("Ideas from `TODO.md` were
     checked against the code (as of 1.2.0) and migrated here.").
3. **Fit the legend to the repo.** Keep the SECURITY.md bullet only if that
   file exists; otherwise drop it, or point to the project's private contact.
   Keep the CHANGELOG bullet only if there is a changelog. If the project's
   docs already use different status or priority words, use theirs.
4. **Migrate old entries**, if any: rewrite each into the template, check
   every claim against the current code, number them `BUG-1`, `FEAT-1`, ...
   in their original order, and put anything already fixed in **Done** and
   anything no longer wanted in **Declined**, each with a one-line reason.
5. If the user also asked for an entry, add it as in sections 2 to 4 above,
   replacing the section's "None yet." line with it.

Mention the new file in the report and offer, without doing it, to link it
from the README or CONTRIBUTING.

## Formatting rules

These apply to a new file, and to an existing one that has no rules of its
own. An existing file's own conventions always win; never reformat entries
you were not asked to touch.

- **Section order:** title (`#`), intro, `## How to use this file`,
  `## Bugs`, `## Feature requests`, `## Done`, `## Declined`. Entries are
  `###` headings; nothing deeper.
- **Heading form:** `### KIND-n: Short title`, sentence case, no trailing
  period, code in backticks.
- **Field line:** the first bullet holds Status, Priority, and Area on one
  line, separated by ` | `. Bold field names end with a colon inside the bold
  (`**Status:**`).
- **Wrapping:** wrap prose at 80 columns; indent continuation lines of a
  bullet by two spaces so they stay inside it. Keep a blank line between
  entries and around headings.
- **Order within a section:** by ID, oldest first, except **Done**, which
  lists the most recently finished first.
- **Done entries:** Status is `done (VERSION)`, or `done (unreleased)` until
  a release ships it; drop Priority. Keep Summary, rewrite Notes to say what
  changed and which tests cover it, and drop Done when.
- **Declined entries:** Status `declined`; Notes say why and what to use
  instead, so the idea is not proposed again unanswered.
- **Empty sections** hold the line "None yet." rather than nothing.
- **Cross-references:** by bare ID ("See FEAT-1", "BUG-5 is the same gap"),
  not links; code locations as relative paths in backticks.
