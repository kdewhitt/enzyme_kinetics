# Module naming conventions and decisions

Read this before suggesting names. It keeps suggestions consistent across packages and
stops a settled question from being reopened. Reopen one only when the module's contents
have changed, and say that is why.

## Conventions seen in enzyme_kinetics

- Packages are named for a pipeline stage or role: `analysis`, `calibration`, `cli`, `core`,
  and `forks` (utilities vendored from other projects; their names follow the source
  project, so rename them only with that project in mind).
- Each pipeline package pairs an `arguments` module (the Pydantic `*Args` model) with the
  module that does the work (`analysis/analyze`, `calibration/calibrate`). `cli` mirrors the
  pipelines with one module each (`cli/analyze`, `cli/calibration`) plus `cli/main`.
- `core` modules name their subject: `models` (equations and fits), `derive` (derived
  constants), `preprocess` (column constants and velocity), `compounds` (peak identity).
- `arguments`, `models`, `main`, and `__main__` keep their conventional meaning.
- A private module keeps its leading underscore.
- The same name in two packages is acceptable when both hold the same subject at two
  levels (`analysis/analyze` and `cli/analyze`, `analysis/arguments` and
  `calibration/arguments`). It is a problem when a reader could not tell which one a
  sentence or traceback means.
- `excluded/` sits outside `src/` and is neither packaged nor imported; leave its files out
  of naming work.

## Decisions

Add a row when the user renames a module, or declines a rename that was suggested.
"Not chosen" means the user passed over a suggestion without ruling it out.

| Date | Module | Outcome | Note |
|---|---|---|---|
