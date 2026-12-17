"""Michaelis-Menten kinetics from HPLC peak areas, with optional per-peak calibration.

The package reads pre-aggregated PeakAnalyzer CSVs (one row per `peak_id` ×
`substrate_conc`, in µM), optionally converts peak areas to µM with a per-peak linear
calibration, and fits Km (µM), Vmax, kcat (s⁻¹), and kcat/Km (s⁻¹·M⁻¹). Velocities and
Vmax are raw (area/s) without a calibration and calibrated (µM/s) with one; kcat and
kcat/Km are physical only when calibrated.

Subpackages, in dependency order:

- `cli`: console entry points (`pipeline`, `analyze`, `calibrate`).
- `analysis`: the kinetics pipeline, its arguments, and plots.
- `calibration`: the per-peak linear fit of peak area against standard concentration.
- `core`: input cleaning, compound labels, kinetic models, and derived constants.
- `io`: vendored general-purpose utilities.

Typical usage:

    $ uv run pipeline analyze --help
    $ uv run pipeline calibrate --help
"""
