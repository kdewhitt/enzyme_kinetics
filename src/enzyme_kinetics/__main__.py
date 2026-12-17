"""Run the package as a script with `python -m enzyme_kinetics`.

Calls `enzyme_kinetics.cli.main` with the process arguments and exits with the code it
returns.

Typical usage:

    $ uv run python -m enzyme_kinetics --help
"""

from enzyme_kinetics.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
