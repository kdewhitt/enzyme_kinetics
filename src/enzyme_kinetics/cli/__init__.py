"""Command-line entry point of the package.

`main` is the only public name. It imports `cli.app` when called, so importing
`enzyme_kinetics.cli` loads nothing else from the command-line layer.

Typical usage:

    from enzyme_kinetics.cli import main

    raise SystemExit(main())
"""

from collections.abc import Sequence

__all__ = ["main"]


def main(argv: Sequence[str] | None = None) -> int:
    """Run the command-line interface and return its exit code.

    Delegates to `cli.app.main`, imported on the first call.

    Args:
        argv: Arguments to parse, excluding the program name. Defaults to `None`
            (`sys.argv[1:]`).

    Returns:
        The exit code of the run: 0, 1, 2, or 130, as defined by `cli.app.ExitCode`.

    Raises:
        SystemExit: On a help flag or a usage error found while parsing.
    """
    from enzyme_kinetics.cli.app import main as run

    return run(argv)
