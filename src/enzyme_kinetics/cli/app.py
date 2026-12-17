"""Run one command-line invocation from parsing to exit code.

`main` prepares the terminal and parses the arguments before it imports Rich, the
logging setup, or the command code, so `--help` and usage errors return quickly. It
then configures logging, executes the command under the live progress display, prints
the result to stdout, and maps each failure to an `ExitCode`. Log records go to stderr
through a Rich console. The progress display is on by default and appears unless
`--no-progress` or `--quiet` is given or stderr or stdout is not an interactive
terminal.

Typical usage:

    import sys

    from enzyme_kinetics.cli.app import main

    sys.exit(main(sys.argv[1:]))
"""

import shlex
import sys
from collections.abc import Sequence
from enum import IntEnum
from typing import TYPE_CHECKING

from .parser import parse_args
from .terminal import configure_terminal

if TYPE_CHECKING:
    from rich.console import Console

    from .arguments import CliArgs
    from .parser import CommandArgs

__all__ = ["ExitCode", "main"]


# Errors a command is expected to raise; each is logged as one message, with no
# console traceback.
_EXPECTED_ERRORS = (NotImplementedError, OSError, ValueError, KeyError, ImportError)


class ExitCode(IntEnum):
    """Exit code of a command, as returned by `main`.

    Attributes:
        OK: The command completed, even if some of its actions failed.
        FAILURE: The command raised an error, or its report could not be written.
        USAGE: A flag was invalid: rejected while parsing, such as an unknown option,
            or as a `UsageError` before the command ran, such as flags that cannot
            be combined; or the `--log-file` could not be opened.
        INTERRUPTED: The command was canceled with Ctrl+C.
    """

    OK = 0
    FAILURE = 1
    USAGE = 2
    INTERRUPTED = 130


def main(argv: Sequence[str] | None = None) -> ExitCode:
    """Parse the arguments, run the selected command, and return its exit code.

    Args:
        argv: Arguments to parse, excluding the program name. Defaults to `None`
            (`sys.argv[1:]`).

    Returns:
        `ExitCode.USAGE` if the `--log-file` cannot be opened; otherwise the exit code
        of the command, as described in `ExitCode`.

    Raises:
        SystemExit: From `parse_args`, on a help flag or a usage error, before any
            command executes.
    """
    configure_terminal()
    args = list(sys.argv[1:] if argv is None else argv)
    parsed = parse_args(args)

    # Keep these imports after parsing so help remains lightweight.
    from rich.console import Console

    from .progress_bar import should_display_progress

    console = Console(stderr=True)
    options = parsed.logging
    show_progress = options.progress and not options.quiet and should_display_progress(console)
    if not _start_logging(parsed, args, console if show_progress else None):
        return ExitCode.USAGE
    return _run_command(parsed, console, show_progress=show_progress)


def _start_logging(
    parsed: CliArgs[CommandArgs],
    args: list[str],
    console: Console | None,
) -> bool:
    """Configure logging, and record the command line and parsed arguments.

    Args:
        parsed: Parsed arguments, holding the logging options.
        args: Arguments as given, excluding the program name.
        console: Console that shows the live progress display, or `None` when it is
            not shown.

    Returns:
        `True` if logging is configured; `False` if the `--log-file` could not be
        opened, which is logged to stderr.
    """
    from loguru import logger

    from .logs import configure_logging

    try:
        configure_logging(
            level=parsed.logging.log_level,
            quiet=parsed.logging.quiet,
            log_file=parsed.logging.log_file,
            console=console,
        )
    except OSError as exc:
        logger.error(
            "Cannot open --log-file: {}. Choose a writable log-file path "
            "and check permissions on its parent directory.",
            exc,
        )
        return False
    # DEBUG reaches the log file whatever --log-level is, so every run records its
    # command.
    logger.debug(
        "Command line: {command_line}",
        command_line=shlex.join(["janitor", *args]),
        argv=args,
    )
    logger.debug("Parsed arguments: {}", parsed)
    return True


def _run_command(
    parsed: CliArgs[CommandArgs],
    console: Console,
    *,
    show_progress: bool,
) -> ExitCode:
    """Execute a parsed command, turning any failure into an exit code.

    Errors are logged rather than raised: a `UsageError` as one message; an expected
    error as one message, including any exception notes, with its traceback at DEBUG;
    any other `Exception` with its traceback; and Ctrl+C as a warning.

    Args:
        parsed: Parsed arguments, holding the command to execute and the `quiet` option.
        console: Console on stderr that the live progress display is shown on.
        show_progress: Whether to show the live progress display.

    Returns:
        `ExitCode.OK` on success, `ExitCode.USAGE` on a `UsageError`,
        `ExitCode.INTERRUPTED` on Ctrl+C, and `ExitCode.FAILURE` on any other error.
    """
    from loguru import logger

    from .arguments import UsageError

    try:
        return _execute_and_render(parsed, console, show_progress=show_progress)
    except UsageError as exc:
        logger.error("Invalid flags: {}", exc)
        return ExitCode.USAGE
    except _EXPECTED_ERRORS as exc:
        details = "\n".join((str(exc), *getattr(exc, "__notes__", ())))
        logger.error("Command failed: {}", details)
        # The log file records DEBUG, so it keeps the traceback the console omits.
        logger.opt(exception=exc).debug("Traceback of the failed command")
    except KeyboardInterrupt:
        logger.warning("Interrupted")
        return ExitCode.INTERRUPTED
    # Last resort: log the traceback of any other error and exit with FAILURE.
    except Exception:  # noqa: BLE001
        logger.exception("Unexpected error")
    return ExitCode.FAILURE


def _execute_and_render(
    parsed: CliArgs[CommandArgs],
    console: Console,
    *,
    show_progress: bool,
) -> ExitCode:
    """Execute a parsed command under the progress display, then print its result.

    The `--save` suffix is checked before the command runs. A report that cannot be
    written is logged here, not raised, because the command has already run; every
    other error propagates to `_run_command`.

    Args:
        parsed: Parsed arguments, holding the command to execute and the `quiet` option.
        console: Console on stderr that the live progress display is shown on.
        show_progress: Whether to show the live progress display.

    Returns:
        `ExitCode.OK`, or `ExitCode.FAILURE` if the report could not be written.

    Raises:
        ValueError: If the `--save` suffix is not `.csv` or `.json`.
    """
    from loguru import logger

    from .dispatch import execute
    from .progress_bar import progress_display
    from .results import check_report_destination, render_result

    report = parsed.report
    if report is not None:
        check_report_destination(report)
    with progress_display(console, enabled=show_progress, dry_run=parsed.dry_run):
        result = execute(parsed.command_skipping_log_file())
    try:
        render_result(result, options=report, quiet=parsed.logging.quiet)
    except OSError as exc:
        logger.error("Could not write the report: {}", exc)
        return ExitCode.FAILURE
    return ExitCode.OK
