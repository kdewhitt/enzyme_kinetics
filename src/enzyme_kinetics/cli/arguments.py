"""Global options, shared option groups, and field types of the CLI argument models.

`CliArgs` holds the selected command and, in `LoggingArgs`, the progress and logging
options every command takes, and `UsageError` rejects flags that cannot be combined.
The type aliases give positional arguments their
metavars and repeatable flags their type, and the option groups (`OutputArgs`,
`ReportArgs`, `TraversalArgs`,
`ProtectedTraversalArgs`) are shared by the command models in
`janitor.cli.commands`. Every model is a frozen dataclass that tyro parses; the
docstring under each field is its option's help text. Models convert themselves
with `to_options()`, importing the library's options type only when a command
runs, so building help stays light.
"""

import dataclasses
from collections.abc import Iterable
from dataclasses import dataclass, field
from itertools import chain
from pathlib import Path
from typing import Annotated, Literal

import tyro

__all__ = [
    "CliArgs",
    "FilePath",
    "InputDir",
    "InputFile",
    "InputPath",
    "LogLevel",
    "LoggingArgs",
    "OutputDir",
    "OutputFile",
    "OutputPath",
    "RootPath",
    "flatten_groups",
    "is_command_group",
    "unwrap_command",
]

type LogLevel = Literal["TRACE", "DEBUG", "INFO", "SUCCESS", "WARNING", "ERROR", "CRITICAL"]

RootPath = Annotated[Path, tyro.conf.Positional, tyro.conf.arg(metavar="ROOT_PATH")]
FilePath = Annotated[Path, tyro.conf.Positional, tyro.conf.arg(metavar="FILE_PATH")]

InputDir = Annotated[Path, tyro.conf.Positional, tyro.conf.arg(metavar="INPUT_DIR")]
InputFile = Annotated[Path, tyro.conf.Positional, tyro.conf.arg(metavar="INPUT_FILE")]
InputPath = Annotated[Path, tyro.conf.Positional, tyro.conf.arg(metavar="INPUT_FILE_OR_DIR")]

OutputDir = Annotated[Path, tyro.conf.Positional, tyro.conf.arg(metavar="OUTPUT_DIR")]
OutputFile = Annotated[Path, tyro.conf.Positional, tyro.conf.arg(metavar="OUTPUT_FILE")]
OutputPath = Annotated[Path, tyro.conf.Positional, tyro.conf.arg(metavar="OUTPUT_DIR_OR_FILE")]


# ---------------------------------------------------------------------------
# Shared options
# ---------------------------------------------------------------------------


def flatten_groups(groups: Iterable[Iterable[str]]) -> tuple[str, ...]:
    """Return the values of a repeatable flag as one tuple, in the order given.

    Args:
        groups: One group of values per occurrence of the flag.
    """
    return tuple(chain.from_iterable(groups))


# ---------------------------------------------------------------------------
# Command groups and the parsed command line
# ---------------------------------------------------------------------------


def is_command_group(command: object) -> bool:
    """Return whether `command` is a command group.

    Args:
        command: Argument model class or instance to check.

    Returns:
        `True` if `command` is a dataclass, or an instance of one, whose only field is
        `command`.
    """
    if not dataclasses.is_dataclass(command):
        return False
    return [item.name for item in dataclasses.fields(command)] == ["command"]


def unwrap_command(command: object) -> object:
    """Return the leaf argument model inside any command groups.

    Args:
        command: Parsed command, a command group or a leaf argument model.

    Returns:
        The first model reached through `command` fields that is not a command group.
    """
    while is_command_group(command):
        command = getattr(command, "command")  # noqa: B009
    return command


@dataclass(frozen=True, kw_only=True, slots=True)
class LoggingArgs:
    """Options for the progress display and logging, shared by every command."""

    progress: bool = True
    """Show live status in interactive terminals. Disable with --no-progress."""

    quiet: Annotated[bool, tyro.conf.arg(aliases=["-q"])] = False
    """Hide progress and table reports. JSON and CSV reports are still
    printed, and errors still go to stderr.
    """

    log_level: LogLevel | None = None
    """Minimum severity written to stderr. Defaults to INFO, or SUCCESS with
    --quiet.
    """

    log_file: Path | None = Path("./logs/enzyme_kinetics.log")
    """Also append DEBUG and higher log records to this file as JSON lines,
    regardless of --log-level. The file rotates at 10 MB into zip
    archives. A log file inside ROOT_PATH, and its rotated copies, are
    skipped as if excluded; a command can still rename or move the folder
    holding it, which fails on Windows while the file is open.
    """


@dataclass(frozen=True, kw_only=True, slots=True)
class CliArgs[T]:
    """Janitor filesystem maintenance utility."""

    command: Annotated[T, tyro.conf.arg(name="")]
    logging: LoggingArgs = field(default_factory=LoggingArgs)
