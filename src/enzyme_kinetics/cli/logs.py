"""Log sinks for the command line: colored stderr lines and an optional log file.

The stderr sink writes each record through a Rich console, so lines land above the
live progress display while it is shown. It builds the line as Rich `Text`
from the record rather than from a loguru format string, so the message is never parsed
as markup: braces, angle brackets, and backslashes appear as written. Paths in the
message are colored magenta and standalone numbers green, found by their text because
loguru has already formatted the message. Color markup from `opt(colors=True)` therefore
has no effect on stderr.

The log file holds one JSON object per record. Its `record` field carries the time,
level, source location, process, thread, and extra, such as the command, action,
source, and destination that filesystem execution binds to each action, or the argv
that `main` logs; its `text` field holds the plain message followed by the traceback,
which `record` does not keep.

`log_file_excludes` gives the globs that keep a command from renaming or moving the log
file, or its rotated copies, when they lie beneath the command's root.
"""

import glob
import re
import traceback
from pathlib import Path
from typing import TYPE_CHECKING, Final

from loguru import logger
from rich.console import Console
from rich.text import Text

if TYPE_CHECKING:
    from loguru import Message, Record

__all__ = ["configure_logging", "log_file_excludes"]

# Loguru renames a rotated file to `<stem>.<time><suffix>`, adding `.<n>` after the time
# when that name is taken, then compresses it to `<name>.zip`.
_ROTATION: Final = "10 MB"
_COMPRESSION: Final = "zip"
_ROTATED_TIME_GLOB: Final = "????-??-??_??-??-??_??????"

# The colors of loguru's default levels; an unlisted level is shown unstyled.
_LEVEL_STYLES = {
    "TRACE": "bold cyan",
    "DEBUG": "bold blue",
    "INFO": "bold",
    "SUCCESS": "bold green",
    "WARNING": "bold yellow",
    "ERROR": "bold red",
    "CRITICAL": "bold on red",
}

# What to color in a formatted message, found in one pass.
#
# path: absolute, home (~), UNC, or dot-relative. It ends at whitespace, a quote, or a
#   delimiter such as a comma, so a path with a space is cut there; trailing sentence
#   punctuation is dropped.
# number: integer, decimal, thousands-grouped (1,234), or exponent form (1e-3), but not
#   digits inside identifiers or filenames (v2, photo_01) or dotted versions (3.2.1).
_TOKEN_PATTERN = re.compile(
    r"""
    (?P<path>
        (?<![\w.~:/\\])
        (?:[A-Za-z]:[\\/] | \\\\ | ~[\\/] | \.{1,2}[\\/] | /(?=[\w.~-]))
        [^\s"'<>|*?,;]*
        (?<![.:)\]])
    )
    |
    (?P<number>
        (?<![\w.])
        (?:\d{1,3}(?:,\d{3})+ | \d+)
        (?:\.\d+)?
        (?:[eE][-+]?\d+)?
        \b
        (?!\.\d)
    )
    """,
    re.VERBOSE,
)

_TOKEN_STYLES = {"path": "magenta", "number": "green"}


def configure_logging(
    *,
    level: str | None = None,
    quiet: bool = False,
    log_file: Path | None = None,
    console: Console | None = None,
) -> None:
    """Configure stderr logging and an optional UTF-8 log file.

    Every existing loguru sink is removed first. Records then go to stderr as colored
    lines and, when `log_file` is given, to that file as one JSON object per record.

    Args:
        level: Minimum severity written to stderr. Defaults to `None` (`INFO`, or
            `SUCCESS` with `quiet`).
        quiet: If `True`, raise the default level to `SUCCESS`. Ignored when `level` is
            given.
        log_file: File that also receives `DEBUG` and higher records, appended.
            Defaults to `None` (no log file).
        console: Console to write through, such as the one showing the live progress
            display. Defaults to `None` (a new console on stderr that writes ANSI
            colors, even to a Windows pipe, when `FORCE_COLOR` is set).

    Raises:
        OSError: If `log_file` cannot be opened. The stderr sink is still added.
    """
    level = level or ("SUCCESS" if quiet else "INFO")
    if console is None:
        # Rich's legacy Windows mode drops colors when stderr is not a VT console.
        console = Console(stderr=True, legacy_windows=False)

    def write_line(message: Message) -> None:
        """Print one record to the console as a styled line.

        Args:
            message: Loguru message carrying the record.
        """
        console.print(_format_record(message.record), end="", soft_wrap=True)

    logger.remove()
    # The line is built from the record, so loguru's formatted text is discarded; turn
    # off the extended tracebacks it would otherwise compute for that text.
    logger.add(write_line, level=level, format="{message}", backtrace=False, diagnose=False)
    if log_file is not None:
        _add_file_sink(log_file)


def _add_file_sink(log_file: Path) -> None:
    """Append `DEBUG` and higher records to `log_file` as JSON lines.

    The path has `~` expanded and its parent directories created. The file rotates at
    10 MB, and old files are zipped.

    Args:
        log_file: Path of the log file.

    Raises:
        OSError: If `log_file` cannot be opened or its directory cannot be created.
    """
    path = _resolve_log_file(log_file)
    path.parent.mkdir(parents=True, exist_ok=True)
    logger.add(
        path,
        level="DEBUG",
        # Loguru appends the traceback to a string format, so text keeps it.
        format="{message}",
        serialize=True,
        backtrace=False,
        diagnose=False,
        rotation=_ROTATION,
        compression=_COMPRESSION,
        encoding="utf-8",
    )


def log_file_excludes(log_file: Path, root: Path) -> tuple[str, ...]:
    """Return exclude globs for a log file and its rotated copies beneath `root`.

    Windows cannot rename or move a file that is open, so a command must not plan
    actions on the log file it is writing. The globs are anchored to `root` and match
    only the log file and the names loguru gives its rotated and compressed copies.

    Args:
        log_file: Path of the log file, as given to `configure_logging`.
        root: Root directory of the command.

    Returns:
        Globs in `GlobSet` syntax, or an empty tuple when the log file is not beneath
        `root`.
    """
    path = _resolve_log_file(log_file)
    if not path.is_relative_to(root := root.expanduser().resolve()):
        return ()
    folder = "".join(f"/{glob.escape(part)}" for part in path.parent.relative_to(root).parts)
    stem, suffix = glob.escape(path.stem), glob.escape(path.suffix)
    rotated = f"{folder}/{stem}.{_ROTATED_TIME_GLOB}*{suffix}"
    return f"{folder}/{glob.escape(path.name)}", rotated, f"{rotated}.{_COMPRESSION}"


def _resolve_log_file(log_file: Path) -> Path:
    """Return the absolute path the log file sink writes to.

    Args:
        log_file: Path of the log file, as given to `configure_logging`.
    """
    return log_file.expanduser().resolve()


def _format_record(record: Record) -> Text:
    """Return the stderr line for one record.

    A line reads `time | level | module:function | message`, with the message in its
    level's style. The record's extra is not shown; only the log file keeps it. The
    traceback, when the record carries an exception, follows unstyled.

    Args:
        record: Log record to format.

    Returns:
        The styled line, ending in a newline, followed by any traceback.
    """
    level = record["level"].name
    style = _LEVEL_STYLES.get(level, "")
    line = Text.assemble(
        (record["time"].strftime("%H:%M:%S"), "yellow"),
        " | ",
        (f"{level: <8}", style),
        " | ",
        (str(record["name"]), "cyan"),
        ":",
        (record["function"], "green"),
        " | ",
    )
    line.append_text(_highlight(record["message"], style))
    line.append("\n")
    if record["exception"] is not None:
        line.append("".join(traceback.format_exception(*record["exception"])))
    return line


def _highlight(message: str, style: str) -> Text:
    """Return a message in `style`, with its paths in magenta and numbers in green.

    Args:
        message: Formatted log message.
        style: Rich style of the whole message.
    """
    text = Text(message, style=style)
    for token in _TOKEN_PATTERN.finditer(message):
        text.stylize(_TOKEN_STYLES[str(token.lastgroup)], *token.span())
    return text
