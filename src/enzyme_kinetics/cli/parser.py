"""Command tree and tyro parsing.

Everything here runs before a command does: `parse_args` composes the argument models
of every command family into one command tree and parses it with the shared tyro
configuration, expanding a leading `~` in path arguments as they are parsed. Help and
usage errors exit from here, so this module and the argument modules it imports stay
light: they must not import operation code or report rendering.

Help comes in two lengths. `-h` prints compact help, with each command described by the
summary line of its docstring; `--help` (or `-H`) prints full help, with the full
docstrings and every option's description. tyro reads command descriptions from class
docstrings while it parses, so for `-h` those docstrings are cut to their summary line
for the length of the parse and restored afterwards.
"""

import dataclasses
import inspect
import sys
from collections.abc import Generator, Iterable, Sequence
from contextlib import contextmanager, nullcontext
from pathlib import Path
from types import UnionType
from typing import Annotated, Final, get_args, get_origin, get_type_hints

import tyro
from tyro.constructors import (
    ConstructorRegistry,
    PrimitiveConstructorSpec,
    PrimitiveTypeInfo,
)

from enzyme_kinetics.analysis.arguments import KineticArgs
from enzyme_kinetics.calibration.arguments import CalibrationArgs
from enzyme_kinetics.cli.arguments import CliArgs, is_command_group

__all__ = ["CommandArgs", "parse_args"]

CommandArgs = (
    Annotated[KineticArgs, tyro.conf.subcommand(name="analyze")]
    | Annotated[CalibrationArgs, tyro.conf.subcommand(name="calibrate")]
)
"""The top-level subcommands; groups such as markers and config nest their own."""

_DESCRIPTION: Final = (
    "Compute Michaelis-Menten enzyme kinetics and fit HPLC calibration curves."
)

_TYRO_CONFIG: Final = (
    tyro.conf.OmitArgPrefixes,
    tyro.conf.OmitSubcommandPrefixes,
    tyro.conf.CascadeSubcommandArgs,
)

_HELP_FLAGS: Final = frozenset({"-h", "--help", "-H", "--help-verbose"})

# The library uses paths exactly as given, and a quoted argument or a Windows shell
# leaves "~" for the program to expand, so path arguments are expanded as tyro parses
# them. The rule also covers optional paths and tuples of paths.
_PATH_RULES: Final = ConstructorRegistry()


@_PATH_RULES.primitive_rule
def _expanded_path_rule(info: PrimitiveTypeInfo) -> PrimitiveConstructorSpec[Path] | None:
    """Return how tyro parses a `Path` argument; `None` for any other type."""
    if info.type is not Path:
        return None
    return PrimitiveConstructorSpec(
        nargs=1,
        metavar="PATH",
        instance_from_str=lambda strings: _expand_user(strings[0]),
        is_instance=lambda value: isinstance(value, Path),
        str_from_instance=lambda path: [str(path)],
    )


def _expand_user(text: str) -> Path:
    """Return the path named by `text`, with a leading `~` expanded.

    Args:
        text: Path as typed on the command line.

    Returns:
        The expanded path.

    Raises:
        ValueError: If the home directory cannot be determined, which tyro reports as a
            usage error.
    """
    try:
        return Path(text).expanduser()
    except RuntimeError as exc:
        raise ValueError(f"{exc} Cannot expand {text!r}; give the full path.") from exc


def parse_args(argv: Sequence[str] | None = None) -> CliArgs[CommandArgs]:
    """Parse command-line arguments, exiting on a help flag or invalid usage.

    `-h` prints compact help, describing each command by its docstring's summary line;
    `--help` and `-H` print full help.

    Args:
        argv: Arguments to parse, excluding the program name. Defaults to `None`
            (`sys.argv[1:]`).

    Returns:
        The parsed command-line arguments, with a leading `~` expanded in every path.

    Raises:
        SystemExit: On a help flag or a usage error.
    """
    args, compact = _prepare_help_args(sys.argv[1:] if argv is None else argv)
    docstrings = (
        _docstrings_cut_to_summary(_command_classes(CommandArgs)) if compact else nullcontext()
    )
    with _PATH_RULES, docstrings:
        return tyro.cli(
            CliArgs[CommandArgs],
            args=args,
            description=_DESCRIPTION,
            compact_help=True,
            config=_TYRO_CONFIG,
        )


# ---------------------------------------------------------------------------
# Help length
# ---------------------------------------------------------------------------


def _prepare_help_args(args: Sequence[str]) -> tuple[list[str], bool]:
    """Return the arguments to give tyro, and whether they ask for compact help.

    tyro acts on the first help flag before any `--` separator. With `compact_help` it
    treats `--help` like `-h`, so each `--help` before the separator becomes
    `--help-verbose`, leaving `-h` as the only compact flag.

    Args:
        args: Command-line arguments, excluding the program name.

    Returns:
        A new list of the arguments with `--help` replaced, and `True` when the first
        help flag is `-h`.
    """
    end = args.index("--") if "--" in args else len(args)
    options = args[:end]
    first_flag = next((arg for arg in options if arg in _HELP_FLAGS), None)
    rewritten = ["--help-verbose" if arg == "--help" else arg for arg in options]
    return [*rewritten, *args[end:]], first_flag == "-h"


def _command_classes(annotation: object) -> list[type]:
    """Return every command class in a command annotation, descending into groups.

    `Annotated` wrappers and unions are unwrapped. A command group is listed and its
    `command` field is searched in turn.

    Args:
        annotation: Type annotation of a command: an argument model, or a union or
            `Annotated` form of argument models.

    Returns:
        The command group and leaf argument model classes, each group before its
        subcommands; empty when the annotation names no dataclass.
    """
    origin = get_origin(annotation)
    if origin is Annotated:
        return _command_classes(get_args(annotation)[0])
    if origin is UnionType:
        return [cls for option in get_args(annotation) for cls in _command_classes(option)]
    if not (isinstance(annotation, type) and dataclasses.is_dataclass(annotation)):
        return []
    if not is_command_group(annotation):
        return [annotation]
    command = get_type_hints(annotation, include_extras=True)["command"]
    return [annotation, *_command_classes(command)]


@contextmanager
def _docstrings_cut_to_summary(classes: Iterable[type]) -> Generator[None]:
    """Cut each class docstring to its summary line inside the block, then restore it.

    Docstrings that are already one line, or missing, are left alone. The original
    docstrings are restored even when the block exits through `SystemExit`.

    Args:
        classes: Command classes whose docstrings tyro reads as help text.

    Yields:
        Nothing; the docstrings stay cut while the block runs.
    """
    saved: dict[type, str] = {}
    for cls in classes:
        doc = cls.__doc__
        if doc is None or cls in saved:
            continue
        summary = inspect.cleandoc(doc).partition("\n")[0]
        if summary != doc.strip():
            saved[cls] = doc
            cls.__doc__ = summary
    try:
        yield
    finally:
        for cls, doc in saved.items():
            cls.__doc__ = doc
