"""Command result and its printing, independent of the scientific library types.

A handler returns a `CommandResult` and `render_result` prints it once the command has
executed, so printed output never mixes with the live progress display. The summary is
logged; reports, a Rich renderable, the output paths, and a closing Done line are
printed, and `--quiet` stops all printing. Reports hold plain data, such as a model
dump, never library objects.
"""

from dataclasses import InitVar, dataclass
from pathlib import Path
from typing import Any, Protocol, Self

from loguru import logger
from rich import box
from rich.console import Console, RenderableType
from rich.pretty import Pretty
from rich.rule import Rule
from rich.table import Table
from rich.text import Text

__all__ = [
    "CommandResult",
    "OutputTable",
    "Report",
    "render_result",
]

# Width in columns of the rule that holds each report title.
_RULE_WIDTH = 40

# Line that closes the printed output of every command.
_DONE_MESSAGE = ":white_heavy_check_mark: Done! :goggles: :lab_coat: :test_tube:"


@dataclass(frozen=True, slots=True)
class Report:
    """Titled data to print, as an items report or a model report.

    Attributes:
        title: Heading printed above the data.
        data: A tuple of items, printed one per line and numbered from 1, or a model
            dump of dicts, lists, and plain values, printed with its nesting expanded.
            An empty tuple prints a line saying none were found, named after the title.
        max_values: Most values printed per list or tuple in a model dump, followed by
            the number omitted; None prints every value. Cutting happens when printing,
            so `data` stays complete. Ignored for a tuple of items. Defaults to None.
    """

    title: str
    data: dict[str, Any] | tuple[object, ...]
    max_values: int | None = None


class _Shaped(Protocol):
    """A two-dimensional table, such as a DataFrame, that has a shape."""

    @property
    def shape(self) -> tuple[int, int]:
        """Number of rows and columns."""
        ...


@dataclass(frozen=True, slots=True)
class OutputTable:
    """A written table and its dimensions before CSV serialization.

    Rows and columns not given are taken from the shape of `table`.

    Attributes:
        name: Human-readable table name.
        path: The output CSV file, as returned by the writer.
        rows: Number of rows in the source table. Defaults to None, which takes it from
            `table`.
        columns: Number of data columns, excluding any serialized index. Defaults to
            None, which takes it from `table`.
        table: Source table whose shape gives the rows and columns not given. Used only
            when the instance is created, and not stored. Defaults to None.

    Raises:
        ValueError: If `rows` or `columns` is not given and no table is passed.
    """

    name: str
    path: Path
    rows: int | None = None
    columns: int | None = None
    table: InitVar[_Shaped | None] = None

    def __post_init__(self, table: _Shaped | None) -> None:
        """Fill the dimensions not given from the source table.

        Args:
            table: Source table, or None when both dimensions are given.

        Raises:
            ValueError: If `rows` or `columns` is None and `table` is None.
        """
        if self.rows is not None and self.columns is not None:
            return
        if table is None:
            raise ValueError(f"Table output {self.name!r} needs rows and columns, or a table")
        rows, columns = table.shape
        # The dataclass is frozen, so fields are set through object.__setattr__.
        if self.rows is None:
            object.__setattr__(self, "rows", rows)
        if self.columns is None:
            object.__setattr__(self, "columns", columns)


@dataclass(frozen=True, kw_only=True, slots=True)
class CommandResult:
    """Command result: what a handler hands back to be logged and printed.

    Attributes:
        summary: Line logged at INFO, even in quiet mode, where the log sinks' levels
            decide where it appears. Nothing is logged when empty.
        renderable: Rich renderable printed after the reports, such as a table. A str is
            read as Rich markup; pass `Text` to print it literally. Neither a str nor
            `Text` is wrapped to the terminal width.
        outputs: Files the command wrote, printed after the renderable. An `OutputTable`
            is listed with its table name and dimensions, and a plain path with its file
            name.
        reports: Reports printed first, in order.
    """

    summary: str = ""
    renderable: RenderableType | None = None
    outputs: tuple[Path | OutputTable, ...] = ()
    reports: tuple[Report, ...] = ()

    @classmethod
    def from_report(
        cls,
        title: str,
        data: dict[str, Any] | tuple[object, ...],
        max_values: int | None = None,
    ) -> Self:
        """Build a command result holding one report.

        Args:
            title: Heading of the report.
            data: Items or model dump of the report, as `Report` takes them.
            max_values: Most values printed per list or tuple in a model dump. Defaults
                to None (every value).

        Returns:
            A command result with that report and nothing else.
        """
        return cls(reports=(Report(title, data, max_values),))

    @classmethod
    def from_table(
        cls,
        name: str,
        path: Path,
        rows: int | None = None,
        columns: int | None = None,
        table: _Shaped | None = None,
        *,
        summary: str = "",
    ) -> Self:
        """Build a command result holding one output table and an optional summary.

        Args:
            name: Human-readable table name.
            path: Path of the output CSV file.
            rows: Number of rows. Defaults to None, which takes it from `table`.
            columns: Number of data columns. Defaults to None, which takes it from
                `table`.
            table: Source table whose shape gives the rows and columns not given.
                Defaults to None.
            summary: Line logged at INFO. Defaults to "" (nothing is logged).

        Returns:
            A command result with that output table and summary.

        Raises:
            ValueError: If `rows` or `columns` is not given and no table is passed.
        """
        output = OutputTable(name, path, rows, columns, table)
        return cls(summary=summary, outputs=(output,))


def render_result(result: CommandResult, *, quiet: bool = False) -> None:
    """Log a command result's summary, then print the rest of it and a Done line.

    Args:
        result: Command result returned by the handler.
        quiet: Whether to print nothing; the summary is still logged. Defaults to False.
    """
    if result.summary:
        logger.info(result.summary)
    if quiet:
        return

    console = Console()
    for report in result.reports:
        _heading(console, report.title)
        match report.data:
            case tuple() as items:
                _print_items(console, report.title, items)
            case data:
                _print_model(console, data, report.max_values)
    if result.renderable:
        console.line()
        # Wrapping would break the rows of a text table; Rich tables lay themselves out.
        is_text = isinstance(result.renderable, str | Text)
        console.print(result.renderable, soft_wrap=is_text)
    if result.outputs:
        _print_outputs(console, result.outputs)
    console.line()
    console.print(_DONE_MESSAGE)


def _heading(console: Console, title: str) -> None:
    """Print a blank line, then a title centered in a bold cyan rule 40 columns wide.

    Args:
        console: Console to print to.
        title: Text of the heading, printed literally.
    """
    console.line()
    console.print(Rule(Text(title, style="bold cyan"), style="bold cyan"), width=_RULE_WIDTH)


def _print_outputs(console: Console, outputs: tuple[Path | OutputTable, ...]) -> None:
    """Print the written files as a table, with table dimensions when available.

    An `OutputTable` row holds its table name, rows, columns, and path; a plain path row
    holds its file name, a dash for each dimension, and the path. Names and paths are
    literal text, so brackets are never read as markup, and long ones wrap without
    truncation.

    Args:
        console: Console to print to.
        outputs: Output tables and paths of other written files, in order.
    """
    table = Table(
        title="Output files",
        title_justify="left",
        title_style="bold magenta",
        header_style="bold cyan",
        box=box.MARKDOWN,
    )
    table.add_column("Name", overflow="fold")
    table.add_column("Rows", justify="right")
    table.add_column("Columns", justify="right")
    table.add_column("Path", overflow="fold")

    for output in outputs:
        match output:
            case OutputTable():
                table.add_row(
                    Text(output.name),
                    f"{output.rows:,}",
                    f"{output.columns:,}",
                    Text(str(output.path)),
                )
            case Path():
                table.add_row(Text(output.name), "—", "—", Text(str(output)))

    console.line()
    console.print(table)


def _print_items(console: Console, title: str, items: tuple[object, ...]) -> None:
    """Print each item numbered from 1, or a line saying none were found.

    Items are printed as plain text, so brackets in a path or title are not read as
    markup.

    Args:
        console: Console to print to.
        title: Report title, lowercased in the line saying none were found.
        items: Items of the items report.
    """
    if not items:
        console.print(Text(f"No {title.lower()} found."))
        return
    lines = (
        Text.assemble((f"{index}.", "bold cyan"), " ", str(item))
        for index, item in enumerate(items, start=1)
    )
    # One print for the whole list: about 4x faster than one per item.
    console.print(Text("\n").join(lines), soft_wrap=True)


def _print_model(console: Console, data: dict[str, Any], max_values: int | None) -> None:
    """Print a model dump with nesting expanded.

    Long values are folded onto further lines rather than shortened; only lists and
    tuples are cut, and only when `max_values` is given.

    Args:
        console: Console to print to.
        data: Model dump to print.
        max_values: Most values printed per list or tuple, or None for every value.
    """
    shown: object = data
    if max_values is not None:
        shown = _truncate_values(data, max_values)
    console.print(Pretty(shown, expand_all=True, overflow="fold"), crop=False)


class _Omitted:
    """Marker printed in place of the values cut from a sequence, such as ... 3591 more.

    Attributes:
        count: Number of values omitted.
    """

    __slots__ = ("count",)

    def __init__(self, count: int) -> None:
        """Initialize printing a marker for values cut from a sequence."""
        self.count = count

    def __repr__(self) -> str:
        """Return the marker as printed, such as "... 3591 more"."""
        return f"... {self.count} more"


def _truncate_values(data: object, limit: int) -> object:
    """Copy a model dump with each list or tuple cut to its first values.

    Dicts keep every key and are walked recursively, as are the items that are kept. A
    cut sequence ends with a marker giving the number of values omitted.

    Args:
        data: Model dump, or a value nested in one.
        limit: Most values kept per list or tuple.

    Returns:
        A copy of each dict, list, and tuple, cut as above; any other value unchanged.
        The input is not modified.
    """
    if isinstance(data, dict):
        return {key: _truncate_values(value, limit) for key, value in data.items()}
    if isinstance(data, list | tuple):
        items = [_truncate_values(item, limit) for item in data[:limit]]
        if len(data) > limit:
            items.append(_Omitted(len(data) - limit))
        return items if isinstance(data, list) else tuple(items)
    return data
