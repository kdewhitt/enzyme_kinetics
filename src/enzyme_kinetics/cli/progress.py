"""Live progress display on stderr, driven by loguru records, while a command runs.

`hplc.pipe.reporting` logs every phase start and advance as a progress record, a loguru
record whose extra holds a `progress` dict. `progress_display` adds
`RichProgressHandler` as a loguru sink while a command executes. The handler reads only
progress records and shows the current phase as one Rich task: a spinner, the phase
description, a bar, the count with its unit, and the elapsed time. When a phase ends,
because another starts or the block ends normally, the handler prints one summary line
above the display, such as
`✓ batch · Exporting detector tables: 3/3 tables exported in 1.4 s`, so the finished
phases stay on screen after the transient display clears.

The handler also follows the pipeline named in a progress record's extra, which
`hplc.pipe.context.entry_point` sets. When the name changes, the handler prints a header
line such as `▶ batch`, followed by the source and target when the extra holds them
under `source_directory` or `source_file` and `target_directory` or `target_file`, and
each phase description starts with the pipeline name.

Log lines from sinks that write through the same console print above the display.
`show_file_progress` shows a second bar below it, of the files a tool has done, for
tools that take a per-file callback such as `hplc.tools.split_lcms.split_directory`.
"""

import sys
from collections.abc import Callable, Generator
from contextlib import contextmanager, suppress
from contextvars import ContextVar
from pathlib import Path
from typing import TYPE_CHECKING, Final

from loguru import logger
from rich.console import Console
from rich.progress import (
    BarColumn,
    Progress,
    ProgressColumn,
    SpinnerColumn,
    Task,
    TaskID,
    TextColumn,
    TimeElapsedColumn,
)
from rich.text import Text

from enzyme_kinetics.cli.reporting import (
    PHASE_LABELS,
    ProgressEvent,
    ProgressPhase,
    event_from_extra,
)

if TYPE_CHECKING:
    from loguru import Message, Record

__all__ = [
    "RichProgressHandler",
    "_build_progress_layout",
    "progress_display",
    "should_display_progress",
    "show_file_progress",
]

# Extra keys entry_point logs the source and destination under, in order of preference.
_SOURCE_KEYS: Final = ("source_directory", "source_file")
_DESTINATION_KEYS: Final = ("target_directory", "target_file")

# Task shown before the first phase starts; it shows no count and gets no summary line.
_INITIAL_DESCRIPTION: Final = "Running HPLC command"

_REFRESH_PER_SECOND: Final = 5

# Console of the live display while progress_display shows one, for file_progress.
_console: ContextVar[Console | None] = ContextVar("progress_console", default=None)


def _count_text(task: Task) -> str:
    """Format a task's count, total, and unit.

    Args:
        task: Rich task, whose `unit` field names what it counts.

    Returns:
        Text such as "3 files" or "3/10 files", without the total when it is unknown, or
        an empty string for a task without a unit.
    """
    unit = task.fields.get("unit")
    if not unit:
        return ""
    done = int(task.completed)
    count = f"{done}" if task.total is None else f"{done}/{int(task.total)}"
    return f"{count} {unit}"


class _CountColumn(ProgressColumn):
    """Rich progress column showing a task's count, total, and unit."""

    def render(self, task: Task) -> Text:
        """Render the count of one task.

        Args:
            task: Rich task to render.

        Returns:
            Text such as "3/10 files read", empty for a task without a unit, such as the
            initial one.
        """
        return Text(_count_text(task))


def _build_progress_layout(console: Console, *extra_columns: ProgressColumn) -> Progress:
    """Build the transient Rich progress display.

    Streams are not redirected, so command output keeps its destination.

    Args:
        console: Console the display renders to.
        *extra_columns: Columns shown after the elapsed time.

    Returns:
        The Rich progress display, not yet started.
    """
    return Progress(
        SpinnerColumn(),
        TextColumn("{task.description}"),
        BarColumn(),
        _CountColumn(),
        TimeElapsedColumn(),
        *extra_columns,
        console=console,
        transient=True,
        refresh_per_second=_REFRESH_PER_SECOND,
        redirect_stdout=False,
        redirect_stderr=False,
    )


class RichProgressHandler:
    """Loguru sink that shows the current progress phase as one Rich task.

    The display starts with a task without a count, which gets no summary line. The task
    is replaced, not updated, whenever a phase starts or an event names another phase,
    so an advance of a phase that was never started starts it. Records without a
    `progress` dict are ignored, so the sink can be added without a filter. A progress
    record whose extra names a pipeline prefixes it to the task description; a new
    pipeline name ends the current phase and prints a header line. A summary line is
    printed above the display as each phase ends.

    Attributes:
        progress: Rich progress display the task is shown in.
    """

    __slots__ = ("_phase", "_pipeline", "_task", "progress")

    def __init__(self, progress: Progress) -> None:
        """Initialize handler that shows phases in progress, starting with the initial task."""
        self.progress = progress
        self._phase: ProgressPhase | None = None
        self._pipeline: str | None = None
        self._task: TaskID = progress.add_task(_INITIAL_DESCRIPTION, total=None)

    def __call__(self, message: Message) -> None:
        """Show the progress event of a record, ignoring records without one.

        The pipeline named in the record's extra is followed first, so a new pipeline's
        header line prints before its first phase starts.

        Args:
            message: Loguru message; only its record's extra is read.
        """
        extra = message.record["extra"]
        event = event_from_extra(extra)
        if event is not None:
            self.enter(extra)
            self.show_event(event)

    def enter(self, extra: dict[str, object]) -> None:
        """Follow the pipeline named in a record's extra.

        When the pipeline name differs from the current one, end the current phase with
        its summary line, then print a header naming the pipeline. The header adds the
        source from `source_directory` or `source_file`, when set, and then the target
        from `target_directory` or `target_file`. Extra without a pipeline name changes
        nothing, so the current pipeline is kept.

        Args:
            extra: The record's extra dict.
        """
        pipeline = extra.get("pipeline")
        if not isinstance(pipeline, str) or pipeline == self._pipeline:
            return
        self.finish()
        self._pipeline = pipeline

        line = Text.assemble(("▶ ", "cyan"), (pipeline, "bold"))
        source = next((extra[key] for key in _SOURCE_KEYS if key in extra), None)
        if source is not None:
            line.append(f": {source}")
            destination = next((extra[key] for key in _DESTINATION_KEYS if key in extra), None)
            if destination is not None:
                line.append(f" → {destination}")
        self.progress.console.print(line, soft_wrap=True)

    def show_event(self, event: ProgressEvent) -> None:
        """Start, replace, or advance the shown task for a progress event.

        Args:
            event: Progress event to show.
        """
        if event.starts_phase or event.phase is not self._phase:
            self.finish()
            self._phase = event.phase
            description, unit = PHASE_LABELS[event.phase]
            if self._pipeline is not None:
                description = f"{self._pipeline} · {description}"
            # Replace rather than reset: Progress.reset keeps the old total when given None.
            self.progress.remove_task(self._task)
            self._task = self.progress.add_task(
                description,
                total=event.total,
                completed=event.advance,
                unit=unit,
            )
        elif event.advance:
            self.progress.update(self._task, advance=event.advance)

    def finish(self) -> None:
        """End the current phase, if any, and print its summary line."""
        if self._phase is None:
            return
        task = next(task for task in self.progress.tasks if task.id == self._task)
        line = Text.assemble(
            ("✓ ", "green"),
            task.description,
            ": ",
            (_count_text(task), "bold"),
            f" in {task.elapsed or 0.0:.1f} s",
        )
        self.progress.console.print(line, soft_wrap=True)
        self._phase = None


def should_display_progress(console: Console) -> bool:
    """Return whether the live progress display can be shown without corrupting output.

    Args:
        console: Console the display would render to.

    Returns:
        True if `console` is a terminal that is not dumb, and both its file and stdout
        are TTYs.
    """
    return (
        console.is_terminal
        and not console.is_dumb_terminal
        and console.file.isatty()
        and sys.stdout.isatty()
    )


@contextmanager
def progress_display(
    console: Console,
    *,
    enabled: bool,
) -> Generator[RichProgressHandler | None]:
    """Show pipeline progress on `console` while the block runs, clearing it on exit.

    The handler is added to loguru at TRACE, since advances are logged at that level,
    and removed on every exit. When the block ends normally, the last phase gets its
    summary line; when it raises, it does not. Logging must use the same console to
    print above the display. Streams are not redirected, so command output keeps its
    destination. While the display is shown, `show_file_progress` shows its bar on
    `console`.

    Args:
        console: Console the transient display renders to.
        enabled: Whether to show the display; if False, the context does nothing.

    Yields:
        The handler, already receiving records, or None when not enabled.
    """
    if not enabled:
        yield None
        return

    with _build_progress_layout(console) as progress, _console.set(console):
        handler = RichProgressHandler(progress)
        handler_id = logger.add(
            handler,
            level="TRACE",
            filter=_has_progress,
            format="{message}",
        )
        try:
            yield handler
        finally:
            # A caller may have removed every sink, this one included, inside the block.
            with suppress(ValueError):
                logger.remove(handler_id)
        # Reached only if the block did not raise: a failed phase gets no summary line.
        handler.finish()


@contextmanager
def show_file_progress(description: str) -> Generator[Callable[[Path, int, int], None] | None]:
    """Show a bar of files done below the live progress display, while one is shown.

    The bar shows `description`, the files done out of the total, the elapsed time, and
    the name of the file in progress, and clears on every exit. It renders to the
    console of the live progress display, so log lines still print above it.

    Args:
        description: What the files are being processed for, such as
            "Splitting LC-MS exports".

    Yields:
        A callback to pass as a tool's per-file callback, which takes the file about to
        be processed, the number of files already done, and the number of files in all;
        or None when no live progress display is shown, so no bar is shown.
    """
    console = _console.get()
    if console is None:
        yield None
        return

    filename_column = TextColumn("{task.fields[filename]}", markup=False)
    with _build_progress_layout(console, filename_column) as progress:
        task = progress.add_task(description, total=None, unit="files", filename="")

        def on_file(file: Path, done: int, total: int) -> None:
            """Update the bar before a file is processed.

            Args:
                file: File about to be processed.
                done: Number of files already done.
                total: Number of files in all.
            """
            progress.update(task, total=total, completed=done, filename=file.name, refresh=True)

        yield on_file


def _has_progress(record: Record) -> bool:
    """Return whether a record is a progress record, for use as a sink filter.

    Args:
        record: Loguru record to check.

    Returns:
        True if the record's extra holds a `progress` key.
    """
    return "progress" in record["extra"]
