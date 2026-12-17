"""Transient Rich status display for interactive command execution."""

import sys
from collections.abc import Generator
from contextlib import contextmanager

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

from enzyme_kinetics.cli.progress import ProgressEvent, ProgressPhase
from enzyme_kinetics.cli.reporting import observe_progress

__all__ = ["progress_display", "should_display_progress"]

_REFRESH_PER_SECOND = 5

# Each phase's description, its description in a dry run, and the unit it counts.
_PHASE_LABELS = {
    ProgressPhase.SCAN: (
        "Scanning / planning",
        "Dry run: Scanning / planning",
        "entries scanned",
    ),
    ProgressPhase.VALIDATE: ("Validating", "Dry run: Validating", "plans validated"),
    ProgressPhase.EXECUTE: (
        "Executing actions",
        "Previewing actions (dry run)",
        "actions processed",
    ),
}


class _PhaseCountColumn(ProgressColumn):
    """A Rich progress column showing the current phase's count and total."""

    def render(self, task: Task) -> Text:
        """Return text such as `"3 entries scanned"` or `"3/10 plans validated"`."""
        total = "" if task.total is None else f"/{int(task.total)}"
        return Text(f"{int(task.completed)}{total} {task.fields['unit']}")


class _PhaseTracker:
    """A progress observer showing one task for the current phase.

    The task is replaced, not updated, whenever the phase changes.
    """

    __slots__ = ("_dry_run", "_phase", "_progress", "_task")

    def __init__(self, progress: Progress, *, dry_run: bool) -> None:
        """Start tracking the scan phase.

        Args:
            progress: Progress bar the tracked task is added to.
            dry_run: If `True`, describe phases as previews rather than changes.
        """
        self._progress = progress
        self._dry_run = dry_run
        self._phase = ProgressPhase.SCAN
        self._task = self._add_task(ProgressEvent(ProgressPhase.SCAN))

    def __call__(self, event: ProgressEvent) -> None:
        """Apply one progress event; usable directly as a `ProgressObserver`.

        Args:
            event: Progress event to apply.
        """
        # Scanning emits no start event, so an unexpected phase starts implicitly.
        if event.start or event.phase is not self._phase:
            # Replace rather than reset: Progress.reset keeps the old total when
            # given None.
            self._progress.remove_task(self._task)
            self._phase = event.phase
            self._task = self._add_task(event)
        elif event.advance:
            self._progress.advance(self._task, event.advance)

    def _add_task(self, event: ProgressEvent) -> TaskID:
        """Add the task for the event's phase, with its total and completed counts.

        Args:
            event: Event that names the phase and its counts.

        Returns:
            The ID of the new task.
        """
        description, dry_run_description, unit = _PHASE_LABELS[event.phase]
        return self._progress.add_task(
            dry_run_description if self._dry_run else description,
            total=event.total,
            completed=event.advance,
            unit=unit,
        )


def should_display_progress(console: Console) -> bool:
    """Return whether the live progress display can be shown without corrupting output.

    Args:
        console: Console the display would render to.

    Returns:
        `True` if `console` is a terminal that is not dumb, and both its file and stdout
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
    dry_run: bool = False,
) -> Generator[None]:
    """Display phases and counts; leave final reports to the existing reporter.

    The display is transient, and streams are not redirected, so command output keeps
    its destination.

    Args:
        console: Console the display renders to.
        enabled: If `False`, the context is a no-op and nothing is displayed.
        dry_run: If `True`, label phases as previews rather than changes.
    """
    if not enabled:
        yield
        return

    columns = (
        SpinnerColumn(),
        TextColumn("{task.description}"),
        BarColumn(),
        _PhaseCountColumn(),
        TimeElapsedColumn(),
    )
    with (
        Progress(
            *columns,
            console=console,
            transient=True,
            refresh_per_second=_REFRESH_PER_SECOND,
            redirect_stdout=False,
            redirect_stderr=False,
        ) as progress,
        observe_progress(_PhaseTracker(progress, dry_run=dry_run)),
    ):
        yield
