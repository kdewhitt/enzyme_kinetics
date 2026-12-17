"""Progress phases and stage names, reported for the pipeline's stage modules.

Stage modules report only through this module. `stage` puts the records logged in a
block under a stage name, the `stage` value in their extra. `start_phase` begins a
phase and `advance_phase` advances it by hand; `track_phase` does both over a loop,
`step` runs a block as one step, and `one_step_phase` runs a block as a whole phase.

Each phase start and advance goes to the observer registered with `observe_progress`,
and to loguru as a record whose extra holds a `progress` dict (`phase`, `advance`,
`total`, `start`). A start is logged at DEBUG, so the log file keeps a timeline of
phases, and an advance at TRACE. A sink that reads the records with `event_from_extra`,
such as `hplc.cli.progress.RichProgressHandler`, can show progress without an observer,
naming each phase by its `PHASE_LABELS` entry. This module imports loguru, never Rich.

A phase is started once, where its work is counted, and each step advances it on
finishing.

Typical usage example:

  from hplc.pipe.reporting import ProgressPhase, track_phase

  for path in track_phase(paths, ProgressPhase.BATCH_READ, total=len(paths)):
      read(path)
"""

from collections.abc import Callable, Generator, Iterable, Iterator
from contextlib import AbstractContextManager, contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from enum import StrEnum
from typing import Final, NamedTuple

from loguru import logger

__all__ = [
    "PHASE_LABELS",
    "PhaseLabel",
    "ProgressEvent",
    "ProgressObserver",
    "ProgressPhase",
    "advance_phase",
    "event_from_extra",
    "observe_progress",
    "one_step_phase",
    "stage",
    "start_phase",
    "step",
    "track_phase",
]


class ProgressPhase(StrEnum):
    """The unit of progress reporting, one for each counted part of the pipeline.

    Attributes:
        BATCH_READ: Reading export files.
        BATCH_EXPORT: Writing the batch stage's output CSV files.
        SELECT_WAVELENGTH: Choosing the PDA wavelengths to analyze.
        ANALYZE: Analyzing the peaks.
        ANALYZE_EXPORT: Writing the analysis tables.
        PLOT: Writing figures.
    """

    BATCH_READ = "batch_read"
    BATCH_EXPORT = "batch_export"
    SELECT_WAVELENGTH = "select_wavelength"
    ANALYZE = "analyze"
    ANALYZE_EXPORT = "analyze_export"
    PLOT = "plot"


class PhaseLabel(NamedTuple):
    """The text a display shows for a phase: its name and what its steps count.

    Attributes:
        description: What the phase does, such as "Drawing figures".
        count_unit: What the number of finished steps counts, such as "files read".
    """

    description: str
    count_unit: str


# A test keeps every phase listed: a display that looks up a missing one raises KeyError.
PHASE_LABELS: Final[dict[ProgressPhase, PhaseLabel]] = {
    ProgressPhase.BATCH_READ: PhaseLabel(
        "Reading and collecting LabSolutions ASCII export files",
        "files read",
    ),
    ProgressPhase.BATCH_EXPORT: PhaseLabel("Exporting detector tables", "tables exported"),
    ProgressPhase.SELECT_WAVELENGTH: PhaseLabel(
        "Selecting PDA wavelength(s)",
        "wavelength(s) selected",
    ),
    ProgressPhase.ANALYZE: PhaseLabel("Analyzing PDA peaks", "steps completed"),
    ProgressPhase.ANALYZE_EXPORT: PhaseLabel("Exporting analysis tables", "tables exported"),
    ProgressPhase.PLOT: PhaseLabel("Drawing figures", "figures saved"),
}
"""The phase label of each `ProgressPhase`."""


@dataclass(frozen=True, slots=True)
class ProgressEvent:
    """The start of a phase, or steps finished within one.

    Attributes:
        phase: Phase the event belongs to.
        advance: Steps finished since the previous event.
        total: Expected number of steps in the phase, if known; set on start events.
        starts_phase: Whether the event begins the phase and resets its count.
    """

    phase: ProgressPhase
    advance: int = 0
    total: int | None = None
    starts_phase: bool = False


type ProgressObserver = Callable[[ProgressEvent], None]

_observer: ContextVar[ProgressObserver | None] = ContextVar("progress_observer", default=None)


@contextmanager
def observe_progress(observer: ProgressObserver, *, chain: bool = False) -> Generator[None]:
    """Send each progress event raised in the block to `observer`.

    The previous observer is restored when the block ends, also on errors.

    Args:
        observer: Function that receives each event.
        chain: If `True`, also send events to the enclosing observer, if any, after
            `observer`, instead of replacing it.

    Yields:
        None.

    Note:
        The observer is stored in a `ContextVar`, which new threads do not inherit by
        default. Submit work to an executor with `contextvars.copy_context().run` to
        keep it observed.
    """
    outer = _observer.get()
    if chain and outer is not None:

        def both(event: ProgressEvent) -> None:
            """Send `event` to `observer`, then to the enclosing observer."""
            observer(event)
            outer(event)

        current: ProgressObserver = both
    else:
        current = observer
    with _observer.set(current):
        yield


def start_phase(phase: ProgressPhase, *, total: int | None = None) -> None:
    """Begin a phase, resetting its count.

    Sends a start event to the observer and logs it at DEBUG.

    Args:
        phase: Phase to begin.
        total: Expected number of steps in the phase, if known.
    """
    _emit(ProgressEvent(phase, total=total, starts_phase=True), depth=1)


def advance_phase(phase: ProgressPhase, steps: int = 1) -> None:
    """Advance a phase when steps finish.

    Sends an event to the observer and logs it at TRACE.

    Args:
        phase: Phase the finished steps belong to.
        steps: Number of steps finished since the last report. Defaults to `1`.
    """
    _emit(ProgressEvent(phase, advance=steps), depth=1)


def _emit(event: ProgressEvent, *, depth: int) -> None:
    """Send an event to the current observer, if any, and log it as a progress record.

    A start is logged at DEBUG and an advance at TRACE. The `progress` dict in the
    record's extra holds the event's fields, with the phase as its string value, so the
    JSON log file gets plain values. Loguru copies the keyword arguments of a log call
    into extra, so no `bind` is needed.

    Args:
        event: Event to send.
        depth: Frames between the caller of `_emit` and the frame the record names.
    """
    observer = _observer.get()
    if observer is not None:
        observer(event)
    phase = event.phase
    progress = {
        "phase": phase.value,
        "advance": event.advance,
        "total": event.total,
        "start": event.starts_phase,
    }
    log = logger.opt(depth=depth + 1)
    if not event.starts_phase:
        log.trace(
            "Advanced {phase} phase by {advance}",
            phase=phase,
            advance=event.advance,
            progress=progress,
        )
    elif event.total is None:
        log.debug("Started {phase} phase", phase=phase, progress=progress)
    else:
        log.debug(
            "Started {phase} phase: {total} steps",
            phase=phase,
            total=event.total,
            progress=progress,
        )


def event_from_extra(extra: dict[str, object]) -> ProgressEvent | None:
    """Return the progress event a log record carries.

    Args:
        extra: The record's extra dict.

    Returns:
        The event, or `None` if `extra` holds no `progress` dict.
    """
    progress = extra.get("progress")
    if not isinstance(progress, dict):
        return None
    return ProgressEvent(
        ProgressPhase(progress["phase"]),
        advance=progress["advance"],
        total=progress["total"],
        starts_phase=progress["start"],
    )


def _advance_each[T](items: Iterable[T], phase: ProgressPhase) -> Iterator[T]:
    """Yield each of `items`, advancing `phase` when the next item is requested."""
    for item in items:
        yield item
        _emit(ProgressEvent(phase, advance=1), depth=1)


def track_phase[T](
    items: Iterable[T],
    phase: ProgressPhase,
    *,
    total: int | None = None,
) -> Iterator[T]:
    """Start a phase now, then advance it once per item the caller finishes.

    An item counts as finished when the caller requests the next one, so an item whose
    work raises, or ends the loop with `break`, is not counted.

    Args:
        items: Items to iterate over, one step each.
        phase: Phase to start and advance.
        total: Expected number of steps in the phase, if known.

    Returns:
        An iterator over `items`.
    """
    _emit(ProgressEvent(phase, total=total, starts_phase=True), depth=1)
    return _advance_each(items, phase)


def stage(*stage_name: str) -> AbstractContextManager[None]:
    """Return a context that puts the records logged in it under a stage name.

    A nested `stage` replaces the stage name until it ends.

    Args:
        *stage_name: Parts of the stage name, outermost first, stored as a tuple.
    """
    return logger.contextualize(stage=stage_name)


@contextmanager
def step(phase: ProgressPhase, *stage_name: str) -> Generator[None]:
    """Run a block as one step of a phase, under a stage name.

    The phase advances only if the block ends normally.

    Args:
        phase: Phase the block is one step of.
        *stage_name: Parts of the stage name of the block's records.

    Yields:
        None.
    """
    with stage(*stage_name):
        yield
    # Depth 2 skips this generator and contextlib, so the record names the caller.
    _emit(ProgressEvent(phase, advance=1), depth=2)


@contextmanager
def one_step_phase(phase: ProgressPhase, *stage_name: str) -> Generator[None]:
    """Run a block as the only step of a phase, under a stage name.

    Args:
        phase: Phase to start and, if the block ends normally, advance.
        *stage_name: Parts of the stage name of the block's records.

    Yields:
        None.
    """
    # Not through step, which would put two more frames between here and the caller.
    _emit(ProgressEvent(phase, total=1, starts_phase=True), depth=2)
    with stage(*stage_name):
        yield
    _emit(ProgressEvent(phase, advance=1), depth=2)
