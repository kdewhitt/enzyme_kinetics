"""Terminal setup that runs before parsing, so help text and printed output render well.

`FORCE_COLOR` and `TERM` get defaults that make Rich treat any output as a terminal
and let tyro color its help text; a value already set in the environment is kept.
stdout and stderr are switched to UTF-8 so names with non-ASCII characters print on
any console. Option names in tyro's help are colored green; tyro has no setting for
this, so its private help-text API is patched.
"""

import contextlib
import os
import sys
from typing import Final, TextIO

from tyro import _arguments, _fmtlib

__all__ = ["configure_terminal"]

_TERMINAL_DEFAULTS: Final = {
    "FORCE_COLOR": "1",  # Rich treats any output as a terminal.
    "TERM": "xterm-256color",  # tyro colors its help text.
}

_OPTION_COLOR: Final = "green"
# Marks the patched method, so a second `configure_terminal` call does not rewrap it.
_PATCHED_FLAG: Final = "_enzyme_kinetics_colors_options"


def configure_terminal() -> None:
    """Prefer color and UTF-8 output unless the environment says otherwise.

    Sets each of `FORCE_COLOR` and `TERM` in `os.environ` only where it is not set
    already, and switches stdout and stderr to UTF-8 so names with non-ASCII
    characters print on any console. Also makes tyro print option names in green.
    """
    for name, value in _TERMINAL_DEFAULTS.items():
        os.environ.setdefault(name, value)
    for stream in (sys.stdout, sys.stderr):
        _reconfigure_utf8(stream)
    _color_option_names()


def _color_option_names() -> None:
    """Make tyro print option names, such as `--dry-run`, in green.

    Wraps tyro's `ArgumentDefinition.get_invocation_text`, which builds an option's
    name and metavar for the usage line and the options list. Metavars keep tyro's
    style (bold, or bright red for a fixed argument), positional arguments, which show
    only a metavar, are left as they are, and `(default: ...)` hints keep their cyan.
    `-h, --help` is drawn apart from the other options and stays uncolored. Calling
    this again has no effect.
    """
    original = _arguments.ArgumentDefinition.get_invocation_text
    if getattr(original, _PATCHED_FLAG, False):
        return

    def get_invocation_text(
        self: _arguments.ArgumentDefinition,
    ) -> tuple[_fmtlib._Text, _fmtlib._Text]:
        invocation_short, invocation_long = original(self)
        if self.is_positional():
            return invocation_short, invocation_long
        return _paint_unstyled(invocation_short), _paint_unstyled(invocation_long)

    setattr(get_invocation_text, _PATCHED_FLAG, True)
    _arguments.ArgumentDefinition.get_invocation_text = get_invocation_text


def _paint_unstyled(text: _fmtlib._Text) -> _fmtlib._Text:
    """Color every unstyled part of tyro help text with `_OPTION_COLOR`, in place.

    A tyro text segment does not inherit its parent's style, so each nested text is
    visited; one that already has a style, such as a bold metavar, keeps it.

    Args:
        text: Text returned by `get_invocation_text`.

    Returns:
        The same `text`, for chaining.
    """
    if not text._styles:
        text._styles = (_OPTION_COLOR,)
    for segment in text._segments:
        if isinstance(segment, _fmtlib._Text):
            _paint_unstyled(segment)
    return text


def _reconfigure_utf8(stream: TextIO | None) -> None:
    """Switch a text stream to UTF-8, replacing unencodable characters.

    A missing stream, one without a `reconfigure` method, and one that raises `OSError`
    or `ValueError` while being reconfigured, such as a detached stream, are left
    unchanged.

    Args:
        stream: Text stream to reconfigure; `None` under `pythonw`.
    """
    reconfigure = getattr(stream, "reconfigure", None)
    if reconfigure is not None:
        with contextlib.suppress(OSError, ValueError):
            # Detached, closed, or already-read streams keep their encoding.
            reconfigure(encoding="utf-8", errors="replace")
