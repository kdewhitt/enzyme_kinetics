"""Execute a parsed command, importing only the module that holds its handler.

A handlers module maps leaf argument models to handler functions in its `HANDLERS`
dict, and a model defined in a `commands.<family>.arguments` module is handled by the
`commands.<family>.handlers` module beside it. To add a command, define its argument
model, add it to `janitor.cli.parser.CommandArgs` (directly or inside a command group),
and add its handler to `HANDLERS`.
"""

from collections.abc import Callable
from importlib import import_module
from typing import Any

from .arguments import unwrap_command
from .results import CommandResult

__all__ = ["execute"]

type _Handler = Callable[[Any], CommandResult]


def execute(command: object) -> CommandResult:
    """Execute the leaf command inside any command groups.

    Only the module holding the leaf's handler is imported. Exceptions raised by the
    handler propagate to the caller.

    Args:
        command: Parsed command, a command group or a leaf argument model.

    Returns:
        The result of the leaf command's handler.

    Raises:
        TypeError: If the leaf argument model has no handler.
        OSError: If the filesystem or a configuration file cannot be read.
        ValueError: If flags or configuration are invalid.
    """
    leaf = unwrap_command(command)
    handler = _find_handler(type(leaf))
    if handler is None:
        raise TypeError(
            f"Unsupported command: {type(leaf).__name__}. "
            "Register a handler for this command type, or use a supported command.",
        )
    return handler(leaf)


def _find_handler(model: type) -> _Handler | None:
    """Return the handler of a leaf argument model.

    Args:
        model: Leaf argument model class.

    Returns:
        The model's entry in the `HANDLERS` of the `handlers` module beside its
        `arguments` module, or `None` if it has no entry there or is not defined in an
        `arguments` module.
    """
    package, _, module = model.__module__.rpartition(".")
    if module != "arguments":
        return None
    handlers: dict[type, _Handler] = import_module(f"{package}.handlers").HANDLERS
    return handlers.get(model)
