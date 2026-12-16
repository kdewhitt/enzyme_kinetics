"""Print a module's surface, one line per name, so two runs can be diffed.

Usage:
    uv run python public_api.py enzyme_kinetics.analysis.analyze [--private]

Lists the functions, classes, and constants defined in the module (not the names it
imports), with signatures, dataclass fields, enum members, and public methods and
properties. With --private, names starting with one underscore are listed too, so a
removed helper shows in the diff. Output is sorted, so moving code does not show as a change.
"""

import annotationlib
import argparse
import dataclasses
import enum
import importlib
import inspect
import re
import sys


def _signature(obj: object) -> str:
    # Annotations stay as written, so a name imported only under TYPE_CHECKING
    # does not raise NameError when the signature is read.
    try:
        return str(
            inspect.signature(obj, annotation_format=annotationlib.Format.STRING)  # type: ignore[arg-type]
        )
    except TypeError, ValueError:
        return "(...)"


def _wanted(name: str, private: bool) -> bool:
    if name.startswith("__"):
        return False
    return private or not name.startswith("_")


def _describe_class(cls: type, private: bool) -> list[str]:
    lines = [f"class {cls.__name__}{_bases(cls)}"]
    if issubclass(cls, enum.Enum):
        lines += [f"  member {m.name} = {m.value!r}" for m in cls]
        return lines
    if dataclasses.is_dataclass(cls):
        params = getattr(cls, "__dataclass_params__", None)
        frozen = bool(params and params.frozen)
        lines.append(f"  dataclass frozen={frozen}")
        for f in dataclasses.fields(cls):
            lines.append(f"  field {f.name}: {_type_name(f.type)} init={f.init}")
    for name, member in sorted(vars(cls).items()):
        if not _wanted(name, private) and name not in {"__init__", "__call__", "__len__"}:
            continue
        if isinstance(member, property):
            lines.append(f"  property {name}")
        elif isinstance(member, (staticmethod, classmethod)):
            lines.append(f"  {type(member).__name__} {name}{_signature(member.__func__)}")
        elif inspect.isfunction(member):
            lines.append(f"  method {name}{_signature(member)}")
    return lines


def _bases(cls: type) -> str:
    names = [b.__name__ for b in cls.__bases__ if b is not object]
    return f"({', '.join(names)})" if names else ""


def _type_name(tp: object) -> str:
    if isinstance(tp, str):
        return tp
    return tp.__name__ if isinstance(tp, type) else str(tp)


def describe(module_name: str, private: bool) -> list[str]:
    """Return the sorted description lines of the module's own definitions."""
    module = importlib.import_module(module_name)
    lines = [f"__all__ = {sorted(getattr(module, '__all__', []))}"]
    for name, obj in sorted(vars(module).items()):
        if not _wanted(name, private):
            continue
        if inspect.isclass(obj) or inspect.isfunction(obj):
            if getattr(obj, "__module__", None) != module_name:
                continue  # imported, not defined here
            if inspect.isclass(obj):
                lines += _describe_class(obj, private)
            else:
                lines.append(f"def {name}{_signature(obj)}")
        elif not inspect.ismodule(obj) and name.isupper():
            # Drop memory addresses, such as those of functions in a dict, so runs diff cleanly.
            text = re.sub(r" at 0x[0-9a-fA-F]+", "", repr(obj))
            lines.append(f"const {name} = {text}"[:200])
    return lines


def main() -> int:
    """Print the description of the module named on the command line."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("module", help="dotted module name, e.g. enzyme_kinetics.analysis.analyze")
    parser.add_argument("--private", action="store_true", help="include _private names")
    args = parser.parse_args()
    print("\n".join(describe(args.module, args.private)))  # noqa: T201
    return 0


if __name__ == "__main__":
    sys.exit(main())
