"""Collision-safe output file paths with portable file name sanitizing.

Provides `PathBuilder`, which turns a target file or directory into an output path: it
sanitizes the name, adds leading and trailing tags such as a date, truncates a name
that is too long, and adds a `_vN` version instead of replacing an existing file. Its
`reserved` context manager claims the name by creating the file exclusively, so
concurrent writers never share a path. `NamePolicy` sets the length limits and
character rules, and `sanitize_component` cleans one name part on its own.

Typical usage example:

    builder = PathBuilder.at("results/report.csv").with_timestamp()
    with builder.reserved() as path:
        frame.to_csv(path)
"""

import re
import sys
import time
from collections.abc import Generator
from contextlib import contextmanager
from dataclasses import dataclass, field, replace
from datetime import datetime, tzinfo
from os import PathLike, scandir
from pathlib import Path
from typing import Final, Literal, Self

from loguru import logger

__all__ = [
    "WINDOWS_MAX_PATH",
    "NamePolicy",
    "PathBuilder",
    "TargetKind",
    "sanitize_component",
]

type TargetKind = Literal["auto", "file", "directory"]
"""How `PathBuilder.at` interprets its target: file, directory, or by inspecting it."""

type StrPath = str | PathLike[str]
"""A filesystem path given as a string or an `os.PathLike` object."""

WINDOWS_MAX_PATH: Final = 260
"""Maximum characters in a full Windows path without long path support."""

# Highest version the collision search emits before it reports exhaustion.
_MAX_VERSION: Final = 999

# Stem bytes held back so every version of a name truncates the same way.
_VERSION_RESERVE_BYTES: Final = len(f"_v{_MAX_VERSION}")

# Extra attempts to claim a name that Windows refuses while another process deletes
# it, and the first wait in seconds; each later wait doubles.
_CLAIM_RETRIES: Final = 6 if sys.platform == "win32" else 0
_CLAIM_BACKOFF: Final = 0.005

# A stem ending in _vN, split into the base stem and the version.
_VERSION_RE: Final = re.compile(r"^(.*)_v(\d+)$")

# Characters outside the portable set, without and with unicode letters and digits.
_UNSAFE_ASCII_RE: Final = re.compile(r"[^a-zA-Z0-9\-_.]")
_UNSAFE_UNICODE_RE: Final = re.compile(r"[^\w\-.]")

# Compression suffixes that join a preceding format suffix, as in .tar.gz. The
# format suffix must start with a letter, so log.2024.gz keeps .2024 in the stem.
_COMPRESSION_SUFFIXES: Final = frozenset({".gz", ".bz2", ".xz", ".zst"})
_FORMAT_SUFFIX_RE: Final = re.compile(r"\.[A-Za-z][A-Za-z0-9]*")

# Device names Windows reserves in every directory, with or without an extension.
# The superscript digits count too, and survive sanitizing when unicode is kept.
_WINDOWS_RESERVED: Final = frozenset(
    {"CON", "PRN", "AUX", "NUL"}
    | {f"{port}{n}" for port in ("COM", "LPT") for n in "123456789¹²³"},
)


# ---------------------------------------------------------------------------
# Name helpers
# ---------------------------------------------------------------------------


def sanitize_component(text: str, *, allow_unicode: bool = False) -> str:
    """Replace characters that are unsafe in file names with underscores.

    Runs of underscores collapse to one. Leading underscores are stripped, and so
    are trailing underscores and dots. Leading dots stay, so `.env` is unchanged.
    Windows device names such as `CON` aren't handled here.

    Args:
        text: A single file name component. Path separators are replaced too, so
            pass a name, not a path.
        allow_unicode: If `True`, keep unicode letters and digits. If `False`, keep
            only ASCII letters, digits, `-`, `_`, and `.`.

    Returns:
        The sanitized component. It is empty when nothing usable remains.
    """
    unsafe = _UNSAFE_UNICODE_RE if allow_unicode else _UNSAFE_ASCII_RE
    cleaned = re.sub("_{2,}", "_", unsafe.sub("_", text)).lstrip("_").rstrip("_.")
    if cleaned != text:
        logger.debug(
            "Sanitized file name component {original!r} to {sanitized!r}",
            original=text,
            sanitized=cleaned,
        )
    return cleaned


def _split_name(filename: str) -> tuple[str, str, int | None]:
    """Split a file name into its stem, extension, and `_vN` version.

    A compression suffix such as `.gz` joins the format suffix before it into one
    extension, so `data_v2.tar.gz` splits into `data`, `.tar.gz`, and 2. Any other
    name splits at its last dot, as `Path.stem` and `Path.suffix` do. Trailing
    dots are dropped first, as Windows drops them.

    Args:
        filename: A bare file name, not a path.

    Returns:
        A `(stem, extension, version)` tuple. The extension keeps its leading dot,
        or is empty. The version is None when the stem has no `_vN` suffix.
    """
    path = Path(filename.rstrip("."))
    stem, extension = path.stem, path.suffix
    *_, fmt, compression = ["", "", *path.suffixes]
    if compression.lower() in _COMPRESSION_SUFFIXES and _FORMAT_SUFFIX_RE.fullmatch(fmt):
        extension = fmt + compression
        stem = path.name.removesuffix(extension)

    if parsed := _VERSION_RE.match(stem):
        return parsed[1], extension, int(parsed[2])
    return stem, extension, None


def _protect_device_name(name: str) -> str:
    """Return `name` with an underscore added if Windows reserves it as a device.

    The underscore goes after the part before the first dot, so `CON` becomes
    `CON_` and `com1.txt` becomes `com1_.txt`. The match ignores case. Any other
    name is unchanged.

    Args:
        name: A file name or stem.
    """
    head, dot, rest = name.partition(".")
    return f"{head}_{dot}{rest}" if head.upper() in _WINDOWS_RESERVED else name


def _claim(path: Path) -> bool:
    """Create an empty file at `path` unless something already exists there.

    The file is created exclusively, so of several racing processes exactly one
    succeeds. On Windows a `PermissionError` usually means another process is
    still deleting a file of that name, so it is retried `_CLAIM_RETRIES` times
    with exponential backoff from `_CLAIM_BACKOFF` seconds.

    Args:
        path: The file to create. Its parent directory must already exist.

    Returns:
        `True` if this call created the file, `False` if the path already existed.

    Raises:
        PermissionError: If the file still can't be created after every retry.
    """
    attempt = 0
    while True:
        try:
            path.touch(exist_ok=False)
        except FileExistsError:
            return False
        except PermissionError:
            if attempt >= _CLAIM_RETRIES:
                raise
            time.sleep(_CLAIM_BACKOFF * 2**attempt)
            attempt += 1
        else:
            return True


# ---------------------------------------------------------------------------
# Policy
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class NamePolicy:
    """Limits and character rules that output file names must follow.

    The defaults suit most local filesystems. If the output must work on Windows
    without long path support, set `max_path_chars` to `WINDOWS_MAX_PATH`.

    Attributes:
        max_name_bytes: Maximum length of one file name in UTF-8 bytes, counting
            tags, version suffix, and extension. A longer name has its stem and
            leading tags truncated.
        max_path_chars: Maximum length of the full path in characters, or None
            for no limit. The path is measured as built, so a relative directory
            counts as given.
        preserve_unicode: If `True`, sanitizing keeps unicode letters and digits.
            Extensions are always ASCII.
    """

    max_name_bytes: int = 255
    max_path_chars: int | None = None
    preserve_unicode: bool = False

    def __post_init__(self) -> None:
        """Validate the limits.

        Raises:
            ValueError: If `max_name_bytes` is less than 1, or if `max_path_chars`
                is set and less than 1.
        """
        if self.max_name_bytes < 1:
            raise ValueError(
                f"Invalid max_name_bytes {self.max_name_bytes!r}. Use a value of at least 1.",
            )
        if self.max_path_chars is not None and self.max_path_chars < 1:
            raise ValueError(
                f"Invalid max_path_chars {self.max_path_chars!r}. "
                "Use a value of at least 1, or None to disable the path-length limit.",
            )

    def sanitize(self, text: str) -> str:
        """Return `text` cleaned by `sanitize_component` under this policy.

        Args:
            text: A single file name component.
        """
        return sanitize_component(text, allow_unicode=self.preserve_unicode)


# ---------------------------------------------------------------------------
# Builder
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class PathBuilder:
    """Immutable builder for collision-safe output file paths.

    A file name is `[leading tags]_[stem]_[trailing tags][_vN][.extension]`, for
    example `20261126_report_raw_v2.csv`. The parts are sanitized under the policy
    when the builder is created, and each `with_*` or `without_*` method returns a
    modified copy.

    A name that is too long loses characters from its leading tags and stem; the
    trailing tags and extension stay whole. Version 1 is the name with no suffix.
    If that name is taken and `overwrite` is off, the builder uses one past the
    highest existing version, up to `_v999`.

    Most builders come from `at`. Call `resolve` to preview the path, and
    `reserved` to claim it.

    Attributes:
        directory: The directory the file goes in. A string becomes a `Path`.
        stem: The base name, without tags, version, or extension.
        extension: The extension, stored with one leading dot, or empty for none.
            The leading dot is optional when you set it.
        overwrite: If `True`, use the starting version even if a file exists
            there, instead of picking a free version.
        policy: The length limits and character rules for the name.
        source_version: The version parsed from a `_vN` suffix on the name passed
            to `at`, or None. It has no effect until `continue_versioning`.
        version_floor: The version to start from, or None for version 1.
        leading_tags: Tags placed before the stem. Tags that sanitize to nothing
            are dropped.
        trailing_tags: Tags placed after the stem. Tags that sanitize to nothing
            are dropped.
    """

    directory: Path
    stem: str = ""
    extension: str = ""
    overwrite: bool = False
    policy: NamePolicy = field(default_factory=NamePolicy)
    source_version: int | None = None
    version_floor: int | None = None
    leading_tags: tuple[str, ...] = ()
    trailing_tags: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        """Validate the versions and normalize the name parts.

        The `with_*` methods copy through `dataclasses.replace`, so this runs
        again on every copy.

        Raises:
            ValueError: If `source_version` is negative, if `version_floor` is
                outside 1 to 999, or if the extension contains no usable
                characters.
        """
        if self.source_version is not None and self.source_version < 0:
            raise ValueError(
                f"Invalid source_version {self.source_version!r}. Use a value "
                "greater than or equal to 0, or None for an unversioned source.",
            )
        if self.version_floor is not None and not 1 <= self.version_floor <= _MAX_VERSION:
            raise ValueError(
                f"Invalid version_floor {self.version_floor!r}. "
                f"Use a value between 1 and {_MAX_VERSION} (inclusive), or None.",
            )

        def clean_tags(tags: tuple[str, ...]) -> tuple[str, ...]:
            """Return `tags` sanitized under the policy, without those left empty."""
            return tuple(filter(None, map(self.policy.sanitize, tags)))

        for name, value in (
            ("directory", Path(self.directory)),
            ("stem", self.policy.sanitize(self.stem)),
            ("extension", _normalize_extension(self.extension)),
            ("leading_tags", clean_tags(self.leading_tags)),
            ("trailing_tags", clean_tags(self.trailing_tags)),
        ):
            object.__setattr__(self, name, value)

    @classmethod
    def at(
        cls,
        target: StrPath,
        *,
        default_name: StrPath | None = None,
        kind: TargetKind = "auto",
        extension: str | None = None,
        overwrite: bool = False,
        policy: NamePolicy | None = None,
    ) -> Self:
        """Return a builder for a target that names an output file or directory.

        A file target gives both the directory and the name. A directory target
        takes its name from `default_name`; without one, the builder has no stem
        until you add tags or call `with_stem`. A trailing `_vN` on the stem is
        moved into `source_version`; call `continue_versioning` to start there.

        Args:
            target: The output file, or the output directory to write in.
            default_name: The file name supplying the stem, version, and extension
                when `target` is a directory. Ignored when `target` is a file.
            kind: How to interpret `target`. With `"auto"`, an existing path is
                treated as what it is. A path that doesn't exist is a file if its
                name has a suffix or starts with a dot, and a directory otherwise.
            extension: The extension to use in place of the name's own. None keeps
                the name's extension. An empty string removes it.
            overwrite: If `True`, replace existing files instead of picking a free
                version.
            policy: The naming rules to apply. None uses a default `NamePolicy`.

        Raises:
            ValueError: If `kind` is unsupported, or if the extension contains no
                usable characters.
        """
        path = Path(target)
        match kind:
            case "file":
                is_directory = False
            case "directory":
                is_directory = True
            case "auto":
                is_directory = (
                    path.is_dir()
                    if path.exists()
                    else not (path.suffix or path.name.startswith("."))
                )
            case _:
                raise ValueError(
                    f"Unsupported target kind: {kind!r}. "
                    "Choose 'auto', 'file', or 'directory'.",
                )

        if is_directory:
            directory, name = path, Path(default_name or "").name
        else:
            directory, name = path.parent, path.name

        stem, own_extension, source_version = _split_name(name)
        return cls(
            directory=directory,
            stem=stem,
            extension=own_extension if extension is None else extension,
            overwrite=overwrite,
            policy=policy or NamePolicy(),
            source_version=source_version,
        )

    # -- copies with changed parts ------------------------------------------

    def with_leading(self, *texts: str) -> Self:
        """Return a copy with `texts` added after the existing leading tags.

        Args:
            *texts: Tags to place before the stem. Empty ones are dropped.
        """
        return replace(self, leading_tags=(*self.leading_tags, *texts))

    def with_trailing(self, *texts: str) -> Self:
        """Return a copy with `texts` added after the existing trailing tags.

        Args:
            *texts: Tags to place after the stem. Empty ones are dropped.
        """
        return replace(self, trailing_tags=(*self.trailing_tags, *texts))

    def without_leading(self) -> Self:
        """Return a copy with no leading tags."""
        return replace(self, leading_tags=())

    def without_trailing(self) -> Self:
        """Return a copy with no trailing tags."""
        return replace(self, trailing_tags=())

    def without_tags(self) -> Self:
        """Return a copy with no leading or trailing tags."""
        return replace(self, leading_tags=(), trailing_tags=())

    def with_stem(self, stem: str) -> Self:
        """Return a copy with `stem` as its stem.

        Unlike `at`, this doesn't parse a `_vN` suffix; it stays in the stem.

        Args:
            stem: The new stem. It is sanitized under the policy.
        """
        return replace(self, stem=stem)

    def with_extension(self, extension: str) -> Self:
        """Return a copy with `extension` as its extension.

        Args:
            extension: The new extension, with or without a leading dot. An empty
                string removes the extension.

        Raises:
            ValueError: If `extension` isn't empty but has no usable characters.
        """
        return replace(self, extension=extension)

    def with_timestamp(
        self,
        when: str | datetime | None = None,
        *,
        fmt: str = "%Y%m%d",
        tz: tzinfo | None = None,
    ) -> Self:
        """Return a copy with a timestamp added after the existing leading tags.

        Args:
            when: The moment to record. A `datetime` is formatted with `fmt`, a
                string is used as is after sanitizing, and None uses now.
            fmt: The `strftime` format for a `datetime`. Defaults to `"%Y%m%d"`, a
                date such as `20261126`. Unsafe characters such as `:` become
                underscores.
            tz: The time zone for the current time when `when` is None. None gives
                naive local time.
        """
        moment = datetime.now(tz) if when is None else when
        return self.with_leading(moment if isinstance(moment, str) else moment.strftime(fmt))

    def with_directory(self, directory: StrPath) -> Self:
        """Return a copy that writes to `directory`.

        Args:
            directory: The new output directory.
        """
        return replace(self, directory=Path(directory))

    def with_overwrite(self, overwrite: bool = True) -> Self:
        """Return a copy with overwriting enabled or disabled.

        Args:
            overwrite: If `True`, overwrite instead of picking a free version.
        """
        return replace(self, overwrite=overwrite)

    def with_policy(self, policy: NamePolicy) -> Self:
        """Return a copy that follows a different name policy.

        The stem and tags are sanitized again; characters an earlier policy
        replaced don't come back.

        Args:
            policy: The new naming rules.
        """
        return replace(self, policy=policy)

    def with_version(self, version: int | None) -> Self:
        """Return a copy whose version search starts at `version`.

        With `overwrite`, the path uses exactly this version. Without it, the path
        uses this version if free, and otherwise one past the highest existing.

        Args:
            version: The version to start from, 1 to 999. None starts at the name
                with no suffix.
        """
        return replace(self, version_floor=version)

    def continue_versioning(self) -> Self:
        """Return a copy whose version search starts at `source_version`.

        Continues a series such as `report_v3.csv`. A source with no version, or
        with `_v0`, starts at the name with no suffix.

        Raises:
            ValueError: If `source_version` is above 999.
        """
        return self.with_version(self.source_version or None)

    # -- filesystem ---------------------------------------------------------

    def ensure_directory(self) -> Self:
        """Create the output directory and any missing parents.

        Returns:
            This builder, unchanged, so calls can be chained.
        """
        self.directory.mkdir(parents=True, exist_ok=True)
        return self

    def resolve(self) -> Path:
        """Return the path a write would use now, without creating anything.

        Without `overwrite`, this reads the directory to find a free version but
        doesn't claim it, so another writer can take the name first. Use
        `reserved` when that matters.

        Raises:
            ValueError: If the stem and tags are all empty, if the name can't fit
                `policy.max_name_bytes`, if the path exceeds
                `policy.max_path_chars`, or if every version up to 999 is taken.
        """
        stem = self._full_stem()
        return self._path_for(stem, self._first_version(stem))

    def _reserve(self) -> Path:
        """Claim an output path and return it.

        Without `overwrite`, this creates the directory if needed and claims the
        first free version by creating an empty file there exclusively, so
        concurrent writers always get different paths. With `overwrite`, it
        creates the directory and returns the path without claiming anything.

        Returns:
            The claimed path, or with `overwrite` the path to write to.

        Raises:
            ValueError: As `resolve`.
            OSError: If the directory or the file can't be created. On Windows, a
                `PermissionError` is raised only after retries.
        """
        stem = self._full_stem()
        version = self._first_version(stem)
        # Building the first path checks its length before any directory exists.
        path = self._path_for(stem, version)
        self.ensure_directory()
        if self.overwrite:
            logger.debug("Using {path} with overwrite; nothing was claimed", path=str(path))
            return path

        while not _claim(path):  # another writer took it since the scan
            version += 1
            path = self._path_for(stem, version)
        logger.debug("Reserved output path {path}", path=str(path))
        return path

    @contextmanager
    def reserved(self) -> Generator[Path]:
        """Claim an output path for a `with` block, and remove it if the block fails.

        Without `overwrite`, this creates the directory if needed and claims the first
        free version by creating an empty file there exclusively, so concurrent writers
        always get different paths. If the block raises, including on
        `KeyboardInterrupt`, the claimed file is deleted (a warning is logged if it
        can't be) and the exception propagates. If the block writes nothing, the empty
        file stays.

        With `overwrite`, it creates the directory and yields the path without claiming
        anything. Nothing is deleted, so a failed write can leave partial output.

        Yields:
            The claimed path, or with `overwrite` the path to write to.

        Raises:
            ValueError: If no path can be formed. See `resolve`.
            OSError: If the directory or the file can't be created. On Windows, a
                `PermissionError` is raised only after retries.
        """
        path = self._reserve()
        try:
            yield path
        except BaseException:
            if not self.overwrite:
                try:
                    path.unlink(missing_ok=True)
                except OSError as error:
                    logger.warning(
                        "Could not remove reserved file {path} after a failed write "
                        "({error_type}: {reason}); partial output may remain",
                        path=str(path),
                        error_type=type(error).__name__,
                        reason=str(error),
                    )
            raise

    # -- name assembly ------------------------------------------------------

    def _full_stem(self) -> str:
        """Return leading tags, stem, and trailing tags joined by underscores.

        The leading tags and stem are truncated to fit `policy.max_name_bytes`,
        and the result is protected against Windows device names.

        Raises:
            ValueError: If the stem and tags are all empty, or if the name can't
                fit `policy.max_name_bytes`.
        """
        base = "_".join(filter(None, (*self.leading_tags, self.stem)))
        trailing = "_".join(self.trailing_tags)
        if base and trailing:
            trailing = f"_{trailing}"

        cut, room = self._truncate(base, trailing)
        if _protect_device_name(cut + trailing) != cut + trailing:
            # Protection adds an underscore, so hold back one byte for it.
            cut, room = self._truncate(base, trailing, spare=1)
        if cut != base:
            logger.warning(
                "File name is too long: stem uses {original_bytes} UTF-8 bytes but "
                "only {available_bytes} fit the {max_name_bytes}-byte limit after "
                "tags, extension, and version; truncated stem to {truncated_stem!r}",
                original_bytes=len(base.encode()),
                available_bytes=room,
                max_name_bytes=self.policy.max_name_bytes,
                truncated_stem=cut,
            )
        stem = cut + trailing
        if not stem:
            raise ValueError(
                "Cannot resolve a path: stem and tags are all empty. Provide a "
                "nonempty file stem or tag, or set default_name for a directory target.",
            )
        return _protect_device_name(stem)

    def _truncate(self, base: str, trailing: str, *, spare: int = 0) -> tuple[str, int]:
        """Return `base` cut to the bytes the name limit leaves for it, and that room.

        The room left is `policy.max_name_bytes` minus the trailing tags, the
        extension, the longest version suffix, and `spare`. Holding back the
        version suffix makes every version truncate the same way. Cuts fall on
        UTF-8 character boundaries. Logging is left to the caller, which may cut
        twice.

        Args:
            base: The leading tags and stem, already joined.
            trailing: The joined trailing tags with their separator, or empty.
            spare: Extra bytes to leave free.

        Raises:
            ValueError: If the fixed parts leave no room for `base`, or if the cut
                leaves no whole character.
        """
        limit = self.policy.max_name_bytes
        fixed = len(f"{trailing}{self.extension}".encode()) + _VERSION_RESERVE_BYTES
        room = limit - fixed - spare
        # An empty base needs no room: trailing tags alone can fill the limit.
        if room < (1 if base else 0):
            raise ValueError(
                f"The extension, trailing tags, and version reserve occupy {fixed} "
                f"bytes, which exceeds max_name_bytes={limit}. Shorten the tags or "
                "raise max_name_bytes.",
            )

        encoded = base.encode()
        if len(encoded) <= room:
            return base, room

        cut = encoded[:room].decode("utf-8", "ignore")
        if not (trailing or self.extension):
            cut = cut.rstrip(".")  # Windows would drop a final dot itself.
        if not cut:
            raise ValueError(
                f"Byte-safe truncation of {base!r} to {room} bytes produced an empty "
                "stem. Raise max_name_bytes or shorten the stem.",
            )
        return cut, room

    def _path_for(self, stem: str, version: int) -> Path:
        """Return the path for `stem` at `version`. Version 1 has no suffix.

        Args:
            stem: The full stem from `_full_stem`.
            version: The version number.

        Raises:
            ValueError: If `version` is above 999, or if the path exceeds
                `policy.max_path_chars`.
        """
        if version > _MAX_VERSION:
            raise ValueError(
                f"Every version up to {_MAX_VERSION} is taken for {stem!r} in "
                f"{self.directory}. Choose a different file name or output directory.",
            )
        suffix = f"_v{version}" if version > 1 else ""
        path = self.directory / f"{stem}{suffix}{self.extension}"
        limit = self.policy.max_path_chars
        if limit is not None and len(str(path)) > limit:
            raise ValueError(
                f"Resolved path is {len(str(path))} characters, which exceeds "
                f"max_path_chars={limit}: {path}. Use a shorter directory or file "
                "name, or increase max_path_chars.",
            )
        return path

    def _first_version(self, stem: str) -> int:
        """Return the version to try first.

        The floor is `version_floor`, or 1 when it is None. With `overwrite`, or when
        nothing exists at the floor, the floor is returned. Otherwise it's one past the
        highest existing version, and always above the floor; gaps aren't reused.

        Args:
            stem: The full stem from `_full_stem`.
        """
        floor = self.version_floor or 1
        if self.overwrite or not self._path_for(stem, floor).exists():
            return floor
        return max(self._highest_version(stem) + 1, floor + 1)

    def _highest_version(self, stem: str) -> int:
        """Return the highest version of `stem` among the directory's files, or 0.

        The name with no suffix counts as version 1, and directories are ignored.
        A name differing only in case counts if the filesystem treats both
        spellings as one name.

        Args:
            stem: The full stem from `_full_stem`.
        """
        pattern = re.compile(
            rf"{re.escape(stem)}(?:_v(\d+))?{re.escape(self.extension)}",
            re.IGNORECASE,
        )
        highest = 0
        with scandir(self.directory) as entries:
            for entry in entries:
                if not (match := pattern.fullmatch(entry.name)) or not entry.is_file():
                    continue
                version = int(match[1] or 1)
                spelled = f"{stem}{f'_v{match[1]}' if match[1] else ''}{self.extension}"
                # Asking for our own spelling tells whether the filesystem ignores case.
                if entry.name == spelled or (self.directory / spelled).exists():
                    highest = max(highest, version)
        return highest


def _normalize_extension(extension: str | None) -> str:
    """Return `extension` sanitized to ASCII, with a single leading dot.

    Surrounding whitespace and leading dots are removed first. The policy's
    unicode setting doesn't apply.

    Args:
        extension: The extension, with or without a leading dot. None or an empty
            string gives no extension.

    Raises:
        ValueError: If `extension` isn't empty but contains no usable characters.
    """
    if not extension:
        return ""
    cleaned = sanitize_component(extension.strip().lstrip("."))
    if not cleaned:
        raise ValueError(
            f"Extension {extension!r} contains no usable characters. "
            "Use a file extension such as 'csv' or '.png'.",
        )
    return f".{cleaned}"
