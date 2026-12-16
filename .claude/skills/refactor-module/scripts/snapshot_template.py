"""Golden snapshot of what a runner or writer does, to diff before and after a refactor.

Copy this file to the scratchpad, fill in exercise(), then run it from the repository
root before and after the change:

    uv run python <scratchpad>/snapshot.py <scratchpad>/snap/before
    uv run python <scratchpad>/snapshot.py <scratchpad>/snap/after
    diff -r <scratchpad>/snap/before <scratchpad>/snap/after

It writes, for each case: the files written (relative name, rows, columns, content
hash) and the log records (level, function, message). Messages that carry timings are
dropped so that the two runs compare equal. PNG hashes can change with matplotlib
versions, so compare their names rather than their hashes across environments.
"""

import hashlib
import shutil
import sys
from collections.abc import Callable
from pathlib import Path

import pandas as pd
from loguru import logger

_TIMING_WORDS = ("finished in", "elapsed", " seconds")


def exercise(out: Path) -> dict[str, Callable[[], object]]:
    """Return named cases; each writes under its own directory in `out`.

    Example for enzyme_kinetics.analysis.analyze:

        from enzyme_kinetics.analysis.analyze import KineticAnalyzer
        frame = pd.DataFrame(...)  # substrate_conc, peak_id, mean, std, count
        def case(tag, **kw):
            def run():
                analyzer = KineticAnalyzer(0.5, 600.0, "substrate", frame, **kw).fit()
                return analyzer.export_csv(out / tag / "assay.csv")
            return run
        return {"mm": case("mm"), "hill": case("hill", special_peaks={"OA": "hill"})}
    """
    raise NotImplementedError("fill in exercise() with two or three calls")


def _describe_files(root: Path) -> list[str]:
    lines = []
    for path in sorted(p for p in root.rglob("*") if p.is_file()):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()[:12]
        shape = ""
        if path.suffix == ".csv":
            table = pd.read_csv(path)
            shape = f" rows={len(table)} columns={list(table.columns)}"
        lines.append(f"{path.relative_to(root).as_posix()} sha={digest}{shape}")
    return lines


def main() -> int:
    """Run every case from exercise() and write its snapshot files."""
    out = Path(sys.argv[1])
    shutil.rmtree(out, ignore_errors=True)
    work = out / "work"
    logger.remove()  # drop the console sink; the records go to the snapshot instead
    for tag, run in exercise(work).items():
        records: list[str] = []
        sink = logger.add(
            lambda m, r=records: r.append(
                f"{m.record['level'].name}|{m.record['function']}|{m.record['message']}"
            ),
            level="DEBUG",
        )
        # The package disables its logger on import, which exercise() may have just done.
        logger.enable("enzyme_kinetics")
        try:
            result = run()
            outcome = f"returned {type(result).__name__}"
        except Exception as error:  # noqa: BLE001 - the snapshot records failures too
            outcome = f"raised {type(error).__name__}: {error}".replace(str(work), "<work>")
        finally:
            logger.remove(sink)
        # Paths differ between the before and after runs, so replace them with <work>.
        kept = [
            r.replace(str(work), "<work>").replace(work.as_posix(), "<work>")
            for r in records
            if not any(w in r for w in _TIMING_WORDS)
        ]
        case_dir = out / tag
        case_dir.mkdir(parents=True, exist_ok=True)
        (case_dir / "outcome.txt").write_text(outcome + "\n")
        (case_dir / "log.txt").write_text("\n".join(kept) + "\n")
        files = _describe_files(work / tag) if (work / tag).exists() else []
        (case_dir / "files.txt").write_text("\n".join(files) + "\n")
    shutil.rmtree(work, ignore_errors=True)
    print(f"snapshot written to {out}")  # noqa: T201
    return 0


if __name__ == "__main__":
    sys.exit(main())
