"""The field checkpoints of a run directory, in either layout (issue #185).

ADAM writes each field save as one HDF5 file per rank, `<basename>-<step>-proc<rank>.h5`, or, with
`[IO] shared_file = .true.`, as one file for all the ranks, `<basename>-<step>.h5`, holding the same datasets with the
same names (`block_<b>-proc<rank>-<name>`). The regression harness (`run.sh`, `digest.py`, `regression_ab.py`) reads
both through this module; the other scripts under `src/tests` and `scripts` read the per-rank layout only.

A restart snapshot is not a checkpoint: `<restart_basename>-proc<rank>.h5` and `<restart_basename>.h5` carry no step,
so they never match (unless the restart basename itself ends in `-<digits>`).

Usage as a script, to list a directory's checkpoints:
    checkpoints.py DIR
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

# <basename>-<step>.h5 (shared) or <basename>-<step>-proc<rank>.h5 (per rank); the step is the zero-padded iteration
CHECKPOINT_RE = re.compile(r"^(?P<basename>.+)-(?P<step>\d+)(?:-proc(?P<rank>\d+))?\.h5$")


def parse(name: str) -> tuple[str, str, int | None] | None:
    """Return (basename, step, rank) of a checkpoint file name, rank None for a shared file; None if not a checkpoint."""
    m = CHECKPOINT_RE.match(name)
    if m is None:
        return None
    rank = m.group("rank")
    return m.group("basename"), m.group("step"), (int(rank) if rank is not None else None)


def is_checkpoint(name: str) -> bool:
    """Return whether a file name is a field checkpoint, of either layout."""
    return CHECKPOINT_RE.match(name) is not None


def checkpoints(directory: Path, basename: str | None = None) -> dict[tuple[str, str], list[Path]]:
    """Return the checkpoints of a directory by (basename, step): the per-rank files of a save sorted by rank, or the one
    shared file. A save written in both layouts (two runs into one directory) is an error."""
    found: dict[tuple[str, str], list[tuple[int, Path]]] = {}
    for path in sorted(Path(directory).iterdir()):
        parsed = parse(path.name)
        if parsed is None or (basename is not None and parsed[0] != basename):
            continue
        base, step, rank = parsed
        found.setdefault((base, step), []).append((-1 if rank is None else rank, path))
    out: dict[tuple[str, str], list[Path]] = {}
    for key, files in found.items():
        ranks = [r for r, _ in files]
        if -1 in ranks and len(ranks) > 1:
            raise ValueError(f"{key[0]}-{key[1]}: both a shared file and per-rank files in {directory}")
        out[key] = [p for _, p in sorted(files)]
    return out


def layout(files: list[Path]) -> str:
    """Return 'shared' or 'per-rank' for the files of one save."""
    return "shared" if len(files) == 1 and parse(files[0].name)[2] is None else "per-rank"


def main(argv: list[str]) -> int:
    """List the checkpoints of a directory, one save per line."""
    if len(argv) != 2:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 2
    for (base, step), files in sorted(checkpoints(Path(argv[1])).items()):
        print(f"{base} {step} {layout(files)} {len(files)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
