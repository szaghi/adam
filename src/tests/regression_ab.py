#!/usr/bin/env python3
"""Compare two runs of the same regression case bit for bit: the A/B check of a refactoring (SELAH M7, ADAM #132).

Why this script exists: the regression harnesses (run.sh) compare a run with its goldens within rtol = 1e-6, so they
cannot tell an identical result from one that moved at round-off. A refactoring that must not change the arithmetic
(ADAM's integrators replaced by SELAH's, #132) needs the stronger statement: the same case run by the old executable
(A) and by the new one (B) gives the same bits. This script compares the outputs of the two run directories:
- every history log `*.dat` both runs wrote (residuals, conservation, div(B), turbulence): byte for byte; on a
  difference, the first row that differs and the largest absolute and relative deviation of its numbers;
- every checkpoint both runs wrote: every dataset, bit for bit (NaN equal to NaN); on a difference, the dataset and the
  largest deviations. A checkpoint is `<basename>-<step>-proc<rank>.h5` (one file per rank) or `<basename>-<step>.h5`
  (one file for all the ranks, `[IO] shared_file`, issue #185; `src/tests/common/checkpoints.py`). Two runs of the same
  layout are compared file by file, the header `/xh5f` included; a per-rank run against a shared one is compared save by
  save: the datasets of all the per-rank files against those of the shared file, by name, and the block table of the
  headers (`/xh5f/blocks`, row by row by block name), not the rest of the header (the rank of the file differs by design).
A save only one run wrote is a difference. Exit 0 when everything is identical, 1 otherwise, 2 on a usage error.

With `--ngc N` a block dataset (rank 3, ghosts included) that differs only in its N ghost layers is not a difference:
it is reported as a note. Two runs of the same FNL executable store different values in some ghost cells of a null
axis (measured on develop 61fa3344, #132 A1: 3 of 56 FLUME cases, histories and interiors bitwise; q and q_gpu are
zeroed at allocation, so these cells are written, with run-dependent values: cause not identified); the interior and
the histories are what a run computes.

Usage:
    regression_ab.py RUN_A RUN_B [--ngc N]
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "common"))
from checkpoints import checkpoints, layout  # noqa: E402


def numbers(line: str) -> list[float]:
    """Return the numbers of a history row (an unparsable token is skipped)."""
    out = []
    for tok in line.split():
        try:
            out.append(float(tok))
        except ValueError:
            pass
    return out


def compare_log(a: Path, b: Path) -> bool:
    """Compare two history logs byte for byte; report the first differing row and the largest deviations."""
    ta, tb = a.read_bytes(), b.read_bytes()
    if ta == tb:
        return True
    la, lb = ta.decode(errors="replace").splitlines(), tb.decode(errors="replace").splitlines()
    first = None
    max_abs = max_rel = 0.0
    for n, (ra, rb) in enumerate(zip(la, lb)):
        if ra == rb:
            continue
        if first is None:
            first = n
        for x, y in zip(numbers(ra), numbers(rb)):
            d = abs(x - y)
            max_abs = max(max_abs, d)
            if d > 0.0:
                max_rel = max(max_rel, d / max(abs(x), abs(y)))
    rows = f"{len(la)} vs {len(lb)} rows" if len(la) != len(lb) else f"{len(la)} rows"
    where = f"first differing row {first} ({rows})" if first is not None else f"row counts differ ({rows})"
    print(f"DIFF {a.name}: {where}; largest deviation abs {max_abs:.3e}, rel {max_rel:.3e}")
    if first is not None:
        print(f"     A: {la[first][:160]}")
        print(f"     B: {lb[first][:160]}")
    return False


def compare_h5(a: Path, b: Path, ngc: int | None = None) -> tuple[bool, int]:
    """Compare every dataset of two checkpoints bit for bit; with ngc, a rank-3 dataset that differs in its ghost layers
    only is counted apart. Return (identical, datasets differing in the ghosts only)."""
    import h5py
    import numpy as np

    same = True
    ghost_only = 0
    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        names_a, names_b = [], []
        fa.visititems(lambda n, o: names_a.append(n) if isinstance(o, h5py.Dataset) else None)
        fb.visititems(lambda n, o: names_b.append(n) if isinstance(o, h5py.Dataset) else None)
        if ("xh5f" in fa) != ("xh5f" in fb):  # one of the two executables is older than the header of the files: the data alone
            names_a = [n for n in names_a if not n.startswith("xh5f/")]
            names_b = [n for n in names_b if not n.startswith("xh5f/")]
        if sorted(names_a) != sorted(names_b):
            print(f"DIFF {a.name}: the datasets differ ({len(names_a)} vs {len(names_b)})")
            return False, 0
        worst = (0.0, 0.0, "")
        ndiff = 0
        for name in sorted(names_a):
            xa, xb = fa[name][()], fb[name][()]
            if np.shape(xa) != np.shape(xb):
                print(f"DIFF {a.name}:{name}: shapes {np.shape(xa)} vs {np.shape(xb)}")
                same = False
                continue
            if np.asarray(xa).dtype.kind in "fc":
                eq = np.array_equal(xa, xb, equal_nan=True)
            else:
                eq = np.array_equal(xa, xb)
            if eq:
                continue
            if ngc and np.ndim(xa) == 3 and min(np.shape(xa)) > 2 * ngc:
                core = (slice(ngc, -ngc),) * 3
                if np.array_equal(np.asarray(xa)[core], np.asarray(xb)[core], equal_nan=True):
                    ghost_only += 1
                    continue
            ndiff += 1
            same = False
            if np.asarray(xa).dtype.kind in "fc":
                d = np.abs(np.asarray(xa, dtype=float) - np.asarray(xb, dtype=float))
                m = float(np.nanmax(d))
                scale = float(np.nanmax(np.abs(np.asarray(xa, dtype=float)))) or 1.0
                if m > worst[0]:
                    worst = (m, m / scale, name)
        if ndiff:
            print(f"DIFF {a.name}: {ndiff} of {len(names_a)} datasets differ; largest abs {worst[0]:.3e} "
                  f"(rel to the dataset max {worst[1]:.3e}) in {worst[2]}")
        if ghost_only:
            print(f"NOTE {a.name}: {ghost_only} datasets differ in their ghost cells only (--ngc {ngc})")
    return same, ghost_only


def datasets_of(files: list[Path]) -> dict[str, Path]:
    """Return the datasets of the files of one save, outside the header, by name: the file that holds each."""
    import h5py

    out: dict[str, Path] = {}
    for f in files:
        names: list[str] = []
        with h5py.File(f, "r") as h5:  # visititems stops at a callback that returns a value: append returns None
            h5.visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) and not n.startswith("xh5f/") else None)
        for n in names:
            if n in out:
                raise ValueError(f"{n} is in both {out[n].name} and {f.name}")
            out[n] = f
    return out


def block_table(files: list[Path]) -> dict[str, tuple] | None:
    """Return the header's block table of the files of one save, row by row by block name (None without a header)."""
    import h5py
    import numpy as np

    rows: dict[str, tuple] = {}
    for f in files:
        with h5py.File(f, "r") as h5:
            if "xh5f/blocks/name" not in h5:
                return None
            g = h5["xh5f/blocks"]
            keys = sorted(k for k in g if k != "name")
            for i, n in enumerate(g["name"][()]):
                name = (n.decode() if isinstance(n, bytes) else str(n)).strip()
                rows[name] = tuple(np.asarray(g[k][()][i]).tobytes() for k in keys)
    return rows


def compare_layouts(label: str, fa: list[Path], fb: list[Path], ngc: int | None = None) -> tuple[bool, int]:
    """Compare one save written per rank by one run and shared by the other: every dataset by name, bit for bit, and the
    block table of the headers. Return (identical, datasets differing in the ghosts only)."""
    import h5py
    import numpy as np

    da, db = datasets_of(fa), datasets_of(fb)
    if sorted(da) != sorted(db):
        print(f"DIFF {label}: the datasets differ ({len(da)} vs {len(db)}; {len(set(da) ^ set(db))} on one side only)")
        return False, 0
    same, ghost_only, ndiff = True, 0, 0
    worst = (0.0, 0.0, "")
    for name in sorted(da):
        with h5py.File(da[name], "r") as ha, h5py.File(db[name], "r") as hb:
            xa, xb = ha[name][()], hb[name][()]
        if np.shape(xa) != np.shape(xb):
            print(f"DIFF {label}:{name}: shapes {np.shape(xa)} vs {np.shape(xb)}")
            same = False
            continue
        if np.array_equal(xa, xb, equal_nan=np.asarray(xa).dtype.kind in "fc"):
            continue
        if ngc and np.ndim(xa) == 3 and min(np.shape(xa)) > 2 * ngc:
            core = (slice(ngc, -ngc),) * 3
            if np.array_equal(np.asarray(xa)[core], np.asarray(xb)[core], equal_nan=True):
                ghost_only += 1
                continue
        ndiff += 1
        same = False
        if np.asarray(xa).dtype.kind in "fc":
            m = float(np.nanmax(np.abs(np.asarray(xa, dtype=float) - np.asarray(xb, dtype=float))))
            if m > worst[0]:
                worst = (m, m / (float(np.nanmax(np.abs(np.asarray(xa, dtype=float)))) or 1.0), name)
    if ndiff:
        print(f"DIFF {label}: {ndiff} of {len(da)} datasets differ; largest abs {worst[0]:.3e} "
              f"(rel to the dataset max {worst[1]:.3e}) in {worst[2]}")
    ta, tb = block_table(fa), block_table(fb)
    if (ta is None) != (tb is None) or (ta is not None and ta != tb):
        print(f"DIFF {label}: the header's block tables differ")
        same = False
    if ghost_only:
        print(f"NOTE {label}: {ghost_only} datasets differ in their ghost cells only (--ngc {ngc})")
    return same, ghost_only


def main(argv: list[str]) -> int:
    """Compare the two run directories; print a one-line verdict."""
    ngc = None
    if len(argv) == 5 and argv[3] == "--ngc":
        ngc = int(argv[4])
        argv = argv[:3]
    if len(argv) != 3:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 2
    ra, rb = Path(argv[1]), Path(argv[2])
    if not (ra.is_dir() and rb.is_dir()):
        print(f"regression_ab: {ra} and {rb} must be run directories", file=sys.stderr)
        return 2
    logs_a = {p.name for p in ra.iterdir() if p.suffix == ".dat"}
    logs_b = {p.name for p in rb.iterdir() if p.suffix == ".dat"}
    saves_a, saves_b = checkpoints(ra), checkpoints(rb)
    ok = True
    for name in sorted(logs_a ^ logs_b):
        print(f"DIFF {name}: written by {'A' if name in logs_a else 'B'} only")
        ok = False
    for base, step in sorted(set(saves_a) ^ set(saves_b)):
        print(f"DIFF {base}-{step}: saved by {'A' if (base, step) in saves_a else 'B'} only")
        ok = False
    logs = sorted(logs_a & logs_b)
    saves = sorted(set(saves_a) & set(saves_b))
    if not logs and not saves:
        print("regression_ab: no history log and no checkpoint to compare")
        return 1
    ghosts = 0
    for name in logs:
        ok = compare_log(ra / name, rb / name) and ok
    nfiles = 0
    mixed = 0
    for key in saves:
        fa, fb = saves_a[key], saves_b[key]
        if [p.name for p in fa] == [p.name for p in fb]:
            for a, b in zip(fa, fb):
                same, g = compare_h5(a, b, ngc)
                ghosts += g
                nfiles += 1
                ok = ok and same
        else:
            same, g = compare_layouts(f"{key[0]}-{key[1]} ({layout(fa)} vs {layout(fb)})", fa, fb, ngc)
            ghosts += g
            mixed += 1
            ok = ok and same
    note = f" (ghost cells differ in {ghosts} datasets)" if ghosts else ""
    across = f", {mixed} saves across the two layouts" if mixed else ""
    print(f"{'BITWISE' if ok else 'DIFFERENT'}: {len(logs)} history logs, {nfiles} checkpoints compared{across}{note}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
