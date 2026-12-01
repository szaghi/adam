#!/usr/bin/env python3
"""Measures of the two PML legs of issue #134 step 2.4 (D8): pml-exact-decay and pml-amr-pulse.

Why: the regression digests (run.sh) pin each case to its golden, which proves nothing about the physics. These two
measures do:

* `reflection WORK`: the energy the absorbing layer sent back. The run starts the pml-restart Gaussian pulse toward
  +x; at its last checkpoint (time_max: the pulse reflected by the PEC wall behind the layer is back in the interior)
  the electromagnetic energy in x < XW = 0.06 m (the interior, away from the layer at 0.08 m) over the energy of the
  first checkpoint (t = 0) is E_r/E_0; (E_r/E_0)^(1/2) is the reflected amplitude of a scaled copy. Prints both.
* `compare WORK_A WORK_B [--rtol R]`: the last checkpoints of two runs of one input (CPU and FNL), field by field over
  every block: max |a - b| over the scale of the field, the largest |component| of its vector for D, B and J (a
  component the solution keeps at round-off, Bx of a plane wave along x, is measured against the vector, not against
  its own noise) and its own max |a| for every other field; exit 1 when one exceeds R.

The energy is sum (|D|^2 / eps0 + |B|^2 / mu0) / 2 dV over the interior cells (ghosts cut), dV per block.

Usage:
    pml_legs.py reflection <work> [--json out.json]
    pml_legs.py compare <work_a> <work_b> [--rtol 1e-12]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import h5py
import numpy as np

C0 = 299792458.0
MU0 = 1.25663706212e-6
EPS0 = 1.0 / (MU0 * C0**2)
NGC = 3
XW = 0.06


def checkpoints(work: Path) -> dict[int, list[Path]]:
    """{step: [files of every rank]} of the field checkpoints of a run directory (restart files apart)."""
    out: dict[int, list[Path]] = {}
    for p in work.glob("*-proc*.h5"):
        parts = p.name.split("-")
        if "restart" in p.name or len(parts) < 3 or not parts[-2].isdigit():
            continue
        out.setdefault(int(parts[-2]), []).append(p)
    if not out:
        sys.exit(f"pml_legs: no checkpoint in {work}")
    return out


def blocks(files: list[Path]):
    """Yield (block name, h5 file handle) over the files of one step."""
    for path in files:
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                yield blk, h5


def energy(files: list[Path], x_max: float | None = None) -> float:
    """Electromagnetic energy of one step, in x < x_max if given."""
    cut = (slice(NGC, -NGC),) * 3
    total = 0.0
    for blk, h5 in blocks(files):
        origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
        dens = sum(h5[f"{blk}-{v}"][()][cut] ** 2 for v in ("Dx", "Dy", "Dz")) / EPS0 + sum(
            h5[f"{blk}-{v}"][()][cut] ** 2 for v in ("Bx", "By", "Bz")
        ) / MU0
        if x_max is not None:
            ni = dens.shape[2]
            x = origin[0] + (np.arange(ni) + NGC + 0.5) * dxyz[0]
            dens = dens[:, :, x < x_max]
        total += 0.5 * float(dens.sum()) * float(np.prod(dxyz))
    return total


def reflection(work: Path) -> dict:
    steps = checkpoints(work)
    first, last = min(steps), max(steps)
    if first != 0:
        sys.exit(f"pml_legs: {work} has no checkpoint at step 0 (first {first})")
    e0, er = energy(steps[first]), energy(steps[last], x_max=XW)
    return {"step_end": last, "E0": e0, "Er": er, "Er_over_E0": er / e0, "amplitude": (er / e0) ** 0.5}


def fields(files: list[Path]) -> dict[str, dict[str, np.ndarray]]:
    """{field: {block: array}} of one step, the cell fields only (origin and spacing apart)."""
    out: dict[str, dict[str, np.ndarray]] = {}
    for blk, h5 in blocks(files):
        for key in h5:
            if not key.startswith(blk + "-"):
                continue
            name = key[len(blk) + 1 :]
            if name in ("origin", "dxdydz") or h5[key].ndim != 3:
                continue
            out.setdefault(name, {})[blk] = h5[key][()][(slice(NGC, -NGC),) * 3]
    return out


def compare(a: Path, b: Path, rtol: float) -> int:
    sa, sb = checkpoints(a), checkpoints(b)
    if max(sa) != max(sb):
        print(f"compare: last steps differ, {max(sa)} and {max(sb)}")
        return 1
    fa, fb = fields(sa[max(sa)]), fields(sb[max(sb)])
    if set(fa) != set(fb):
        print(f"compare: different fields: {sorted(set(fa) ^ set(fb))}")
        return 1
    worst, bad = 0.0, []
    groups = {v: [v[0] + c for c in "xyz"] for v in fa if len(v) == 2 and v[0] in "DBJ" and v[1] in "xyz"}
    for name in sorted(fa):
        if set(fa[name]) != set(fb[name]):
            print(f"compare: {name}: different blocks")
            return 1
        members = [m for m in groups.get(name, [name]) if m in fa]
        scale = max(float(np.abs(v).max()) for m in members for v in fa[m].values())
        diff = max(float(np.abs(fa[name][k] - fb[name][k]).max()) for k in fa[name])
        rel = diff / scale if scale > 0.0 else diff
        print(f"compare {name:8s} scale {scale:.6e}  max|a-b| {diff:.3e}  relative {rel:.3e}")
        worst = max(worst, rel)
        if rel > rtol:
            bad.append(name)
    print(f"compare: step {max(sa)}, {len(fa)} fields, worst relative difference {worst:.3e} "
          f"(rtol {rtol:g}): {'PASS' if not bad else 'FAIL ' + ' '.join(bad)}")
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("reflection")
    r.add_argument("work", type=Path)
    r.add_argument("--json", type=Path)
    c = sub.add_parser("compare")
    c.add_argument("a", type=Path)
    c.add_argument("b", type=Path)
    c.add_argument("--rtol", type=float, default=1e-12)
    args = ap.parse_args()
    if args.cmd == "compare":
        return compare(args.a, args.b, args.rtol)
    res = reflection(args.work)
    print(f"reflection {args.work}: step {res['step_end']}, E_r/E_0 {res['Er_over_E0']:.6e}, "
          f"(E_r/E_0)^(1/2) {res['amplitude']:.6e}")
    if args.json:
        args.json.write_text(json.dumps(res, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
