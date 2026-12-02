#!/usr/bin/env python3
"""Symmetry of a 3-D MHD checkpoint under the inversion about the centre of the box (issue #166, G3).

Every interior cell is paired with its image (x -> x_min + x_max - x, the extremes over the cell centres, all three axes):
r, rE and the field are even, the momentum and psi odd. The defect of a variable is max |q - parity q_image| over the largest
magnitude of its vector group; the script prints each and fails when the largest exceeds --tol (default 0: bit for bit).

Usage: mirror3d_oracle.py <work> [--tol T] [--ngc N]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

PARITY = {"r": 1.0, "ru": -1.0, "rv": -1.0, "rw": -1.0, "rE": 1.0, "bx": 1.0, "by": 1.0, "bz": 1.0, "psi": -1.0}
GROUP = {"r": ("r",), "rE": ("rE",), "ru": ("ru", "rv", "rw"), "rv": ("ru", "rv", "rw"), "rw": ("ru", "rv", "rw"),
         "bx": ("bx", "by", "bz"), "by": ("bx", "by", "bz"), "bz": ("bx", "by", "bz"), "psi": ("bx", "by", "bz")}


def load(work: Path, ngc: int) -> tuple[int, dict[str, np.ndarray]]:
    """Assemble the last checkpoint on the uniform grid."""
    import h5py

    files = [p for p in work.glob("*-proc*.h5") if "restart" not in p.name]
    last = max(int(p.name.split("-")[-2]) for p in files)
    blocks = []
    for path in (p for p in files if int(p.name.split("-")[-2]) == last):
        with h5py.File(path, "r") as h5:
            for b in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                d = h5[f"{b}-dxdydz"][()][::-1]
                o = h5[f"{b}-origin"][()][::-1] + ngc * d
                blocks.append((o, d, {v: h5[f"{b}-{v}"][()][(slice(ngc, -ngc),) * 3] for v in PARITY if f"{b}-{v}" in h5}))
    d = blocks[0][1]
    lo = np.min([b[0] for b in blocks], axis=0)
    hi = np.max([b[0] + d * np.array(b[2]["r"].shape[::-1]) for b in blocks], axis=0)
    n = np.rint((hi - lo) / d).astype(int)
    out = {v: np.full((n[2], n[1], n[0]), np.nan) for v in blocks[0][2]}
    for o, _, q in blocks:
        i = np.rint((o - lo) / d).astype(int)
        s = q["r"].shape
        for v in out:
            out[v][i[2]:i[2] + s[0], i[1]:i[1] + s[1], i[0]:i[0] + s[2]] = q[v]
    if any(np.isnan(v).any() for v in out.values()):
        sys.exit("mirror3d_oracle: the blocks do not cover the grid")
    return last, out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path)
    ap.add_argument("--tol", type=float, default=0.0)
    ap.add_argument("--ngc", type=int, default=3)
    args = ap.parse_args()
    step, q = load(args.work, args.ngc)
    worst = 0.0
    for v, f in q.items():
        scale = max(float(np.abs(q[g]).max()) for g in GROUP[v] if g in q)
        dev = float(np.abs(f - PARITY[v] * f[::-1, ::-1, ::-1]).max()) / scale
        zero = float(np.abs(f).max()) == 0.0
        print(f"   symmetry {v:3s}: {dev:.3e} (max {np.abs(f).max():.3e}{', vanishes' if zero else ''})")
        worst = max(worst, dev)
    live = all(float(np.abs(q[v]).max()) > 0.0 for v in ("ru", "rv", "rw", "bx", "by", "bz"))
    ok = worst <= args.tol and live
    print(f"inversion symmetry at step {step}, worst relative defect {worst:.3e}  {'PASS' if ok else 'FAIL'} (max {args.tol:.1e}"
          f"{'' if live else ', a component vanishes'})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
