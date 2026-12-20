#!/usr/bin/env python3
"""FLUME verification IV-11a (#178 6.1): conduction between two isothermal no-slip immersed walls.

Why this oracle exists: between two concentric isothermal cylinders (inner r_i at T_i, outer r_o at T_o) a gas at rest
conducts heat to the exact steady state T(r) = T_i + (T_o - T_i) ln(r / r_i) / ln(r_o / r_i), u = 0, p uniform
(steady, no flow: the momentum equations reduce to grad p = 0 and the energy equation to the Laplacian of T). It needs
no source term and no moving wall, and it tests what the sharp closure's isothermal wall adds to the slip wall: the
temperature's Dirichlet condition at a curved wall, the energy equation's second normal derivative through the wall's
curvature (the tangential second derivatives along the straight tangent lines), and the no-slip velocity (the fluid
must stay at rest). Every case starts from uniform rest at the mean temperature and runs several diffusion times.

For each work directory (one level each), on the last checkpoint: the L1 and largest relative errors of T over the
fluid cells (r_i < r < r_o, cell centres) against the exact profile, and the largest speed over the fluid cells
relative to the sound speed; with several directories, the observed orders of the L1 error. `--order-min P` makes the
finest-pair order a gate, `--speed-max S` the largest relative speed of the finest level.

Usage: conduction_oracle.py <work-dir>... [--ti T] [--to T] [--ri R] [--ro R] [--gamma G] [--order-min P]
       [--speed-max S]
"""

from __future__ import annotations

import argparse
import configparser
import math
import sys
from pathlib import Path

import h5py
import numpy as np

VARIABLES = ("r", "ru", "rv", "rw", "rE")


def last_blocks(work: Path) -> list[tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """[(x centres, y centres, q[v, x, y] interior)] of the last checkpoint of one run (z null)."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(next(work.glob("*.ini")))
    ngc = int(ini["grid"]["ngc"])
    files = sorted(p for p in work.glob("*-proc*.h5") if "restart" not in p.name)
    last = max(int(p.name.split("-")[-2]) for p in files)
    out = []
    for path in (p for p in files if int(p.name.split("-")[-2]) == last):
        with h5py.File(path, "r") as h5:
            for blk in {k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}:
                dx = h5[f"{blk}-dxdydz"][()][::-1]
                lo = h5[f"{blk}-origin"][()][::-1] + ngc * dx
                q = np.stack([h5[f"{blk}-{v}"][()].transpose(2, 1, 0) for v in VARIABLES])
                q = q[:, ngc:-ngc, ngc:-ngc, 0]
                xc = lo[0] + (np.arange(q.shape[1]) + 0.5) * dx[0]
                yc = lo[1] + (np.arange(q.shape[2]) + 0.5) * dx[1]
                out.append((xc, yc, q))
    return out


def errors(work: Path, a: argparse.Namespace) -> tuple[float, float, float, int]:
    """L1 and largest relative T errors over the fluid cells, largest speed / sound speed, fluid cells."""
    l1, linf, smax, n = 0.0, 0.0, 0.0, 0
    for xc, yc, q in last_blocks(work):
        x, y = np.meshgrid(xc, yc, indexing="ij")
        r = np.hypot(x, y)
        fluid = (r > a.ri) & (r < a.ro)
        if not fluid.any():
            continue
        rho = q[0][fluid]
        vel = q[1:4, fluid] / rho
        p = (a.gamma - 1.0) * (q[4][fluid] - 0.5 * rho * (vel**2).sum(axis=0))
        t = p / rho  # R = 1
        t_ex = a.ti + (a.to - a.ti) * np.log(r[fluid] / a.ri) / math.log(a.ro / a.ri)
        e = np.abs(t - t_ex) / t_ex
        l1 += e.sum()
        linf = max(linf, e.max())
        smax = max(smax, (np.sqrt((vel**2).sum(axis=0)) / np.sqrt(a.gamma * t)).max())
        n += int(fluid.sum())
    return l1 / n, linf, smax, n


def main() -> int:
    """Print the errors per level and their orders; gate on the finest pair's order and speed."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("works", nargs="+", type=Path)
    ap.add_argument("--ti", type=float, default=1.2)
    ap.add_argument("--to", type=float, default=1.0)
    ap.add_argument("--ri", type=float, default=1.0)
    ap.add_argument("--ro", type=float, default=1.384)
    ap.add_argument("--gamma", type=float, default=1.4)
    ap.add_argument("--order-min", type=float, default=None)
    ap.add_argument("--speed-max", type=float, default=None)
    a = ap.parse_args()
    rows = []
    for w in a.works:
        l1, linf, smax, n = errors(w, a)
        rows.append((n, l1, linf, smax))
    rows.sort()
    status = 0
    order = None
    for k, (n, l1, linf, smax) in enumerate(rows):
        line = f"   fluid cells {n:7d}: L1(T) {l1:.4e}  Linf(T) {linf:.4e}  max |u|/c {smax:.3e}"
        if k > 0:
            order = math.log(rows[k - 1][1] / l1) / math.log(math.sqrt(n / rows[k - 1][0]))
            line += f"  order {order:+.2f}"
        print(line)
    if a.order_min is not None and order is not None:
        ok = order >= a.order_min
        print(f"   finest-pair L1(T) order {order:+.2f} >= {a.order_min}: {'PASS' if ok else 'FAIL'}")
        status |= 0 if ok else 1
    if a.speed_max is not None:
        ok = rows[-1][3] <= a.speed_max
        print(f"   finest max |u|/c {rows[-1][3]:.3e} <= {a.speed_max}: {'PASS' if ok else 'FAIL'}")
        status |= 0 if ok else 1
    return status


if __name__ == "__main__":
    sys.exit(main())
