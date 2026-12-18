#!/usr/bin/env python3
"""Diagnostics of an IV-7a run, one row per checkpoint (issue #178 3.3, the stand-off investigation).

For each checkpoint of a `check.sh --legs iv7a --keep` work directory (or any cylinder run of slip_cases.py): the time
(from the conservation history), the stand-off (slip_cases.standoff), the mass of the fluid cells, the mass fluxes
through the box faces (cell values of the boundary cells), the total-enthalpy error (H / H_inf - 1) of the wall cells
(within 1.5 h of the wall) in four sectors of the angle phi from the stagnation point (0-45, 45-90, 90-135, 135-180
degrees: mean and largest magnitude), the entropy of the stagnation-point cells against the normal-shock value
(s / s_2 - 1), and the mean total-enthalpy error of the front shock layer (x < -0.5, r < 1.45, beyond 1.5 h from the
wall). Steady Euler keeps H = H_inf everywhere, so these errors measure what the wall and the scheme add or remove.

At the end, the wall mass source from the global budget over the second half of the checkpoints:
    S = dM_fluid/dt - (F_in - F_out),
F_in - F_out integrated in time by the trapezoidal rule over the checkpoints (dense checkpoints: `it_save` a few
hundred steps), as a percentage of the stream through the cylinder's frontal width 2R.

Usage:
    cylinder_budget.py <work-dir> [--every K] [--series FILE]

`--series FILE` writes instead one row per checkpoint (it, t, stand-off, the largest speed in the fluid, the fluid
mass, the box's net inflow F_in - F_out): the time series the figures of #178 3.9 draw, small enough to copy where
the checkpoints are not.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import h5py
import numpy as np

GAMMA = 1.4
NGC = 3
RHO, U, P = 1.4, 3.0, 1.0
H_INF = (P / (GAMMA - 1) + 0.5 * RHO * U * U + P) / RHO
M2 = U * U * RHO / (GAMMA * P)
P2 = P * (1 + 2 * GAMMA / (GAMMA + 1) * (M2 - 1))
R2 = RHO * (GAMMA + 1) * M2 / ((GAMMA - 1) * M2 + 2)
S2 = P2 / R2**GAMMA  # entropy function p / rho^gamma behind a normal shock


def read_blocks(work: Path, base: str, it: int) -> list[tuple[np.ndarray, ...]]:
    """Return (origin, spacing, rho, rho u, rho v, E) of every block of checkpoint `it`, ghost cells stripped."""
    out = []
    for path in sorted(work.glob(f"{base}-{it:09d}-proc*.h5")):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                o, d = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                f = [h5[f"{blk}-{n}"][()].transpose(2, 1, 0)[NGC:-NGC, NGC:-NGC, NGC:-NGC][:, :, 0]
                     for n in ("r", "ru", "rv", "rE")]
                out.append((o, d, *f))
    return out


def checkpoint_row(blocks: list[tuple[np.ndarray, ...]]) -> dict[str, float | list[float]]:
    """Return the diagnostics of one checkpoint."""
    lo = np.min([b[0][:2] + NGC * b[1][:2] for b in blocks], axis=0)
    hi = np.max([b[0][:2] + NGC * b[1][:2] + np.array(b[2].shape) * b[1][:2] for b in blocks], axis=0)
    mass = f_in = f_out = 0.0
    wall: list[list[float]] = [[], [], [], []]
    stag: list[float] = []
    layer: list[float] = []
    xs: list[float] = []
    rs: list[float] = []
    for o, d, r, mx, my, e in blocks:
        h = d[0]
        xc = o[0] + (np.arange(r.shape[0]) + NGC + 0.5) * d[0]
        yc = o[1] + (np.arange(r.shape[1]) + NGC + 0.5) * d[1]
        x, y = np.meshgrid(xc, yc, indexing="ij")
        rad = np.hypot(x, y)
        fluid = rad > 1.0
        p = (GAMMA - 1) * (e - 0.5 * (mx * mx + my * my) / r)
        dh = (e + p) / r / H_INF - 1
        mass += float(r[fluid].sum()) * d[0] * d[1]
        if abs(xc[0] - 0.5 * h - lo[0]) < 1e-9:
            f_in += float(mx[0, :].sum()) * d[1]
        if abs(xc[-1] + 0.5 * h - hi[0]) < 1e-9:
            f_out += float(mx[-1, :].sum()) * d[1]
        if abs(yc[-1] + 0.5 * h - hi[1]) < 1e-9:
            f_out += float(my[:, -1].sum()) * d[0]
        if abs(yc[0] - 0.5 * h - lo[1]) < 1e-9:
            f_out -= float(my[:, 0].sum()) * d[0]
        near = fluid & (rad - 1.0 < 1.5 * h)
        phi = np.degrees(np.arccos(np.clip(-x / np.maximum(rad, 1e-12), -1.0, 1.0)))
        for k in range(4):
            wall[k].extend(dh[near & (phi >= 45 * k) & (phi < 45 * (k + 1))].tolist())
        sel = near & (x < -1.0) & (np.abs(y) < 0.5 * h + 1e-12)
        stag.extend((p[sel] / r[sel] ** GAMMA / S2 - 1).tolist())
        layer.extend(dh[fluid & (x < -0.5) & (rad < 1.45) & (rad - 1.0 >= 1.5 * h)].tolist())
        jj = np.where(np.abs(yc - 0.5 * d[1]) < 1e-9)[0]
        if jj.size:
            xs.extend(xc[xc < -1.0].tolist())
            rs.extend(r[xc < -1.0, jj[0]].tolist())
    order = np.argsort(xs)
    x_, r_ = np.array(xs)[order], np.array(rs)[order]
    level = 0.5 * (RHO + R2)
    k = int(np.where(r_ > level)[0][0])
    standoff = -1.0 - (x_[k - 1] + (level - r_[k - 1]) * (x_[k] - x_[k - 1]) / (r_[k] - r_[k - 1]))
    return {"standoff": standoff, "mass": mass, "f_in": f_in, "f_out": f_out,
            "wall": [v for w in wall for v in (float(np.mean(w)), float(np.max(np.abs(w))))],
            "stag": float(np.mean(stag)) if stag else math.nan, "layer": float(np.mean(layer))}


def main() -> int:
    """Print the rows and the budget; return the exit status."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("work", type=Path, help="the run's work directory")
    ap.add_argument("--every", type=int, default=1, help="every K-th checkpoint (default 1)")
    ap.add_argument("--series", type=Path, default=None, help="write the per-checkpoint series to this file and stop")
    a = ap.parse_args()
    base = next(a.work.glob("cylinder-*.ini")).stem
    hist = np.loadtxt(next(a.work.glob("*conservation_history.dat")), skiprows=1, usecols=(0, 1))
    steps = sorted({int(f.name.split("-")[-2]) for f in a.work.glob(f"{base}-*-proc000000.h5")})
    steps = [s for s in steps if s > 0][:: a.every]
    print("# it t stand-off M_fluid F_in F_out | wall dH/H mean,max: phi 0-45 45-90 90-135 135-180 | "
          "stagnation s/s2-1 | front layer dH/H")
    if a.series is not None:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import slip_cases  # noqa: PLC0415

        with a.series.open("w") as fh:
            fh.write("# it t stand-off max-speed M_fluid F_in-F_out\n")
            for it in steps:
                t = float(np.interp(it, hist[:, 0], hist[:, 1]))
                c = checkpoint_row(read_blocks(a.work, base, it))
                speed = slip_cases.cylinder_line(a.work, it)[4]["max_speed"]
                fh.write(f"{it} {t:.9e} {c['standoff']:.9e} {speed:.9e} {c['mass']:.12e} {c['f_in'] - c['f_out']:.12e}\n")
        return 0
    rows = []
    for it in steps:
        t = float(np.interp(it, hist[:, 0], hist[:, 1]))
        c = checkpoint_row(read_blocks(a.work, base, it))
        rows.append((t, c["mass"], c["f_in"], c["f_out"]))
        w = c["wall"]
        print(f"{it:7d} {t:7.3f} {c['standoff']:.4f} {c['mass']:.4f} {c['f_in']:.4f} {c['f_out']:.4f} | "
              + " ".join(f"{w[2 * k]:+.2e},{w[2 * k + 1]:.2e}" for k in range(4))
              + f" | {c['stag']:+.3e} | {c['layer']:+.3e}", flush=True)
    if len(rows) > 4:
        b = np.array(rows[len(rows) // 2 :])
        span = b[-1, 0] - b[0, 0]
        dmdt = (b[-1, 1] - b[0, 1]) / span
        net = np.trapezoid(b[:, 2] - b[:, 3], b[:, 0]) / span
        src = dmdt - net
        print(f"# budget over t {b[0, 0]:.2f}..{b[-1, 0]:.2f}: dM/dt {dmdt:+.4e}, mean F_in - F_out {net:+.4e}, "
              f"wall source {src:+.4e} = {100 * src / (RHO * U * 2):+.3f} % of the stream through 2R")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
