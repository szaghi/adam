#!/usr/bin/env python3
"""Compare SETH's stencil sensors with the Ducros sensor on a FLUME run (issue #165).

The run has ``[numerics] hybrid_sensor_diagnostics = .true.``: each checkpoint holds, per cell, ``s_lcr, s_tau, s_teno,
s_ren`` (the smoothness of SETH's sensors on density and pressure, 1 smooth, below 1 flagged at the papers' thresholds) and
``ducros`` (the sensor the hybrid scheme switches on, density-jump override included) and ``ducros0`` (the ratio alone).
A cell is flagged by a stencil sensor when ``s < t`` (``t`` = 1, the published test, 0.5 and 0.1) and by Ducros when it is at
least 0.05, 0.1, 0.2 (the hybrid's default) or 0.5. Cells within ``--skin`` (default 3) of the block-independent domain
boundary along a non-periodic axis are left out and counted apart.

Modes:
    sensor_compare.py <work> [--it N ...]            fractions, overlaps with Ducros, disagreements by vorticity and dilatation
    sensor_compare.py <work> --bands RE_TAU          the same per wall-normal band of a channel |y| <= 1 (y+ < 30, 30-100, core)
    sensor_compare.py <work> --shock [--bl X0 X1 D]  the fraction of the shock's cells each sensor flags (shock: compression, h |grad p| / p >=
                                                     SHOCK_GRAD, and its neighbours within 3 cells), and of the boundary layer x0 < x < x1, y < d
    sensor_compare.py --unit FILE                    the dump of test_flume_sensor: the flag counts must be the ones it printed
    sensor_compare.py --table OUT.md NAME=JSON ...   the table of the collected results
    sensor_compare.py --figure DOCS_DIR RUN64 RUN128  the flagged fractions of two Taylor-Green runs against time (their JSONs and
                                                     residual histories), light and dark
Writes <work>/sensors[-bands|-shock]-<it>.json; exit status 1 on a failed check (--unit) or a missing field.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

STENCIL = ("s_lcr", "s_tau", "s_teno", "s_ren")
DUCROS = ("ducros", "ducros0")
T_STENCIL = (1.0, 0.5, 0.1)  # flagged when s < t
T_DUCROS = (0.05, 0.1, 0.2, 0.5)  # flagged when psi >= t
THR = 0.2  # the hybrid's default threshold, the reference of the overlaps
SHOCK_GRAD = 0.1  # a shock cell: theta < 0 and h |grad p| / p at least this
NGC = 3


def flags(field: np.ndarray, name: str, t: float) -> np.ndarray:
    """Return the flagged cells of one sensor field at threshold t."""
    return field >= t if name in DUCROS else field < t


def ini_value(work: Path, key: str) -> str:
    """Return the value of a key of the run's input."""
    m = re.search(rf"^\s*{key}\s*=\s*(\S+)", (work / "input.ini").read_text(), flags=re.M)
    if not m:
        sys.exit(f"sensor_compare: no {key} in {work}/input.ini")
    return m.group(1)


def checkpoints(work: Path) -> dict[int, list[Path]]:
    """Return {step: files of every rank}."""
    out: dict[int, list[Path]] = {}
    for p in sorted(work.glob("*-proc*.h5")):
        if "restart" not in p.name:
            out.setdefault(int(p.name.split("-")[-2]), []).append(p)
    if not out:
        sys.exit(f"sensor_compare: no checkpoint in {work}")
    return out


def load(files: list[Path], names: tuple[str, ...]) -> tuple[dict[str, np.ndarray], np.ndarray, np.ndarray]:
    """Assemble the fields of one step on the uniform grid: {name: (nz, ny, nx)}, the origin and the spacing (x, y, z)."""
    import h5py

    blocks = []
    for path in files:
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                d = h5[f"{blk}-dxdydz"][()][::-1]
                missing = [n for n in names if f"{blk}-{n}" not in h5]
                if missing:
                    sys.exit(f"sensor_compare: {path.name} has no {missing} (run with hybrid_sensor_diagnostics = .true.)")
                g = [min(NGC, (s - 1) // 2) for s in h5[f"{blk}-{names[0]}"].shape]  # a null axis keeps its ghosts too
                cut = tuple(slice(a, s - a) for a, s in zip(g, h5[f"{blk}-{names[0]}"].shape, strict=True))
                blocks.append((h5[f"{blk}-origin"][()][::-1] + np.array(g[::-1]) * d, d, {n: h5[f"{blk}-{n}"][()][cut] for n in names}))
    d = blocks[0][1]
    if any(not np.allclose(b[1], d) for b in blocks):
        sys.exit("sensor_compare: a refined grid (one spacing only)")
    lo = np.min([b[0] for b in blocks], axis=0)
    hi = np.max([b[0] + d * np.array(b[2][names[0]].shape[::-1]) for b in blocks], axis=0)
    n = np.rint((hi - lo) / d).astype(int)
    out = {k: np.full((n[2], n[1], n[0]), np.nan) for k in names}
    for o, _, q in blocks:
        i = np.rint((o - lo) / d).astype(int)
        s = q[names[0]].shape
        for k in names:
            out[k][i[2]:i[2] + s[0], i[1]:i[1] + s[1], i[0]:i[0] + s[2]] = q[k]
    if any(np.isnan(v).any() for v in out.values()):
        sys.exit("sensor_compare: the blocks do not cover the grid")
    return out, lo, d


def gradients(q: dict[str, np.ndarray], d: np.ndarray, periodic: tuple[bool, bool, bool]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return |omega|, the dilatation and h |grad p| / p (2nd-order central differences), gamma = 1.4."""
    r = q["r"]
    vel = [q[k] / r for k in ("ru", "rv", "rw")]
    p = 0.4 * (q["rE"] - 0.5 * r * (vel[0] ** 2 + vel[1] ** 2 + vel[2] ** 2))

    def diff(f: np.ndarray, axis: int) -> np.ndarray:  # axis 0 = x
        a = 2 - axis
        if f.shape[a] == 1:
            return np.zeros_like(f)
        if periodic[axis]:
            return (np.roll(f, -1, a) - np.roll(f, 1, a)) / (2.0 * d[axis])
        return np.gradient(f, d[axis], axis=a)

    g = [[diff(v, b) for b in range(3)] for v in vel]
    omega = np.sqrt((g[2][1] - g[1][2]) ** 2 + (g[0][2] - g[2][0]) ** 2 + (g[1][0] - g[0][1]) ** 2)
    theta = g[0][0] + g[1][1] + g[2][2]
    gp = np.sqrt(sum((diff(p, b) * d[b]) ** 2 for b in range(3))) / p
    return omega, theta, gp


def summary(q: dict[str, np.ndarray], mask: np.ndarray, omega: np.ndarray, theta: np.ndarray) -> dict:
    """Return the fractions, the overlaps with Ducros and the disagreement statistics of the cells of a mask."""
    n = int(mask.sum())
    res: dict = {"cells": n, "fraction": {}, "overlap": {}, "disagree": {}}
    for k in STENCIL + DUCROS:
        res["fraction"][k] = {f"{t:g}": float(flags(q[k], k, t)[mask].mean()) for t in (T_DUCROS if k in DUCROS else T_STENCIL)}
    ducros = flags(q["ducros"], "ducros", THR)[mask]
    om, th = omega[mask], theta[mask]
    w = np.quantile(om, [0.5, 0.9])
    rms = float(np.sqrt(np.mean(th**2)))
    for k in STENCIL:
        f = flags(q[k], k, 1.0)[mask]
        res["overlap"][k] = {"both": float((f & ducros).mean()), "only_ducros": float((ducros & ~f).mean()),
                             "only_stencil": float((f & ~ducros).mean())}
        dis = {}
        for name, sel in (("only_ducros", ducros & ~f), ("only_stencil", f & ~ducros)):
            m = max(int(sel.sum()), 1)
            dis[name] = {"cells": int(sel.sum()),
                         "vorticity_below_median": float((sel & (om < w[0])).sum() / m),
                         "vorticity_top_tenth": float((sel & (om >= w[1])).sum() / m),
                         "compression": float((sel & (th < -rms)).sum() / m),
                         "expansion": float((sel & (th > rms)).sum() / m)}
        res["disagree"][k] = dis
    return res


def dilate(mask: np.ndarray, n: int, periodic: tuple[bool, bool, bool]) -> np.ndarray:
    """Return the mask grown by n cells along every axis."""
    for axis in range(3):
        a = 2 - axis
        grown = mask.copy()
        for k in range(1, n + 1):
            for s in (k, -k):
                m = np.roll(mask, s, a)
                if not periodic[axis]:
                    idx = [slice(None)] * 3
                    idx[a] = slice(0, s) if s > 0 else slice(s, None)
                    m[tuple(idx)] = False
                grown |= m
        mask = grown
    return mask


def unit(path: Path) -> int:
    """Check the flag counts of the dump of test_flume_sensor against the ones it printed in the dump."""
    data: dict[str, list[list[float]]] = {}
    want: dict[str, list[int]] = {}
    for line in path.read_text().splitlines():
        w = line.split()
        if w[0] == "count":
            want[w[1]] = [int(v) for v in w[2:]]
        else:
            data.setdefault(w[0], []).append([float(v) for v in w[1:]])
    bad = 0
    for name, rows in data.items():
        a = np.array(rows)
        got = [int(flags(a[:, i], k, 1.0).sum()) for i, k in enumerate(STENCIL)]
        got += [int(flags(a[:, 4 + i], k, THR).sum()) for i, k in enumerate(DUCROS)]
        print(f"unit {name}: {got} (test {want[name]}) {'PASS' if got == want[name] else 'FAIL'}")
        bad += got != want[name]
    return 1 if bad or not data else 0


def table(out: Path, items: list[str]) -> int:
    """Write the markdown table of collected results: one row per flow or region and sensor."""
    lines = ["| Flow | " + " | ".join(f"{k} (s < 1)" for k in STENCIL) + " | Ducros 0.05 | 0.1 | 0.2 | 0.5 | ratio 0.2 |", "|---" * 10 + "|"]
    for it in items:
        name, _, path = it.partition("=")
        res = json.loads(Path(path).read_text())
        for region, r in res["regions"].items():
            f = r["fraction"]
            cells = [f"{100 * f[k]['1']:.2f} %" for k in STENCIL] + [f"{100 * f['ducros'][t]:.2f} %" for t in ("0.05", "0.1", "0.2", "0.5")]
            lines.append(f"| {name} {region} | " + " | ".join(cells) + f" | {100 * f['ducros0']['0.2']:.2f} % |")
    out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


def figure(docs: Path, runs: list[Path]) -> int:
    """The flagged fraction of each sensor against time on the Taylor-Green runs (solid: the first run, dashed: the second)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sys.path.insert(0, str(Path(__file__).resolve().parents[5] / "docs" / "scripts"))
    from figure_theme import theme

    label = {"s_lcr": "Li, Chen & Ren", "s_tau": "Wan & Xia", "s_teno": "TENO (Fu)", "s_ren": "Ren", "ducros": "Ducros, 0.2"}
    series = []
    for run in runs:
        hist = {0: 0.0}  # the history starts at step 1
        for ln in (run / "tgv-residuals.dat").read_text().splitlines():
            w = ln.split()
            if w and w[0].lstrip("+").isdigit():
                hist[int(w[0])] = float(w[1])
        res = [json.loads(f.read_text()) for f in sorted(run.glob("sensors-0*.json"))]
        t = [hist.get(r["it"], np.nan) for r in res]
        series.append((run.name, t, {k: [r["regions"]["all"]["fraction"][k]["0.2" if k == "ducros" else "1"] for r in res] for k in label}))
    docs.mkdir(parents=True, exist_ok=True)
    for name in ("light", "dark"):
        with matplotlib.rc_context({"figure.facecolor": "#f3ede1", "savefig.facecolor": "#f3ede1", "font.size": 8.0}), theme(name):
            fig, ax = plt.subplots(figsize=(5.2, 3.0), layout="constrained")
            for (_, t, fr), ls in zip(series, ("-", "--"), strict=False):
                for k, (key, lab) in enumerate(label.items()):
                    ax.plot(t, fr[key], ls=ls, color=f"C{k}", label=lab if ls == "-" else None)
            ax.set_xlabel("$t$")
            ax.set_ylabel("flagged fraction of the cells")
            ax.set_xlim(0.0, 20.0)
            ax.grid(True)
            ax.legend(fontsize=6.5, loc="center right")
            fig.savefig(docs / "tgv-sensors.png", dpi=150)  # theme("dark") writes tgv-sensors-dark.png
            plt.close(fig)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("work", type=Path, nargs="?")
    ap.add_argument("--it", type=int, nargs="*")
    ap.add_argument("--bands", type=float, metavar="RE_TAU")
    ap.add_argument("--shock", action="store_true")
    ap.add_argument("--bl", type=float, nargs=3, metavar=("X0", "X1", "D"))
    ap.add_argument("--skin", type=int, default=3)
    ap.add_argument("--unit", type=Path)
    ap.add_argument("--table", nargs="+", metavar="OUT NAME=JSON")
    ap.add_argument("--figure", nargs=3, metavar=("DOCS_DIR", "RUN64", "RUN128"))
    args = ap.parse_args()
    if args.unit:
        return unit(args.unit)
    if args.figure:
        return figure(Path(args.figure[0]), [Path(p) for p in args.figure[1:]])
    if args.table:
        return table(Path(args.table[0]), args.table[1:])
    if args.work is None:
        ap.error("a run directory, --unit or --table")
    cks = checkpoints(args.work)
    text = (args.work / "input.ini").read_text()
    periodic = tuple(re.search(rf"\[bc_{a}_min\][^\[]*?type\s*=\s*periodic", text, flags=re.S) is not None for a in "xyz")
    for it in args.it or sorted(cks):
        q, lo, d = load(cks[it], ("r", "ru", "rv", "rw", "rE") + STENCIL + DUCROS)
        omega, theta, gp = gradients(q, d, periodic)
        nz, ny, nx = q["r"].shape
        x = lo[0] + (np.arange(nx) + 0.5) * d[0]
        y = lo[1] + (np.arange(ny) + 0.5) * d[1]
        inner = np.ones_like(theta, dtype=bool)
        for axis in range(3):  # the skin of the non-periodic faces
            if not periodic[axis] and inner.shape[2 - axis] > 2 * args.skin:
                idx = [slice(None)] * 3
                for sl in (slice(0, args.skin), slice(-args.skin, None)):
                    idx[2 - axis] = sl
                    inner[tuple(idx)] = False
        yy = np.broadcast_to(y[None, :, None], theta.shape)
        xx = np.broadcast_to(x[None, None, :], theta.shape)
        res: dict = {"it": it, "grid": [nx, ny, nz], "regions": {}}
        if args.bands:
            yp = args.bands * (1.0 - np.abs(yy))
            regions = {"y+ < 30": yp < 30.0, "30 < y+ < 100": (yp >= 30.0) & (yp < 100.0), "core": yp >= 100.0}
            tag = "-bands"
        elif args.shock:
            core = inner & (theta < 0.0) & (gp >= SHOCK_GRAD)
            near = dilate(core, 3, periodic) & inner
            regions = {"shock cells": core, "within 3 cells of the shock": near, "elsewhere": inner & ~near}
            if args.bl:
                regions["boundary layer upstream"] = inner & (xx > args.bl[0]) & (xx < args.bl[1]) & (yy < args.bl[2]) & ~near
            tag = "-shock"
        else:
            regions = {"all": inner}
            tag = ""
        regions.setdefault("skin", ~inner) if not inner.all() else None
        for name, mask in regions.items():
            if mask.any():
                res["regions"][name] = summary(q, mask, omega, theta)
        if args.shock:
            res["missed"] = {k: 1.0 - v for k, v in ((k, res["regions"]["shock cells"]["fraction"][k]["1" if k in STENCIL else "0.2"])
                                                     for k in STENCIL + DUCROS)} if "shock cells" in res["regions"] else {}
        out = args.work / f"sensors{tag}-{it:09d}.json"
        out.write_text(json.dumps(res, indent=1) + "\n")
        for name, r in res["regions"].items():
            f = r["fraction"]
            print(f"{args.work.name} it {it} {name} ({r['cells']} cells): " +
                  ", ".join(f"{k} {f[k]['1' if k in STENCIL else '0.2']:.4f}" for k in STENCIL + DUCROS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
