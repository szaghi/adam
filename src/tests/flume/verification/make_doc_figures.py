#!/usr/bin/env python3
"""Draw the figures of the FLUME documentation (docs/applications/flume/) from verification runs.

Why this script exists: the documentation shows real FLUME results, not sketches. Every figure is drawn from the
checkpoints of a verification input (the case directories of this tree, or the same inputs re-run into `--runs`), with
the exact or reference solution of the corresponding oracle where one exists, so a figure can be regenerated after any
change of the solver and compared with the published one.

Usage:
    make_doc_figures.py --out DIR [--runs DIR] [--only NAME ...] [--theme {light,dark,both}]
    make_doc_figures.py --out DIR --style paper [--runs DIR] [--only paper | NAME ...] [--usetex]

`--runs` holds the re-runs of inputs whose work directories keep no checkpoint, one sub-directory per case, all written
by `make_doc_runs.sh` (its groups: the MHD gallery, the limited blasts, the Euler near-vacuum problems, the linear-wave
ladders, the rotated shock tube, the quadtree, the runtime regrids, the multi-realm unions, the gravity and
self-gravity cases).
A figure whose data is missing is skipped with a message. `--theme dark` writes the silver-ink twin `<name>-dark.png`
of every figure instead (docs/scripts/figure_theme.py; the docs show it in the dark theme), `--theme both` the two;
the default, light, is the washi figure. `--only paper` draws the docs versions of the paper's figures.

`--style paper` draws the figures of the ADAM paper instead (issue #142; `paper_figures` lists them): the same loaders
and figure functions, restyled at save time by paper_style.py (white, no titles, no code identifiers, sized for the
MDPI page, 8 pt, PDF with rasterized field maps + PNG, physical file names), plus figures.json, the manifest of their
source runs and provenance. The docs figures do not change. Needs numpy, h5py and matplotlib.
"""

from __future__ import annotations

import argparse
import configparser
import itertools
import math
import re
import sys
import tempfile
from pathlib import Path

import h5py
import matplotlib as mpl
import numpy as np

mpl.use("Agg")
# the washi ground of the docs identity (docs/BRAND.md): figures read as part of the page, not as white cards
mpl.rcParams["figure.facecolor"] = "#f3ede1"
mpl.rcParams["savefig.facecolor"] = "#f3ede1"
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, Rectangle  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "docs" / "scripts"))
from figure_theme import PAGE_WIDTHS, THEMES, theme, themes  # noqa: E402

HERE = Path(__file__).resolve().parent
RF = HERE / "riemann-flux"
TAG = "work-adam_flume_cpu-np2"
DPI = 110
EULER = ("r", "ru", "rv", "rw", "rE")
MHD = ("r", "ru", "rv", "rw", "rE", "bx", "by", "bz")


def read_ini(path: Path) -> configparser.ConfigParser:
    """Read a FLUME INI file (`;` comments, no interpolation, case-sensitive keys)."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.optionxform = str
    ini.read(path)
    return ini


def gamma_of(ini: configparser.ConfigParser) -> float:
    """Return the specific heats ratio of an input."""
    return float(ini["physics"]["cp"]) / float(ini["physics"]["cv"])


def last_files(work: Path, prefix: str = "", it: int | None = None) -> list[Path]:
    """Return the checkpoint files of the last saved iteration of a run (of the realm `prefix`, or of iteration `it`)."""
    files = sorted(p for p in work.glob(f"{prefix}*-proc*.h5") if "restart" not in p.name)
    if not files:
        raise FileNotFoundError(f"no checkpoint in {work}")
    last = max(int(p.name.split("-")[-2]) for p in files) if it is None else it
    return [p for p in files if int(p.name.split("-")[-2]) == last]


def blocks(work: Path, ngc: int, names: tuple[str, ...], prefix: str = "", it: int | None = None) -> list[dict]:
    """Return the blocks of the last checkpoint (of the realm `prefix`, or of iteration `it`): interior fields (x, y,
    z order), cell spacing and interior corner."""
    out = []
    for path in last_files(work, prefix, it):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                # geometry and fields are stored (z, y, x) with ghosts: reverse and strip them
                origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                fields = {}
                for v in names:
                    if f"{blk}-{v}" in h5:
                        a = h5[f"{blk}-{v}"][()].transpose(2, 1, 0)
                        fields[v] = a[ngc:-ngc, ngc:-ngc, ngc:-ngc] if ngc else a
                out.append({"lo": origin + ngc * dxyz, "d": dxyz, "f": fields})
    return out


def slab_blocks(work: Path, ngc: int, names: tuple[str, ...], z: float, prefix: str = "", it: int | None = None,
                halo: int = 0) -> list[dict]:
    """Return, as `blocks` does, the blocks of the last checkpoint that hold the plane z (the cell layer just above it
    when z lies on a cell face), with that one layer of their fields: a 3-D run is sliced without loading it. `halo`
    keeps that many ghost cells around the block in x and y (`lo` stays the interior corner)."""
    out = []
    for path in last_files(work, prefix, it):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                lo = origin + ngc * dxyz
                nz = h5[f"{blk}-{names[0]}"].shape[0] - 2 * ngc
                k = math.floor((z - lo[2]) / dxyz[2] + 1.0e-9)
                if not 0 <= k < nz:
                    continue
                s = slice(ngc - halo, -(ngc - halo) or None)
                fields = {v: h5[f"{blk}-{v}"][ngc + k, s, s].T[:, :, None] for v in names if f"{blk}-{v}" in h5}
                out.append({"lo": lo, "d": dxyz, "f": fields, "halo": halo})
    return out


def profile(work: Path, ngc: int, names: tuple[str, ...], prefix: str = "") -> tuple[int, np.ndarray, np.ndarray]:
    """Return the active axis, the cell centres and the fields of a 1-D run (first transverse copy)."""
    cells: dict[float, np.ndarray] = {}
    axis = -1
    for b in blocks(work, ngc, names, prefix):
        q = np.stack([b["f"][v] for v in names])
        if axis < 0:
            axis = int(np.argmax(q.shape[1:]))
        n = q.shape[1 + axis]
        col = np.moveaxis(q, 1 + axis, 1).reshape(len(names), n, -1)[:, :, 0]
        for c, v in zip(b["lo"][axis] + (np.arange(n) + 0.5) * b["d"][axis], col.T, strict=True):
            cells[float(c)] = v
    xs = np.array(sorted(cells))
    return axis, xs, np.array([cells[c] for c in xs]).T


def primitives(q: np.ndarray, gamma: float, axis: int = 0) -> dict[str, np.ndarray]:
    """Return density, velocity components along the axis frame, pressure (and field) of conservative profiles."""
    r = q[0]
    out = {"r": r, "u": q[1 + axis] / r, "v": q[1 + (axis + 1) % 3] / r, "w": q[1 + (axis + 2) % 3] / r}
    kin = 0.5 * (q[1] ** 2 + q[2] ** 2 + q[3] ** 2) / r
    mag = 0.5 * (q[5] ** 2 + q[6] ** 2 + q[7] ** 2) if q.shape[0] >= 8 else 0.0
    out["p"] = (gamma - 1.0) * (q[4] - kin - mag)
    if q.shape[0] >= 8:
        out["bn"], out["bt1"], out["bt2"] = q[5 + axis], q[5 + (axis + 1) % 3], q[5 + (axis + 2) % 3]
    return out


def exact_riemann(x: np.ndarray, t: float, x0: float, gamma: float, left: tuple, right: tuple) -> tuple:
    """Return the exact density, velocity and pressure of a 1-D Euler Riemann problem (Toro, chapter 4)."""
    rl, ul, pl = left
    rr, ur, pr = right
    al, ar = math.sqrt(gamma * pl / rl), math.sqrt(gamma * pr / rr)
    g1, g2 = (gamma - 1.0) / (gamma + 1.0), (gamma - 1.0) / (2.0 * gamma)
    ex = 2.0 / (gamma - 1.0)

    def fk(p: float, rk: float, pk: float, ak: float) -> tuple[float, float]:
        if p > pk:
            a_, b_ = 2.0 / ((gamma + 1.0) * rk), g1 * pk
            sq = math.sqrt(a_ / (p + b_))
            return (p - pk) * sq, sq * (1.0 - 0.5 * (p - pk) / (p + b_))
        return ex * ak * ((p / pk) ** g2 - 1.0), (p / pk) ** (-(gamma + 1.0) / (2.0 * gamma)) / (rk * ak)

    p = 0.5 * (pl + pr)
    for _ in range(100):
        fl, dl = fk(p, rl, pl, al)
        fr, dr = fk(p, rr, pr, ar)
        p = max(1e-12, p - (fl + fr + ur - ul) / (dl + dr))
    fl, _ = fk(p, rl, pl, al)
    fr, _ = fk(p, rr, pr, ar)
    us = 0.5 * (ul + ur) + 0.5 * (fr - fl)
    rho, u, pp = np.empty_like(x), np.empty_like(x), np.empty_like(x)
    for n, xn in enumerate(x):
        s = (xn - x0) / t
        if s <= us:
            if p > pl:
                sl = ul - al * math.sqrt((gamma + 1.0) / (2.0 * gamma) * p / pl + g2)
                rho[n], u[n], pp[n] = (rl, ul, pl) if s <= sl else (rl * (p / pl + g1) / (g1 * p / pl + 1.0), us, p)
            elif s <= ul - al:
                rho[n], u[n], pp[n] = rl, ul, pl
            elif s >= us - al * (p / pl) ** g2:
                rho[n], u[n], pp[n] = rl * (p / pl) ** (1.0 / gamma), us, p
            else:
                c = 2.0 / (gamma + 1.0) + g1 / al * (ul - s)
                rho[n], pp[n] = rl * c**ex, pl * c ** (gamma * ex)
                u[n] = 2.0 / (gamma + 1.0) * (al + 0.5 * (gamma - 1.0) * ul + s)
        elif p > pr:
            sr = ur + ar * math.sqrt((gamma + 1.0) / (2.0 * gamma) * p / pr + g2)
            rho[n], u[n], pp[n] = (rr, ur, pr) if s >= sr else (rr * (p / pr + g1) / (g1 * p / pr + 1.0), us, p)
        elif s >= ur + ar:
            rho[n], u[n], pp[n] = rr, ur, pr
        elif s <= us + ar * (p / pr) ** g2:
            rho[n], u[n], pp[n] = rr * (p / pr) ** (1.0 / gamma), us, p
        else:
            c = 2.0 / (gamma + 1.0) - g1 / ar * (s - ur)
            rho[n], pp[n] = rr * c**ex, pr * c ** (gamma * ex)
            u[n] = 2.0 / (gamma + 1.0) * (-ar + 0.5 * (gamma - 1.0) * ur + s)
    return rho, u, pp


def riemann_figure(out: Path, name: str, title: str, runs: list[tuple[str, Path, str]]) -> None:
    """Draw density, velocity and pressure of 1-D Euler Riemann runs against the exact solution."""
    ini = read_ini(next(runs[0][1].glob("*.ini")))
    gamma, t, ngc = gamma_of(ini), float(ini["time"]["time_max"]), int(ini["grid"]["ngc"])
    r1, r2 = ini["initial_conditions_region_1"], ini["initial_conditions_region_2"]
    left, right = (float(r1["r"]), float(r1["u"]), float(r1["p"])), (float(r2["r"]), float(r2["u"]), float(r2["p"]))
    xe = np.linspace(0.0, 1.0, 2001)
    ex = dict(zip(("r", "u", "p"), exact_riemann(xe, t, 0.5, gamma, left, right), strict=True))
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6), constrained_layout=True)
    for ax, key, label in zip(axs, ("r", "u", "p"), (r"$\rho$", r"$u$", r"$p$"), strict=True):
        ax.plot(xe, ex[key], "k-", lw=1.0, label="exact")
        for lab, work, mk in runs:
            axis, xs, q = profile(work, ngc, EULER)
            ax.plot(xs, primitives(q, gamma, axis)[key], mk, ms=3, mfc="none", label=lab)
        ax.set_xlabel("x")
        ax.set_title(label)
        ax.grid(alpha=0.3)
    axs[0].legend(fontsize=8)
    fig.suptitle(title)
    fig.savefig(out / f"{name}.png", dpi=DPI)
    plt.close(fig)


def fig_sod(out: Path, runs: Path) -> None:
    """V1 / RV-3: Sod, 200 cells, split scheme and weno-riemann HLLC against the exact solution."""
    riemann_figure(out, "sod", "Sod shock tube, 200 cells, t = 0.2",
                   [("weno (split)", HERE / "sod" / f"{TAG}-x", "s"),
                    ("weno-riemann HLLC", RF / f"{TAG}-hllc-6th-weno-characteristic-sod-x", "o")])


def fig_lax(out: Path, runs: Path) -> None:
    """RV-3: Lax, 200 cells, split, LLF and HLLC against the exact solution."""
    riemann_figure(out, "lax", "Lax problem, 200 cells, t = 0.13",
                   [("weno (split)", RF / f"{TAG}-split-6th-weno-characteristic-lax-x", "s"),
                    ("weno-riemann LLF", RF / f"{TAG}-llf-6th-weno-characteristic-lax-x", "^"),
                    ("weno-riemann HLLC", RF / f"{TAG}-hllc-6th-weno-characteristic-lax-x", "o")])


def fig_shu_osher(out: Path, runs: Path) -> None:
    """RV-3: Shu-Osher, 400 cells, split and HLLC against the 16x split reference (cached by shu_osher_oracle)."""
    rho_ref = np.load(Path(tempfile.gettempdir()) / "flume-shu-osher-ref-6400-t1.8.npy")
    xr = -5.0 + (np.arange(rho_ref.size) + 0.5) * 10.0 / rho_ref.size
    fig, axs = plt.subplots(1, 2, figsize=(12, 4), constrained_layout=True, gridspec_kw={"width_ratios": [3, 2]})
    for ax, lim in zip(axs, ((-5.0, 5.0), (0.4, 2.6)), strict=True):
        ax.plot(xr, rho_ref, "k-", lw=0.8, label="reference (split, 6400 cells)")
        for lab, tag, mk in (("weno (split)", "split", "s"), ("weno-riemann HLLC", "hllc", "o")):
            _, xs, q = profile(RF / f"{TAG}-{tag}-6th-weno-characteristic-shu-osher-x", 3, EULER)
            ax.plot(xs, q[0], mk, ms=3, mfc="none", label=lab)
        ax.set_xlim(*lim)
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
    axs[0].set_ylabel(r"$\rho$")
    axs[1].set_ylim(3.0, 4.9)
    axs[1].set_title("entropy waves behind the shock")
    axs[0].legend(fontsize=8, loc="lower left")
    fig.suptitle("Shu-Osher shock / entropy-wave interaction, 400 cells, t = 1.8")
    fig.savefig(out / "shu-osher.png", dpi=DPI)
    plt.close(fig)


def field_map(ax, bl: list[dict], values, cmap: str = "viridis", outline: bool = False):  # noqa: ANN001, ANN201
    """Draw a 2-D field (the first z plane of every block) and optionally the block outlines."""
    vals = [values(b) for b in bl]
    lo, hi = min(float(v.min()) for v in vals), max(float(v.max()) for v in vals)
    im = None
    for b, v in zip(bl, vals, strict=True):
        nx, ny = v.shape
        xe = b["lo"][0] + np.arange(nx + 1) * b["d"][0]
        ye = b["lo"][1] + np.arange(ny + 1) * b["d"][1]
        im = ax.pcolormesh(xe, ye, v.T, cmap=cmap, vmin=lo, vmax=hi, shading="flat")
        if outline:
            ax.add_patch(Rectangle((xe[0], ye[0]), xe[-1] - xe[0], ye[-1] - ye[0], fill=False, lw=0.3, ec="w"))
    ax.set_aspect("equal")
    return im


def plane(b: dict, gamma: float, key: str) -> np.ndarray:
    """Return a derived 2-D field of a block (its first z plane): density, pressure, magnetic pressure or Mach."""
    f = {k: v[:, :, 0] for k, v in b["f"].items()}
    r = f["r"]
    kin = 0.5 * (f["ru"] ** 2 + f["rv"] ** 2 + f["rw"] ** 2) / r
    mag = 0.5 * (f["bx"] ** 2 + f["by"] ** 2 + f["bz"] ** 2) if "bx" in f else 0.0
    p = (gamma - 1.0) * (f["rE"] - kin - mag)
    return {"r": r, "p": p, "pb": mag, "mach": np.sqrt(2.0 * kin / r) / np.sqrt(gamma * p / r)}[key]


def first_plane(bl: list[dict]) -> list[dict]:
    """Return the blocks of the lowest z layer (2-D cases are stacked along the null z axis)."""
    zmin = min(b["lo"][2] for b in bl)
    return [b for b in bl if abs(b["lo"][2] - zmin) < 1e-12]


def rerun_or(runs: Path, name: str, work: Path) -> Path:
    """Return the re-run `<runs>/<name>` of make_doc_runs.sh when it exists, else the work directory of check.sh."""
    return runs / name if (runs / name).is_dir() else work


def fig_vortex(out: Path, runs: Path) -> None:
    """V2 / RV-2: isentropic vortex, density field and convergence of four schemes (the make_doc_runs.sh `vortex`
    group in --runs when present, else the work directories of vortex/check.sh and riemann-flux/check.sh)."""
    sys.path.insert(0, str(HERE / "vortex"))
    import vortex_oracle  # noqa: PLC0415

    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)
    work = rerun_or(runs, "vortex-hllc-n128", RF / f"{TAG}-hllc-6th-weno-characteristic-vortex-n128")
    ini = read_ini(next(work.glob("vortex-*.ini")))
    bl = first_plane(blocks(work, int(ini["grid"]["ngc"]), EULER))
    im = field_map(axs[0], bl, lambda b: b["f"]["r"][:, :, 0])
    fig.colorbar(im, ax=axs[0], label=r"$\rho$")
    axs[0].set_title("density at t = 0.1 (a tenth of the period), 128², HLLC")
    ladder = ("064", "128", "256")
    for lab, fmt, dirs in (("weno (split)", "s-", [rerun_or(runs, f"vortex-split-n{n}", HERE / "vortex" / f"{TAG}-n{n}")
                                                   for n in ladder]),
                           ("weno-riemann LLF", "^-", [rerun_or(runs, f"vortex-llf-n{n}",
                                                                RF / f"{TAG}-llf-6th-weno-characteristic-vortex-n{n}")
                                                       for n in ladder]),
                           ("weno-riemann HLL", "d-", [rerun_or(runs, f"vortex-hll-n{n}",
                                                                RF / f"{TAG}-hll-6th-weno-characteristic-vortex-n{n}")
                                                       for n in ladder]),
                           ("weno-riemann HLLC", "o-", [rerun_or(runs, f"vortex-hllc-n{n}",
                                                                 RF / f"{TAG}-hllc-6th-weno-characteristic-vortex-n{n}")
                                                        for n in ladder])):
        try:
            res = [vortex_oracle.run_error(d) for d in dirs]
        except (StopIteration, SystemExit, FileNotFoundError):
            print(f"vortex: {lab} ladder incomplete, skipped")
            continue
        axs[1].loglog([r[0] for r in res], [r[1] for r in res], fmt, mfc="none", label=lab)
    n = np.array([64, 256])
    axs[1].loglog(n, 1.2e-4 * (64 / n) ** 5, "k:", label="order 5")
    axs[1].set_xlabel("cells per side")
    axs[1].set_ylabel(r"$L_1(\rho)$")
    axs[1].grid(alpha=0.3, which="both")
    axs[1].legend(fontsize=8)
    axs[1].set_title("convergence")
    fig.savefig(out / "vortex.png", dpi=DPI)
    plt.close(fig)


def fig_annulus(out: Path, runs: Path) -> None:
    """IV-0 (issue #178 0.1, G3): the supersonic vortex between two immersed walls, the density error over the fluid cells
    at 256 cells per side with the default closure (the sharp one since #178 3.4) and the convergence of density,
    pressure and speed: the `a1` ladder of ib-annulus/check.sh with the default (`annulus-a1-n<N>` in --runs, else the
    untagged or `-silw-` work directories) and with `--closure legacy` (`annulus-legacy-n<N>`, else `-legacy-`)."""
    sys.path.insert(0, str(HERE / "ib-annulus"))
    import annulus_oracle  # noqa: PLC0415

    work_dir = HERE / "ib-annulus"
    ladder = ("064", "128", "256", "512")
    sharp, dirs = [], []
    for n in ladder:
        found = sorted(d for d in work_dir.glob(f"work-*-a1-n{n}") if "-legacy-" not in d.name and "-ne" not in d.name)
        sharp.append(rerun_or(runs, f"annulus-a1-n{n}", found[0] if found else work_dir / f"missing-n{n}"))
        found = sorted(work_dir.glob(f"work-*-legacy-a1-n{n}"))
        dirs.append(rerun_or(runs, f"annulus-legacy-n{n}", found[0] if found else work_dir / f"missing-legacy-n{n}"))
    if not all(d.is_dir() for d in sharp):
        print("annulus: a1 ladder incomplete, skipped")
        return
    work = sharp[2]
    ini = read_ini(next(work.glob("annulus-*.ini")))
    gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
    xc0, yc0, r_in, r_out = annulus_oracle.walls(ini)
    bl = first_plane(blocks(work, ngc, EULER))

    def error(b: dict) -> np.ndarray:
        rho = b["f"]["r"][:, :, 0]
        nx, ny = rho.shape
        xc = b["lo"][0] + (np.arange(nx) + 0.5) * b["d"][0]
        yc = b["lo"][1] + (np.arange(ny) + 0.5) * b["d"][1]
        xx, yy = np.meshgrid(xc, yc, indexing="ij")
        rr = np.hypot(xx - xc0, yy - yc0)
        err = np.abs(rho - annulus_oracle.exact(xx, yy, ini)["rho"])
        return np.ma.masked_where((rr <= r_in) | (rr >= r_out), err)

    bl = [b for b in bl if not np.ma.getmaskarray(error(b)).all()]  # the blocks with fluid cells
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), constrained_layout=True)
    im = field_map(axs[0], bl, error, cmap="magma")
    for rad in (r_in, r_out):
        axs[0].add_patch(Circle((xc0, yc0), rad, fill=False, ec="0.5", lw=0.6))
    axs[0].set_xlim(-1.45, 1.45)
    axs[0].set_ylim(-1.45, 1.45)
    fig.colorbar(im, ax=axs[0], label=r"$|\rho - \rho_{exact}|$", shrink=0.85)
    axs[0].set_title(f"density error at t = 1, 256 cells per side, sharp closure (gamma {gamma:.2f})")
    if all(d.is_dir() for d in dirs):
        for var, fmt, lab in (("rho", "o-", r"$\rho$"), ("p", "s-", "$p$"), ("speed", "^-", "speed")):
            res = sorted(annulus_oracle.run_error(d, var) for d in dirs)
            axs[1].loglog([r[0] for r in res], [r[1] for r in res], fmt, mfc="none", label=f"legacy closure, {lab}")
    # the default: the sharp closure (#178 3.4)
    for var, fmt, lab in (("rho", "o--", r"$\rho$"), ("p", "s--", "$p$"), ("speed", "^--", "speed")):
        res = sorted(annulus_oracle.run_error(d, var) for d in sharp)
        axs[1].loglog([r[0] for r in res], [r[1] for r in res], fmt, label=f"sharp closure, {lab}")
    n = np.array([64, 512])
    axs[1].loglog(n, 6e-2 * (64 / n), "k:", label="order 1")
    axs[1].loglog(n, 3e-3 * (64 / n) ** 5, "k--", lw=0.8, label="order 5")
    axs[1].set_xlabel("cells per side")
    axs[1].set_ylabel("$L_1$ error (mean over the fluid cells)")
    axs[1].grid(alpha=0.3, which="both")
    axs[1].legend(fontsize=7, ncol=2)
    axs[1].set_title("convergence")
    fig.savefig(out / "annulus-vortex.png", dpi=DPI)
    plt.close(fig)


def fig_ib_slip_cylinder(out: Path, runs: Path) -> None:
    """IV-7a (issue #178 3.3, 3.5, 3.7): Mach 3 flow past the unit cylinder with the sharp closure's defaults: the
    pressure at h = 1/80, t = 20, and the density along the stagnation line at h = 1/40 and 1/80 against the stand-off
    of the body-fitted inviscid reference (Billig's correlation for context). Runs `ib-slip-iv7a-h040`, `-h080` in
    --runs (the `check.sh --legs iv7a --keep` work directories of the defaults otherwise)."""
    sc, _ = _slip_modules()
    slip = HERE / "ib-slip"
    cyl = {h: rerun_or(runs, f"ib-slip-iv7a-h{h:03d}", slip / f"work-ib-slip-iv7a-silw-hybrid-h{h}") for h in (40, 80)}
    if not all(d.is_dir() for d in cyl.values()):
        print("ib-slip-cylinder: runs missing, skipped")
        return
    work = cyl[80]
    ini = read_ini(next(work.glob("cylinder-*.ini")))
    gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
    bl = [b for b in first_plane(blocks(work, ngc, EULER)) if b["lo"][0] < 3.0 and abs(b["lo"][1]) < 4.5]

    def pressure(b: dict) -> np.ndarray:
        v = plane(b, gamma, "p")
        nx, ny = v.shape
        xc = b["lo"][0] + (np.arange(nx) + 0.5) * b["d"][0]
        yc = b["lo"][1] + (np.arange(ny) + 0.5) * b["d"][1]
        xx, yy = np.meshgrid(xc, yc, indexing="ij")
        return np.ma.masked_where(xx * xx + yy * yy < 1.0, v)

    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    im = field_map(axs[0], bl, pressure, cmap="viridis")
    axs[0].add_patch(Circle((0.0, 0.0), 1.0, fill=False, ec="0.5", lw=0.6))
    axs[0].set_xlim(-3.0, 3.0)
    axs[0].set_ylim(-3.0, 3.0)
    fig.colorbar(im, ax=axs[0], label="$p / p_\\infty$", shrink=0.85)
    axs[0].set_title("h = 1/80, t = 20: pressure")
    billig = sc.BILLIG[0] * math.exp(sc.BILLIG[1] / 9.0)
    for h, fmt in ((40, "-"), (80, "--")):
        _, _, x, rho, _ = sc.cylinder_line(cyl[h])
        axs[1].plot(x, rho, fmt, label=f"h = 1/{h}: stand-off {sc.standoff(x, rho):.4f}")
    axs[1].axvline(-1.0 - sc.STANDOFF_REF, color="k", lw=0.9, label=f"body-fitted reference {sc.STANDOFF_REF:.4f}")
    axs[1].axvline(-1.0 - billig, color="0.5", lw=0.8, ls=":", label=f"Billig (context) {billig:.4f}")
    axs[1].set_xlim(-2.2, -1.0)
    axs[1].set_xlabel("x (y = 0)")
    axs[1].set_ylabel("$\\rho$")
    axs[1].grid(alpha=0.3)
    axs[1].legend(fontsize=8)
    axs[1].set_title("stagnation line, t = 20")
    fig.savefig(out / "ib-slip-cylinder.png", dpi=DPI)
    plt.close(fig)


def fig_ib_slip_octree(out: Path, runs: Path) -> None:
    """IV-8 (issue #178 3.3): the supersonic vortex with the sharp closure on a 3-D octree against the 2-D grid (IV-0):
    the L1 error of the density against the cells per side (runs `ib-slip-iv8-nNNN` and `annulus-silw-nNNN` in --runs,
    else the work directories of ib-slip/check.sh --keep and ib-annulus/check.sh --closure silw)."""
    sys.path.insert(0, str(HERE / "ib-annulus"))
    import annulus_oracle  # noqa: PLC0415

    slip = HERE / "ib-slip"
    iv8 = [rerun_or(runs, f"ib-slip-iv8-n{n:03d}", slip / f"work-ib-slip-iv8-silw-n{n:03d}") for n in (64, 128, 256)]
    iv0 = [rerun_or(runs, f"annulus-silw-n{n:03d}", HERE / "ib-annulus" / "missing") for n in (64, 128, 256, 512)]
    if not all(d.is_dir() for d in iv8):
        print("ib-slip-octree: runs missing, skipped")
        return
    fig, ax = plt.subplots(figsize=(6.5, 4.6), constrained_layout=True)
    for dirs, fmt, lab in ((iv0, "o-", "2-D grid (IV-0)"), (iv8, "s--", "3-D octree, cubic cells (IV-8)")):
        if not all(d.is_dir() for d in dirs):
            continue
        res = sorted(annulus_oracle.run_error(d, "rho") for d in dirs)
        ax.loglog([r[0] for r in res], [r[1] for r in res], fmt, label=lab)
    n = np.array([64, 512])
    ax.loglog(n, 3e-3 * (64 / n) ** 5, "k--", lw=0.8, label="order 5")
    ax.set_xlabel("cells per side")
    ax.set_ylabel("$L_1(\\rho)$ (mean over the fluid cells)")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    ax.set_title("supersonic vortex, sharp closure")
    fig.savefig(out / "ib-slip-octree.png", dpi=DPI)
    plt.close(fig)


def fig_ib_slip_channel(out: Path, runs: Path) -> None:
    """IV-5 (issue #178 3.3): free-stream preservation in a channel at arctan(1/2) to the grid between two immersed
    walls: the largest relative deviation from the stream per fluid cell at N = 128 (log scale) and the largest one at
    N = 64, 128 (runs `ib-slip-iv5-nNNN` in --runs, else the work directories of ib-slip/check.sh --keep)."""
    sc, _ = _slip_modules()
    slip = HERE / "ib-slip"
    dirs = {n: rerun_or(runs, f"ib-slip-iv5-n{n:03d}", slip / f"work-ib-slip-iv5-silw-n{n}") for n in (64, 128)}
    if not all(d.is_dir() for d in dirs.values()):
        print("ib-slip-channel: runs missing, skipped")
        return
    work = dirs[128]
    ini = read_ini(next(work.glob("channel-*.ini")))
    gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
    region = ini["initial_conditions_region_1"]
    r0, u0, v0, p0 = (float(region[k]) for k in ("r", "u", "v", "p"))
    s0 = math.hypot(u0, v0)
    _, nn = sc.frame()

    def deviation(b: dict) -> np.ndarray:
        f = {k: v[:, :, 0] for k, v in b["f"].items()}
        r, u, v = f["r"], f["ru"] / f["r"], f["rv"] / f["r"]
        p = (gamma - 1.0) * (f["rE"] - 0.5 * r * (u * u + v * v))
        d = np.maximum.reduce([np.abs(r / r0 - 1.0), np.abs(u - u0) / s0, np.abs(v - v0) / s0, np.abs(p / p0 - 1.0)])
        nx, ny = d.shape
        xc = b["lo"][0] + (np.arange(nx) + 0.5) * b["d"][0]
        yc = b["lo"][1] + (np.arange(ny) + 0.5) * b["d"][1]
        xx, yy = np.meshgrid(xc, yc, indexing="ij")
        fluid = np.abs((xx - sc.CENTRE[0]) * nn[0] + (yy - sc.CENTRE[1]) * nn[1]) < sc.W
        return np.ma.masked_where(~fluid, np.log10(np.maximum(d, 1e-17)))

    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True, gridspec_kw={"width_ratios": [1.6, 1]})
    im = field_map(axs[0], first_plane(blocks(work, ngc, EULER)), deviation, cmap="viridis")
    fig.colorbar(im, ax=axs[0], label="log$_{10}$ largest relative deviation", shrink=0.85)
    axs[0].set_title("N = 128, the last checkpoint")
    ns, devs = [], []
    for n, d in dirs.items():
        _, dev, _ = sc.channel_deviation(d)
        ns.append(n)
        devs.append(dev)
    axs[1].semilogy(ns, devs, "o-", label="sharp closure")
    axs[1].axhline(1e-10, color="k", lw=0.8, ls="--", label="the gate, $10^{-10}$")
    axs[1].set_xticks(ns)
    axs[1].set_xlabel("cells per side")
    axs[1].set_ylabel("largest relative deviation over the fluid")
    axs[1].grid(alpha=0.3, which="both")
    axs[1].legend(fontsize=8)
    axs[1].set_title("free-stream preservation")
    fig.savefig(out / "ib-slip-channel.png", dpi=DPI)
    plt.close(fig)


def fig_ib_slip_dmr(out: Path, runs: Path) -> None:
    """IV-7b (issue #178 3.7): the double Mach reflection on the 30-degree wedge, in the frame of the wedge at the finest
    h. The reference (`ramp`: the wedge in its own frame, the ramp exact, the upstream wall immersed), the immersed wedge
    of the laboratory frame minus it, and Woodward & Colella's grid-aligned problem minus it; the relative L1 differences
    against h and each run's change from h to h/2 (the `ib-slip-iv7b-{aligned,wedge,ramp}-hNNN` runs in --runs, else the
    work directories of ib-slip/check.sh --legs iv7b --keep)."""
    sys.path.insert(0, str(HERE / "ib-slip"))
    import slip_cases  # noqa: PLC0415

    slip = HERE / "ib-slip"
    kinds = ("ramp", "wedge", "aligned")

    def run(kind: str, n: int) -> Path:
        return rerun_or(runs, f"ib-slip-iv7b-{kind}-h{n:03d}", slip / f"work-ib-slip-iv7b-{kind}-silw-h{n:03d}")

    levels = [n for n in (80, 160, 320) if all(run(k, n).is_dir() for k in kinds)]
    if not levels:
        print("ib-slip-dmr: runs missing, skipped")
        return
    l1 = {k: [slip_cases.dmr_compare(run("ramp", n), run(k, n))["l1"] for n in levels] for k in ("wedge", "aligned")}
    self_l1 = {k: [slip_cases.dmr_self(run(k, m), run(k, n)) for m, n in itertools.pairwise(levels)] for k in kinds}
    h = 1.0 / levels[-1]
    xmax, ymax = slip_cases.DMR_FRONT[0], 1.0
    f = {k: slip_cases.dmr_window(slip_cases.dmr_field(run(k, levels[-1]))[1], k, h, xmax, ymax) for k in kinds}
    ext = [slip_cases.DMR_X0, xmax, 0, ymax]
    fig = plt.figure(figsize=(11, 7.2), constrained_layout=True)
    gs = fig.add_gridspec(3, 2, width_ratios=[2.5, 1])
    ax = fig.add_subplot(gs[0, 0])
    im = ax.imshow(f["ramp"].T, origin="lower", extent=ext, cmap="viridis", vmin=1.4, vmax=22)
    ax.set_title(f"reference: the wedge in its own frame, h = 1/{levels[-1]}: $\\rho$")
    fig.colorbar(im, ax=ax, shrink=0.9, label="$\\rho$")
    for row, (k, title) in enumerate((("wedge", "immersed wedge (laboratory frame, rotated) - reference"),
                                      ("aligned", "Woodward & Colella's grid-aligned problem - reference")), start=1):
        ax = fig.add_subplot(gs[row, 0])
        im = ax.imshow((f[k] - f["ramp"]).T, origin="lower", extent=ext, cmap="RdBu_r", vmin=-4, vmax=4)
        ax.set_title(title)
        fig.colorbar(im, ax=ax, shrink=0.9, label="$\\Delta\\rho$")
    ax = fig.add_subplot(gs[:, 1])
    ax.yaxis.set_label_position("right")
    ax.yaxis.tick_right()
    ax.loglog(levels, l1["wedge"], "o-", label="immersed wedge against reference")
    ax.loglog(levels, l1["aligned"], "D-", label="grid-aligned against reference")
    for k, mk in zip(kinds, ("v", "^", "s"), strict=True):
        name = {"ramp": "reference", "wedge": "immersed wedge", "aligned": "grid-aligned"}[k]
        ax.loglog(levels[1:], self_l1[k], f"{mk}--", label=f"{name}: change from h to h/2")
    n = np.array([levels[0], levels[-1]], float)
    ax.loglog(n, l1["wedge"][0] * (levels[0] / n), "k:", lw=0.8, label="order 1")
    ax.set_xticks(levels, [str(n) for n in levels])
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_xlabel("1 / h")
    ax.set_ylabel("relative $L_1(\\rho)$")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7)
    ax.set_title("differences in the window")
    fig.savefig(out / "ib-slip-dmr.png", dpi=DPI)
    plt.close(fig)


def _dmr_times(work: Path) -> dict[int, float]:
    """Return the time of each step of an IV-7b run, from its residuals file (step, time every residuals_save steps)."""
    out = {}
    for line in next(work.glob("dmr-*-residuals.dat")).read_text().splitlines():
        w = line.split()
        if len(w) > 1 and not line.startswith("#"):
            try:
                out[int(float(w[0]))] = float(w[1])
            except ValueError:
                continue
    return out


def fig_ib_slip_dmr_stem(out: Path, runs: Path) -> None:
    """IV-7b (issue #178 3.8, R-5): the Mach stem of the immersed 30-degree wedge against the reference (`ramp`, the
    ramp exact). Left: the front's offset from the reference's against the height above the wall, the wedge at every h,
    Woodward & Colella's grid-aligned problem and `rampimm` (the ramp immersed but grid-aligned) at the finest h each
    has; right: the foot's lag against time at h = 1/160 (`ib-slip-iv7b-{wedge,ramp}-h160-dense`, a checkpoint every
    100 steps), with the lag at t = 0.2 of the runs at other CFL numbers (`ib-slip-iv7b-{wedge,ramp}-h160-cflNNN`, each
    against the reference at its own CFL): the spread of the measurement."""
    sys.path.insert(0, str(HERE / "ib-slip"))
    import slip_cases  # noqa: PLC0415

    def front(work: Path, step: int | None = None) -> dict:
        h, b, _ = slip_cases.dmr_field(work, step)
        return slip_cases.dmr_front(b, slip_cases.dmr_kind(work), h) | {"h": h}

    ref = {n: runs / f"ib-slip-iv7b-ramp-h{n:03d}" for n in (80, 160, 320)}
    levels = [n for n in (80, 160, 320) if ref[n].is_dir() and (runs / f"ib-slip-iv7b-wedge-h{n:03d}").is_dir()]
    if not levels:
        print("ib-slip-dmr-stem: runs missing, skipped")
        return
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), constrained_layout=True)
    ax = axs[0]
    curves = [(f"ib-slip-iv7b-wedge-h{n:03d}", n, f"immersed wedge, h = 1/{n}", "-") for n in levels]
    curves += [(f"ib-slip-iv7b-aligned-h{levels[-1]:03d}", levels[-1], f"grid-aligned, h = 1/{levels[-1]}", "--")]
    curves += [(f"ib-slip-iv7b-rampimm-h{n:03d}", n, f"ramp immersed, grid-aligned, h = 1/{n}", ":") for n in levels]
    for name, n, label, ls in curves:
        if not (runs / name).is_dir():
            continue
        fr, fw = front(ref[n]), front(runs / name)
        keep = fr["y"] <= 0.38  # below the triple points (0.41 .. 0.44)
        ax.plot(fw["front"][keep] - fr["front"][keep], fr["y"][keep], ls, label=label)
    ax.axvline(0.0, color="k", lw=0.6)
    ax.set_xlabel("front minus the reference's front, $x$ (frame of the wedge)")
    ax.set_ylabel("height above the wall, $y$")
    ax.set_title("the Mach stem's front against the reference, t = 0.2")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
    ax = axs[1]
    wd, rd = runs / "ib-slip-iv7b-wedge-h160-dense", runs / "ib-slip-iv7b-ramp-h160-dense"
    if wd.is_dir() and rd.is_dir():
        tw, tr = _dmr_times(wd), _dmr_times(rd)

        def feet(work: Path, times: dict[int, float]) -> tuple[np.ndarray, np.ndarray]:
            steps = sorted({int(f.name.split("-")[-2]) for f in work.glob("dmr-*-proc000000.h5")} & set(times))
            steps = [s for s in steps if s > 0]
            return np.array([times[s] for s in steps]), np.array([front(work, s)["foot"] for s in steps])

        t_w, f_w = feet(wd, tw)
        t_r, f_r = feet(rd, tr)
        keep = (t_w >= t_r[0]) & (t_w <= t_r[-1])
        lag = (f_w[keep] - np.interp(t_w[keep], t_r, f_r)) * 160.0
        ax.plot(t_w[keep], lag, "o-", ms=3, label="immersed wedge, CFL 0.3")
        cfl = []
        for c in ("028", "029", "031"):
            w, r = runs / f"ib-slip-iv7b-wedge-h160-cfl{c}", runs / f"ib-slip-iv7b-ramp-h160-cfl{c}"
            if w.is_dir() and r.is_dir():
                cfl.append((front(w)["foot"] - front(r)["foot"]) * 160.0)
        if cfl:
            ax.plot([slip_cases.DMR_TMAX] * len(cfl), cfl, "s", color="C3", label="CFL 0.28, 0.29, 0.31")
        ax.legend(fontsize=8)
    ax.axhline(-2.0, color="0.5", ls="--", lw=0.8)
    ax.set_xlabel("t")
    ax.set_ylabel("foot minus the reference's, cells")
    ax.set_title("the Mach stem's foot, h = 1/160")
    ax.grid(alpha=0.3)
    fig.savefig(out / "ib-slip-dmr-stem.png", dpi=DPI)
    plt.close(fig)


def fig_ib_closure_switch(out: Path, runs: Path) -> None:
    """#178 3.4: the three solid regression cases with the legacy closure (their goldens) and the sharp one (the
    default since 3.4, the `-silw` cases): the pressure of the fluid cells next to the wall (within 1.5 h of it) against
    the angle from the upstream stagnation point, and the pressure along the line through the body's centre parallel to
    the flow (the shock positions). Runs in --runs: `reg-<case>` and `reg-<case>-silw` (the cases' work directories)."""
    cases = (("shock-cylinder-ib", "analytic circle, solid AMR"), ("shock-cylinder-curve", "FOSSIL 256-gon, solid AMR"),
             ("shock-sphere-stl", "FOSSIL STL sphere, 32$^3$"))
    centre, radius = np.array([0.5, 0.5, 0.5]), 0.13
    fig, axs = plt.subplots(2, 3, figsize=(15, 8.2), constrained_layout=True)
    for col, (case, label) in enumerate(cases):
        for tag, style in (("legacy", dict(c="C0", ls="-")), ("silw", dict(c="C3", ls="--"))):
            work = runs / (f"reg-{case}" + ("-silw" if tag == "silw" else ""))
            ini = read_ini(next(work.glob("*.ini")))
            gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
            bl = slab_blocks(work, ngc, EULER, z=0.5) if case.endswith("stl") else first_plane(blocks(work, ngc, EULER))
            ang, pw, xl, pl = [], [], [], []
            for b in bl:
                p = plane(b, gamma, "p")
                nx, ny = p.shape
                xc = b["lo"][0] + (np.arange(nx) + 0.5) * b["d"][0]
                yc = b["lo"][1] + (np.arange(ny) + 0.5) * b["d"][1]
                xx, yy = np.meshgrid(xc, yc, indexing="ij")
                dist = np.hypot(xx - centre[0], yy - centre[1]) - radius
                h = float(b["d"][0])
                near = (dist > 0.0) & (dist <= 1.5 * h)
                ang.extend(np.degrees(np.arctan2(np.abs(yy[near] - centre[1]), centre[0] - xx[near])))
                pw.extend(p[near])
                j = np.argmin(np.abs(yc - centre[1]))
                if abs(yc[j] - centre[1]) <= h:
                    keep = np.hypot(xc - centre[0], yc[j] - centre[1]) > radius
                    xl.extend(xc[keep])
                    pl.extend(p[keep, j])
            o = np.argsort(ang)
            axs[0, col].plot(np.array(ang)[o], np.array(pw)[o], marker=".", ms=3, lw=0.6, label=tag, **style)
            o = np.argsort(xl)
            xs, ps = np.array(xl)[o], np.array(pl)[o]
            gap = np.flatnonzero(np.diff(xs) > 0.05) + 1  # the body: no line across it
            axs[1, col].plot(np.insert(xs, gap, np.nan), np.insert(ps, gap, np.nan), lw=1.0, label=tag, **style)
        axs[0, col].set_title(f"{case}: {label}")
        axs[0, col].set_xlabel("angle from the upstream stagnation point (deg)")
        axs[0, col].set_ylabel("p, fluid cells within 1.5 h of the wall")
        axs[1, col].set_xlabel("x (line through the centre, y = 0.5)")
        axs[1, col].set_ylabel("p")
        for ax in axs[:, col]:
            ax.legend()
    fig.suptitle("The default switch (#178 3.4): legacy closure (the goldens) against the sharp closure (silw), final steps")
    fig.savefig(out / "ib-closure-switch.png", dpi=DPI)
    plt.close(fig)


def _ib_monitor_rows(work: Path) -> np.ndarray:
    """The rows of a run's `<basename>-ib_conservation.dat` (#178 5.1): it, t, M_h, D_h/M_h(0), identity, B, L_h(s)."""
    return np.loadtxt(next(work.glob("*-ib_conservation.dat")), comments="#", ndmin=2)


def _ib_budget_runs(runs: Path) -> list[tuple[str, list[tuple[float, Path]]]]:
    """The budget runs in --runs: `annulus-budget-n<N>` (h = 3 / N, the annulus box) and `cylinder-budget-L<l>`
    (h = 1 / (16 2^l), uniform), each case's levels sorted by h."""
    cases = []
    ann = sorted((3.0 / int(w.name.rsplit("n", 1)[1]), w) for w in runs.glob("annulus-budget-n*"))
    cyl = sorted((1.0 / (16 * 2 ** int(w.name.rsplit("L", 1)[1])), w) for w in runs.glob("cylinder-budget-L*"))
    if ann:
        cases.append(("annulus (supersonic vortex)", ann[::-1]))
    if cyl:
        cases.append(("Mach 2 shock over a cylinder", cyl[::-1]))
    return cases


def fig_ib_monitors(out: Path, runs: Path) -> None:
    """#178 5.1: the conservation monitors against t, the annulus and the shock-cylinder at every level of their budget
    legs (ib-annulus/check.sh --leg budget, shock-cylinder/check.sh --leg budget): D_h / M_h(0) and the walls' leak
    L_h / M_h(0) (the staircase's, summed over the solids)."""
    cases = _ib_budget_runs(runs)
    fig, axs = plt.subplots(2, len(cases), figsize=(6.5 * len(cases), 8), constrained_layout=True, squeeze=False)
    for col, (title, levels) in enumerate(cases):
        for h, w in levels:
            r = _ib_monitor_rows(w)
            m0 = r[0, 2]
            axs[0, col].plot(r[:, 1], np.abs(r[:, 3]) + 1e-18, label=f"h = {h:.3g}")
            axs[1, col].plot(r[:, 1], r[:, 6:].sum(axis=1) / m0, label=f"h = {h:.3g}")
        axs[0, col].set_yscale("log")
        axs[0, col].set_title(f"{title}: |D_h| / M_h(0)")
        axs[1, col].set_title(f"{title}: L_h / M_h(0), all walls")
        for ax in axs[:, col]:
            ax.set_xlabel("t")
            ax.legend()
    fig.suptitle("Conservation monitors of the sharp closure (#178 5.1): budget defect with exact fluid fractions, wall leak")
    fig.savefig(out / "ib-monitors.png", dpi=DPI)
    plt.close(fig)


def fig_ib_noslip_conduction(out: Path, runs: Path) -> None:
    """#178 6.1: conduction between two isothermal no-slip immersed walls (IV-11a, ib-viscous/check.sh --legs
    conduction): the relative L1 and largest errors of T against h at the steady state, with a slope-3 line (the wall
    order floor D7) through the finest point, and the temperature against r at the finest level with the exact profile.
    Reads `conduction-n<N>` in --runs (the work directories of the leg)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent / "ib-viscous"))
    from conduction_oracle import errors, last_blocks  # noqa: PLC0415

    class _A:  # the oracle's defaults
        ti, to, ri, ro, gamma = 1.2, 1.0, 1.0, 1.384, 1.4

    levels = sorted((int(w.name.rsplit("n", 1)[1]), w) for w in runs.glob("conduction-n*"))
    hs = np.array([3.0 / n for n, _ in levels])
    err = np.array([errors(w, _A)[:2] for _, w in levels])
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    axs[0].loglog(hs, err[:, 0], "o-", label="L1(T), relative")
    axs[0].loglog(hs, err[:, 1], "s--", label="largest, relative")
    axs[0].loglog(hs, err[-1, 0] * (hs / hs[-1]) ** 3, ":", color="0.5", label="slope 3 (the D7 floor)")
    for k in range(1, len(hs)):
        axs[0].annotate(f"{np.log(err[k-1, 0] / err[k, 0]) / np.log(hs[k-1] / hs[k]):.2f}", (hs[k], err[k, 0]), fontsize=8)
    axs[0].set_xlabel("h")
    axs[0].set_ylabel("error of T")
    axs[0].legend()
    axs[0].set_title("Error at the steady state")
    rr, tt = [], []
    for xc, yc, q in last_blocks(levels[-1][1]):
        x, y = np.meshgrid(xc, yc, indexing="ij")
        r = np.hypot(x, y)
        f = (r > _A.ri) & (r < _A.ro)
        rho = q[0][f]
        vel = q[1:4, f] / rho
        rr.append(r[f])
        tt.append((_A.gamma - 1.0) * (q[4][f] - 0.5 * rho * (vel**2).sum(axis=0)) / rho)
    rr, tt = np.concatenate(rr), np.concatenate(tt)
    re = np.linspace(_A.ri, _A.ro, 200)
    axs[1].plot(rr, tt, ".", ms=2, label=f"FLUME, N = {levels[-1][0]}")
    axs[1].plot(re, _A.ti + (_A.to - _A.ti) * np.log(re / _A.ri) / np.log(_A.ro / _A.ri), "-", lw=1, label="exact")
    axs[1].set_xlabel("r")
    axs[1].set_ylabel("T")
    axs[1].legend()
    axs[1].set_title("Temperature between the walls")
    fig.suptitle("Conduction between two isothermal no-slip immersed walls (#178 6.1)")
    fig.savefig(out / "ib-noslip-conduction.png", dpi=DPI)
    plt.close(fig)


def fig_ib_conservation_order(out: Path, runs: Path) -> None:
    """#178 5.2: |D_h(T)| / M_h(0) against h, the annulus and the shock-cylinder, with the measured wall order's slope
    (5, the annulus ladder of 3.3) through each finest point."""
    cases = _ib_budget_runs(runs)
    fig, ax = plt.subplots(figsize=(7, 5.2), constrained_layout=True)
    for title, levels in cases:
        hs = np.array([h for h, _ in levels])
        ds = np.array([abs(_ib_monitor_rows(w)[-1, 3]) for _, w in levels])
        ax.loglog(hs, ds, "o-", label=title)
        ax.loglog(hs, ds[-1] * (hs / hs[-1]) ** 5, ":", color="0.5")
        for k in range(1, len(hs)):
            ax.annotate(f"{np.log(ds[k-1] / ds[k]) / np.log(hs[k-1] / hs[k]):.2f}", (hs[k], ds[k]), fontsize=8)
    ax.plot([], [], ":", color="0.5", label="slope 5 (the wall order, #178 3.3)")
    ax.set_xlabel("h")
    ax.set_ylabel("|D_h(T)| / M_h(0)")
    ax.legend()
    ax.set_title("The conservation defect of the sharp closure under refinement (#178 5.2)")
    fig.savefig(out / "ib-conservation-order.png", dpi=DPI)
    plt.close(fig)


IB_KERNELS = ("silw_fill_dev", "silw_accumulate_dev", "silw_finish_dev", "silw_sum_dev", "silw_wall_extrapolate_dev",
              "silw_characteristic_dev", "silw_close_dev", "silw_scatter_dev", "pack_cells_dev", "eikonal")  # the closures'
                                                                                                     # kernels (#178)


def _nsys_kernels(work: Path) -> dict[str, float]:
    """Total time (ns) per kernel of `nsys stats --report cuda_gpu_kern_sum --format csv` in a run directory."""
    import csv  # noqa: PLC0415

    path = next(work.glob("kern*.csv"))
    rows = list(csv.reader(path.open()))
    head = rows[0]
    it, iname = head.index("Total Time (ns)"), head.index("Name")
    return {r[iname]: float(r[it]) for r in rows[1:] if len(r) > iname}


def fig_ib_share(out: Path, runs: Path) -> None:
    """#178 4.2: the immersed boundary's share of the device time on an A30, shock-sphere-stl (legacy: the eikonal
    sweeps and the inversion) and shock-sphere-stl-silw (the gather's pack, the fill, the scatter), 100 steps, 1 rank;
    the sharp closure before and after the finish's optimisation (#178 night i178-finish-ncu). `nsys-<case>` in --runs:
    the kernel summaries of medooza jobs 1375689 (legacy), 1376558 (sharp, 924cf389) and 1376969 (sharp, the night's
    last step)."""
    cases = (("legacy\n(eikonal sweeps + inversion)", "nsys-shock-sphere-stl"),
             ("sharp, 924cf389\n(fill + scatter + pack)", "nsys-shock-sphere-stl-silw"),
             ("sharp, the finish without\ndevice heap temporaries", "nsys-shock-sphere-stl-silw-finish"))
    fig, ax = plt.subplots(figsize=(8.5, 4.4), constrained_layout=True)
    for x, (label, name) in enumerate(cases):
        k = _nsys_kernels(runs / name)
        total = sum(k.values())
        ib = sum(v for n, v in k.items() if any(t in n for t in IB_KERNELS))
        ax.bar(x, 100.0 * ib / total, color=f"C{x}")
        ax.annotate(f"{100.0 * ib / total:.1f} %\n({ib * 1e-9:.3f} of {total * 1e-9:.3f} s)", (x, 100.0 * ib / total),
                    ha="center", va="bottom", fontsize=9)
    ax.set_xticks(range(len(cases)), [c[0] for c in cases])
    ax.set_ylabel("share of the device kernel time (%)")
    ax.set_ylim(0, 110)
    ax.set_title("IB share of the device time, A30, shock-sphere-stl 32$^3$, 100 steps, 1 rank (#178)", fontsize=10)
    fig.savefig(out / "ib-share.png", dpi=DPI)
    plt.close(fig)


def fig_cylinder(out: Path, runs: Path) -> None:
    """V6: Mach 2 shock over a cylinder, immersed boundary and solid AMR: density with block outlines, Mach (the
    make_doc_runs.sh `shock-cylinder-hllc` run in --runs when present, else riemann-flux/check.sh's work directory)."""
    work = rerun_or(runs, "shock-cylinder-hllc", RF / f"{TAG}-hllc-6th-weno-characteristic-cylinder")
    ini = read_ini(next(work.glob("*.ini")))
    gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
    sol = ini["solid_1"]
    cx, cy, rad = (float(sol[k]) for k in ("circle_center_x", "circle_center_y", "circle_radius"))
    bl = first_plane(blocks(work, ngc, EULER))

    def masked(b: dict, key: str) -> np.ndarray:
        v = plane(b, gamma, key)
        nx, ny = v.shape
        xc = b["lo"][0] + (np.arange(nx) + 0.5) * b["d"][0]
        yc = b["lo"][1] + (np.arange(ny) + 0.5) * b["d"][1]
        xx, yy = np.meshgrid(xc, yc, indexing="ij")
        return np.ma.masked_where((xx - cx) ** 2 + (yy - cy) ** 2 < rad * rad, v)

    fig, axs = plt.subplots(1, 2, figsize=(12, 5.2), constrained_layout=True)
    for ax, key, lab in zip(axs, ("r", "mach"), (r"$\rho$", "Mach number"), strict=True):
        im = field_map(ax, bl, lambda b, k=key: masked(b, k), cmap="magma" if key == "r" else "coolwarm",
                       outline=(key == "r"))
        ax.add_patch(Circle((cx, cy), rad, fill=True, fc="0.6", ec="k", lw=0.8))
        fig.colorbar(im, ax=ax, label=lab, shrink=0.85)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    axs[0].set_title("density, blocks outlined (refined ring on the surface)")
    axs[1].set_title("Mach number")
    fig.suptitle("Mach 2 shock over a cylinder: immersed boundary + solid AMR, weno-riemann HLLC")
    fig.savefig(out / "shock-cylinder.png", dpi=DPI)
    plt.close(fig)


def fig_step(out: Path, runs: Path) -> None:  # noqa: ARG001
    """EV-step: Woodward-Colella Mach 3 step at t = 4, three realms on quadtrees with static refined boxes: density
    with blocks, Mach number, and a zoom on the Mach stem (on the B-C seam, base grid) and the reflected shock crossing
    C's quadtree 2:1 seam at x = 0.9, against the uniform 1/80 control."""
    work = HERE / "step" / f"{TAG}-full"
    ini = read_ini(work / "step-A.ini")
    gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
    bl = first_plane(blocks(work, ngc, EULER))
    uniform = HERE / "step" / f"{TAG}-full-uniform"
    bu = first_plane(blocks(uniform, ngc, EULER)) if any(uniform.glob("*-proc*.h5")) else None
    fig = plt.figure(figsize=(12, 12.5), constrained_layout=True)
    grid = fig.add_gridspec(3, 2, height_ratios=(1.0, 1.0, 1.25))
    axs = [fig.add_subplot(grid[0, :]), fig.add_subplot(grid[1, :]), fig.add_subplot(grid[2, 0]),
           fig.add_subplot(grid[2, 1])]
    panels = ((axs[0], "r", (0.0, 3.0, 0.0, 1.0)), (axs[1], "mach", (0.0, 3.0, 0.0, 1.0)),
              (axs[2], "r", (0.4, 1.4, 0.2, 1.0)), (axs[3], "r" if bu else "p", (0.4, 1.4, 0.2, 1.0)))
    labels = {"r": r"$\rho$", "mach": "Mach number", "p": "p"}
    for ax, key, (x0, x1, y0, y1) in panels:
        cmap = {"r": "magma", "mach": "coolwarm", "p": "viridis"}[key]
        src = bu if (bu and ax is axs[3]) else bl
        im = field_map(ax, src, lambda b, k=key: plane(b, gamma, k), cmap=cmap, outline=(key != "mach"))
        ax.add_patch(Rectangle((0.6, 0.0), 2.4, 0.2, fill=True, fc="0.6", ec="k", lw=0.8))
        ax.plot([0.0, 0.6], [0.2, 0.2], "w--", lw=0.8)  # seam A-B
        ax.plot([0.6, 0.6], [0.2, 1.0], "w--", lw=0.8)  # seam B-C
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        fig.colorbar(im, ax=ax, label=labels[key], shrink=0.9)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    axs[0].set_title("density, blocks outlined (static refined boxes), inter-realm seams dashed")
    axs[1].set_title("Mach number")
    axs[2].set_title("density, zoom: C refined from x = 0.9 (2:1 seam)")
    axs[3].set_title("density, same zoom, uniform 1/80 (no refined box)" if bu else "pressure, same zoom")
    fig.suptitle("Woodward-Colella Mach 3 step, t = 4: three realms on quadtrees, 1/80 base, 1/160 in static boxes")
    fig.savefig(out / "step.png", dpi=DPI)
    plt.close(fig)


def fig_step_trees(out: Path, runs: Path) -> None:  # noqa: ARG001
    """EV-step trees leg: the step forest at t = 0.5 on quadtrees and on octrees, and their column-wise difference."""
    works = {tree: HERE / "step" / f"{TAG}-trees-{tree}" for tree in ("quad", "oct")}
    ini = read_ini(works["quad"] / "step-A.ini")
    gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
    bl = {tree: blocks(w, ngc, EULER) for tree, w in works.items()}

    def key(b: dict, i: int, j: int) -> tuple[float, float]:
        return (round(float(b["lo"][0] + (i + 0.5) * b["d"][0]), 12),
                round(float(b["lo"][1] + (j + 0.5) * b["d"][1]), 12))

    cols = {}
    for tree in ("quad", "oct"):
        cols[tree] = {}
        for b in bl[tree]:
            q = np.stack([b["f"][v][:, :, 0] for v in EULER])
            for i in range(q.shape[1]):
                for j in range(q.shape[2]):
                    cols[tree].setdefault(key(b, i, j), q[:, i, j])
    scale = np.max(np.abs(np.array(list(cols["oct"].values()))), axis=0)
    scale[1:4] = scale[1:4].max()  # momentum as one vector
    diff = {k: float(np.max(np.abs(cols["quad"][k] - cols["oct"][k]) / scale)) for k in cols["quad"]}
    fig, axs = plt.subplots(3, 1, figsize=(11, 11.5), constrained_layout=True)
    for ax, tree, title in ((axs[0], "quad", "quadtree (nk = 1)"), (axs[1], "oct", "octree, null z (nk = 4, 16 in A)")):
        im = field_map(ax, first_plane(bl[tree]), lambda b: plane(b, gamma, "r"), cmap="magma", outline=True)
        fig.colorbar(im, ax=ax, label=r"$\rho$", shrink=0.9)
        ax.set_title(f"density, {title}, blocks outlined")
    floor = 1.0e-16
    im = None
    for b in bl["quad"]:
        nx, ny = b["f"]["r"].shape[:2]
        v = np.array([[max(diff[key(b, i, j)], floor) for j in range(ny)] for i in range(nx)])
        xe = b["lo"][0] + np.arange(nx + 1) * b["d"][0]
        ye = b["lo"][1] + np.arange(ny + 1) * b["d"][1]
        im = axs[2].pcolormesh(xe, ye, v.T, cmap="viridis", norm=mpl.colors.LogNorm(vmin=floor, vmax=1e-11),
                               shading="flat")
        axs[2].add_patch(Rectangle((xe[0], ye[0]), xe[-1] - xe[0], ye[-1] - ye[0], fill=False, lw=0.3, ec="w"))
    axs[2].set_aspect("equal")
    fig.colorbar(im, ax=axs[2], label="max relative difference (0 shown as 1e-16)", shrink=0.9)
    axs[2].set_title(f"quadtree against octree, per (x, y) column: max {max(diff.values()):.1e}")
    for ax in axs:
        ax.add_patch(Rectangle((0.6, 0.0), 2.4, 0.2, fill=True, fc="0.6", ec="k", lw=0.8))
        ax.plot([0.0, 0.6], [0.2, 0.2], "c--", lw=0.8)
        ax.plot([0.6, 0.6], [0.2, 1.0], "c--", lw=0.8)
        ax.set_xlim(0.0, 3.0)
        ax.set_ylim(0.0, 1.0)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    fig.suptitle("Woodward-Colella step, t = 0.5, 1/40 base: the three-realm forest on quadtrees and on octrees")
    fig.savefig(out / "step-trees.png", dpi=DPI)
    plt.close(fig)


def fig_step3d(out: Path, runs: Path) -> None:
    """The 3-D Mach 3 forward-facing step on runtime AMR (issue #142, paper figure; run `<runs>/step-3d`, written by
    step/make_step.py --layout aligned --dims 3 [--runtime]): three realms A [0, 0.6] x [0, 0.2], B [0, 0.6] x
    [0.2, 1], C [0.6, 3] x [0.2, 1] on octrees, extruded over [0, Lz] in z. The cell layer just above the mid plane
    z = Lz/2 at the last checkpoint: the density with the blocks outlined, and the numerical schlieren log10|grad rho|
    (second-order differences inside each block, one-sided at its faces: the ghost cells are not read, since the
    checkpoint's seam ghosts need not hold the neighbour's values)."""
    work = runs / "step-3d"
    ini = read_ini(work / "step-A.ini")
    gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
    zmid = 0.5 * (float(ini["grid"]["emin_z"]) + float(ini["grid"]["emax_z"]))
    bl = [b for name in ("A", "B", "C") for b in slab_blocks(work, ngc, EULER, zmid, prefix=f"step-{name}-")]
    if not bl:
        raise FileNotFoundError(f"no block holds z = {zmid} in {work}")
    inner = bl
    grads = []
    for b in bl:
        gx, gy = np.gradient(b["f"]["r"][:, :, 0], b["d"][0], b["d"][1], edge_order=2)
        grads.append(np.log10(np.maximum(np.hypot(gx, gy), 1.0e-3)))
    fig, axs = plt.subplots(2, 1, figsize=(11, 8.5), constrained_layout=True)
    im = field_map(axs[0], inner, lambda b: plane(b, gamma, "r"), cmap="magma", outline=False)
    for b in inner:
        nx, ny = b["f"]["r"].shape[:2]
        axs[0].add_patch(Rectangle((b["lo"][0], b["lo"][1]), nx * b["d"][0], ny * b["d"][1], fill=False, lw=0.2,
                                   ec="w", alpha=0.7))
    fig.colorbar(im, ax=axs[0], label=r"$\rho$", shrink=0.95, pad=0.01)
    lo, hi = min(float(g.min()) for g in grads), max(float(g.max()) for g in grads)
    lo = max(lo, hi - 4.0)  # four decades below the strongest gradient
    for b, g in zip(inner, grads, strict=True):
        nx, ny = g.shape
        xe = b["lo"][0] + np.arange(nx + 1) * b["d"][0]
        ye = b["lo"][1] + np.arange(ny + 1) * b["d"][1]
        sm = axs[1].pcolormesh(xe, ye, g.T, cmap="Greys", vmin=lo, vmax=hi, shading="flat")
    axs[1].set_aspect("equal")
    fig.colorbar(sm, ax=axs[1], label=r"$\log_{10}|\nabla\rho|$", shrink=0.95, pad=0.01)
    for ax in axs:
        ax.add_patch(Rectangle((0.6, 0.0), 2.4, 0.2, fill=True, fc="0.6", ec="k", lw=0.6))
        ax.set_xlim(0.0, 3.0)
        ax.set_ylim(0.0, 1.0)
        ax.set_xlabel("$x$")
        ax.set_ylabel("$y$")
    hmin = min(float(b["d"][0]) for b in bl)
    t_end = float("nan")
    hist = work / "step-A-conservation_history.dat"
    if hist.is_file():
        rows = [ln.split() for ln in hist.read_text().splitlines() if ln.split() and ln.split()[0][0] in "+-0123456789"]
        t_end = float(rows[-1][1]) if rows else t_end
    axs[0].set_title(f"density, z = Lz/2, t = {t_end:.3g}, finest h = {hmin:.4g}, {len(bl)} blocks in the plane")
    axs[1].set_title("numerical schlieren")
    fig.suptitle("Mach 3 forward-facing step, 3-D, three realms on octrees")
    fig.paper_notes = {"time": t_end, "finest_spacing": hmin, "blocks_in_plane": len(bl), "plane_z": zmid}
    fig.savefig(out / "step-3d.png", dpi=DPI)
    plt.close(fig)


def fig_conservation(out: Path, runs: Path) -> None:
    """V3 / RV-4: relative drift of the volume integrals of the periodic AMR box, with and without reflux."""
    fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    for reflux, ls in (("true", "-"), ("false", "--")):
        hist = next((HERE / "conservation" / f"{TAG}-reflux-{reflux}").glob("*-conservation_history.dat"))
        rows = [ln.split() for ln in hist.read_text().splitlines() if ln.split() and ln.split()[0][0] in "+-0123456789"]
        h = np.array([[float(v) for v in r] for r in rows])
        for c, name in zip(range(2, 7), ("mass", "x momentum", "y momentum", "z momentum", "energy"), strict=True):
            d = np.abs(h[:, c] - h[0, c]) / abs(h[0, c])
            ax.semilogy(h[:, 1], np.maximum(d, 1e-17), ls, label=f"{name}, reflux {reflux}")
    ax.set_xlabel("t")
    ax.set_ylabel("relative drift of the volume integral")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7, ncol=2)
    ax.set_title("periodic box with a refined octant: reflux on (solid) and off (dashed)")
    fig.savefig(out / "conservation.png", dpi=DPI)
    plt.close(fig)


def fig_reflux_cells(out: Path, runs: Path) -> None:
    """V3, leg v3-cells (issue #172): the largest residual of the cell-by-cell reflux check at every step, in units of
    its round-off bound, for the octant and the seven-octant cases (check.sh work directories, CPU solid, FNL dashed)."""
    import re as _re
    pat = _re.compile(r"reflux cell check: step \+?(\d+),.*largest residual ([-+0-9.eE]+) round-off units")
    fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    found = False
    for exe, ls in (("cpu", "-"), ("fnl", "--")):
        for case, label in (("amr-periodic", "one refined octant (single-face cells)"),
                            ("amr-periodic-cells", "seven refined octants (72 edge, 8 corner cells)")):
            log = HERE / "conservation" / f"work-adam_flume_{exe}-np2-cells-{case}" / "log.txt"
            if not log.is_file():
                continue
            rows = [(int(m[1]), float(m[2])) for m in pat.finditer(log.read_text(errors="replace"))]
            if not rows:
                continue
            found = True
            st, res = zip(*rows, strict=True)
            ax.plot(st, res, ls, marker="o", ms=3, label=f"{label}, {exe.upper()}")
    if not found:
        print("fig_reflux_cells: no v3-cells log found (run conservation/check.sh --legs v3-cells), skipped")
        plt.close(fig)
        return
    ax.axhline(8.0, color="0.4", lw=0.8, ls=":", label="failure threshold (8 round-off units)")
    ax.set_xlabel("step")
    ax.set_ylabel("largest cell residual / round-off bound")
    ax.set_ylim(0.0, 9.0)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
    ax.set_title("cell-by-cell reflux check: applied against owed correction, every coarse cell")
    fig.savefig(out / "reflux-cells.png", dpi=DPI)
    plt.close(fig)


def mhd_field_figure(out: Path, name: str, work: Path, panels: tuple, title: str, outline: bool = False) -> None:
    """Draw 2-D MHD fields of a run, one panel per (field key, label, colour map)."""
    ini = read_ini(next(work.glob("*.ini")))
    gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
    bl = first_plane(blocks(work, ngc, (*MHD, "psi")))
    fig, axs = plt.subplots(1, len(panels), figsize=(5.6 * len(panels), 4.8), constrained_layout=True, squeeze=False)
    for ax, (key, lab, cmap) in zip(axs[0], panels, strict=True):
        im = field_map(ax, bl, lambda b, k=key: plane(b, gamma, k), cmap=cmap, outline=outline)
        fig.colorbar(im, ax=ax, label=lab, shrink=0.85)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title(lab)
    fig.suptitle(title)
    fig.savefig(out / f"{name}.png", dpi=DPI)
    plt.close(fig)


def fig_orszag_tang(out: Path, runs: Path) -> None:
    """MV-12: Orszag-Tang vortex, 128^2, density and pressure; the AMR variant with its blocks."""
    mhd_field_figure(out, "orszag-tang", runs / "orszag-tang", (("r", r"$\rho$", "magma"), ("p", "$p$", "viridis")),
                     "Orszag-Tang vortex, 128²")
    mhd_field_figure(out, "orszag-tang-amr", runs / "orszag-tang-amr", (("r", r"$\rho$", "magma"),),
                     "Orszag-Tang, 32² with the centre box refined (2:1 seams)", outline=True)


def fig_orszag_tang_merged(out: Path, runs: Path) -> None:
    """MV-12, one figure for the paper (issue #142): the Orszag-Tang vortex on the uniform 128^2 grid, density and
    pressure, and on 32^2 with the centre box refined, density with the blocks (runs orszag-tang, orszag-tang-amr)."""
    fig, axs = plt.subplots(1, 3, figsize=(16.8, 4.8), constrained_layout=True)
    panels = ((runs / "orszag-tang", "r", r"$\rho$", "magma", False, "density, 128²"),
              (runs / "orszag-tang", "p", "$p$", "viridis", False, "pressure, 128²"),
              (runs / "orszag-tang-amr", "r", r"$\rho$", "magma", True, "density, 32² + refined centre box"))
    times = {}
    for ax, (work, key, lab, cmap, outline, title) in zip(axs, panels, strict=True):
        ini = read_ini(next(work.glob("*.ini")))
        gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
        times[work.name] = ini["time"]["time_max"] if "time" in ini else "?"
        bl = first_plane(blocks(work, ngc, (*MHD, "psi")))
        im = field_map(ax, bl, lambda b, k=key: plane(b, gamma, k), cmap=cmap, outline=outline)
        fig.colorbar(im, ax=ax, label=lab, shrink=0.85)
        ax.set_xlabel("$x$")
        ax.set_ylabel("$y$")
        ax.set_title(title)
    fig.suptitle("Orszag-Tang vortex: uniform grid and static 2:1 refinement")
    fig.paper_notes = {"time_max": times}
    fig.savefig(out / "orszag-tang-merged.png", dpi=DPI)
    plt.close(fig)


def fig_rotor(out: Path, runs: Path) -> None:
    """MV-13: MHD rotor, density and magnetic pressure."""
    mhd_field_figure(out, "rotor", runs / "rotor", (("r", r"$\rho$", "magma"), ("pb", r"$|B|^2/2$", "viridis")),
                     "MHD rotor")


def fig_field_loop(out: Path, runs: Path) -> None:
    """MV-9: advected field loop, magnetic pressure at the final time."""
    mhd_field_figure(out, "field-loop", runs / "field-loop", (("pb", r"$|B|^2/2$", "viridis"),),
                     "Field loop advected across the periodic box")


def mhd_profile_figure(out: Path, name: str, work: Path, title: str, exact=None,  # noqa: ANN001
                       label: str = "FLUME", extra: tuple[tuple[str, Path, str], ...] = ()) -> None:
    """Draw density, normal velocity, pressure and the tangential field of a 1-D MHD run (and of the `extra` runs)."""
    keys = (("r", r"$\rho$"), ("u", r"$u_n$"), ("p", "$p$"), ("bt1", r"$B_{t1}$"), ("bt2", r"$B_{t2}$"))
    fig, axs = plt.subplots(1, 5, figsize=(16, 3.4), constrained_layout=True)
    for n, (lab_run, w, marker) in enumerate(((label, work, "o"), *extra)):
        ini = read_ini(next(w.glob("*.ini")))
        gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
        axis, xs, q = profile(w, ngc, MHD)
        pr = primitives(q, gamma, axis)
        ex = exact(xs) if exact and n == 0 else None
        for ax, (k, _) in zip(axs, keys, strict=True):
            if ex is not None:
                ax.plot(xs, ex[k], "k-", lw=1.0, label="exact")
            ax.plot(xs, pr[k], marker, ms=2.5, mfc="none", label=lab_run)
    for ax, (_, lab) in zip(axs, keys, strict=True):
        ax.set_title(lab)
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
    axs[0].legend(fontsize=8)
    fig.suptitle(title)
    fig.savefig(out / f"{name}.png", dpi=DPI)
    plt.close(fig)


def fig_mhd_riemann(out: Path, runs: Path) -> None:
    """MV-4 and the riemann tests: Ryu-Jones 2a against its exact solution, Brio-Wu, Ryu-Jones 4d."""
    sys.path.insert(0, str(HERE / "mhd" / "rj2a"))
    import rj2a_oracle  # noqa: PLC0415

    def rj2a_exact(xs: np.ndarray) -> dict[str, np.ndarray]:
        q = rj2a_oracle.exact(xs)
        kin = 0.5 * (q[1] ** 2 + q[2] ** 2 + q[3] ** 2) / q[0]
        mag = 0.5 * (q[5] ** 2 + q[6] ** 2 + q[7] ** 2)
        return {"r": q[0], "u": q[1] / q[0], "p": (rj2a_oracle.GAMMA - 1.0) * (q[4] - kin - mag), "bt1": q[6],
                "bt2": q[7]}

    mhd_profile_figure(out, "rj2a", runs / "rj2a", "Ryu-Jones 2a (all seven waves), 256 cells", rj2a_exact,
                       label="weno (split)", extra=(("weno-riemann HLLD", runs / "rj2a-hlld", "s"),))
    mhd_profile_figure(out, "brio-wu", runs / "brio-wu", "Brio-Wu shock tube, GLM")
    mhd_profile_figure(out, "rj4d", runs / "rj4d", "Ryu-Jones 4d")


def fig_glm_pulse(out: Path, runs: Path) -> None:
    """MV-3: the (B_x, psi) telegraph system, FLUME against the exact damped solution."""
    sys.path.insert(0, str(HERE / "mhd" / "glm-pulse"))
    import glm_pulse_oracle as g  # noqa: PLC0415

    work = runs / "glm-pulse"
    ini = g.read_ini(work)
    ngc = int(ini["grid"]["ngc"])
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.6), constrained_layout=True)
    for step in ("first", "last"):
        xs, prof = g.load(work, ngc, step)
        t = 0.0 if step == "first" else g.final_time(work)
        bx, psi = g.exact(ini, xs, t)
        for ax, k, e in zip(axs, ("bx", "psi"), (bx, psi), strict=True):
            ax.plot(xs, e, "k-", lw=1.0, label=f"exact, t = {t:g}")
            if k in prof:
                ax.plot(xs, prof[k], "o", ms=2.5, mfc="none", label=f"FLUME, t = {t:g}")
    axs[0].set_title("$B_x$")
    axs[1].set_title(r"$\psi$")
    for ax in axs:
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle(r"GLM pulse (no damping): the divergence error splits into two pulses travelling at $\pm c_h$")
    fig.savefig(out / "glm-pulse.png", dpi=DPI)
    plt.close(fig)


def fig_blast(out: Path, runs: Path) -> None:
    """PV-1 and PV-2: the limited blasts, density and magnetic pressure on the two schemes."""
    cases = (("blast", r"Balsara-Spicer blast, $\beta = 2.5\cdot10^{-4}$, 128², t = 0.01, EGLM, positivity limiter"),
             ("blast-wushu", r"Wu-Shu blast, $\beta = 2.51\cdot10^{-6}$, 128², t = 0.001, EGLM, positivity limiter"))
    for name, title in cases:
        fig, axs = plt.subplots(2, 2, figsize=(11.2, 9.4), constrained_layout=True)
        for row, (scheme, lab) in zip(axs, (("split", "weno (split)"), ("hlld", "weno-riemann HLLD")), strict=True):
            work = runs / f"{name}-{scheme}"
            ini = read_ini(next(work.glob("*.ini")))
            gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
            bl = first_plane(blocks(work, ngc, (*MHD, "psi")))
            for ax, (key, sym, cmap) in zip(row, (("r", r"$\rho$", "magma"), ("pb", r"$|B|^2/2$", "viridis")),
                                            strict=True):
                im = field_map(ax, bl, lambda b, k=key, g=gamma: plane(b, g, k), cmap=cmap)
                fig.colorbar(im, ax=ax, shrink=0.85)
                ax.set_title(f"{sym}, {lab}")
                ax.set_xlabel("x")
                ax.set_ylabel("y")
        fig.suptitle(title)
        fig.savefig(out / f"{name}.png", dpi=DPI)
        plt.close(fig)


def double_rarefaction_exact(xs: np.ndarray, t: float, gamma: float, state: tuple) -> tuple:
    """Return density, velocity and pressure of two symmetric rarefactions leaving the origin (state: rho, |u|, p)."""
    r0, u0, p0 = state
    a0 = math.sqrt(gamma * p0 / r0)
    xi = np.abs(xs) / t  # the right half; the left one is its mirror image
    a = np.clip(2.0 / (gamma + 1.0) * (a0 - 0.5 * (gamma - 1.0) * (u0 - xi)), 0.0, a0)
    fan = xi < u0 + a0
    r = np.where(fan, r0 * (a / a0) ** (2.0 / (gamma - 1.0)), r0)
    p = np.where(fan, p0 * (a / a0) ** (2.0 * gamma / (gamma - 1.0)), p0)
    u = np.where(fan, xi - a, u0)
    return r, np.sign(xs) * u, p


def fig_vacuum(out: Path, runs: Path) -> None:
    """PV-3: LeBlanc, the double rarefaction and the planar Sedov blast, the two schemes with the limiter."""
    cases = (("leblanc", "LeBlanc shock tube, 400 cells, t = 6", True),
             ("double-rarefaction", "double rarefaction, 400 cells, t = 0.6", False),
             ("sedov", "planar Sedov blast, 800 cells, t = 0.001", True))
    fig, axs = plt.subplots(3, 3, figsize=(13.5, 10.2), constrained_layout=True)
    for row, (name, title, logy) in zip(axs, cases, strict=True):
        for scheme, lab, marker in (("split", "weno (split)", "s"), ("hllc", "weno-riemann HLLC", "o")):
            work = runs / f"{name}-{scheme}"
            ini = read_ini(next(work.glob("*.ini")))
            gamma, ngc = gamma_of(ini), int(ini["grid"]["ngc"])
            axis, xs, q = profile(work, ngc, EULER)
            pr = primitives(q, gamma, axis)
            if scheme == "split" and name != "sedov":
                t = float(ini["time"]["time_max"])
                reg = [ini[f"initial_conditions_region_{i}"] for i in (1, 2)]
                st = [(float(s["r"]), float(s["u"]), float(s["p"])) for s in reg]
                if name == "leblanc":
                    ex = exact_riemann(xs, t, float(reg[0]["emax_x"]), gamma, st[0], st[1])
                else:
                    ex = double_rarefaction_exact(xs, t, gamma, st[1])
                for ax, e in zip(row, ex, strict=True):
                    ax.plot(xs, e, "k-", lw=1.0, label="exact")
            for ax, k in zip(row, ("r", "u", "p"), strict=True):
                ax.plot(xs, pr[k], marker, ms=2.5, mfc="none", label=lab)
        for ax, sym in zip(row, (r"$\rho$", "$u$", "$p$"), strict=True):
            ax.set_title(f"{sym}, {title}", fontsize=9)
            ax.set_xlabel("x")
            ax.grid(alpha=0.3)
        if logy:
            row[0].set_yscale("log")
            row[2].set_yscale("log")
        row[0].legend(fontsize=8)
    fig.suptitle("Euler near vacuum with the positivity limiter (no floors)")
    fig.savefig(out / "near-vacuum.png", dpi=DPI)
    plt.close(fig)


def fig_eglm_energy(out: Path, runs: Path) -> None:  # noqa: ARG001
    """EV-4: drift of the total energy on the Orszag-Tang vortex, GLM and EGLM on the two schemes (history files)."""
    ot = HERE / "mhd" / "orszag-tang"
    curves = (("GLM, weno (split)", TAG, "C0", "-"), ("EGLM, weno (split)", f"{TAG}-eglm", "C1", "-"),
              ("GLM, weno-riemann HLLD", f"{TAG}-hlld-characteristic-6th-weno", "C0", "--"),
              ("EGLM, weno-riemann HLLD", f"{TAG}-hlld-characteristic-6th-weno-eglm", "C1", "--"))
    fig, ax = plt.subplots(figsize=(7.2, 4.2), constrained_layout=True)
    for lab, d, colour, style in curves:
        h = np.loadtxt(ot / d / "orszag-tang-conservation_history.dat", skiprows=1)
        ax.plot(h[:, 1], (h[:, 6] - h[0, 6]) / h[0, 6], color=colour, ls=style, label=lab)
    ax.set_xlabel("t")
    ax.set_ylabel(r"$(\int E - \int E_0) / \int E_0$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    ax.set_title("Orszag-Tang vortex, 128²: drift of the total energy")
    fig.savefig(out / "eglm-energy.png", dpi=DPI)
    plt.close(fig)


def fig_order(out: Path, runs: Path) -> None:
    """MV-5: convergence of the four linear-wave families (1-D), the two schemes."""
    sys.path.insert(0, str(HERE / "mhd" / "linear-wave"))
    import linear_wave_oracle  # noqa: PLC0415

    ladder = (16, 32, 64)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True, sharey=True)
    for ax, (scheme, lab) in zip(axs, (("split", "weno (split)"), ("hlld", "weno-riemann HLLD")), strict=True):
        for wave, marker in (("fast", "o"), ("alfven", "s"), ("slow", "^"), ("entropy", "d")):
            eps = []
            for n in ladder:
                work = runs / f"linear-wave-{scheme}-{wave}-{n}"
                eps.append(linear_wave_oracle.error(work, int(read_ini(next(work.glob("*.ini")))["grid"]["ngc"])))
            orders = " / ".join(f"{math.log2(a / b):.2f}" for a, b in zip(eps[:-1], eps[1:], strict=True))
            ax.loglog(ladder, eps, marker + "-", ms=5, mfc="none", label=f"{wave}, orders {orders}")
        ref = [eps[0] * (ladder[0] / n) ** 5 for n in ladder]
        ax.loglog(ladder, ref, "k:", lw=1.0, label=r"$N^{-5}$")
        ax.set_xticks(ladder, [str(n) for n in ladder])
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        ax.set_xlabel("cells per wavelength")
        ax.set_title(lab)
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=8)
    axs[0].set_ylabel(r"$\epsilon$ after one period")
    fig.suptitle("MHD linear waves (Stone et al. 2008), amplitude $10^{-7}$: order of accuracy")
    fig.savefig(out / "linear-wave-order.png", dpi=DPI)
    plt.close(fig)


def fig_wedge_oblique(out: Path, runs: Path) -> None:
    """The oblique shock on a FOSSIL wedge (#170 4.1; make_doc_runs.sh wedge-oblique): the pressure of the finest level
    with the exact shock, and the errors of the shock angle and of p2/p1 against the cell size."""
    sys.path.insert(0, str(HERE / "wedge-oblique"))
    import wedge_oblique_oracle as wo  # noqa: PLC0415

    levels = [runs / f"wedge-L{lv}" for lv in (2, 3, 4)]
    ini = wo.read_ini(levels[0])
    gamma = float(ini["physics"]["cp"]) / float(ini["physics"]["cv"])
    beta_ex, p2_ex = wo.exact(1.96, 10.0, gamma)
    a = argparse.Namespace(apex=[0.1, 0.0], theta=10.0, window=[0.15, 0.45], margin=5.0)
    res = [wo.measure(r, a, beta_ex, p2_ex, 1.0, gamma) for r in levels]
    xs, ys, p, _, _ = wo.pressure_rows(wo.last_blocks(levels[-1]), gamma)
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13.0, 4.6), constrained_layout=True,
                                   gridspec_kw={"width_ratios": [1.6, 1.0]})
    im = ax0.imshow(p.T, origin="lower", extent=(xs[0], xs[-1], ys[0], ys[-1]), cmap="viridis", vmin=1.0, vmax=1.75)
    xw = np.array([0.1, 1.0])
    ax0.fill_between(xw, 0.0, np.tan(np.radians(10.0)) * (xw - 0.1), color="0.3", zorder=3)
    ax0.plot([0.1, 0.1 + 0.5 / np.tan(np.radians(beta_ex))], [0.0, 0.5], "w--", lw=1.0, label=f"exact shock {beta_ex:.2f}°")
    th = np.linspace(np.radians(10.0 + 5.0), np.radians(beta_ex - 5.0), 30)
    for r0 in (0.15, 0.45):
        ax0.plot(0.1 + r0 * np.cos(th), r0 * np.sin(th), "w:", lw=0.8)
    ax0.set_xlabel("x")
    ax0.set_ylabel("y")
    ax0.set_title("p / p1, finest level (dx = 1/512); dotted: the plateau window")
    ax0.legend(loc="upper left", fontsize=8)
    fig.colorbar(im, ax=ax0, shrink=0.8)
    dx = np.array([r["dx"] for r in res])
    eb = np.array([abs(r["beta"] - beta_ex) for r in res])
    ep = np.array([abs(r["p2"] - p2_ex) / p2_ex for r in res])
    ax1.loglog(dx, eb, "o-", label="|β − β_exact| (degrees)")
    ax1.loglog(dx, 100.0 * ep, "s-", label="|p2/p1 − exact| (%)")
    ax1.axhline(0.3, color="C0", ls=":", lw=0.8)
    ax1.axhline(1.0, color="C1", ls=":", lw=0.8)
    ax1.set_xlabel("dx")
    ax1.set_title("errors (dotted: the gates at the finest level)")
    ax1.legend(fontsize=8)
    fig.suptitle("Oblique shock on a FOSSIL wedge: Mach 1.96, 10° (exact β 40.145°, p2/p1 1.6963)")
    fig.savefig(out / "wedge-oblique.png", dpi=DPI)
    plt.close(fig)


def fig_taylor_maccoll_cone(out: Path, runs: Path) -> None:
    """The conical flow over a FOSSIL cone against Taylor-Maccoll (#170 4.2-4.3; make_doc_runs.sh cone-tm): the pressure
    on the cell layer next to the symmetry plane z = 0 with the TM shock, and the pressure along the generator: the
    near-wall cells, FLUME's wall loads (one sample per facet) and the TM value."""
    sys.path.insert(0, str(HERE / "cone-tm"))
    import cone_tm_oracle as co  # noqa: PLC0415
    from taylor_maccoll import solve  # noqa: PLC0415

    run = runs / "cone-L2"
    tm = solve(1.96, 22.5, 1.4)
    (xs, ys, zs), p, _, d = co.image(co.last_blocks(run), 1.4)
    th = np.radians(22.5)
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13.0, 4.8), constrained_layout=True)
    im = ax0.imshow(p[:, :, 0].T, origin="lower", extent=(xs[0], xs[-1], ys[0], ys[-1]), cmap="viridis", vmin=1.0,
                    vmax=2.2)
    xc = np.array([0.1, 1.0])
    ax0.fill_between(xc, 0.0, np.tan(th) * (xc - 0.1), color="0.3", zorder=3)
    ax0.plot([0.1, 0.1 + 0.5 / np.tan(np.radians(tm.beta))], [0.0, 0.5], "w--", lw=1.0,
             label=f"Taylor-Maccoll shock {tm.beta:.2f}°")
    ax0.set_xlabel("x")
    ax0.set_ylabel("y")
    ax0.set_title("p / p_inf next to the symmetry plane z = 0 (dx = 1/128)")
    ax0.legend(loc="upper left", fontsize=8)
    fig.colorbar(im, ax=ax0, shrink=0.8)
    xx, yy, zz = np.meshgrid(xs, ys, zs, indexing="ij")
    rr = np.hypot(yy, zz)
    big = np.hypot(xx - 0.1, rr)
    dist = big * np.sin(np.arctan2(rr, xx - 0.1) - th)
    foot = big * np.cos(np.arctan2(rr, xx - 0.1) - th)
    near = (dist > 0.5 * d[0]) & (dist <= 1.5 * d[0])
    ax1.plot(foot[near], p[near], ".", ms=1.5, color="C0", alpha=0.4, label="near-wall cells")
    csv = sorted(run.glob("*-solid_1-*.csv"))[-1]
    w = np.genfromtxt(csv, delimiter=",", names=True)
    sel = (w["found"] == 1) & (w["nx"] < 0.0)
    ax1.plot(np.hypot(w["x"][sel] - 0.1, np.hypot(w["y"][sel], w["z"][sel])), w["p"][sel], "s", ms=2.5, color="C1",
             label="wall loads: p per facet")
    ax1.axhline(tm.p_surface, color="k", ls="--", lw=1.0, label=f"Taylor-Maccoll {tm.p_surface:.4f}")
    gl = min((xs[-1] + 0.5 * d[0] - 0.1) / np.cos(th), min(ys[-1], zs[-1]) / np.sin(th))
    for f in (0.2, 0.8):
        ax1.axvline(f * gl, color="0.5", ls=":", lw=0.8)
    ax1.set_xlim(0.0, gl)
    ax1.set_ylim(1.8, 2.2)
    ax1.set_xlabel("distance from the tip along the generator")
    ax1.set_ylabel("p / p_inf")
    ax1.set_title("surface pressure (dotted: the middle 60 % checked)")
    ax1.legend(fontsize=8, loc="lower right")
    fig.suptitle("Taylor-Maccoll cone on a FOSSIL STL: 22.5°, Mach 1.96 (Album fig. 257)")
    fig.savefig(out / "taylor-maccoll-cone.png", dpi=DPI)
    plt.close(fig)


def fig_album_fig241(out: Path, runs: Path) -> None:
    """Album fig. 241 on a FOSSIL wedge (#170 5.2; the kept runs of iris/scripts/fig241_check.sh as runs/fig241-ms<Ms>):
    numerical shadowgraphs (iris/scripts/shadowgraph.py) of the three Mach numbers of D6 at three moments each: the shock on
    the face (Mach reflection), past the base, the base vortices grown."""
    from matplotlib.patches import Polygon  # noqa: PLC0415

    sys.path.insert(0, str(HERE.parents[3] / "iris" / "scripts"))
    import shadowgraph as sg  # noqa: PLC0415

    machs = ("1.3", "1.5", "2.0")
    fig, axes = plt.subplots(3, 3, figsize=(13.0, 9.2), constrained_layout=True)
    for row, ms in enumerate(machs):
        run = runs / f"fig241-ms{ms}"
        steps = sg.steps(run)
        poly = sg.body_polygons(run / "wedge.loop", [0, 1], [])[0]
        for col, frac in enumerate((0.4, 0.7, 1.0)):
            st = steps[min(len(steps) - 1, round(frac * (len(steps) - 1)))]
            img, ext, _ = sg.image_of_run(run, st, "shadowgraph", "z", [])
            shown = -img
            m = float(np.percentile(np.abs(shown), 99.0))
            ax = axes[row, col]
            ax.imshow(shown.T, origin="lower", extent=ext, cmap="gray", vmin=-m, vmax=m, interpolation="nearest")
            ax.add_patch(Polygon(poly, closed=True, fc="0.15", ec="0.15"))
            ax.set_xlim(-0.6, 2.6)
            ax.set_ylim(-1.5, 1.5)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(f"Ms {ms}, step {st}", fontsize=9)
    fig.suptitle("Album fig. 241 on a FOSSIL wedge (54.4°): numerical shadowgraphs, level 6 (dx = 1/256)")
    fig.savefig(out / "album-fig241.png", dpi=DPI)
    plt.close(fig)


def fig_fossil_bodies(out: Path, runs: Path) -> None:  # noqa: ARG001
    """The FOSSIL bodies of #170 (src/tests/flume/geometry/make_bodies.py, default set at sagitta 2e-3): the 2-D curves
    and the 3-D STL facets, with their element counts. No run needed: the bodies are generated on the fly."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: PLC0415

    sys.path.insert(0, str(HERE.parents[1] / "flume" / "geometry"))
    import make_bodies  # noqa: PLC0415

    base = vars(make_bodies.parser().parse_args([]))
    fig = plt.figure(figsize=(13.0, 7.2), constrained_layout=True)
    for i, (body, params) in enumerate(make_bodies.DEFAULTS.items()):
        ns = argparse.Namespace(**{**base, **params})
        kind, data, _, sagitta, _ = make_bodies.BODIES[body](ns)
        if kind == "curve":
            ax = fig.add_subplot(2, 3, i + 1)
            loop = np.vstack([data, data[:1]])
            ax.fill(loop[:, 0], loop[:, 1], fc="0.8", ec="k", lw=1.0)
            ax.plot(data[:, 0], data[:, 1], "k.", ms=4)
            ax.set_aspect("equal")
            ax.set_xlabel("x")
            ax.set_ylabel("y")
            ax.set_title(f"{body}: {len(data)} segments, sagitta {sagitta:.1e}")
        else:
            ax = fig.add_subplot(2, 3, i + 1, projection="3d")
            nrm = np.cross(data[:, 1] - data[:, 0], data[:, 2] - data[:, 0])
            nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
            shade = 0.45 + 0.5 * np.clip(nrm @ np.array([0.3, -0.5, 0.8]), 0.0, 1.0)
            ax.add_collection3d(Poly3DCollection(data, facecolors=plt.cm.gray(shade), edgecolors="k", linewidths=0.15))
            lo, hi = data.reshape(-1, 3).min(axis=0), data.reshape(-1, 3).max(axis=0)
            ctr, half = 0.5 * (lo + hi), 0.5 * float(np.max(hi - lo))
            ax.set_xlim(ctr[0] - half, ctr[0] + half)
            ax.set_ylim(ctr[1] - half, ctr[1] + half)
            ax.set_zlim(ctr[2] - half, ctr[2] + half)
            ax.set_box_aspect((1, 1, 1))
            ax.view_init(elev=22, azim=-62)
            ax.set_axis_off()
            ax.set_title(f"{body}: {len(data)} facets, sagitta {sagitta:.1e}")
    fig.suptitle("FOSSIL bodies of the FLUME immersed-solid cases (make_bodies.py, sagitta target 2e-3)")
    fig.savefig(out / "fossil-bodies.png", dpi=DPI)
    plt.close(fig)


def fossil_flow_report(path: Path) -> dict:
    """Parse a report of fossil_flow_oracle.py (#170 G2): the coarser runs (facet size, flipped centres, L1 from the
    reference), the reference, the fitted order and the analytic twin's difference."""
    out = {"runs": [], "reference": None, "fit": None, "analytic": None}
    run_re = re.compile(r"^(\S+): (\d+) facets, l ([\d.e+-]+), sagitta ([\d.e+-]+), flipped centres (\d+);")
    for line in path.read_text().splitlines():
        m = run_re.match(line)
        if m:
            row = {"name": m[1], "facets": int(m[2]), "l": float(m[3]), "sagitta": float(m[4]), "flips": int(m[5])}
            d = re.search(r"L1\(rho - reference\) ([\d.e+-]+)", line)
            if d:
                row["l1"] = float(d[1])
                out["runs"].append(row)
            else:
                out["reference"] = row
        elif line.startswith("convergence over the flip-free runs"):
            out["fit"] = float(re.search(r"fitted order in l ([\d.e+-]+)", line)[1])
        elif line.startswith("analytic twin"):
            out["analytic"] = float(re.search(r"L1\(rho\) ([\d.e+-]+)", line)[1])
    return out


def fig_fossil_flow(out: Path, runs: Path) -> None:
    """G2 of #170: the L1 density difference of each faceting from the finest one against the facet size, for the
    circle (N-gon curves) and the sphere (icospheres), from the oracle reports in <runs>/fossil-flow/ (make_doc_runs.sh
    fossil-flow; the sphere's from medooza). Filled: the facetings that flip no cell centre, over which the order is
    fitted; open: those that flip centres (inside the analytic body, outside the faceted one)."""
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 4.8), constrained_layout=True)
    for ax, (kind, title) in zip(axs, (("circle", "circle (N-gon curves)"), ("sphere", "sphere (icospheres, 128$^3$)")),
                                 strict=True):
        path = runs / "fossil-flow" / f"{kind}.txt"
        if not path.is_file():
            ax.text(0.5, 0.5, f"no report: {path}", ha="center", va="center", transform=ax.transAxes)
            ax.set_axis_off()
            continue
        rep = fossil_flow_report(path)
        rows = rep["runs"]
        free = [r for r in rows if r["flips"] == 0]
        flip = [r for r in rows if r["flips"] > 0]
        ax.loglog([r["l"] for r in free], [r["l1"] for r in free], "ko", ms=7, label="no centre flipped")
        if flip:
            ax.loglog([r["l"] for r in flip], [r["l1"] for r in flip], "s", mfc="none", mec="tab:red", ms=8,
                      label="centres flipped")
            for r in flip:
                ax.annotate(f"{r['flips']} flipped", (r["l"], r["l1"]), textcoords="offset points", xytext=(6, -12),
                            fontsize=8, color="tab:red")
        if len(free) >= 2:
            lf, df = np.log([r["l"] for r in free]), np.log([r["l1"] for r in free])
            k, c = np.polyfit(lf, df, 1)
            xs = np.exp(np.linspace(lf.min(), lf.max(), 2))
            ax.loglog(xs, np.exp(c) * xs**k, "k-", lw=1.0, label=f"fit over the filled points: order {k:.2f}")
            x0, y0 = free[-1]["l"], free[-1]["l1"]
            xg = np.array([x0, x0 * 8.0])
            ax.loglog(xg, y0 * xg / x0, "--", color="0.5", lw=1.0, label="first order")
        if rep["analytic"] is not None:
            ax.axhline(rep["analytic"], color="tab:blue", ls=":", lw=1.2, label="analytic twin vs reference")
        for r in rows:
            ax.annotate(str(r["facets"]), (r["l"], r["l1"]), textcoords="offset points", xytext=(6, 4), fontsize=8)
        ref = rep["reference"]
        ax.set_title(f"{title}: reference {ref['facets']} facets" if ref else title)
        ax.set_xlabel("facet size l")
        ax.set_ylabel("L1(rho - reference)")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=8)
    fig.suptitle("FOSSIL solids in a flow (#170 G2): the faceting error of the density, last checkpoint")
    fig.savefig(out / "fossil-flow-convergence.png", dpi=DPI)
    plt.close(fig)


def fig_ghosts(out: Path, runs: Path) -> None:  # noqa: ARG001
    """GP: every face and edge ghost of the step forest on a linear field, its error before and after #65 P0.

    The "before" run is the same probe built from 3f51451d (the inward diagonal copy at the realm edges), kept as
    ghosts/work-before-p0-np2-step; the "after" run is `ghosts/check.sh --cases step --np 2 --keep`.
    """
    sys.path.insert(0, str(HERE / "ghosts"))
    import ghost_probe  # noqa: PLC0415

    cases = (("before #65 P0: realm edges held an inward diagonal copy", HERE / "ghosts" / "work-before-p0-np2-step"),
             ("after: realm edges compose the conditions of the faces", HERE / "ghosts" / f"{TAG}-step"))
    floor = 1.0e-16
    norm = mpl.colors.LogNorm(vmin=floor, vmax=1.0)
    fig, axs = plt.subplots(2, 2, figsize=(12.5, 7.6), constrained_layout=True, gridspec_kw={"width_ratios": (2.4, 1)})
    sc = None
    for row, (title, work) in enumerate(cases):
        groups = ghost_probe.probe(work)
        pts = np.array([(c[0], c[1], max(err, floor)) for (cls, _), rows in groups.items()
                        for err, _, _, _, c in rows if cls in ("face", "edge")])
        order = np.argsort(pts[:, 2])  # largest errors drawn last, on top
        worst = pts[:, 2].max()
        views = ((-0.05, 3.05, -0.05, 1.05, 2.0), (0.45, 0.75, -0.04, 0.34, 14.0))  # x0, x1, y0, y1, marker size
        for col, (x0, x1, y0, y1, size) in enumerate(views):
            ax = axs[row, col]
            sc = ax.scatter(pts[order, 0], pts[order, 1], c=pts[order, 2], s=size, marker="s", cmap="inferno_r",
                            norm=norm, linewidths=0)
            ax.add_patch(Rectangle((0.6, 0.0), 2.4, 0.2, fill=True, fc="0.85", ec="k", lw=0.8, zorder=0))
            for x, y in (((0.0, 0.6), (0.2, 0.2)), ((0.6, 0.6), (0.2, 1.0))):
                ax.plot(x, y, "c--", lw=0.8)  # inter-realm seams
            ax.add_patch(Rectangle((0.0, 0.0), 0.6, 1.0, fill=False, ec="k", lw=0.8))
            ax.add_patch(Rectangle((0.6, 0.2), 2.4, 0.8, fill=False, ec="k", lw=0.8))
            ax.set_xlim(x0, x1)
            ax.set_ylim(y0, y1)
            ax.set_aspect("equal")
            ax.set_xlabel("x")
            ax.set_ylabel("y")
        axs[row, 0].set_title(f"{title}: max {worst:.1e}")
        axs[row, 1].set_title("zoom: the step corner of realm A")
    fig.colorbar(sc, ax=axs, label="error of a face or edge ghost, relative to the field scale (0 shown as 1e-16)",
                 shrink=0.8)
    fig.suptitle("Ghost probe GP on the Woodward-Colella step forest (N = 80, refined boxes, 2 ranks): linear field")
    fig.savefig(out / "ghosts.png", dpi=DPI)
    plt.close(fig)


def fig_viscous(out: Path, runs: Path) -> None:  # noqa: ARG001
    """VV-1 to VV-5: convergence of the Navier-Stokes and Ohmic legs, and Becker's shock against the exact profile."""
    sys.path.insert(0, str(HERE / "viscous"))
    import profiles  # noqa: PLC0415
    import waves  # noqa: PLC0415

    vdir = HERE / "viscous"
    fig, axs = plt.subplots(1, 3, figsize=(16.5, 4.6), constrained_layout=True)
    legs = (("VV-1 shear x, order 4", "o-", waves.run_error, "shear-x-o4", (32, 64, 128)),
            ("VV-1 shear x, order 2", "s-", waves.run_error, "shear-x-o2", (32, 64, 128)),
            ("VV-1 shear 45°, order 4", "d-", waves.run_error, "shear-xy-o4", (24, 48, 96)),
            ("VV-2 acoustic, order 4", "^-", waves.run_error, "acoustic-x-o4", (32, 64, 128)),
            ("VV-3 Couette (T), order 4", "v-", profiles.run_error, "couette-o4", (32, 64, 128)),
            ("VV-4 Becker M=2, order 4", "x-", profiles.run_error, "becker-m2-o4", (64, 128, 256)),
            ("VV-4 Becker M=3, order 4", "+-", profiles.run_error, "becker-m3-o4", (64, 128, 256)))
    for lab, fmt, fn, name, ns in legs:
        res = [fn(vdir / f"{TAG}-{name}-n{n}") for n in ns]
        err = [r[2] if name.startswith("couette") else r[1] for r in res]
        axs[0].loglog([r[0] for r in res], np.array(err) / err[0], fmt, mfc="none", label=lab)
    mhd = (("VV-5 Ohmic x, order 4", "o-", "ohmic-x-o4", (32, 64, 128)),
           ("VV-5 Ohmic x, order 2", "s-", "ohmic-x-o2", (32, 64, 128)),
           ("VV-5 Ohmic 45°, order 4", "d-", "ohmic-xy-o4", (24, 48, 96)),
           ("VV-5 Alfvén, $\\mu$ and $\\eta$, order 4", "^-", "alfven-x-o4", (32, 64, 128)),
           ("VV-5 acoustic on MHD, B = 0, order 4", "v-", "acoustic-mhd-x-o4", (32, 64, 128)))
    for lab, fmt, name, ns in mhd:
        res = [waves.run_error(vdir / f"{TAG}-{name}-n{n}") for n in ns]
        err = [r[1] for r in res]
        axs[1].loglog([r[0] for r in res], np.array(err) / err[0], fmt, mfc="none", label=lab)
    n = np.array([24.0, 256.0])
    for ax, title in ((axs[0], "Navier-Stokes convergence (CPU, 2 ranks)"),
                      (axs[1], "Ohmic (MHD) convergence (CPU, 2 ranks)")):
        ax.loglog(n, (24 / n) ** 4, "k:", label="order 4")
        ax.loglog(n, (24 / n) ** 2, "k--", label="order 2")
        ax.set_xlabel("cells along the wave or profile")
        ax.set_ylabel("RMS error / coarsest RMS error")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=7)
        ax.set_title(title)
    for mach, color in ((2, "C0"), (3, "C3")):
        for n, mk in ((64, "o"), (256, ".")):
            work = vdir / f"{TAG}-becker-m{mach}-o4-n{n}"
            ini = read_ini(work / "input.ini")
            _, xs, q = profile(work, int(ini["grid"]["ngc"]), EULER)
            u = q[1] / q[0]
            mu = float(ini["physics"]["viscosity"])
            ue, u1, u2 = profiles.becker_u(xs, float(mach), mu)
            axs[2].plot(xs, (u - u2) / (u1 - u2), mk, color=color, ms=4 if n == 64 else 2, mfc="none",
                        label=f"M = {mach}, {n} cells")
        xx = np.linspace(-0.1, 0.1, 801)
        ue, u1, u2 = profiles.becker_u(xx, float(mach), mu)
        axs[2].plot(xx, (ue - u2) / (u1 - u2), "-", color=color, lw=0.9, label=f"M = {mach}, $\\mu$ = {mu}, Becker")
    axs[2].set_xlim(-0.06, 0.06)
    axs[2].set_xlabel("x")
    axs[2].set_ylabel(r"$(u - u_2)/(u_1 - u_2)$")
    axs[2].grid(alpha=0.3)
    axs[2].legend(fontsize=7)
    axs[2].set_title("VV-4: Becker's shock, Pr = 3/4")
    fig.savefig(out / "viscous.png", dpi=DPI)
    plt.close(fig)


def fig_viscous_fields(out: Path, runs: Path) -> None:  # noqa: ARG001
    """VV-1 and VV-8 in 2-D: the diagonal shear wave and its pointwise error on a uniform grid, then the error maps of
    the shear and Ohmic waves on the quadtree refined 2:1 in its centre (where the seam error lives)."""
    sys.path.insert(0, str(HERE / "viscous"))
    import waves  # noqa: PLC0415

    vdir = HERE / "viscous"

    def wave_blocks(name: str) -> tuple[list[dict], callable, callable]:
        work = vdir / f"{TAG}-{name}"
        ini = read_ini(work / "input.ini")
        mode, k, n, coef, _ = waves.linear_solution(ini)
        bl = first_plane(blocks(work, int(ini["grid"]["ngc"]), ("r", "ru", "rv", "bx", "by")))

        def measured(b: dict) -> np.ndarray:
            f = {key: v[:, :, 0] for key, v in b["f"].items()}
            if mode == "magnetic":
                return -n[1] * f["bx"] + n[0] * f["by"]
            return (-n[1] * f["ru"] + n[0] * f["rv"]) / f["r"]

        def error(b: dict) -> np.ndarray:
            nx, ny = b["f"]["r"].shape[:2]
            xc = b["lo"][0] + (np.arange(nx) + 0.5) * b["d"][0]
            yc = b["lo"][1] + (np.arange(ny) + 0.5) * b["d"][1]
            xx, yy = np.meshgrid(xc, yc, indexing="ij")
            exact = np.real(coef * np.exp(1j * k * (n[0] * xx + n[1] * yy)))
            return np.abs(measured(b) - exact)

        return bl, measured, error

    def error_map(ax, bl: list[dict], error, title: str) -> None:  # noqa: ANN001
        vals = [error(b) for b in bl]
        hi = max(float(v.max()) for v in vals)
        norm = mpl.colors.LogNorm(vmin=hi * 1.0e-4, vmax=hi)
        im = None
        for b, v in zip(bl, vals, strict=True):
            nx, ny = v.shape
            xe = b["lo"][0] + np.arange(nx + 1) * b["d"][0]
            ye = b["lo"][1] + np.arange(ny + 1) * b["d"][1]
            im = ax.pcolormesh(xe, ye, np.maximum(v, hi * 1.0e-4).T, cmap="viridis", norm=norm, shading="flat")
            ax.add_patch(Rectangle((xe[0], ye[0]), xe[-1] - xe[0], ye[-1] - ye[0], fill=False, lw=0.4, ec="w"))
        ax.set_aspect("equal")
        fig.colorbar(im, ax=ax, label="|error|", shrink=0.85)
        ax.set_title(title, fontsize=9)

    fig, axs = plt.subplots(2, 2, figsize=(11.5, 10.5), constrained_layout=True)
    bl, measured, error = wave_blocks("shear-xy-o4-n96")
    im = field_map(axs[0, 0], bl, measured, cmap="RdBu_r", outline=True)
    fig.colorbar(im, ax=axs[0, 0], label=r"$u_t$", shrink=0.85)
    axs[0, 0].set_title(r"VV-1 shear wave at 45$^\circ$, uniform 96$^2$, $\mu$ = 0.01, t = 0.1", fontsize=9)
    error_map(axs[0, 1], bl, error, "VV-1 pointwise error, uniform 96$^2$ (4th order, smooth)")
    bl, _, error = wave_blocks("seam-shear-o4-n48")
    error_map(axs[1, 0], bl, error, "VV-8 shear error, 48$^2$ with the centre refined 2:1 (96$^2$ cells)")
    bl, _, error = wave_blocks("seam-ohmic-o4-n48")
    error_map(axs[1, 1], bl, error, r"VV-8 Ohmic error ($\eta$ = 0.01, mhd-none), same grid")
    for ax in axs.flat:
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    fig.savefig(out / "viscous-fields.png", dpi=DPI)
    plt.close(fig)


def fig_couette(out: Path, runs: Path) -> None:  # noqa: ARG001
    """VV-3 in 2-D: the Couette channel (u and T fields, profiles against the exact ones) and where its error lives."""
    sys.path.insert(0, str(HERE / "viscous"))
    import profiles  # noqa: PLC0415

    vdir = HERE / "viscous"
    c = profiles.COUETTE
    k = c["mu"] * profiles.GAMMA / (profiles.GAMMA - 1.0) / c["prandtl"]

    def exact(y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return c["U"] * y / c["H"], c["Tw"] + c["mu"] * c["U"] ** 2 / (k * c["H"]) * (y - y**2 / (2.0 * c["H"]))

    def channel(n: int) -> list[dict]:
        work = vdir / f"{TAG}-couette-o4-n{n}"
        bl = first_plane(blocks(work, int(read_ini(work / "input.ini")["grid"]["ngc"]), ("r", "ru", "rE")))
        for b in bl:
            f = {key: v[:, :, 0] for key, v in b["f"].items()}
            u = f["ru"] / f["r"]
            ny = u.shape[1]
            y = np.broadcast_to(b["lo"][1] + (np.arange(ny) + 0.5) * b["d"][1], u.shape)
            ue, te = exact(y)
            b["u"], b["T"] = u / c["U"], (profiles.GAMMA - 1.0) * (f["rE"] - 0.5 * f["r"] * u**2) / f["r"] / c["Tw"]
            b["eu"], b["eT"], b["y"] = np.abs(b["u"] - ue / c["U"]), np.abs(b["T"] - te / c["Tw"]), y
        return bl

    def log_map(ax, bl: list[dict], key: str, label: str, title: str) -> None:  # noqa: ANN001
        hi = max(float(b[key].max()) for b in bl)
        norm = mpl.colors.LogNorm(vmin=hi * 1.0e-4, vmax=hi)
        im = None
        for b in bl:
            nx, ny = b[key].shape
            xe = b["lo"][0] + np.arange(nx + 1) * b["d"][0]
            ye = b["lo"][1] + np.arange(ny + 1) * b["d"][1]
            im = ax.pcolormesh(xe, ye, np.maximum(b[key], hi * 1.0e-4).T, cmap="viridis", norm=norm, shading="flat")
            ax.add_patch(Rectangle((xe[0], ye[0]), xe[-1] - xe[0], ye[-1] - ye[0], fill=False, lw=0.3, ec="w"))
        fig.colorbar(im, ax=ax, label=label, shrink=0.85)
        ax.set_title(title, fontsize=9)

    fig, axs = plt.subplots(2, 3, figsize=(15.5, 9.5), constrained_layout=True)
    bl = channel(64)
    for ax, key, label, cmap in ((axs[0, 0], "u", "$u/U$", "viridis"), (axs[0, 1], "T", "$T/T_w$", "magma")):
        im = field_map(ax, bl, lambda b, key=key: b[key], cmap=cmap, outline=True)
        fig.colorbar(im, ax=ax, label=label, shrink=0.85)
        ax.set_title(f"{label}, 64 cells across the channel, t = 0.2", fontsize=9)
    log_map(axs[1, 0], bl, "eu", "$|u - u_e|/U$", "pointwise error of $u$ (64 cells)")
    log_map(axs[1, 1], bl, "eT", "$|T - T_e|/T_w$", "pointwise error of $T$ (64 cells)")
    for ax in (axs[0, 0], axs[0, 1], axs[1, 0], axs[1, 1]):
        ax.set_aspect("equal")
        ax.set_xlabel("x (periodic)")
        ax.set_ylabel("y")
        ax.axhline(0.0, color="c", lw=3)
        ax.axhline(1.0, color="orange", lw=3)
    axs[0, 0].text(0.5, 0.03, "isothermal wall at rest", ha="center", color="c", fontsize=8, transform=axs[0, 0].transAxes)
    axs[0, 0].text(0.5, 0.93, "adiabatic wall moving at U", ha="center", color="orange", fontsize=8,
                   transform=axs[0, 0].transAxes)
    # profiles at 32 cells against the exact solution, and the x-averaged temperature error at every resolution
    yy = np.linspace(0.0, c["H"], 201)
    ue, te = exact(yy)
    ax = axs[0, 2]
    b32 = channel(32)
    ys = np.concatenate([b["y"][0] for b in b32 if b["lo"][0] < 1.0e-12])
    us = np.concatenate([b["u"][0] for b in b32 if b["lo"][0] < 1.0e-12])
    ts = np.concatenate([b["T"][0] for b in b32 if b["lo"][0] < 1.0e-12])
    ax.plot(ue / c["U"], yy, "C0-", lw=1, label="$u/U$ exact")
    ax.plot(us, ys, "C0o", ms=3, mfc="none", label="$u/U$, 32 cells")
    ax2 = ax.twiny()
    ax2.plot(te / c["Tw"], yy, "C3-", lw=1, label="$T/T_w$ exact")
    ax2.plot(ts, ys, "C3s", ms=3, mfc="none", label="$T/T_w$, 32 cells")
    ax.set_xlabel("$u/U$", color="C0")
    ax2.set_xlabel("$T/T_w$", color="C3")
    ax.set_ylabel("y")
    ax.legend(loc="upper left", fontsize=7)
    ax2.legend(loc="lower right", fontsize=7)
    ax = axs[1, 2]
    for n, fmt in ((32, "o-"), (64, "s-"), (128, "^-")):
        rows: dict[float, list[float]] = {}
        for b in channel(n):
            for y, e in zip(b["y"][0], b["eT"].mean(axis=0), strict=True):
                rows.setdefault(round(float(y), 12), []).append(float(e))
        y = np.array(sorted(rows))
        ax.semilogy(y, [np.mean(rows[v]) for v in y], fmt, ms=3, mfc="none", label=f"{n} cells")
    ax.set_xlabel("y")
    ax.set_ylabel(r"$|T - T_e|/T_w$, averaged along x")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7)
    ax.set_title("the error enters at the isothermal wall (2nd-order mirror) and diffuses in;\n"
                 "the moving adiabatic wall's mirror is exact", fontsize=9)
    fig.suptitle("VV-3: compressible Couette flow, $\\mu$ = 0.01, Pr = 0.75, order-4 fluxes (CPU, 2 ranks)")
    fig.savefig(out / "couette.png", dpi=DPI)
    plt.close(fig)


def fig_regrid(out: Path, runs: Path) -> None:  # noqa: ARG001
    """AV (#74 P4): runtime regridding. The tracked vortex (base N = 32, finest N = 128) at t = 0.2 with its blocks and
    its pointwise density error against the exact solution, and the tracked field loop (GLM, N = 64 to 128) at t = 1
    with its blocks: the refined blocks follow the vortex core and the loop edge."""
    sys.path.insert(0, str(HERE / "vortex"))
    import vortex_oracle  # noqa: PLC0415

    vortex = HERE / "regrid" / "work-adam_flume_cpu-av2-tracked"
    loop = HERE / "regrid" / "work-adam_flume_cpu-av4-glm-tracked"
    ini_v, ini_l = read_ini(vortex / "vortex-av.ini"), read_ini(loop / "field-loop.ini")
    bl_v = first_plane(blocks(vortex, int(ini_v["grid"]["ngc"]), EULER))
    bl_l = first_plane(blocks(loop, int(ini_l["grid"]["ngc"]), MHD))
    oracle_ini = vortex_oracle.read_ini(vortex / "vortex-av.ini")

    def error(b: dict) -> np.ndarray:
        r = b["f"]["r"][:, :, 0]
        xc = b["lo"][0] + (np.arange(r.shape[0]) + 0.5) * b["d"][0]
        yc = b["lo"][1] + (np.arange(r.shape[1]) + 0.5) * b["d"][1]
        xx, yy = np.meshgrid(xc, yc, indexing="ij")
        return np.log10(np.abs(r - vortex_oracle.exact_density(xx, yy, oracle_ini)) + 1e-12)

    fig, axs = plt.subplots(1, 3, figsize=(17, 4.8), constrained_layout=True)
    im = field_map(axs[0], bl_v, lambda b: b["f"]["r"][:, :, 0], outline=True)
    fig.colorbar(im, ax=axs[0], label=r"$\rho$", shrink=0.85)
    axs[0].set_title(f"tracked vortex, t = 0.2: density, {len(bl_v)} blocks (uniform 128: 64)")
    im = field_map(axs[1], bl_v, error, cmap="magma", outline=True)
    fig.colorbar(im, ax=axs[1], label=r"$\log_{10}|\rho - \rho_{exact}|$", shrink=0.85)
    axs[1].set_title("its pointwise density error")
    im = field_map(axs[2], bl_l, lambda b: plane(b, gamma_of(ini_l), "pb"), outline=True)
    fig.colorbar(im, ax=axs[2], label=r"$|B|^2/2$", shrink=0.85)
    axs[2].set_title(f"tracked field loop (GLM), t = 1: {len(bl_l)} blocks (uniform 128: 64)")
    for ax in axs:
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    fig.suptitle("Runtime regridding: the refined blocks follow the vortex and the loop edge (regrid every 5 steps)")
    fig.savefig(out / "regrid.png", dpi=DPI)
    plt.close(fig)


def gravity_oracle():  # noqa: ANN201
    """Import gravity/atmosphere_oracle.py (the GV checks, #73), whose measures the gravity figures reuse."""
    sys.path.insert(0, str(HERE / "gravity"))
    import atmosphere_oracle  # noqa: PLC0415

    return atmosphere_oracle


FLOOR = 1e-18  # an exact zero on a log axis


def fig_gravity_atmospheres(out: Path, runs: Path) -> None:
    """GV (G0): the isothermal and polytropic atmospheres of iso2d and poly2d (g = (0, -1), N = 32, CPU, 2 ranks) after
    one negligible step with poisoned ghosts: interior cells and the `hydrostatic` ghosts against the analytic profile,
    and their relative error. The ghosts beyond a polytropic face follow the isothermal extension of the boundary cell
    (the rule of the `hydrostatic` boundary), so that is their reference."""
    ao = gravity_oracle()
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    for case, color in (("iso2d", "C0"), ("poly2d", "C3")):
        work = runs / case
        ini = ao.read_ini(work)
        atm = ao.Atmosphere(ini)
        ngc = int(ini["grid"]["ngc"])
        pts = {"interior": [], "ghost": []}
        for path in last_files(work):
            with h5py.File(path, "r") as h5:
                for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                    origin, d = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                    a = {n: h5[f"{blk}-{n}"][()].transpose(2, 1, 0) for n in EULER}
                    nx, ny = a["r"].shape[:2]
                    k = ngc if a["r"].shape[2] > 2 * ngc else 0
                    for i in range(ngc, nx - ngc):
                        for j in range(ny):
                            y = origin[1] + (j + 0.5) * d[1]
                            inside = ngc <= j < ny - ngc
                            if not inside and 0.0 < y < 1.0:
                                continue  # a ghost of a block interface
                            q = {n: float(v[i, j, k]) for n, v in a.items()}
                            rho = q["r"]
                            p = (atm.gamma - 1.0) * (q["rE"] - 0.5 * (q["ru"] ** 2 + q["rv"] ** 2) / rho)
                            c = np.array([origin[0] + (i + 0.5) * d[0], y, 0.0])
                            if inside:
                                re, pe = atm.state(c)
                            else:  # the isothermal extension of the boundary cell
                                c1 = c.copy()
                                c1[1] = 0.5 * d[1] if y < 0.0 else 1.0 - 0.5 * d[1]
                                r1, p1 = atm.state(c1)
                                re = r1 * math.exp(atm.g[1] * (y - c1[1]) * r1 / p1)
                                pe = re * p1 / r1
                            err = max(abs(rho / re - 1.0), abs(p / pe - 1.0))
                            pts["interior" if inside else "ghost"].append((y, rho, p, err))
        ys = np.linspace(0.0, 1.0, 200)
        prof = np.array([atm.state(np.array([0.0, y, 0.0])) for y in ys])
        label = "isothermal" if case == "iso2d" else f"polytropic G = {atm.G:g}"
        axs[0].plot(ys, prof[:, 0], "-", color=color, lw=1, label=rf"$\rho$ exact, {label}")
        axs[0].plot(ys, prof[:, 1], "--", color=color, lw=1, label=rf"$p$ exact, {label}")
        for kind, mk in (("interior", "."), ("ghost", "x")):
            v = np.array(pts[kind])
            axs[0].plot(v[:, 0], v[:, 1], mk, color=color, ms=3)
            axs[0].plot(v[:, 0], v[:, 2], mk, color=color, ms=3)
            axs[1].semilogy(v[:, 0], np.maximum(v[:, 3], FLOOR), mk, color=color, ms=4,
                            label=f"{case}, {kind} ({len(v)} cells), max {v[:, 3].max():.1e}")
    axs[0].axvspan(-0.2, 0.0, color="0.9")
    axs[0].axvspan(1.0, 1.2, color="0.9")
    axs[0].set_xlim(-0.14, 1.14)
    axs[0].set_xlabel("y (shaded: the hydrostatic ghosts)")
    axs[0].set_ylabel(r"$\rho$, $p$ (dots: interior, crosses: ghosts)")
    axs[0].legend(fontsize=7)
    axs[0].set_title("the atmospheres and their hydrostatic ghosts (beyond a polytropic face: the isothermal\n"
                     "extension of the boundary cell, the rule of the boundary)", fontsize=10)
    axs[1].set_xlabel("y")
    axs[1].set_ylabel(r"$\max(|\rho/\rho_e - 1|, |p/p_e - 1|)$")
    axs[1].grid(alpha=0.3, which="both")
    axs[1].legend(fontsize=7)
    axs[1].set_title("relative error against the analytic profile (exact zero drawn at 1e-18)")
    fig.suptitle("GV (G0): stratified atmospheres under g = (0, -1), N = 32, ghosts filled in RK-stage order "
                 "(CPU, 2 ranks)")
    fig.savefig(out / "gravity-atmospheres.png", dpi=DPI)
    plt.close(fig)


def fig_gravity_force(out: Path, runs: Path) -> None:
    """GV (G1, G2a): the force. Free fall in a periodic box (freefall2d: rho v against rho g t, and its error), the
    energy budget of the closed boxes (box2d, box2d-mhd: mass, E + rho Phi and W over time) and the box2d density after
    the gas has fallen onto the bottom wall."""
    ao = gravity_oracle()
    fig, axs = plt.subplots(1, 3, figsize=(18, 4.8), constrained_layout=True)
    work = runs / "freefall2d"
    ini = ao.read_ini(work)
    atm = ao.Atmosphere(ini)
    rows = []
    for _, (t, paths) in sorted(ao.checkpoints(work).items()):
        mom = [q["rv"] for _, _, q in ao.interior(ini, paths)]
        exact = atm.rho1 * atm.g[1] * t
        err = max(abs(m - exact) for m in mom) / abs(exact) if t > 0.0 else 0.0
        rows.append((t, float(np.mean(mom)), err))
    r = np.array(rows)
    ax = axs[0]
    ax.plot(r[:, 0], r[:, 1], "o", ms=5, mfc="none", label=r"FLUME $\rho v$ (mean over the cells)")
    ax.plot(r[:, 0], atm.rho1 * atm.g[1] * r[:, 0], "-", lw=1, label=r"exact $\rho g t$")
    ax.set_xlabel("t")
    ax.set_ylabel(r"$\rho v$")
    ax.legend(fontsize=7, loc="lower left")
    ax2 = ax.twinx()
    ax2.semilogy(r[1:, 0], np.maximum(r[1:, 2], FLOOR), "s-", color="C3", ms=3, lw=0.8)
    ax2.set_ylabel(r"$\max |\rho v - \rho g t| / |\rho g t|$", color="C3")
    ax.set_title("GV-1 free fall, every face periodic")
    ax = axs[1]
    for case, ls in (("box2d", "-"), ("box2d-mhd", "--")):
        e = np.array(ao.energy_rows(runs / case))
        t, m, ee, w, b = e[:, 1], e[:, 2], e[:, 3], e[:, 4], e[:, 5]
        tot, wtot = ee + w, ee + w + b
        for val, name, color in ((m, "mass", "C0"), (tot, r"$E + \rho\Phi$", "C1"), (wtot, "W", "C2")):
            ax.semilogy(t, np.maximum(np.abs(val - val[0]) / abs(val[0]), FLOOR), ls, color=color,
                        label=f"{name}, {case}")
    ax.set_xlabel("t")
    ax.set_ylabel("relative drift")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7, ncol=2)
    ax.set_title("GV-3 closed boxes: W is the invariant, E + ρΦ differs by\nthe O(Δx²) wall-row term of the "
                 "fourth-order source")
    work = runs / "box2d"
    ini = ao.read_ini(work)
    bl = first_plane(blocks(work, int(ini["grid"]["ngc"]), EULER))
    im = field_map(axs[2], bl, lambda b: b["f"]["r"][:, :, 0], outline=True)
    fig.colorbar(im, ax=axs[2], label=r"$\rho$", shrink=0.85)
    t_end = max(t for t, _ in ao.checkpoints(work).values())
    axs[2].set_title(f"box2d at t = {t_end:.3f}: the gas has settled into a stratification")
    axs[2].set_xlabel("x")
    axs[2].set_ylabel("y")
    fig.suptitle("GV (G1): uniform gas under g = (0, -1), N = 32, CFL 0.4 (CPU, 2 ranks)")
    fig.savefig(out / "gravity-force.png", dpi=DPI)
    plt.close(fig)


def fig_gravity_order(out: Path, runs: Path) -> None:
    """GV-9 (G2a): the falling density wave of wave2d at N = 32, 64, 128, L1 errors of rho and p against the exact
    solution on `weno` and on `weno-riemann` (HLLC), with slopes 5 and 2 (the order of the G1 face form alone)."""
    ao = gravity_oracle()
    fig, ax = plt.subplots(figsize=(7.5, 5), constrained_layout=True)
    for scheme, label, color in (("weno", "weno", "C0"), ("riemann", "weno-riemann HLLC", "C3")):
        e = np.array([(4 * n, *ao.wave_errors(runs / f"wave-{scheme}-{n}")[1:]) for n in (8, 16, 32)])
        for col, name, ls in ((1, r"$\rho$", "o-"), (2, r"$p/p_1$", "s--")):
            order = math.log2(e[-2, col] / e[-1, col])
            ax.loglog(e[:, 0], e[:, col], ls, color=color, mfc="none",
                      label=f"{name}, {label}: finest order {order:.2f}")
    n = np.array([32.0, 128.0])
    for slope, y0 in ((5, 4e-6), (2, 4e-6)):
        ax.loglog(n, y0 * (n / 32.0) ** -slope, ":", color="0.4", lw=1)
        ax.annotate(f"slope {slope}", (n[-1], y0 * 4.0 ** -slope), fontsize=8, color="0.4")
    ax.set_xlabel("N (cells per side)")
    ax.set_ylabel("L1 error at t = 0.2")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7)
    ax.set_title("GV-9: a density wave falling freely, g = (-0.6, -0.8)\nwith the fourth-order energy source "
                 "(the G1 face form alone gave 2.12 / 2.00)")
    fig.savefig(out / "gravity-order.png", dpi=DPI)
    plt.close(fig)


def fig_gravity_balance(out: Path, runs: Path) -> None:
    """GV (G2b): the well-balanced mode. max |u| / c over time, unbalanced and balanced, on strat2d (isothermal, ten
    scale heights), polystrat2d and strat2d-amr; the spurious Mach number of strat2d-amr at t = 0.5 with its blocks,
    unbalanced and balanced; the response to the 1e-6 and 1e-4 pulses along x = 0.5 at t = 0.1, balanced and not; the
    balanced 1e-6 response field."""
    ao = gravity_oracle()
    fig, axs = plt.subplots(2, 3, figsize=(18, 10), constrained_layout=True)
    ax = axs[0, 0]
    for case, color in (("strat2d", "C0"), ("polystrat2d", "C1"), ("strat2d-amr", "C2")):
        for mode, ls in (("unb", "-"), ("bal", "--")):
            work = runs / f"{case}-{mode}"
            ini = ao.read_ini(work)
            m = np.array([(t, ao.max_mach(ini, paths)) for t, paths in
                          (v for _, v in sorted(ao.checkpoints(work).items()))])
            ax.semilogy(m[:, 0], np.maximum(m[:, 1], FLOOR), ls, color=color,
                        label=f"{case}, {'balanced' if mode == 'bal' else 'unbalanced'}: {m[-1, 1]:.1e} at the end")
    ax.set_xlabel("t")
    ax.set_ylabel(r"$\max |u| / c$  (exact zero at 1e-18)")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7)
    ax.set_title("atmospheres at rest, N = 32")
    for ax, mode in ((axs[0, 1], "unb"), (axs[0, 2], "bal")):
        work = runs / f"strat2d-amr-{mode}"
        ini = ao.read_ini(work)
        gamma = float(ini["physics"]["gamma"])
        bl = first_plane(blocks(work, int(ini["grid"]["ngc"]), EULER))
        im = field_map(ax, bl, lambda b, g=gamma: np.log10(np.maximum(plane(b, g, "mach"), FLOOR)), cmap="magma",
                       outline=True)
        fig.colorbar(im, ax=ax, label=r"$\log_{10} |u| / c$", shrink=0.85)
        ax.set_title(f"strat2d-amr {'balanced' if mode == 'bal' else 'unbalanced'}, t = 0.5: refined box "
                     "[0.25, 0.75]²")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
    for ax, mode in ((axs[1, 0], "bal"), (axs[1, 1], "unb")):
        for a, ls in (("6", "-"), ("4", "--")):
            work = runs / f"lin-{mode}-{a}"
            cps = ao.checkpoints(work)
            amp, resp = ao.pulse_response(work, cps[max(cps)][1])
            xs = sorted({k[0] for k in resp})
            x0 = min(xs, key=lambda x: abs(x - 0.5))
            cut = sorted((k[1], v[0]) for k, v in resp.items() if k[0] == x0)
            c = np.array(cut)
            ax.plot(c[:, 0], c[:, 1], ls, label=f"A = {amp:g}")
        ax.set_xlabel(f"y (cut x = {x0:.3f})")
        ax.set_ylabel(r"$(p/p_e - 1)/A$")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
        ax.set_title("pulse response at t = 0.1, " + ("balanced: the two overlap" if mode == "bal" else
                     "unbalanced: the stationary truncation flow over A"))
    ax = axs[1, 2]
    work = runs / "lin-bal-6"
    cps = ao.checkpoints(work)
    amp, resp = ao.pulse_response(work, cps[max(cps)][1])
    xs = np.array(sorted({k[0] for k in resp}))
    ys = np.array(sorted({k[1] for k in resp}))
    z0 = next(iter(resp))[2]
    grid = np.array([[resp[(x, y, z0)][0] for y in ys] for x in xs])
    pc = ax.pcolormesh(np.r_[xs - 0.5 * (xs[1] - xs[0]), xs[-1] + 0.5 * (xs[1] - xs[0])],
                       np.r_[ys - 0.5 * (ys[1] - ys[0]), ys[-1] + 0.5 * (ys[1] - ys[0])], grid.T, cmap="RdBu_r",
                       shading="flat")
    fig.colorbar(pc, ax=ax, label=r"$(p/p_e - 1)/A$", shrink=0.85)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"balanced, A = {amp:g}, t = 0.1: the acoustic response")
    fig.suptitle("GV (G2b): the well-balanced mode, [gravity] equilibrium = atmosphere (CPU, 2 ranks)")
    fig.savefig(out / "gravity-balance.png", dpi=DPI)
    plt.close(fig)


def fig_gravity_rt_linear(out: Path, runs: Path) -> None:
    """GV-4 (G3): the linear Rayleigh-Taylor stage of rt2d at N = 32 and 64 against the compressible linear theory of
    rt_oracle.py: the mode amplitude, its local growth rate, and its vertical profile against the eigenfunction."""
    ao = gravity_oracle()
    from rt_oracle import column_of, eigenfunction, growth_rate  # noqa: PLC0415

    fig, axs = plt.subplots(1, 3, figsize=(18, 4.8), constrained_layout=True)
    works = [(runs / f"rt-{c}", f"N = {4 * c}", m) for c, m in ((8, "o"), (16, "s"))]
    col, k = column_of(works[0][0] / "input.ini")
    sigma = growth_rate(col, k)
    for work, label, mk in works:
        s = np.array(ao.mode_amplitude(work))
        fit = np.polyfit(s[(s[:, 0] >= 2.0), 0], np.log(s[(s[:, 0] >= 2.0), 1]), 1)[0]
        axs[0].semilogy(s[:, 0], s[:, 1], mk, ms=4, mfc="none", label=f"{label}: fitted rate {fit:.5f}")
        rate = np.diff(np.log(s[:, 1])) / np.diff(s[:, 0])
        axs[1].plot(0.5 * (s[1:, 0] + s[:-1, 0]), rate, mk + "-", ms=3, mfc="none", lw=0.8, label=label)
        ini = ao.read_ini(work)
        cps = ao.checkpoints(work)
        rows, _ = ao.mode_rows(ini, cps[max(cps)][1])
        ys = np.array(list(rows))
        vs = np.abs(np.array(list(rows.values())))
        axs[2].plot(vs / vs.max(), ys, mk, ms=4, mfc="none", label=f"{label}, t = {cps[max(cps)][0]:.1f}")
    t = np.linspace(2.0, 4.0, 2)
    a4 = np.array(ao.mode_amplitude(works[-1][0]))[-1]
    axs[0].semilogy(t, a4[1] * np.exp(sigma * (t - a4[0])), "k-", lw=1, label=f"linear theory {sigma:.5f}")
    axs[0].axvspan(2.0, 4.0, color="0.92")
    axs[0].set_xlabel("t")
    axs[0].set_ylabel(r"mode amplitude $a$ of $v$")
    axs[0].legend(fontsize=7)
    axs[0].set_title("the seeded mode (shaded: the fit window of GV-4)")
    axs[1].axhline(sigma, color="k", lw=1, label="linear theory")
    axs[1].axhspan(sigma * (1 - 1e-3), sigma * (1 + 1e-3), color="0.85", label=r"$\pm 10^{-3}$")
    axs[1].set_ylim(0.97 * sigma, 1.015 * sigma)
    axs[1].set_xlabel("t")
    axs[1].set_ylabel(r"$d \ln a / dt$ between checkpoints")
    axs[1].legend(fontsize=7)
    axs[1].set_title("local growth rate: the solenoidal seed settles on the mode")
    h, v = eigenfunction(col, k, sigma)
    axs[2].plot(np.abs(v), h, "k-", lw=1, label="eigenfunction |v|")
    axs[2].axhline(col.h0, color="0.6", lw=0.6, ls="--")
    axs[2].set_xlabel(r"$|v_k| / \max |v_k|$")
    axs[2].set_ylabel("y")
    axs[2].legend(fontsize=7)
    axs[2].set_title("vertical profile of the mode at t = 4")
    fig.suptitle("GV-4: Rayleigh-Taylor, two isothermal layers 2:1, interface width 0.05, g = 1, wavelength 0.5 "
                 "(CPU, 2 ranks)")
    fig.savefig(out / "gravity-rt-linear.png", dpi=DPI)
    plt.close(fig)


def fig_gravity_rt(out: Path, runs: Path) -> None:
    """G3: the nonlinear single-mode Rayleigh-Taylor (rt2d-nl, interface width 0.01, seed 1e-2, N = 128) without and
    with a horizontal field at half the critical field of the mode (rt2d-mhd, EGLM): density at four times."""
    ao = gravity_oracle()
    times = (2.0, 3.0, 4.0, 5.0)
    fig, axs = plt.subplots(2, len(times), figsize=(4.2 * len(times), 8.6), constrained_layout=True)
    for row, (case, names, label) in enumerate((("rt2d-nl", EULER, "hydro"),
                                                ("rt2d-mhd", MHD, r"MHD, $B_x = 0.1$ (half critical)"))):
        work = runs / case
        ini = ao.read_ini(work)
        ngc = int(ini["grid"]["ngc"])
        cps = ao.checkpoints(work)
        for ax, t in zip(axs[row], times, strict=True):
            step = min(cps, key=lambda s: abs(cps[s][0] - t))
            bl = []
            for path in cps[step][1]:
                with h5py.File(path, "r") as h5:
                    for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                        origin, d = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                        a = h5[f"{blk}-r"][()].transpose(2, 1, 0)[ngc:-ngc, ngc:-ngc, :]
                        bl.append({"lo": origin + ngc * d, "d": d, "f": {"r": a[:, :, :1]}})
            im = field_map(ax, bl, lambda b: b["f"]["r"][:, :, 0], cmap="RdYlBu_r")
            ax.set_title(f"{label}, t = {cps[step][0]:.2f}", fontsize=9)
            ax.set_xticks([])
            ax.set_yticks([])
        fig.colorbar(im, ax=axs[row, -1], label=r"$\rho$", shrink=0.8)
    fig.suptitle("Rayleigh-Taylor single mode: layers 2:1, interface width 0.01, g = 1, wavelength 0.5, seed 1e-2, "
                 "N = 128 (CPU, 2 ranks)")
    fig.savefig(out / "gravity-rt.png", dpi=DPI)
    plt.close(fig)


RT_SYM_CLEANINGS = (("rt2d-nl", "hydro", "k", "-"), ("rt-sym-none", "MHD, no cleaning", "tab:gray", "-"),
                    ("rt-sym-glm", "GLM, $c_h$ = 3", "tab:green", "-"),
                    ("rt-sym-ch1.5", "EGLM, $c_h$ = 1.5", "tab:blue", "--"),
                    ("rt2d-mhd", "EGLM, $c_h$ = 3", "tab:blue", "-"),
                    ("rt-sym-ch6", "EGLM, $c_h$ = 6", "tab:blue", ":"))
RT_SYM_DAMPING = (("rt-sym-a0", r"$\alpha$ = 0", "tab:red"), ("rt2d-mhd", r"$\alpha$ = 0.18 (default)", "tab:blue"),
                  ("rt-sym-a1", r"$\alpha$ = 1", "tab:orange"), ("rt-sym-a5", r"$\alpha$ = 5", "tab:purple"),
                  ("rt-sym-mincell", r"$\alpha$ = 0.18, $L = \Delta x$", "tab:brown"))


def fig_gravity_rt_symmetry(out: Path, runs: Path) -> None:
    """Issue #83: the mirror asymmetry of the magnetised Rayleigh-Taylor run (rt2d-mhd, N = 128) under each divergence
    control (left) and each EGLM damping (centre), and its growth rate over t in [2, 4] against the cleaning speed,
    with the largest growth rate of the linearised cleaned equations on a magnetised shear layer (right)."""
    ao = gravity_oracle()
    from glm_linear import max_growth  # noqa: PLC0415 (gravity/, on the path once gravity_oracle ran)

    series = {case: ao.mirror_asymmetry(runs / case)
              for case in {c for c, *_ in RT_SYM_CLEANINGS} | {c for c, *_ in RT_SYM_DAMPING}}

    def rate(case: str) -> float:
        fit = [(t, np.log(a)) for t, a in series[case] if 2.0 <= t <= 4.0 and a > 0.0]
        return float(np.polyfit(*zip(*fit, strict=True), 1)[0])

    fig, axs = plt.subplots(1, 3, figsize=(15.5, 4.6), constrained_layout=True)
    for case, label, color, style in RT_SYM_CLEANINGS:
        t, a = zip(*series[case], strict=True)
        axs[0].semilogy(t, np.maximum(a, FLOOR), color=color, ls=style, label=f"{label} ({rate(case):.2f})")
    axs[0].set_title("divergence control (EGLM damping $\\alpha$ = 0.18, $L$ = 1)", fontsize=10)
    t, a = zip(*series["rt-sym-none"], strict=True)
    axs[1].semilogy(t, np.maximum(a, FLOOR), color="tab:gray", label=f"no cleaning ({rate('rt-sym-none'):.2f})")
    for case, label, color in RT_SYM_DAMPING:
        t, a = zip(*series[case], strict=True)
        axs[1].semilogy(t, np.maximum(a, FLOOR), color=color, label=f"{label} ({rate(case):.2f})")
    axs[1].set_title("EGLM, $c_h$ = 3: damping rate $\\alpha c_h / L$", fontsize=10)
    for ax in axs[:2]:
        ax.axvspan(2.0, 4.0, color="0.92", zorder=0)
        ax.set_xlabel("t")
        ax.set_ylabel(r"max $|\rho(x, y) - \rho(\lambda - x, y)|$")
        ax.set_ylim(1e-15, 1e-1)
        ax.legend(fontsize=8, title="rate over t in [2, 4]", title_fontsize=8)
    chs = np.array([0.75, 1.5, 3.0, 6.0])
    measured = [(1.5, "rt-sym-ch1.5"), (3.0, "rt2d-mhd"), (6.0, "rt-sym-ch6")]
    axs[2].plot([c for c, _ in measured], [rate(r) for _, r in measured], "o-", color="tab:blue",
                label="FLUME, EGLM: asymmetry rate")
    axs[2].plot([3.0], [rate("rt-sym-glm")], "s", color="tab:green", label="FLUME, GLM: asymmetry rate")
    axs[2].axhline(rate("rt-sym-none"), color="tab:gray", ls="--", label="FLUME, no cleaning")
    axs[2].axhline(rate("rt2d-nl"), color="k", ls="--", label="FLUME, hydro")
    for model, marker in (("eglm", "^"), ("glm", "v")):
        axs[2].plot(chs, [max_growth(model, 128, 2.0 * np.pi, c) for c in chs], marker, ls=":", color="tab:red",
                    label=f"linearised {model.upper()} PDE, shear layer, $k = 2\\pi$")
    axs[2].set_xlabel(r"cleaning speed $c_h$")
    axs[2].set_ylabel("growth rate")
    axs[2].set_ylim(0.0, None)
    axs[2].legend(fontsize=8)
    axs[2].set_title("the growth rises with $c_h$; the cleaned PDE's does not", fontsize=10)
    fig.suptitle("Magnetised Rayleigh-Taylor ($B_x$ = 0.1, N = 128): the mirror symmetry under each cleaning "
                 "(MHD on FNL, hydro on CPU, 2 ranks)")
    fig.savefig(out / "gravity-rt-symmetry.png", dpi=DPI)
    plt.close(fig)


def fig_ranks(out: Path, runs: Path) -> None:
    """DV-1 (issue #82): the runtime-AMR case of ranks/check.sh on 2 ranks, a checkpoint every step. Left and centre,
    the speed with the block outlines coloured by owner rank before and after the first regrid; right, the blocks of
    each rank against the step, and the np 2 - np 1 difference of the state at every step (bitwise: zero)."""
    ao = gravity_oracle()
    work = runs / "ranks-amr-np2"
    ini = ao.read_ini(work)
    ngc = int(ini["grid"]["ngc"])
    cps, cps1 = ao.checkpoints(work), ao.checkpoints(runs / "ranks-amr-np1")
    colors = ("tab:blue", "tab:orange")

    def blocks(step: int) -> list[dict]:
        bl = []
        for path in cps[step][1]:
            rank = int(path.stem.rsplit("-proc", 1)[1])
            with h5py.File(path, "r") as h5:
                for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                    origin, d = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                    f = {n: h5[f"{blk}-{n}"][()].transpose(2, 1, 0)[ngc:-ngc, ngc:-ngc, :1] for n in ("r", "ru", "rv")}
                    bl.append({"lo": origin + ngc * d, "d": d, "f": f, "rank": rank})
        return bl

    steps = sorted(cps)
    regrid = next(s for s in steps if any(n for r, n in _rank_blocks(cps[s][1]).items() if r > 0))
    fig, axs = plt.subplots(1, 3, figsize=(15.5, 4.8), constrained_layout=True)
    for ax, step in zip(axs[:2], (regrid - 1, steps[-1]), strict=True):
        bl = blocks(step)
        im = field_map(ax, bl, lambda b: np.hypot(b["f"]["ru"], b["f"]["rv"])[:, :, 0] / b["f"]["r"][:, :, 0],
                       cmap="Greys")
        for b in bl:
            nx, ny = b["f"]["r"].shape[:2]
            ax.add_patch(Rectangle((b["lo"][0], b["lo"][1]), nx * b["d"][0], ny * b["d"][1], fill=False, lw=1.6,
                                   ec=colors[b["rank"]]))
        count = {r: sum(1 for b in bl if b["rank"] == r) for r in (0, 1)}
        ax.set_title(f"step {step}, t = {cps[step][0]:.4f}: rank 0 {count[0]} blocks, rank 1 {count[1]}", fontsize=10)
        ax.set_xticks([])
        ax.set_yticks([])
        fig.colorbar(im, ax=ax, label="|u|", shrink=0.8)
    owned = np.array([[_rank_blocks(cps[s][1]).get(r, 0) for r in (0, 1)] for s in steps])
    for r, (style, width) in zip((0, 1), (("-", 3.5), ("--", 1.8)), strict=True):
        axs[2].step(steps, owned[:, r], where="post", color=colors[r], ls=style, lw=width, label=f"blocks of rank {r}")
    diffs = []
    for s in steps:
        a = {tuple(c.round(12)): q for c, _, q in ao.interior(ini, cps1[s][1])}
        b = {tuple(c.round(12)): q for c, _, q in ao.interior(ini, cps[s][1])}
        diffs.append(max(abs(a[c][n] - b[c][n]) for c in a for n in a[c]))
    axs[2].text(0.97, 0.5, f"max |np 2 - np 1| over every field,\ncell and step ({len(steps)} checkpoints): "
                f"{max(diffs):g}", transform=axs[2].transAxes, ha="right", va="center", fontsize=9,
                bbox={"fc": "w", "ec": "0.6"})
    axs[2].set_xlabel("step")
    axs[2].set_ylabel("blocks")
    axs[2].set_ylim(-0.5, 9.5)
    axs[2].legend(loc="upper left", fontsize=8)
    axs[2].set_title("rank 1 owns no block until the first regrid", fontsize=10)
    fig.suptitle("DV-1: EGLM atmosphere with a pressure pulse, 4 blocks (one sibling family) on 2 ranks, regrids every "
                 "5 steps (FNL, 2 A30 GPUs)")
    fig.savefig(out / "ranks.png", dpi=DPI)
    plt.close(fig)


def fig_selfgravity_potential(out: Path, runs: Path) -> None:
    """SV-1 (issue #81, M8-P1): the closed box (M7 box2d, g = (0, -1), x periodic, y walls) to t = 0.2 through the
    constant-g path (fourth-order energy source) and through the potential path (`[gravity] potential = linear`, the
    second-order face form of self-gravity). Left, N = 64: the drift of the conserved energy of each path (W for the
    constant one, which adds the O(dx^2) wall term of its fourth-order source; E + rho Phi for the potential one) and of
    E alone, which exchanges with rho Phi. Right: the falling wave (GV-9, exact solution) to t = 0.2, the L1 errors of
    rho and p against N through each path."""
    ao = gravity_oracle()
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.6), constrained_layout=True)
    for pot, color in (("uniform", "tab:blue"), ("linear", "tab:red")):
        rows = ao.energy_rows(runs / f"sv1-box2d-{pot}")
        t = np.array([r[1] for r in rows])
        e, w, b = (np.array([r[k] for r in rows]) for k in (3, 4, 5))
        total = e + w + b
        label = "constant g: W = E + rho Phi + wall term" if pot == "uniform" else "potential: E + rho Phi"
        axs[0].semilogy(t[1:], np.maximum(np.abs(total[1:] / total[0] - 1.0), FLOOR), "o-", color=color, ms=3,
                        label=label)
        if pot == "uniform":
            axs[0].semilogy(t[1:], np.maximum(np.abs((e + w)[1:] / (e + w)[0] - 1.0), FLOOR), ":", color=color,
                            label="constant g: E + rho Phi without the wall term")
        axs[0].semilogy(t[1:], np.abs(e[1:] / total[0] - e[0] / total[0]), "--", color=color, alpha=0.6,
                        label=f"{'constant g' if pot == 'uniform' else 'potential'}: E alone")
    axs[0].set_xlabel("t")
    axs[0].set_ylabel("relative drift")
    axs[0].set_ylim(1e-17, 1e-1)
    axs[0].legend(fontsize=8)
    axs[0].set_title("energy budget of the closed box, N = 64", fontsize=10)
    ns = np.array([32, 64, 128], dtype=float)
    for pot, color, name in (("uniform", "tab:blue", "constant g"), ("linear", "tab:red", "potential")):
        errs = np.array([ao.wave_errors(runs / f"sv1-wave-{pot}-{cells}")[1:] for cells in (8, 16, 32)])
        for k, (var, style) in enumerate((("rho", "o-"), ("p", "s--"))):
            order = np.log2(errs[-2, k] / errs[-1, k])
            axs[1].loglog(ns, errs[:, k], style, color=color, label=f"{name}: L1 {var}, order {order:.2f}")
    for slope in (2, 4):
        axs[1].loglog(ns, 1e-5 * (ns[0] / ns) ** slope, ":", color="0.6")
        axs[1].annotate(f"dx^{slope}", (ns[-1], 1e-5 * (ns[0] / ns[-1]) ** slope), fontsize=8, color="0.4")
    axs[1].set_xlabel("N")
    axs[1].set_ylabel("L1 error at t = 0.2")
    axs[1].legend(fontsize=8)
    axs[1].set_title("the falling wave: the potential path is second order", fontsize=10)
    fig.suptitle("SV-1: gravity through the cell potential Phi = -g . x against the constant g (CPU, 2 ranks)")
    fig.savefig(out / "selfgravity-potential.png", dpi=DPI)
    plt.close(fig)

def fig_selfgravity_star(out: Path, runs: Path) -> None:
    """SV-7 and SV-8 (issue #81, M8-P4): the n = 1 polytrope star of selfgravity/make_polytrope.py (radius 1/2,
    rho_c = 1, G = 1, gamma = 2) in the closed box [-1, 1]^3 under isolated self-gravity (CPU, 2 ranks). Top: SV-7, the
    equilibrium in a light atmosphere with the positivity limiter, at 32^3 and 64^3: the central density against its
    initial value, and the largest Mach number inside 0.8 a. Bottom left: SV-8, the collapse (pressure halved) at
    32^3, the drift of E + W at CFL 0.4, 0.2, 0.1, with E and W alone. Bottom right: its density on the plane through
    the centre at the densest checkpoint."""
    sys.path.insert(0, str(HERE / "selfgravity"))
    import jeans_oracle  # noqa: PLC0415
    import star_oracle  # noqa: PLC0415

    fig, axs = plt.subplots(2, 2, figsize=(12.5, 9.0), constrained_layout=True)
    for lev, color in ((2, "tab:blue"), (3, "tab:red")):
        rows = star_oracle.star_rows(runs / f"sv7-l{lev}")
        t = np.array([r[0] for r in rows])
        rc = np.array([r[1] for r in rows])
        mach = np.array([r[3] for r in rows])
        n = 8 * 2**lev
        axs[0, 0].plot(t, rc / rc[0] - 1.0, "-", color=color, label=f"{n}^3")
        axs[0, 1].plot(t, mach, "-", color=color, label=f"{n}^3")
    axs[0, 0].axhline(0.0, color="0.6", lw=0.6)
    axs[0, 0].set_xlabel("t")
    axs[0, 0].set_ylabel("central density / initial - 1")
    axs[0, 0].legend(fontsize=8)
    axs[0, 0].set_title("SV-7: the equilibrium star, its core", fontsize=10)
    axs[0, 1].set_xlabel("t")
    axs[0, 1].set_ylabel("largest Mach number inside 0.8 a")
    axs[0, 1].legend(fontsize=8)
    axs[0, 1].set_title("SV-7: the spurious motion inside the star", fontsize=10)
    ax = axs[1, 0]
    for cfl, color in (("0.4", "tab:blue"), ("0.2", "tab:orange"), ("0.1", "tab:green")):
        h = jeans_oracle.history(runs / f"sv8-collapse-{cfl}")
        ew0 = h["E_plus_W"][0]
        ax.semilogy(h["time"][1:], np.maximum(np.abs(h["E_plus_W"][1:] - ew0) / abs(ew0), FLOOR), "-", color=color,
                    label=f"E + W, CFL {cfl}")
        if cfl == "0.1":
            ax.semilogy(h["time"][1:], np.abs(h["int_rE"][1:] - h["int_rE"][0]) / abs(ew0), "--", color="0.4",
                        label="E alone")
            ax.semilogy(h["time"][1:], np.abs(h["W"][1:] - h["W"][0]) / abs(ew0), ":", color="0.4", label="W alone")
    ax.set_xlabel("t")
    ax.set_ylabel("relative change")
    ax.legend(fontsize=8)
    ax.set_title("SV-8: the collapse, E + W drifts at the time integration's order", fontsize=10)
    ax = axs[1, 1]
    col = runs / "sv8-collapse-0.1"
    rows = star_oracle.star_rows(col)
    k = int(np.argmax([r[1] for r in rows]))
    ini = star_oracle.read_ini(col)
    cps = star_oracle.checkpoints(col)
    tc, paths = cps[sorted(cps)[k]]
    cells = [(c, q["r"]) for c, dxyz, _, q in star_oracle.interior_steps(ini, paths) if abs(c[2]) < 0.6 * dxyz[2]]
    xs = sorted({round(float(c[0]), 10) for c, _ in cells})
    ys = sorted({round(float(c[1]), 10) for c, _ in cells})
    img = np.zeros((len(xs), len(ys)))
    ix = {x: i for i, x in enumerate(xs)}
    iy = {y: j for j, y in enumerate(ys)}
    for c, r in cells:
        img[ix[round(float(c[0]), 10)], iy[round(float(c[1]), 10)]] = r
    im = ax.imshow(img.T, origin="lower", extent=(-1.0, 1.0, -1.0, 1.0), cmap="magma")
    fig.colorbar(im, ax=ax, shrink=0.85)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"SV-8: the density at t = {tc:.2f}, z = h/2 (max {img.max():.3f})", fontsize=10)
    fig.suptitle("SV-7, SV-8: the n = 1 polytrope under isolated self-gravity in a closed box (CPU, 2 ranks)")
    fig.savefig(out / "selfgravity-star.png", dpi=DPI)
    plt.close(fig)


def fig_selfgravity_star_amr(out: Path, runs: Path) -> None:
    """SV-14 (issue #87, P3): the n = 1 polytrope of SV-7 and SV-8 on AMR, isolated self-gravity by the multigrid's
    symmetric James step, the star of radius 0.3 so that the 2:1 seam of the box [-1/2, 1/2]^3 lies in the atmosphere
    (CPU, 2 ranks). Top: the equilibrium with the box refined once over the 32^3 base (the star at the 64^3 spacing)
    against the same star on the uniform 32^3 grid: the central density against its initial value, and the largest
    Mach number inside 0.8 a. Bottom left: the
    collapse on that grid with the per-stage reflux, the drift of E + W at CFL 0.4, 0.2, 0.1, with E and W alone.
    Bottom right: the equilibrium star at the end on the plane z = h/2, block by block, its radius dashed: the 2:1
    seam of the box lies in the atmosphere."""
    sys.path.insert(0, str(HERE / "selfgravity"))
    import jeans_oracle  # noqa: PLC0415
    import star_oracle  # noqa: PLC0415

    fig, axs = plt.subplots(2, 2, figsize=(12.5, 9.0), constrained_layout=True)
    eq = [("sv14-uniform", "uniform 32^3", "tab:blue", "-"),
          ("sv14-box", "AMR, 32^3 + the box [-1/2, 1/2]^3 at 64^3", "tab:green", "-")]
    for name, label, color, ls in eq:
        rows = star_oracle.star_rows(runs / name)
        t = np.array([r[0] for r in rows])
        rc = np.array([r[1] for r in rows])
        axs[0, 0].plot(t, rc / rc[0] - 1.0, ls, color=color, label=label)
        axs[0, 1].plot(t, [r[3] for r in rows], ls, color=color, label=label)
    axs[0, 0].axhline(0.0, color="0.6", lw=0.6)
    axs[0, 0].set_xlabel("t")
    axs[0, 0].set_ylabel("central density / initial - 1")
    axs[0, 0].legend(fontsize=8)
    axs[0, 0].set_title("the equilibrium star on AMR, its core", fontsize=10)
    axs[0, 1].set_xlabel("t")
    axs[0, 1].set_ylabel("largest Mach number inside 0.8 a")
    axs[0, 1].legend(fontsize=8)
    axs[0, 1].set_title("the spurious motion inside the star", fontsize=10)
    ax = axs[1, 0]
    for cfl, color in (("0.4", "tab:blue"), ("0.2", "tab:orange"), ("0.1", "tab:green")):
        h = jeans_oracle.history(runs / f"sv14-collapse-{cfl}")
        ew0 = h["E_plus_W"][0]
        ax.semilogy(h["time"][1:], np.maximum(np.abs(h["E_plus_W"][1:] - ew0) / abs(ew0), FLOOR), "-", color=color,
                    label=f"E + W, CFL {cfl}")
        if cfl == "0.1":
            ax.semilogy(h["time"][1:], np.abs(h["int_rE"][1:] - h["int_rE"][0]) / abs(ew0), "--", color="0.4",
                        label="E alone")
            ax.semilogy(h["time"][1:], np.abs(h["W"][1:] - h["W"][0]) / abs(ew0), ":", color="0.4", label="W alone")
    ax.set_xlabel("t")
    ax.set_ylabel("relative change")
    ax.legend(fontsize=8)
    ax.set_title("the collapse on AMR, E + W drifts at the time integration's order", fontsize=10)
    ax = axs[1, 1]
    work = runs / "sv14-box"
    ini = jeans_oracle.read_ini(work)
    ngc = int(ini["grid"]["ngc"])
    cps = jeans_oracle.checkpoints(work)
    tc, paths = cps[max(cps)]
    rmax, blocks = -math.inf, []
    for path in paths:
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                r = h5[f"{blk}-r"][()].transpose(2, 1, 0)[ngc:-ngc, ngc:-ngc, ngc:-ngc]
                x0, y0, z0 = (origin + ngc * dxyz)[:3]
                k = int(np.floor((0.0 - z0) / dxyz[2]))  # the cell layer just above z = 0
                if not 0 <= k < r.shape[2]:
                    continue
                rmax = max(rmax, float(r[:, :, k].max()))
                blocks.append((x0, y0, r.shape[0] * dxyz[0], r.shape[1] * dxyz[1], r[:, :, k]))
    for x0, y0, wx, wy, r in blocks:
        im = ax.imshow(r.T, origin="lower", extent=(x0, x0 + wx, y0, y0 + wy), cmap="magma", vmin=0.0, vmax=rmax)
        ax.add_patch(Rectangle((x0, y0), wx, wy, fill=False, lw=0.4, ec="w", alpha=0.6))
    ax.add_patch(Circle((0.0, 0.0), float(ini["initial_conditions"]["star_radius"].split(";")[0]), fill=False, lw=0.8,
                        ec="c", ls="--"))
    ax.set_xlim(-1.0, 1.0)
    ax.set_ylim(-1.0, 1.0)
    fig.colorbar(im, ax=ax, shrink=0.85)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"the AMR star at t = {tc:.2f}, z = h/2: the seam 0.2 off the surface (dashed)", fontsize=10)
    fig.suptitle("SV-14: an n = 1 polytrope (radius 0.3) on AMR, isolated self-gravity by the multigrid's James step "
                 "(CPU, 2 ranks)")
    fig.savefig(out / "selfgravity-star-amr.png", dpi=DPI)
    plt.close(fig)


def fig_selfgravity_star_regrid(out: Path, runs: Path) -> None:
    """SV-15 (issue #88): the runtime-AMR collapse of the star of radius 0.3 on the 32^3 base, a regrid every 5 steps
    on the density (Loehner), per-stage reflux, no limiter (CPU, 2 ranks), with the default prolongation
    (`conservative`, each variable limited by its own slope) and with `conservative-state` (one limit for the whole
    state). Left: the smallest specific internal energy e / rho over the leaves, per checkpoint, the regrids that
    refine blocks dotted. Right: the drift of the mass and of E + W. Middle row, SV-16 (issue #91): the smaller star
    (radius 0.22) with and without a Jeans marker (8 cells per Jeans length), the same two measures. Bottom row, SV-17
    (issue #91, P2): the SV-15 star with `euler` (the default prolongation) and with `euler-de`."""
    sys.path.insert(0, str(HERE / "selfgravity"))
    import jeans_oracle  # noqa: PLC0415

    def emin(work: Path) -> tuple[np.ndarray, np.ndarray]:
        ini = jeans_oracle.read_ini(work)
        ngc = int(ini["grid"]["ngc"])
        ts, es = [], []
        for _, (t, paths) in sorted(jeans_oracle.checkpoints(work).items()):
            e = math.inf
            for path in paths:
                with h5py.File(path, "r") as h5:
                    for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                        q = {v: h5[f"{blk}-{v}"][()][ngc:-ngc, ngc:-ngc, ngc:-ngc] for v in ("r", "ru", "rv", "rw", "rE")}
                        ie = q["rE"] - 0.5 * (q["ru"] ** 2 + q["rv"] ** 2 + q["rw"] ** 2) / q["r"]
                        e = min(e, float(np.nanmin(ie / q["r"])))
            ts.append(t)
            es.append(e)
        return np.array(ts), np.array(es)

    def regrid_times(work: Path) -> list[float]:
        h = jeans_oracle.history(work)
        steps = [int(m.group(1)) for m in re.finditer(r"flume: regrid at step (\d+): .* ([1-9]\d*) refined",
                                                     (work / "log.txt").read_text(errors="replace"))]
        return [float(h["time"][np.searchsorted(h["it"], n)]) for n in steps if n <= h["it"][-1]]

    fig, axs = plt.subplots(3, 2, figsize=(12.5, 13.0), constrained_layout=True)
    rows = [(0, "SV-15, radius 0.3", [("sv15-conservative", "conservative (the default)", "tab:red"),
                                      ("sv15-conservative-state", "conservative-state", "tab:blue")]),
            (1, "SV-16, radius 0.22", [("sv16-control", "Loehner marker only", "tab:red"),
                                       ("sv16-jeans", "Loehner and Jeans markers", "tab:green")]),
            (2, "SV-17, radius 0.3", [("sv15-conservative", "euler", "tab:red"),
                                      ("sv17-de", "euler-de (dual energy)", "tab:purple")])]
    for row, title, cases in rows:
        for name, label, color in cases:
            work = runs / name
            t, e = emin(work)
            axs[row, 0].plot(t, e, "-", color=color, label=label)
            for tr in regrid_times(work):
                axs[row, 0].axvline(tr, color=color, ls=":", lw=0.8)
            h = jeans_oracle.history(work)
            axs[row, 1].semilogy(h["time"][1:], np.maximum(np.abs(h["int_r"][1:] / h["int_r"][0] - 1.0), FLOOR), "-",
                                 color=color, label=f"mass, {label}")
            ew0 = h["E_plus_W"][0]
            axs[row, 1].semilogy(h["time"][1:], np.maximum(np.abs(h["E_plus_W"][1:] - ew0) / abs(ew0), FLOOR), "--",
                                 color=color, label=f"E + W, {label}")
        axs[row, 0].axhline(0.0, color="0.6", lw=0.6)
        axs[row, 0].set_xlabel("t")
        axs[row, 0].set_ylabel("min e / rho over the leaves")
        axs[row, 0].legend(fontsize=8)
        axs[row, 0].set_title(f"{title}: the coldest cell; dotted: the regrids that refine blocks", fontsize=10)
        axs[row, 1].set_xlabel("t")
        axs[row, 1].set_ylabel("relative drift")
        axs[row, 1].legend(fontsize=7)
        axs[row, 1].set_title(f"{title}: mass at round-off; E + W at the time integration's error", fontsize=10)
    fig.suptitle("SV-15 to SV-17: the runtime-AMR collapse of the n = 1 polytrope, a regrid every 5 steps "
                 "(CPU, 2 ranks)")
    fig.savefig(out / "selfgravity-star-regrid.png", dpi=DPI)
    plt.close(fig)


def fig_dual_energy(out: Path, runs: Path) -> None:
    """DE (issue #91, P2): the cold planar Noh shock, two streams rho = 1, u = +-1, p = 1e-6 (Mach 845, gamma = 1.4)
    colliding at x = 0.5, at t = 0.6, with `euler` and `euler-de` (the dual-energy floor at its default switch), 50
    cells (CPU, 2 ranks). Left: the density, the exact solution dashed (6 behind the shocks at 0.5 +- 0.12). Right: the
    pressure, log scale (1.2 behind the shocks, 1e-6 in the cold streams): the floor keeps the shock's heat."""
    sys.path.insert(0, str(HERE / "dualenergy"))
    import de_oracle  # noqa: PLC0415

    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.6), constrained_layout=True)
    xe = np.linspace(0.0, 1.0, 2001)
    shocked = np.abs(xe - 0.5) < 0.12
    axs[0].plot(xe, np.where(shocked, 6.0, 1.0), "--", color="0.5", lw=1.0, label="exact")
    axs[1].semilogy(xe, np.where(shocked, 1.2, 1.0e-6), "--", color="0.5", lw=1.0, label="exact")
    for name, label, style in (("noh-euler", "euler", "o-"), ("noh-euler-de", "euler-de", "x--")):
        x, f, gamma = de_oracle.last_line(runs / name)
        axs[0].plot(x, f["r"], style, ms=3, lw=0.8, label=label)
        axs[1].semilogy(x, de_oracle.pressure(f, gamma), style, ms=3, lw=0.8, label=label)
    axs[0].set_xlabel("x")
    axs[0].set_ylabel("density")
    axs[0].legend(fontsize=8)
    axs[0].set_title("density at t = 0.6", fontsize=10)
    axs[1].set_xlabel("x")
    axs[1].set_ylabel("pressure")
    axs[1].legend(fontsize=8)
    axs[1].set_title("pressure: the shock heats both, the cold streams stay at 1e-6", fontsize=10)
    fig.suptitle("DE: the cold planar Noh shock (Mach 845) with and without dual energy (CPU, 2 ranks)")
    fig.savefig(out / "dual-energy-noh.png", dpi=DPI)
    plt.close(fig)


def fig_passive_scalars(out: Path, runs: Path) -> None:
    """PS (issue #92): passive scalars (CPU, 2 ranks). Left: Sod with two scalars, s = 1 left of the diaphragm and 0
    right of it, at t = 0.2, 50 cells: the scalar rides the contact (exact at x = 0.6855, dashed), the density for
    reference. Right: the regridded vortex (6 regrids) with a uniform scalar s1 = 1: the largest |s1 - 1| over the
    cells per checkpoint and the drift of its integral, both round-off; the regrids that change the grid dotted."""
    sys.path.insert(0, str(HERE / "dualenergy"))
    import de_oracle  # noqa: PLC0415

    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.6), constrained_layout=True)
    work = runs / "ps-sod"
    x, f, _ = de_oracle.last_line(work)
    ngc = int(_ini(work)["grid"]["ngc"])
    files = sorted(work.glob("*-proc*.h5"))
    last = max(int(p.name.split("-")[-2]) for p in files)
    cells = {}
    for path in (p for p in files if int(p.name.split("-")[-2]) == last):
        with h5py.File(path, "r") as h5:
            for blk in {k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}:
                o, d = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                q = (h5[f"{blk}-rs1"][()] / h5[f"{blk}-r"][()])[ngc:-ngc, ngc:-ngc, ngc:-ngc][0, 0, :]
                for i, v in enumerate(q):
                    cells[round(float(o[0] + (i + ngc + 0.5) * d[0]), 10)] = float(v)
    s1 = np.array([cells[c] for c in x])
    axs[0].plot(x, s1, "o-", ms=3, lw=0.8, label="s1 (mass fraction)")
    axs[0].plot([0.0, 0.6855, 0.6855, 1.0], [1.0, 1.0, 0.0, 0.0], "--", color="0.5", lw=1.0, label="exact s1")
    axs[0].plot(x, f["r"], "-", color="0.75", lw=1.0, label="density")
    axs[0].set_xlabel("x")
    axs[0].set_title(f"Sod at t = 0.2: the scalar rides the contact (range [{s1.min():.1e}, {s1.max():.4f}])", fontsize=10)
    axs[0].legend(fontsize=8)
    work = runs / "ps-vortex"
    ngc = int(_ini(work)["grid"]["ngc"])
    steps, devs = [], []
    files = sorted(work.glob("*-proc*.h5"))
    for it in sorted({int(p.name.split("-")[-2]) for p in files}):
        dev = 0.0
        for path in (p for p in files if int(p.name.split("-")[-2]) == it):
            with h5py.File(path, "r") as h5:
                for blk in {k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}:
                    q = (h5[f"{blk}-rs1"][()] / h5[f"{blk}-r"][()])[ngc:-ngc, ngc:-ngc, ngc:-ngc]
                    dev = max(dev, float(np.abs(q - 1.0).max()))
        steps.append(it)
        devs.append(max(dev, FLOOR))
    lines = next(work.glob("*-conservation_history.dat")).read_text().splitlines()
    names = [n.strip('"') for n in lines[0].split("=", 1)[1].split()]
    data = np.array([[float(v) for v in r.split()] for r in lines[1:] if r.strip()])
    col = data[:, names.index("int_rs1")]
    axs[1].semilogy(steps, devs, "o-", ms=3, label="max |s1 - 1| over the cells")
    axs[1].semilogy(data[1:, 0], np.maximum(np.abs(col[1:] / col[0] - 1.0), FLOOR), "-", lw=0.8,
                    label="relative drift of the s1 integral")
    log = (work / "log.txt").read_text(errors="replace")
    for m in re.finditer(r"flume: regrid at step (\d+): .* ([1-9]\d*) refined", log):
        axs[1].axvline(int(m.group(1)), color="0.6", ls=":", lw=0.8)
    axs[1].set_xlabel("step")
    axs[1].set_ylim(FLOOR, 1.0e-10)
    axs[1].legend(fontsize=8)
    axs[1].set_title("the regridded vortex, s1 = 1: round-off through every regrid (dotted)", fontsize=10)
    fig.suptitle("PS: passive scalars (CPU, 2 ranks)")
    fig.savefig(out / "passive-scalars.png", dpi=DPI)
    plt.close(fig)


def fig_sink_particles(out: Path, runs: Path) -> None:
    """SI (issue #94): sink particles (CPU, 2 ranks). Top left: the equal-mass circular binary (sinks/check.sh si2), the
    two sinks over one orbit against the Kepler circle. Top right: its separation and orbital energy against their
    initial values over the orbit. Bottom left: the overdense singular isothermal sphere (si11, A = 29.3) at 32^3 and
    64^3, the sink's accretion rate (the slope of its mass over 5 rows) over Shu's m_0(A) a^3 / G (the similarity ODEs,
    si_oracle.py). Bottom right: the si10 collapse on runtime AMR, the density on the cell layer above z = 0 with the
    block outlines and the sink."""
    sys.path.insert(0, str(HERE / "sinks"))
    import si_oracle  # noqa: PLC0415

    fig, axs = plt.subplots(2, 2, figsize=(12.5, 10.0), constrained_layout=True)
    sinks = si_oracle.sinks_by_id(runs / "si-binary")
    ax = axs[0, 0]
    for k, (sid, s) in enumerate(sorted(sinks.items())):
        ax.plot(s["x"], s["y"], "-", color=f"C{k}", lw=1.2, label=f"sink {sid}")
    th = np.linspace(0.0, 2.0 * np.pi, 200)
    ax.plot(0.25 * np.cos(th), 0.25 * np.sin(th), "--", color="0.5", lw=0.8, label="Kepler circle, d = 0.5")
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.legend(fontsize=8)
    ax.set_title("the circular binary, one orbit (separation 8 cells)", fontsize=10)
    s1, s2 = sinks[1], sinks[2]
    d = np.sqrt((s1["x"] - s2["x"]) ** 2 + (s1["y"] - s2["y"]) ** 2 + (s1["z"] - s2["z"]) ** 2)
    mu = s1["m"] * s2["m"] / (s1["m"] + s2["m"])
    dv2 = (s1["u"] - s2["u"]) ** 2 + (s1["v"] - s2["v"]) ** 2 + (s1["w"] - s2["w"]) ** 2
    e = 0.5 * mu * dv2 - s1["m"] * s2["m"] / d  # G = 1
    period = 2.0 * np.pi * 0.25
    ax = axs[0, 1]
    ax.plot(s1["time"] / period, d / d[0] - 1.0, "-", label="separation / initial - 1")
    ax.plot(s1["time"] / period, e / e[0] - 1.0, "-", label="orbital energy / initial - 1")
    ax.axhline(0.0, color="0.7", lw=0.8)
    ax.set_xlabel("t / P (Kepler)")
    ax.legend(fontsize=8)
    dsep, de = float(np.max(np.abs(d / d[0] - 1.0))), float(np.max(np.abs(e / e[0] - 1.0)))
    ax.set_title(f"the mesh force (softened at about two cells): separation {100 * dsep:.1f} %, energy "
                 f"{100 * de:.2f} %", fontsize=10)
    ax = axs[1, 0]
    for k, cells in enumerate((32, 64)):
        work = runs / f"si-shu-{cells}"
        ini = read_ini(work / "input.ini")
        a3 = (float(ini["initial_conditions_region_1"]["p"]) / float(ini["initial_conditions_region_1"]["r"])) ** 1.5
        overdensity = float(ini["initial_conditions"]["sis_overdensity"])
        rate = si_oracle.shu_m0(overdensity) * a3 / float(ini["gravity"]["G"])
        col = si_oracle.read_history(next(work.glob("*-sinks_history.dat")))
        t, m = col["time"], col["m"]
        tm = 0.5 * (t[5:] + t[:-5])
        ax.plot(tm, (m[5:] - m[:-5]) / (t[5:] - t[:-5]) / rate, "-", color=f"C{k}", label=f"{cells}^3")
        window = t >= 0.4 * t[-1]
        fit = float(np.polyfit(t[window], m[window], 1)[0]) / rate
        ax.plot(t[window], np.full(window.sum(), fit), ":", color=f"C{k}", label=f"{cells}^3 fit: {fit:.3f}")
    ax.axhline(1.0, color="0.5", ls="--", lw=0.8, label="Shu (1977), m_0(29.3) = 138.9")
    ax.set_ylim(0.0, 2.0)
    ax.set_xlabel("t")
    ax.set_ylabel("dM / dt over m_0 a^3 / G")
    ax.legend(fontsize=8)
    ax.set_title("the overdense isothermal sphere (A = 29.3, F10): the accretion rate", fontsize=10)
    ax = axs[1, 1]
    work = runs / "si-collapse-amr"
    ngc = int(read_ini(work / "input.ini")["grid"]["ngc"])
    layer = []
    for blk in blocks(work, ngc, ("r",)):
        hi_z = blk["lo"][2] + blk["f"]["r"].shape[2] * blk["d"][2]
        if blk["lo"][2] <= 1.0e-12 < hi_z:  # the blocks holding the layer just above z = 0, its first plane
            k = int((1.0e-12 - blk["lo"][2]) / blk["d"][2])
            layer.append({"lo": blk["lo"], "d": blk["d"], "f": {"r": blk["f"]["r"][:, :, k : k + 1]}})
    im = field_map(ax, layer, lambda b: np.log10(b["f"]["r"][:, :, 0]), cmap="magma", outline=True)
    fig.colorbar(im, ax=ax, label="log10 rho")
    last = si_oracle.final_sinks(work)
    for s in last.values():
        ax.plot(s["x"], s["y"], "+", color="c", ms=12, mew=2)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    t_end = next(iter(last.values()))["time"] if last else float("nan")
    ax.set_title(f"the collapse on runtime AMR at t = {t_end:.2f}: the sink (+) on the finest level", fontsize=10)
    fig.suptitle("SI: sink particles (CPU, 2 ranks)")
    fig.savefig(out / "sink-particles.png", dpi=DPI)
    plt.close(fig)


def fig_radiative_cooling(out: Path, runs: Path) -> None:
    """CO (issue #93): radiative cooling (CPU, 2 ranks). Top left: the uniform box from T = 5 (cooling/check.sh co1),
    the temperature of every step against the isochoric ODE (Gauss-Legendre quadrature, co_oracle.py), the table's
    nodes dotted. Top right: the relative error of the CFL-step run and of the dt_factor 0.01 run, round-off. Bottom
    left: the radiative shock (co7) at t = 3, density and temperature against the steady cooling layer of the ODE
    aligned at the shock, the dense layer rho_d and the floor T_1 dashed. Bottom right: the distance of the shock from
    the centre against time, the line of slope V_s (the isothermal jump at T_1) through the last point."""
    sys.path.insert(0, str(HERE / "cooling"))
    import co_oracle  # noqa: PLC0415

    fig, axs = plt.subplots(2, 2, figsize=(12.5, 9.0), constrained_layout=True)
    box = co_oracle.Case(runs / "co-box")
    t0, rho = float(box.temperature[0]), float(box.r[0])
    t_floor = box.cooling_time_to(t0, rho, float(box.t_nodes[0]))
    grid = np.linspace(0.0, min(float(box.time[-1]), t_floor), 300)
    axs[0, 0].plot(grid, [box.temperature_at(t0, rho, float(t)) for t in grid], "-", color="0.5", lw=2.0,
                   label="ODE (quadrature)")
    every = max(1, box.time.size // 60)
    axs[0, 0].plot(box.time[::every], box.temperature[::every], "o", ms=3, label="run (every %d steps)" % every)
    for tn in box.t_nodes:
        axs[0, 0].axhline(tn, color="0.7", ls=":", lw=0.8)
    axs[0, 0].set_yscale("log")
    axs[0, 0].set_xlabel("t")
    axs[0, 0].set_ylabel("T")
    axs[0, 0].set_title("the uniform box from T = 5: through the extension and the three segments", fontsize=10)
    axs[0, 0].legend(fontsize=8)
    for name, label in (("co-box", "CFL step, from T = 5"), ("co-limited", "dt_factor 0.01, from T = 1")):
        c = co_oracle.Case(runs / name)
        t0, rho = float(c.temperature[0]), float(c.r[0])
        before = c.time < c.cooling_time_to(t0, rho, float(c.t_nodes[0])) * (1.0 - 1.0e-9)
        oracle = np.array([c.temperature_at(t0, rho, float(t)) for t in c.time[before]])
        axs[0, 1].semilogy(c.time[before], np.maximum(np.abs(c.temperature[before] / oracle - 1.0), FLOOR), "-",
                           lw=0.8, label=label)
    axs[0, 1].axhline(co_oracle.TOL_T, color="tab:red", ls="--", lw=0.8, label="bound")
    axs[0, 1].set_xlabel("t")
    axs[0, 1].set_ylabel("|T / T_ODE - 1|")
    axs[0, 1].set_ylim(FLOOR, 1.0e-10)
    axs[0, 1].set_title("Townsend's exact integration: round-off at any step", fontsize=10)
    axs[0, 1].legend(fontsize=8)
    work = runs / "co-shock"
    c = co_oracle.Case(work)
    ini = _ini(work)
    ngc = int(ini["grid"]["ngc"])
    reg = ini["initial_conditions_region_1"]
    rho0, u0, p0 = float(reg["r"]), float(reg["u"]), float(reg["p"])
    g, gas, t1 = c.gamma, c.R, float(c.t_nodes[0])
    vs = (-u0 + np.sqrt(u0**2 + 4.0 * gas * t1)) / 2.0
    m, pm = rho0 * (u0 + vs), rho0 * (u0 + vs) ** 2 + p0
    mach2 = (u0 + vs) ** 2 / (g * p0 / rho0)
    rho1 = rho0 * (g + 1.0) * mach2 / ((g - 1.0) * mach2 + 2.0)
    p1 = p0 * (2.0 * g * mach2 - (g - 1.0)) / (g + 1.0)
    temps = np.geomspace(p1 / (rho1 * gas), t1 * (1.0 + 1.0e-12), 200001)
    w = (pm / m - np.sqrt((pm / m) ** 2 - 4.0 * gas * temps)) / 2.0
    mid = np.sqrt(temps[1:] * temps[:-1])
    rho_mid = m / ((pm / m - np.sqrt((pm / m) ** 2 - 4.0 * gas * mid)) / 2.0)
    h = g / (g - 1.0) * gas * temps + 0.5 * w**2
    xi = np.concatenate([[0.0], np.cumsum(-m * np.diff(h) / ((rho_mid / c.m) ** 2 * c.lam(mid)))])
    its = sorted(int(f.name.split("-")[-2]) for f in work.glob("*-proc000000.h5"))
    time_of = dict(zip(c.col["it"].astype(int), c.time, strict=True))

    def front(x: np.ndarray, r: np.ndarray) -> float:
        xl, rl = x[x < 0.5], r[x < 0.5]
        thr = 0.5 * (rho0 + rho1)
        i = int(np.argmax(rl > thr))
        return float(xl[i - 1] + (thr - rl[i - 1]) * (xl[i] - xl[i - 1]) / (rl[i] - rl[i - 1]))

    x, q = co_oracle.checkpoint_line(work, its[-1], ngc)
    temp = (g - 1.0) * (q["rE"] - 0.5 * q["ru"] ** 2 / q["r"]) / (q["r"] * gas)
    xs = front(x, q["r"])
    ax = axs[1, 0]
    ax.plot(x, q["r"], "o", ms=3, label="density")
    ax.plot(xs + xi, m / w, "-", color="0.4", lw=1.2, label="ODE cooling layer")
    ax.axhline(m / vs, color="0.6", ls="--", lw=0.8, label=f"rho_d = {m / vs:.2f}")
    ax.set_xlim(xs - 0.05, 0.52)
    ax.set_xlabel("x")
    ax.set_ylabel("rho")
    ax2 = ax.twinx()
    ax2.plot(x, temp, "s", ms=2, color="tab:red", label="temperature")
    ax2.plot(xs + xi, temps, "-", color="tab:red", lw=0.8, alpha=0.6)
    ax2.axhline(t1, color="tab:red", ls="--", lw=0.6)
    ax2.set_ylabel("T", color="tab:red")
    ax.legend(fontsize=8, loc="center right")
    ax.set_title(f"the radiative shock at t = {time_of[its[-1]]:.1f}: the layer of 20 cells, the dense layer", fontsize=10)
    times, dist = [], []
    for it in its[1:]:
        xx, qq = co_oracle.checkpoint_line(work, it, ngc)
        times.append(time_of[it])
        dist.append(0.5 - front(xx, qq["r"]))
    times, dist = np.array(times), np.array(dist)
    axs[1, 1].plot(times, dist, "o", ms=4, label="shock distance from the centre")
    axs[1, 1].plot(times, dist[-1] + vs * (times - times[-1]), "--", color="0.5", label=f"slope V_s = {vs:.4f}")
    axs[1, 1].axvline(co_oracle.SHOCK_T_FIT, color="0.7", ls=":", lw=0.8)
    axs[1, 1].set_xlabel("t")
    axs[1, 1].legend(fontsize=8)
    axs[1, 1].set_title("the structure settles after t ~ 1 and moves at V_s (fit from the dotted line)", fontsize=10)
    fig.suptitle("CO: optically thin radiative cooling (CPU, 2 ranks)")
    fig.savefig(out / "radiative-cooling.png", dpi=DPI)
    plt.close(fig)


def fig_isothermal_eos(out: Path, runs: Path) -> None:
    """EO (issue #100, P1): the isothermal gas P = c0^2 rho (CPU). Top left: the shock tube (eos/check.sh eo1) at
    t = 0.2, density and transverse velocity against the exact solution (eos_oracle.py), WENO-5 characteristic and
    weno-riemann HLLC. Top right: the Mach-5 collision (eo2) at t = 1, the dense layer rho* = M^2 and its decaying
    post-shock oscillation train. Bottom left: the L1 density error of the acoustic wave (eo3) after one period against
    N, the slope 5 dashed. Bottom right: the wave of amplitude 0.3 (eo5, 200 cells), which breaks into a shock at t ~ 0.53,
    its density at t = 0, 0.5, 1 and, inset, the relative drift of the total mass, round-off."""
    sys.path.insert(0, str(HERE / "eos"))
    import eos_oracle as eo  # noqa: PLC0415

    fig, axs = plt.subplots(2, 2, figsize=(12.5, 9.0), constrained_layout=True)
    eos = eo.isothermal(1.0)
    ax = axs[0, 0]
    sol = eo.Solution(eos, eo.State(1.0, 0.0, 0.3), eo.State(0.125, 0.0, -0.2))
    ax2 = ax.twinx()
    for name, label, marker in (("eo-tube", "WENO-5 characteristic", "o"), ("eo-tube-hllc", "weno-riemann HLLC", "s")):
        work = runs / name
        it = eo.checkpoints(work)[-1]
        t = eo.checkpoint_time(work, it)
        x, q = eo.checkpoint_line(work, it)
        ax.plot(x, q["r"], marker, ms=2.5, mfc="none", label=f"rho, {label}")
        ax2.plot(x, q["rv"] / q["r"], marker, ms=2.0, color="tab:red", alpha=0.6, mfc="none")
    xs = np.linspace(0.0, 1.0, 2001)
    exact = [sol.sample((xi - 0.5) / t) for xi in xs]
    ax.plot(xs, [s.rho for s in exact], "-", color="0.3", lw=1.0, label="exact")
    ax2.plot(xs, [s.v for s in exact], "-", color="tab:red", lw=0.8, label="v exact")
    ax2.set_ylabel("v (transverse velocity)", color="tab:red")
    ax.set_xlabel("x")
    ax.set_ylabel("rho")
    ax.legend(fontsize=8, loc="lower left")
    ax.set_title(f"shock tube, 400 cells, t = {t:.1f}: rarefaction, contact (v only), shock", fontsize=10)
    ax = axs[0, 1]
    work = runs / "eo-collide"
    it = eo.checkpoints(work)[-1]
    t = eo.checkpoint_time(work, it)
    x, q = eo.checkpoint_line(work, it)
    sol = eo.Solution(eos, eo.State(1.0, 5.0), eo.State(1.0, -5.0))
    ax.plot(x, q["r"], "o", ms=2.5, mfc="none", label="run")
    ax.plot(xs, [sol.sample((xi - 0.5) / t).rho for xi in xs], "-", color="0.3", lw=1.0, label="exact")
    ax.axhline(sol.rho_star, color="0.6", ls="--", lw=0.8, label=f"rho* = M^2 = {sol.rho_star:.2f}")
    ax.set_xlim(0.2, 0.8)
    ax.set_xlabel("x")
    ax.set_ylabel("rho")
    ax.legend(fontsize=8)
    ax.set_title(f"Mach-5 collision, 400 cells, t = {t:.0f}: the layer mean within 1e-3", fontsize=10)
    ax = axs[1, 0]
    ns, errs = [], []
    for n in (12, 24, 48):
        work = runs / f"eo-wave-{n}"
        it = eo.checkpoints(work)[-1]
        x, q = eo.checkpoint_line(work, it)
        rho_ex, _ = eo.linear_wave(eos, 1.0, 1.0e-6, 2.0 * np.pi, x, eo.checkpoint_time(work, it))
        ns.append(x.size)
        errs.append(float(np.mean(np.abs(q["r"] - rho_ex))))
    ns, errs = np.array(ns), np.array(errs)
    ax.loglog(ns, errs, "o-", label="L1 density error")
    ax.loglog(ns, errs[-1] * (ns / ns[-1]) ** -5.0, "--", color="0.5", label="slope 5")
    for k in range(1, ns.size):
        order = np.log(errs[k - 1] / errs[k]) / np.log(ns[k] / ns[k - 1])
        ax.annotate(f"{order:.2f}", (np.sqrt(ns[k - 1] * ns[k]), np.sqrt(errs[k - 1] * errs[k])), fontsize=8)
    ax.set_xticks(ns, [str(n) for n in ns])
    ax.minorticks_off()
    ax.set_xlabel("N")
    ax.set_ylabel("L1")
    ax.legend(fontsize=8)
    ax.set_title("acoustic wave, amplitude 1e-6, one period: SSP-54, CFL 0.1", fontsize=10)
    ax = axs[1, 1]
    work = runs / "eo-steep"
    its = eo.checkpoints(work)
    times = np.array([eo.checkpoint_time(work, it) for it in its])
    for target in (0.0, 0.5, 1.0):
        it = its[int(np.argmin(np.abs(times - target)))]
        x, q = eo.checkpoint_line(work, it)
        ax.plot(x, q["r"], "-", lw=1.0, label=f"t = {eo.checkpoint_time(work, it):.2f}")
    ax.set_xlabel("x")
    ax.set_ylabel("rho")
    ax.legend(fontsize=8, loc="lower left")
    ax.set_title("amplitude 0.3: the wave breaks at t ~ 0.53, rE stays 0", fontsize=10)
    names, rows = eo.history(work)
    mass = rows[:, names.index("int_r")]
    inset = ax.inset_axes([0.62, 0.62, 0.35, 0.33])
    inset.semilogy(rows[:, names.index("time")], np.maximum(np.abs(mass / mass[0] - 1.0), FLOOR), "-", lw=0.8)
    inset.set_ylim(FLOOR, 1.0e-12)
    inset.set_title("|M / M0 - 1|", fontsize=8)
    inset.tick_params(labelsize=7)
    fig.suptitle("EO: the isothermal equation of state, P = c0^2 rho (CPU)")
    fig.savefig(out / "isothermal-eos.png", dpi=DPI)
    plt.close(fig)


def _turbulence_history(work: Path) -> np.ndarray:
    """Return the turbulence history per unit volume, rows run twice by a restart kept once, the last copy."""
    rows = np.loadtxt(work / "tgv-turbulence_history.dat", comments="VARIABLES", ndmin=2)
    _, last = np.unique(rows[::-1, 0], return_index=True)
    rows = rows[::-1][last]
    rows[:, 2:] /= (2.0 * np.pi) ** 3
    return rows


def _dns_curve(axs) -> None:
    """Draw the 512^3 spectral DNS of the High-Order CFD Workshop, C3.5 (turbulence/reference/)."""
    path = Path(__file__).resolve().parent / "turbulence" / "reference" / "spectral_Re1600_512.gdiag"
    if not path.exists():
        return
    t, _, d, z = np.loadtxt(path, comments="#").T
    axs[0].plot(t, d, color="k", ls="--", lw=1.0, label="DNS $512^3$")
    axs[1].plot(t, z, color="k", ls="--", lw=1.0, label="DNS $512^3$")


def _turbulence_panels(axs, runs: Path, cases: list[tuple[str, str]], tscale: float = 1.0, dns: bool = False) -> None:
    """Draw -dK/dt and the enstrophy of the cases (name, label) on the two axes; a case not run yet is left out."""
    if dns:
        _dns_curve(axs)
    for name, label in cases:
        work = runs / name
        if not (work / "tgv-turbulence_history.dat").exists():
            continue
        h = _turbulence_history(work)
        axs[0].plot(h[:, 1] / tscale, -np.gradient(h[:, 2], h[:, 1]), label=label, lw=1.2)
        axs[1].plot(h[:, 1] / tscale, h[:, 3], label=label, lw=1.2)
    axs[0].set_ylabel(r"$-dK/dt$")
    axs[1].set_ylabel(r"$Z$")
    for ax in axs:
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)


def fig_tgv_iles(out: Path, runs: Path) -> None:
    """T0.3, T0.4 (issue #119): the ILES baseline on the Taylor-Green vortex, Re 1600, from verification/turbulence/tgv_campaign.sh
    (`runs/tgv/<case>`). Rows: M 0.1 on the WENO-5 flux splitting at 64, 128, 256; M 0.1 at 128 by scheme and order; M 1.25 at 64, 128, 256.
    Left the total dissipation -dK/dt, right the enstrophy, both per unit volume; the dotted line is the enstrophy peak about 10.3 quoted
    for the incompressible reference by Svard (2022). The DNS curves themselves are not available to this tree."""
    root = runs / "tgv"
    if not (root / "m0.1-weno-5-n64").exists():
        raise FileNotFoundError(root / "m0.1-weno-5-n64")
    fig, axs = plt.subplots(3, 2, figsize=(11.0, 10.0), constrained_layout=True, sharex=True)
    _turbulence_panels(axs[0], root, [(f"m0.1-weno-5-n{n}", f"WENO-5, ${n}^3$") for n in (64, 128, 256)], dns=True)
    _turbulence_panels(axs[1], root, [("m0.1-weno-5-n128", "WENO-5"), ("m0.1-riemann-5-n128", "WENO-5 HLLC"),
                                      ("m0.1-weno-7-n128", "WENO-7"), ("m0.1-weno-9-n128", "WENO-9")], dns=True)
    _turbulence_panels(axs[2], root, [(f"m1.25-weno-5-n{n}", f"$M_0$ 1.25, ${n}^3$") for n in (64, 128, 256)])
    axs[2, 0].set_xlabel("t")
    axs[2, 1].set_xlabel("t")
    fig.savefig(out / "tgv-iles.png", dpi=DPI)
    plt.close(fig)


def fig_tgv_models(out: Path, runs: Path) -> None:
    """T1, T0.6 (issue #119): M 0.1, Re 1600. Rows: the subgrid-scale models against no model at 64^3; the same at 128^3; a 2:1 box on the
    centre of the 64^3 grid against the uniform 64^3 and 128^3. Left -dK/dt, right the enstrophy."""
    root = runs / "tgv"
    if not (root / "m0.1-vreman-5-n64").exists():
        raise FileNotFoundError(root / "m0.1-vreman-5-n64")
    fig, axs = plt.subplots(3, 2, figsize=(11.0, 10.0), constrained_layout=True, sharex=True)
    for row, n in ((0, 64), (1, 128)):
        _turbulence_panels(axs[row], root, [(f"m0.1-weno-5-n{n}", f"no model, ${n}^3$"), (f"m0.1-vreman-5-n{n}", "Vreman"),
                                            (f"m0.1-wale-5-n{n}", "WALE"), (f"m0.1-sigma-5-n{n}", "Sigma")], dns=True)
    _turbulence_panels(axs[2], root, [("m0.1-weno-5-n64", "uniform $64^3$"), ("m0.1-box-5-n64", "2:1 box, tricubic, mean"),
                                      ("m0.1-box-q6-5-n64", "2:1 box, quintic, lagrange6"), ("m0.1-weno-5-n128", "uniform $128^3$")], dns=True)
    axs[2, 0].set_xlabel("t")
    axs[2, 1].set_xlabel("t")
    fig.savefig(out / "tgv-models.png", dpi=DPI)
    plt.close(fig)


def fig_hit(out: Path, runs: Path) -> None:
    """T0.5 (issue #119): decaying compressible isotropic turbulence, M_t 0.6, Re_lambda 100, k_0 4, tau = lambda_0 / u_rms = 0.5. Left the
    enstrophy against t / tau, right the spectrum of sqrt(rho) u at t / tau = 4 with the initial one."""
    root = runs / "tgv"
    if not (root / "hit-iles-5-n64").exists():
        raise FileNotFoundError(root / "hit-iles-5-n64")
    fig, axs = plt.subplots(1, 2, figsize=(11.0, 4.2), constrained_layout=True)
    cases = [("hit-iles-5-n64", "no model, $64^3$"), ("hit-vreman-5-n64", "Vreman, $64^3$"), ("hit-iles-5-n128", "no model, $128^3$"),
             ("hit-vreman-5-n128", "Vreman, $128^3$"), ("hit-iles-5-n256", "no model, $256^3$")]
    for name, label in cases:
        work = root / name
        if (work / "tgv-turbulence_history.dat").exists():
            h = _turbulence_history(work)
            axs[0].plot(h[:, 1] / 0.5, h[:, 3], label=label, lw=1.2)
        files = sorted(work.glob("spectrum-*.dat"))
        if files:
            sp = np.loadtxt(files[-1])
            axs[1].loglog(sp[1:, 0], sp[1:, 1], label=label, lw=1.2)
    k = np.arange(1, 129)
    axs[1].loglog(k, 16.0 * np.sqrt(2.0 / np.pi) / 4.0 * (k / 4.0) ** 4 * np.exp(-2.0 * (k / 4.0) ** 2), "k:", lw=0.8, label="initial")
    axs[1].set_ylim(1e-7, 2.0)
    axs[0].set_xlabel(r"$t/\tau$")
    axs[0].set_ylabel(r"$Z$")
    axs[1].set_xlabel("k")
    axs[1].set_ylabel("E(k)")
    for ax in axs:
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    fig.savefig(out / "hit.png", dpi=DPI)
    plt.close(fig)


def fig_tgv_hybrid(out: Path, runs: Path) -> None:
    """T2 (issue #119): the hybrid central/WENO scheme on the Taylor-Green vortex. Rows: M 0.1 at 64 and 128 against WENO-5, 128 and 256; with Vreman; M_0 1.25.
    Left -dK/dt, right the enstrophy; the dotted line as in `fig_tgv_iles`."""
    root = runs / "tgv"
    if not (root / "m0.1-hybrid-n64").exists():
        raise FileNotFoundError(root / "m0.1-hybrid-n64")
    fig, axs = plt.subplots(3, 2, figsize=(11.0, 10.0), constrained_layout=True, sharex=True)
    _turbulence_panels(axs[0], root, [("m0.1-hybrid-n64", "hybrid, $64^3$"), ("m0.1-hybrid-n128", "hybrid, $128^3$"), ("m0.1-weno-5-n128", "WENO-5, $128^3$"),
                                      ("m0.1-weno-5-n256", "WENO-5, $256^3$")], dns=True)
    _turbulence_panels(axs[1], root, [("m0.1-hybrid-n64", "hybrid, $64^3$"), ("m0.1-hybrid-vreman-n64", "hybrid + Vreman, $64^3$"), ("m0.1-hybrid-n128", "hybrid, $128^3$"),
                                      ("m0.1-hybrid-vreman-n128", "hybrid + Vreman, $128^3$")], dns=True)
    _turbulence_panels(axs[2], root, [("m1.25-hybrid-n128", "hybrid, $128^3$"), ("m1.25-hybrid-n256", "hybrid, $256^3$"), ("m1.25-weno-5-n128", "WENO-5, $128^3$"),
                                      ("m1.25-weno-5-n256", "WENO-5, $256^3$")])
    axs[2, 0].set_xlabel("t")
    axs[2, 1].set_xlabel("t")
    fig.savefig(out / "tgv-hybrid.png", dpi=DPI)
    plt.close(fig)
    fig, axs = plt.subplots(1, 2, figsize=(11.0, 3.6), constrained_layout=True)
    _turbulence_panels(axs, root, [("m0.1-hybrid-n64", "hybrid, uniform $64^3$"), ("m0.1-hybrid-box-n64", "hybrid, 2:1 box, WENO skin"),
                                   ("m0.1-hybrid-box-central-n64", "hybrid, 2:1 box, central skin"), ("m0.1-box-5-n64", "WENO-5, 2:1 box"),
                                   ("m0.1-hybrid-n128", "hybrid, uniform $128^3$")], dns=True)
    axs[0].set_xlabel("t")
    axs[1].set_xlabel("t")
    fig.savefig(out / "tgv-hybrid-box.png", dpi=DPI)
    plt.close(fig)


def fig_channel_wm(out: Path, runs: Path) -> None:
    """T3 (issue #119): the plane channel at bulk Mach 1.5, Re 3000 (Coleman, Kim & Moser 1995), after the no-slip leak fix (channel_cases_t35.txt). The
    wall shear stress, the mean driving force per unit volume times the half height, against time; left the equilibrium model (3rd-cell sample on three
    grids, matching height 0.15 with classical or semi-local damping) with resolved walls on the coarse grid and the wall-resolved reference, right the
    inverse-transformation model. The dashed band: Re_tau 220-222 as cited for the DNS, with the wall density 1.30 of the first table."""
    root = runs / "channel"
    if not (root / "wm-hybrid-g1").exists():
        raise FileNotFoundError(root / "wm-hybrid-g1")
    g1, g2, g3 = "$64\\times32\\times32$", "$96\\times48\\times48$", "$128\\times64\\times64$"
    panels = ((("resolved-hybrid", "resolved walls, $256\\times192\\times128$"), ("nowm-hybrid-g1", f"resolved walls, {g1}"),
               ("wm-hybrid-g1", f"3rd cell, {g1}"), ("wm-hybrid-g3", f"3rd cell, {g3}"), ("wm-hybrid-g3-h15", f"$h=0.15$, {g3}"),
               ("wm-hybrid-g2-h15-sl", f"$h=0.15$ semi-local, {g2}"), ("wm-hybrid-g3-h15-sl", f"$h=0.15$ semi-local, {g3}")),
              (("resolved-hybrid", "resolved walls, $256\\times192\\times128$"), ("wm-hybrid-g3-h15-inv", f"$h=0.15$, $u_e=1.18$, {g3}"),
               ("wm-hybrid-g3-h15-inv-f1", f"$h=0.15$, $u_e=1.18$, $T_f=1$, {g3}"), ("wm-hybrid-g2-h15-inv", f"$h=0.15$, $u_e=1.18$, {g2}"),
               ("wm-hybrid-g2-inv", f"3rd cell, $u_e=1.18$, {g2}"), ("wm-hybrid-g2-h15-inv-ue110", f"$h=0.15$, $u_e=1.10$, {g2}")))
    fig, axs = plt.subplots(1, 2, figsize=(11.0, 4.2), constrained_layout=True, sharey=True)
    for ax, cases, title in zip(axs, panels, ("equilibrium model", "inverse-transformation model"), strict=True):
        for name, label in cases:
            f = np.loadtxt(root / name / "channel-forcing_history.dat", ndmin=2, comments="VARIABLES")  # header since #119 follow-up
            _, last = np.unique(f[::-1, 0], return_index=True)  # restarts repeat rows: keep the last of each step
            f = f[::-1][last]
            w = max(1, len(f) // 300)
            sm = np.convolve(f[:, 2], np.ones(w) / w, "valid")  # no padding: a padded end would dip
            ax.plot(f[w // 2 : w // 2 + len(sm), 1][::w], sm[::w], label=label, lw=1.6 if name == "resolved-hybrid" else 1.0,
                    color="k" if name == "resolved-hybrid" else None)
        rhow = 1.30
        for ret in (220.0, 222.0):
            ax.axhline((ret / 3000.0) ** 2 / rhow, color="k", ls="--", lw=0.8)
        ax.axhline(3.0 / 3000.0, color="k", ls=":", lw=0.8)
        ax.set_xlabel("t ($h / U_b$)")
        ax.set_title(title, fontsize=9)
        ax.set_ylim(0.0, 6.0e-3)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7, loc="lower right")
    axs[0].set_ylabel(r"$\tau_w$")
    fig.savefig(out / "channel-wm.png", dpi=DPI)
    plt.close(fig)


def fig_channel_m3(out: Path, runs: Path) -> None:
    """T3 (issue #119): the plane channel at bulk Mach 3, Re 4880 (Coleman, Kim & Moser 1995), channel_cases_t3_mach3.txt. Left the wall shear stress
    against time of the equilibrium model on two grids; right the first cell of the two h = 0.15 runs on 128 x 64 x 64 against time, from the checkpoints
    of channel_cases_t3_mach3_drain.txt (the same runs, bitwise, with a checkpoint every 500 steps): T / T_w per wall (Favre plane means) and the share
    of the mass in the two first-cell layers."""
    root = runs / "channel"
    if not (root / "m3-wm-g3-h15").exists():
        raise FileNotFoundError(root / "m3-wm-g3-h15")
    sys.path.insert(0, str(HERE / "turbulence"))
    import channel_wall_cells as cw  # noqa: PLC0415

    g2, g3 = "$96\\times48\\times48$", "$128\\times64\\times64$"
    cases = (("m3-wm-g2", f"3rd cell, {g2}"), ("m3-wm-g2-h15-sl", f"$h=0.15$ semi-local, {g2}"), ("m3-wm-g3", f"3rd cell, {g3}"),
             ("m3-wm-g3-sl", f"3rd cell semi-local, {g3}"), ("m3-wm-g3-h15", f"$h=0.15$, {g3}"), ("m3-wm-g3-h15-sl", f"$h=0.15$ semi-local, {g3}"))
    fig, axs = plt.subplots(1, 3, figsize=(14.0, 4.0), constrained_layout=True)
    for name, label in cases:
        f = cw.history(root / name / "channel-forcing_history.dat")
        w = max(1, len(f) // 300)
        sm = np.convolve(f[:, 2], np.ones(w) / w, "valid")
        axs[0].plot(f[w // 2 : w // 2 + len(sm), 1][::w], sm[::w], label=label, lw=1.0)
    axs[0].axhline(3.0 / 4880.0, color="k", ls=":", lw=0.8)
    axs[0].set_ylabel(r"$\tau_w$")
    axs[0].set_title("equilibrium model", fontsize=9)
    tw = 1.0 / (1.4 * 9.0)
    for (name, label), color in zip((("m3-wm-g3-h15", "$h=0.15$"), ("m3-wm-g3-h15-sl", "$h=0.15$ semi-local")), ("C4", "C5"), strict=True):
        rows = []
        for t, tag in cw.checkpoints(root / name):
            lay, side, dy, _ = cw.layers(root / name, tag)
            d1 = min(lay)
            fav = [float((z[0] * z[3]).mean() / z[0].mean()) / tw for z in (side[(-1.0, d1)], side[(1.0, d1)])]
            rows.append((t, *fav, float(lay[d1][0].mean()) * dy))
        a = np.array(rows)
        axs[1].plot(a[:, 0], a[:, 1], color=color, label=f"{label}, $y_{{min}}$")
        axs[1].plot(a[:, 0], a[:, 2], color=color, ls="--", label=f"{label}, $y_{{max}}$")
        axs[2].plot(a[:, 0], a[:, 3], color=color, label=label)
    axs[1].axhline(1.0, color="k", lw=0.6)
    axs[1].set_ylabel(r"first cell $\tilde T / T_w$")
    axs[1].set_title(f"first cell, {g3}", fontsize=9)
    axs[2].axhline(axs[2].get_lines()[0].get_ydata()[0], color="k", ls=":", lw=0.8)
    axs[2].set_ylabel("first-cell share of the mass")
    axs[2].set_title(f"first cell, {g3} (dotted: uniform)", fontsize=9)
    for ax in axs:
        ax.set_xlabel("t ($h / U_b$)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.savefig(out / "channel-m3.png", dpi=DPI)
    plt.close(fig)


def fig_channel_m3_ev(out: Path, runs: Path) -> None:
    """T3 (issue #119): the plane channel at bulk Mach 3 with the wall model's eddy viscosity below h (wall_model_eddy_viscosity), 128 x 64 x 64,
    channel_cases_t3_mach3_ev.txt to t = 200 then channel_cases_t3_mach3_ev800.txt to t = 800. Left Re_tau against time, with the wall density of
    each checkpoint (first-cell mean pressure over T_w) interpolated in time; middle the first-cell T / T_w (Favre, both walls); right the wall heat
    flux over the forcing work in 50-unit windows, from the total-energy budget of channel_wall_cells.py (1 at a thermal steady state)."""
    root = runs / "channel"
    if not (root / "m3-wm-g3-ev").exists():
        raise FileNotFoundError(root / "m3-wm-g3-ev")
    sys.path.insert(0, str(HERE / "turbulence"))
    import channel_wall_cells as cw  # noqa: PLC0415

    tw = 1.0 / (1.4 * 9.0)
    cases = (("m3-wm-g3-h15-sl-ev", "$h=0.15$, semi-local"), ("m3-wm-g3-ev", "3rd cell, classical"), ("m3-wm-g3-h15-ev", "$h=0.15$, classical"))
    fig, axs = plt.subplots(1, 3, figsize=(14.0, 4.0), constrained_layout=True)
    for (name, label), color in zip(cases, ("C0", "C1", "C2"), strict=True):
        work = root / name
        f, c = cw.history(work / "channel-forcing_history.dat"), cw.history(work / "channel-conservation_history.dat")
        rows, ratio = [], 1.0
        for t, tag in cw.checkpoints(work):
            lay, _, _, _ = cw.layers(work, tag)
            r1, _, _, t1 = lay[min(lay)]
            rows.append((t, float((r1 * t1).mean()) / tw, float((r1 * t1).mean() / r1.mean()) / tw))
            ratio = sum(float(u.sum()) for _, u, _, _ in lay.values()) / sum(float((r * u).sum()) for r, u, _, _ in lay.values())
        a = np.array(rows)
        w = max(1, len(f) // 400)
        sm = np.convolve(f[:, 2], np.ones(w) / w, "valid")
        ts = f[w // 2 : w // 2 + len(sm), 1]
        axs[0].plot(ts[::w], 4880.0 * np.sqrt(sm[::w] * np.interp(ts[::w], a[:, 0], a[:, 1])), color=color, lw=1.0, label=label)
        axs[1].plot(a[:, 0], a[:, 2], color=color, label=label)
        work_rate = np.interp(c[:, 1], f[:, 1], f[:, 2]) * c[:, 3] * ratio  # int(u dV) from int(rho u dV), the ratio of the last checkpoint
        win = []
        for lo in range(0, int(c[-1, 1] + 1e-9), 50):
            m = (c[:, 1] > lo) & (c[:, 1] <= lo + 50.0)
            if m.sum() > 3:
                wr = float(work_rate[m].mean())
                win.append((lo + 25.0, (wr - np.polyfit(c[m, 1], c[m, 6], 1)[0]) / wr))
        b = np.array(win)
        axs[2].plot(b[:, 0], b[:, 1], "o-", color=color, ms=3, label=label)
    axs[0].axhline(451.0, color="k", ls="--", lw=0.8, label="DNS")
    axs[0].set_ylabel(r"$Re_\tau = Re\sqrt{\tau_w \rho_w}$")
    axs[1].axhline(1.0, color="k", lw=0.6)
    axs[1].set_ylabel(r"first cell $\tilde T / T_w$")
    axs[2].axhline(1.0, color="k", lw=0.6)
    axs[2].set_ylabel(r"$Q_w / W$, 50-unit windows")
    for ax in axs:
        ax.set_xlabel("t ($h / U_b$)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.savefig(out / "channel-m3-ev.png", dpi=DPI)
    plt.close(fig)


def _fig_tbl(out: Path, runs: Path, case: str, stat_name: str, png: str, recovery: float, cf_top: float, re_inf: float | None = None, show_bq: bool = False) -> None:
    """A wall-modelled boundary layer of T3.7 against its Zhang, Duan & Choudhari (2018) station (fig_tbl_m2p5, fig_tbl_m6); show_bq adds the wall
    heat-flux parameter to the title (a cold wall: near the recovery temperature it is ~0)."""
    import json  # noqa: PLC0415
    import tempfile  # noqa: PLC0415

    work = runs / "tbl" / case
    if not work.exists():
        raise FileNotFoundError(work)
    sys.path.insert(0, str(HERE / "turbulence"))
    import tbl_oracle as to  # noqa: PLC0415

    stat = HERE / "turbulence" / "reference" / stat_name
    with tempfile.TemporaryDirectory() as tmp:
        js = Path(tmp) / "tbl.json"
        to.compare(str(work), str(stat), 180.0001, str(js), re_inf)
        j = json.loads(js.read_text())
    _, d = to.read_stat(stat)
    ist = j["station"]
    fig, axs = plt.subplots(1, 3, figsize=(14.0, 4.0), constrained_layout=True)
    re_t = np.array(j["re_theta"])
    cf = np.array([np.nan if c is None else c for c in j["cf"]])
    cfm = np.array([np.nan if c is None else c for c in j["cf_mom"]])
    ax = axs[0]
    x = np.array(j["x"])
    ok = np.isfinite(cfm)
    ax.plot(x[ok], cfm[ok] * 1e3, color="0.7", lw=0.6, label=r"momentum integral $2\,d\theta/dx$")
    ax.plot(x, cf * 1e3, color="C0", lw=1.4, label=r"wall model's $\tau_w$")
    ax.plot([x[ist]], [j["cf_dns"] * 1e3], "ks", label=f"DNS at its $Re_\\theta$ {j['re_dns']:.0f}")
    ax.axvspan(recovery, x[-1], color="0.9", zorder=0, label="past the recovery length")
    tw = ax.twinx()
    tw.plot(x, re_t, color="C1", lw=0.8)
    tw.set_ylabel(r"$Re_\theta$", color="C1")
    ax.set_xlabel(r"$x/\delta_i$")
    ax.set_ylabel(r"$C_f\times10^3$")
    ax.set_ylim(0.0, cf_top)
    ax = axs[1]
    ax.semilogx(j["yplus"], j["uvd"], "o-", color="C0", ms=3, label="wall-modelled LES")
    ax.semilogx(d[1:, 2], d[1:, 24], "k-", lw=1.0, label="DNS")
    yp = np.logspace(1.0, 3.0, 20)
    ax.semilogx(yp, np.log(yp) / 0.41 + 5.2, "k:", lw=0.8, label="log law")
    ax.set_xlim(1.0, 3000.0)
    ax.set_xlabel(r"$y^+$")
    ax.set_ylabel(r"$u^+_{VD}$")
    ax = axs[2]
    eta = np.array(j["y"]) / j["delta_station"]
    for (k, col, lab), c in zip((("u", 8, "u"), ("v", 10, "v (normal)"), ("w", 9, "w (span)")), ("C0", "C1", "C2"), strict=True):
        ax.plot(eta, j["rms"][k], color=c, label=rf"${lab.split()[0]}_{{rms}}$" + (" " + lab.split()[1] if " " in lab else ""))
        ax.plot(d[:, 1], d[:, col], color=c, ls="--", lw=0.9)
    ax.plot(eta, -np.array(j["uv"]), color="C3", label=r"$-\langle u'v'\rangle$")
    ax.plot(d[:, 1], -d[:, 15], color="C3", ls="--", lw=0.9)
    ax.set_xlim(0.0, 1.3)
    ax.set_xlabel(r"$y/\delta$")
    ax.set_ylabel(r"over $u_\tau$ ($u_\tau^2$); dashed: DNS")
    for ax in axs:
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    title = f"station x = {j['x'][ist]:.1f} $\\delta_i$, $Re_\\theta$ = {re_t[ist]:.0f}"
    if show_bq:
        title += f", $B_q$ = {j['b_q']:.4f} (DNS {j['b_q_dns']:.4f})"
    fig.suptitle(title, fontsize=9)
    fig.savefig(out / png, dpi=DPI)
    plt.close(fig)


def fig_tbl_m2p5(out: Path, runs: Path) -> None:
    """T3.7 (issue #119): the Mach 2.5 boundary layer of the Zhang, Duan & Choudhari (2018) DNS (case M2p5), wall-modelled, digital-filter inflow, on the
    90 delta_i box of tbl_cases_t37_l90.txt, the checkpoints and the wall history of 180 < t <= 360 averaged over the span and in time (tbl_oracle.py
    compare). Left C_f from the wall model's tau_w (wall_history_save) and, grey, from the momentum integral 2 d theta / dx (a quadratic fit of theta
    over +-3 delta_i), the DNS at its station; middle u+_VD against y+ at the station of the DNS's Re_theta
    (with the run's own u_tau), the DNS and the log law (the left panel against x, Re_theta on the right axis); right the rms of u, v (wall-normal), w (spanwise) and -<u'v'> over u_tau against y / delta."""
    _fig_tbl(out, runs, "m2p5-wm-l90", "M2p5_Stat.txt", "tbl-m2p5.png", 40.0, 6.0)


def fig_tbl_m6(out: Path, runs: Path) -> None:
    """T3.7 (issue #119): the Mach 5.86 cold-wall layer of the same DNS (case M6Tw076, T_w / T_r = 0.76) on the 120 delta_i box of
    tbl_cases_t37_m6.txt, the panels of fig_tbl_m2p5; Re_theta with the DNS's free-stream Reynolds number (the input's is lowered by the viscosity
    matched at the wall), B_q from the wall model's q_w in the title."""
    _fig_tbl(out, runs, "m6tw076-wm", "M6Tw076_Stat.txt", "tbl-m6.png", 50.0, 3.0, re_inf=137350.0, show_bq=True)


def fig_tbl_m2p5_res(out: Path, runs: Path) -> None:
    """T3.7 (issue #119): the Mach 2.5 boundary layer at delta_i / 12 (tbl_cases_t37_l90.txt) and delta_i / 16 (tbl_cases_t37_r16.txt), the
    same box, wall model and inflow, the matching point the 3rd cell in both, against the DNS (tbl_oracle.py compare of each, 180 < t <= 360).
    Left C_f from the wall model's tau_w against x, the DNS at its station; middle u+_VD at the station of the DNS's Re_theta, each with its own
    u_tau; right the rms of u, v, w and -<u'v'> over u_tau against y / delta (solid delta_i / 16, dashed delta_i / 12, black the DNS)."""
    import json  # noqa: PLC0415
    import tempfile  # noqa: PLC0415

    sys.path.insert(0, str(HERE / "turbulence"))
    import tbl_oracle as to  # noqa: PLC0415

    stat = HERE / "turbulence" / "reference" / "M2p5_Stat.txt"
    res = {}
    for case, lab in (("m2p5-wm-l90", r"$\delta_i/12$"), ("m2p5-wm-r16", r"$\delta_i/16$")):
        work = runs / "tbl" / case
        if not work.exists():
            raise FileNotFoundError(work)
        with tempfile.TemporaryDirectory() as tmp:
            js = Path(tmp) / "tbl.json"
            to.compare(str(work), str(stat), 180.0001, str(js))
            res[lab] = json.loads(js.read_text())
    _, d = to.read_stat(stat)
    fig, axs = plt.subplots(1, 3, figsize=(14.0, 4.0), constrained_layout=True)
    for (lab, j), ls in zip(res.items(), ("--", "-"), strict=True):
        x = np.array(j["x"])
        cf = np.array([np.nan if c is None else c for c in j["cf"]])
        ist = j["station"]
        axs[0].plot(x, cf * 1e3, color="C0", ls=ls, lw=1.2, label=f"{lab}: {cf[ist] * 1e3:.3f} at x = {x[ist]:.1f}")
        axs[1].semilogx(j["yplus"], j["uvd"], color="C0", ls=ls, marker="o", ms=2.5, label=lab)
        eta = np.array(j["y"]) / j["delta_station"]
        for k, c in zip(("u", "v", "w"), ("C0", "C1", "C2"), strict=True):
            axs[2].plot(eta, j["rms"][k], color=c, ls=ls, lw=1.0)
        axs[2].plot(eta, -np.array(j["uv"]), color="C3", ls=ls, lw=1.0)
    j = next(iter(res.values()))
    axs[0].plot([j["x"][j["station"]]], [j["cf_dns"] * 1e3], "ks", label=f"DNS {j['cf_dns'] * 1e3:.3f}")
    axs[0].set_xlabel(r"$x/\delta_i$")
    axs[0].set_ylabel(r"$C_f\times10^3$ (wall model's $\tau_w$)")
    axs[0].set_ylim(0.0, 3.5)
    axs[1].semilogx(d[1:, 2], d[1:, 24], "k-", lw=1.0, label="DNS")
    axs[1].set_xlim(1.0, 3000.0)
    axs[1].set_xlabel(r"$y^+$")
    axs[1].set_ylabel(r"$u^+_{VD}$")
    for col, c in ((8, "C0"), (10, "C1"), (9, "C2")):
        axs[2].plot(d[:, 1], d[:, col], color=c, ls=":", lw=1.2)
    axs[2].plot(d[:, 1], -d[:, 15], color="C3", ls=":", lw=1.2)
    axs[2].plot([], [], "k-", label=r"$\delta_i/16$")
    axs[2].plot([], [], "k--", label=r"$\delta_i/12$")
    axs[2].plot([], [], "k:", label="DNS")
    axs[2].set_xlim(0.0, 1.3)
    axs[2].set_xlabel(r"$y/\delta$")
    axs[2].set_ylabel(r"$u_{rms}, v_{rms}, w_{rms}$ (C0, C1, C2), $-\langle u'v'\rangle$ (C3) over $u_\tau$")
    for ax in axs:
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.savefig(out / "tbl-m2p5-res.png", dpi=DPI)
    plt.close(fig)


def fig_tbl_hdef(out: Path, runs: Path) -> None:
    """T3.7 (issue #119): the Mach 2.5 layer at delta_i / 12, four runs that differ in one setting each (tbl_cases_t37_l90.txt, the baseline;
    tbl_cases_t37_hdef.txt, the filter's integral lengths 1.2, 0.5, 0.5 delta_i; tbl_cases_t37_sgs.txt, WALE and Vreman; the span of 12 delta_i,
    whose checkpoints stay on the cluster, in the table only),
    against the DNS (tbl_oracle.py compare of each, 180 < t <= 360). Left H against the local edge state against x, the DNS at its station;
    middle u+_VD at the station of the DNS's Re_theta, each with its own u_tau; right -<u'v'> over u_tau^2 against y / delta."""
    import json  # noqa: PLC0415
    import tempfile  # noqa: PLC0415

    sys.path.insert(0, str(HERE / "turbulence"))
    import tbl_oracle as to  # noqa: PLC0415

    stat = HERE / "turbulence" / "reference" / "M2p5_Stat.txt"
    res = {}
    for case, lab in (("m2p5-wm-l90", "baseline"), ("m2p5-wm-df", r"lengths $1.2, 0.5, 0.5\,\delta_i$"), 
                      ("m2p5-wm-wale", "WALE"), ("m2p5-wm-vreman", "Vreman")):
        work = runs / "tbl" / case
        if not work.exists():
            raise FileNotFoundError(work)
        with tempfile.TemporaryDirectory() as tmp:
            js = Path(tmp) / "tbl.json"
            to.compare(str(work), str(stat), 180.0001, str(js))
            res[lab] = json.loads(js.read_text())
    _, d = to.read_stat(stat)
    fig, axs = plt.subplots(1, 3, figsize=(14.0, 4.0), constrained_layout=True)
    for (lab, j), c in zip(res.items(), ("C0", "C1", "C3", "C4"), strict=True):
        ist = j["station"]
        h = np.array([np.nan if v is None else v for v in j["H"]])
        axs[0].plot(j["x"], h, color=c, lw=1.2, label=f"{lab}: {h[ist]:.2f} at x = {j['x'][ist]:.1f}")
        axs[1].semilogx(j["yplus"], j["uvd"], color=c, marker="o", ms=2.5, label=lab)
        axs[2].plot(np.array(j["y"]) / j["delta_station"], -np.array(j["uv"]), color=c, lw=1.0, label=lab)
    j = next(iter(res.values()))
    axs[0].plot([j["x"][j["station"]]], [j["h_dns"]], "ks", label=f"DNS {j['h_dns']:.2f}")
    axs[0].set_xlabel(r"$x/\delta_i$")
    axs[0].set_ylabel(r"$H=\delta^*/\theta$")
    axs[1].semilogx(d[1:, 2], d[1:, 24], "k-", lw=1.0, label="DNS")
    axs[1].set_xlim(1.0, 3000.0)
    axs[1].set_xlabel(r"$y^+$")
    axs[1].set_ylabel(r"$u^+_{VD}$")
    axs[2].plot(d[:, 1], -d[:, 15], "k-", lw=1.0, label="DNS")
    axs[2].set_xlim(0.0, 1.3)
    axs[2].set_xlabel(r"$y/\delta$")
    axs[2].set_ylabel(r"$-\langle u'v'\rangle/u_\tau^2$")
    for ax in axs:
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.savefig(out / "tbl-m2p5-hdef.png", dpi=DPI)
    plt.close(fig)


def fig_tbl_edge(out: Path, runs: Path) -> None:
    """T3.7 (issue #119): H against the local edge state, as the DNS normalises its profiles, and against the nominal free stream, which the
    compression of the free stream over the layer biases (tbl_oracle.py compare of each, 180 < t <= 360). Left the Mach 2.5 baseline
    (tbl_cases_t37_l90.txt), right the Mach 5.86 cold wall (tbl_cases_t37_m6.txt), H against x, the DNS's header H and its profile's (the
    same integrals) at its station; middle p_e / p_inf and rho_e / rho_inf at the edge of both layers against x."""
    import json  # noqa: PLC0415
    import tempfile  # noqa: PLC0415

    sys.path.insert(0, str(HERE / "turbulence"))
    import tbl_oracle as to  # noqa: PLC0415

    fig, axs = plt.subplots(1, 3, figsize=(14.0, 4.0), constrained_layout=True)
    for (case, stat, re_inf, x_dns, ax, lab), c in zip(
        (("m2p5-wm-l90", "M2p5_Stat.txt", None, 53.0, axs[0], "Mach 2.5"), ("m6tw076-wm", "M6Tw076_Stat.txt", 137350.0, 54.0, axs[2], "Mach 5.86")),
        ("C0", "C3"), strict=True):
        work = runs / "tbl" / case
        if not work.exists():
            raise FileNotFoundError(work)
        st = HERE / "turbulence" / "reference" / stat
        with tempfile.TemporaryDirectory() as tmp:
            js = Path(tmp) / "tbl.json"
            to.compare(str(work), str(st), 180.0001, str(js), re_inf)
            j = json.loads(js.read_text())
        x = np.array(j["x"])
        ist = j["station"]
        h, hn = (np.array([np.nan if v is None else v for v in j[k]]) for k in ("H", "H_nominal"))
        ax.plot(x, h, color=c, lw=1.2, label=f"against the edge state: {h[ist]:.2f} at x = {x[ist]:.1f}")
        ax.plot(x, hn, color=c, lw=0.8, ls="--", label=f"against the nominal free stream: {hn[ist]:.2f}")
        ax.plot([x_dns], [j["h_dns"]], "ks", label=f"DNS, its header: {j['h_dns']:.2f}")
        ax.plot([x_dns], [j["h_dns_profile"]], "k^", label=f"DNS, its profile: {j['h_dns_profile']:.2f}")
        ax.set_xlabel(r"$x/\delta_i$")
        ax.set_ylabel(rf"$H=\delta^*/\theta$, {lab}")
        axs[1].plot(x, j["p_e"], color=c, lw=1.0, label=rf"{lab}: $p_e/p_\infty$")
        axs[1].plot(x, j["rho_e"], color=c, lw=1.0, ls=":", label=rf"{lab}: $\rho_e/\rho_\infty$")
    axs[1].axhline(1.0, color="k", lw=0.6)
    axs[1].set_xlabel(r"$x/\delta_i$")
    axs[1].set_ylabel(r"the edge state (means over $1.5$-$2.5\,\delta$)")
    for ax in axs:
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.savefig(out / "tbl-edge.png", dpi=DPI)
    plt.close(fig)


def fig_shockgen(out: Path, runs: Path) -> None:
    """#121 S3: the oblique-shock generator (boundary/check.sh leg sg1, Mach 2, deflection 10 degrees, 64 x 32 cells, t = 2.5). Left: p / p1
    in the x-y plane, the shock line of the theory (dashed, beta 39.314 from the foot x = 0.5 at the top) and the streamline from its foot
    (dotted). Right: p / p1 and rho / rho1 along the row nearest y = 0.5 against the step of Rankine-Hugoniot at the theory's shock."""
    import math  # noqa: PLC0415

    sys.path.insert(0, str(HERE / "boundary"))
    import shockgen_oracle as so  # noqa: PLC0415

    work = runs / "boundary" / "work-adam_flume_cpu-np2-sg1-def"
    if not work.exists():
        raise FileNotFoundError(work)
    th = so.theory(2.0, 10.0, None)
    c = so.cells(work)
    tb, tt = math.tan(math.radians(th["beta"])), math.tan(math.radians(th["theta"]))
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 4.0), constrained_layout=True)
    ax = axs[0]
    xs, ys = np.unique(c["x"]), np.unique(c["y"])
    grid = np.full((len(ys), len(xs)), np.nan)
    ix, iy = np.searchsorted(xs, c["x"]), np.searchsorted(ys, c["y"])
    grid[iy, ix] = c["p"] / so.P_INF
    im = ax.pcolormesh(xs, ys, grid, shading="nearest", cmap="viridis")
    fig.colorbar(im, ax=ax, label=r"$p/p_1$")
    yy = np.linspace(0.0, 1.0, 50)
    ax.plot(0.5 + (1.0 - yy) / tb, yy, "w--", lw=1.0, label=rf"theory, $\beta$ = {th['beta']:.3f}$^\circ$")
    xx = np.linspace(0.5, 2.0, 50)
    ax.plot(xx, 1.0 - (xx - 0.5) * tt, "w:", lw=1.0, label="streamline from the foot")
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$y$")
    ax.set_aspect("equal")
    ax.legend(fontsize=7, loc="lower left")
    ax = axs[1]
    y0 = ys[np.argmin(np.abs(ys - 0.5))]
    m = np.isclose(c["y"], y0)
    xr = np.unique(c["x"][m])
    pr = np.array([c["p"][m][c["x"][m] == v].mean() for v in xr]) / so.P_INF
    rr = np.array([c["r"][m][c["x"][m] == v].mean() for v in xr])
    xshock = 0.5 + (1.0 - y0) / tb
    ax.plot(xr, pr, "o", ms=3, color="C0", label=r"$p/p_1$")
    ax.plot(xr, rr, "s", ms=3, color="C1", label=r"$\rho/\rho_1$")
    for v, col in ((th["p21"], "C0"), (th["r21"], "C1")):
        ax.plot([0.0, xshock, xshock, 2.0], [1.0, 1.0, v, v], color=col, lw=0.8)
    ax.set_xlabel(rf"$x$ (row $y$ = {y0:.3f})")
    ax.set_ylabel("over the free stream; lines: Rankine-Hugoniot")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
    fig.savefig(out / "shockgen.png", dpi=DPI)
    plt.close(fig)


def fig_shockgen_reflect(out: Path, runs: Path) -> None:
    """#121 S4a: the regular reflection off a slip wall (boundary/check.sh leg sg4, Mach 2, deflection 10 degrees, 96 x 48 cells, t = 5).
    Left: p / p1 in the x-y plane, the incident and the reflected shock of the exact solution (dashed). Right: p / p1 along the row nearest
    y = 0.25 against the steps of the exact solution (p2 / p1 behind the incident shock, p3 / p1 behind the reflected one)."""
    import math  # noqa: PLC0415

    sys.path.insert(0, str(HERE / "boundary"))
    import shockgen_oracle as so  # noqa: PLC0415

    work = runs / "boundary" / "work-adam_flume_cpu-np2-sg4-refl"
    if not work.exists():
        raise FileNotFoundError(work)
    rf = so.reflection(2.0, 10.0)
    c = so.cells(work)
    tb, tr = math.tan(math.radians(rf["incident"]["beta"])), math.tan(math.radians(rf["angle"]))
    x0 = 0.1
    xw = x0 + 1.0 / tb
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 4.0), constrained_layout=True)
    xs, ys = np.unique(c["x"]), np.unique(c["y"])
    grid = np.full((len(ys), len(xs)), np.nan)
    grid[np.searchsorted(ys, c["y"]), np.searchsorted(xs, c["x"])] = c["p"] / so.P_INF
    im = axs[0].pcolormesh(xs, ys, grid, shading="nearest", cmap="viridis")
    fig.colorbar(im, ax=axs[0], label=r"$p/p_1$")
    yy = np.linspace(0.0, 1.0, 50)
    axs[0].plot(x0 + (1.0 - yy) / tb, yy, "w--", lw=1.0, label=rf"incident, $\beta$ = {rf['incident']['beta']:.3f}$^\circ$")
    yr = np.linspace(0.0, (2.0 - xw) * tr, 50)
    axs[0].plot(xw + yr / tr, yr, "w:", lw=1.2, label=rf"reflected, {rf['angle']:.3f}$^\circ$ to the wall")
    axs[0].set_xlabel(r"$x$")
    axs[0].set_ylabel(r"$y$")
    axs[0].set_aspect("equal")
    axs[0].legend(fontsize=7, loc="upper right")
    y0 = ys[np.argmin(np.abs(ys - 0.25))]
    m = np.isclose(c["y"], y0)
    xr = np.unique(c["x"][m])
    pr = np.array([c["p"][m][c["x"][m] == v].mean() for v in xr]) / so.P_INF
    xa, xb = x0 + (1.0 - y0) / tb, xw + y0 / tr
    axs[1].plot(xr, pr, "o", ms=3, color="C0", label=r"$p/p_1$")
    axs[1].plot([0.0, xa, xa, xb, xb, 2.0], [1.0, 1.0, rf["incident"]["p21"], rf["incident"]["p21"], rf["p31"], rf["p31"]], "k-", lw=0.8,
                label="exact regular reflection")
    axs[1].set_xlabel(rf"$x$ (row $y$ = {y0:.3f})")
    axs[1].set_ylabel(r"$p/p_1$")
    axs[1].grid(alpha=0.3)
    axs[1].legend(fontsize=7)
    fig.savefig(out / "shockgen-reflect.png", dpi=DPI)
    plt.close(fig)


def _slices(path: Path) -> dict:
    """The planes of a 3-D run written by turbulence/field_slices.py (on the machine that holds the checkpoints)."""
    if not path.exists():
        raise FileNotFoundError(path)
    with np.load(path) as z:
        return {k: z[k] for k in z.files}


def _schlieren(r: np.ndarray, dx: float, dy: float) -> np.ndarray:
    """Numerical schlieren of a density plane: exp(-10 |grad rho| / max |grad rho|), dark where the density jumps."""
    gx, gy = np.gradient(r, dx, dy)
    g = np.hypot(gx, gy)
    return np.exp(-10.0 * g / np.nanpercentile(g, 99.9))


def _mach(s: dict, plane: str) -> np.ndarray:
    g = float(s["gamma"])
    return np.sqrt(s[f"{plane}_u"] ** 2 + s[f"{plane}_v"] ** 2 + s[f"{plane}_w"] ** 2) / np.sqrt(g * s[f"{plane}_p"] / s[f"{plane}_r"])


def _sbli_data(runs: Path, case: str = "sbli-m2p28-8") -> tuple[dict, dict]:
    import json  # noqa: PLC0415

    root = runs / "sbli"
    js = root / f"{case}.json"
    if not js.exists():
        raise FileNotFoundError(js)
    return json.loads(js.read_text()), _slices(root / f"{case}-slices.npz")


def _sbli_refs(ax) -> None:
    """Draw the wall-pressure references of the IUSTI interaction on `ax`, (p_w - p_inf) / (p_2 - p_inf) against x* = (x - x_imp) / L_int
    (turbulence/sbli_oracle.py `references`): the STREAmS DNS and the IUSTI points of Bernardini et al. (2021) Fig. 7a, whose x* is measured from
    the reflected shock (shifted by one), and the STREAmS DNS at Re_theta 6882 of Bernardini et al. (2022, arXiv:2204.10531) Fig. 4a."""
    sys.path.insert(0, str(HERE / "turbulence"))
    sys.path.insert(0, str(HERE / "boundary"))
    import sbli_oracle as so

    refs = so.references(so.shocks(2.28, 8.0)["incident"]["p21"])
    ax.plot(refs["dns"][:, 0], refs["dns"][:, 1], "k-", lw=1.0, label="DNS (STREAmS 2021)")
    ax.plot(refs["dns_hre"][:, 0], refs["dns_hre"][:, 1], "k--", lw=1.0, label=r"DNS, Re$_\theta$ 6882 (Bernardini et al. 2022)")
    ax.plot(refs["iusti"][:, 0], refs["iusti"][:, 1], "^", ms=4, mfc="none", color="0.35", label="IUSTI experiment")


def fig_sbli(out: Path, runs: Path) -> None:
    """#121 S4b: the wall-modelled shock/boundary layer interaction, Mach 2.28, deflection 8 degrees, Re_theta ~ 5000 (make_tbl.py --top-shock,
    tbl_cases_s4.txt; the IUSTI experiment as computed by the STREAmS DNS). Data: the JSON of turbulence/sbli_oracle.py compare --json (the span and
    time average from t = 300) in <runs>/sbli/sbli-m2p28-8.json. Left: the wall pressure (p_w - p_inf) / (p_2 - p_inf) against
    x* = (x - x_imp) / L_int, L_int = x_imp - the apparent origin of the reflected shock (the STREAmS normalisation), against the DNS and the IUSTI
    measurements digitised from Bernardini et al. (2021, STREAmS) Fig. 7a. Right: C_f from the wall model's tau_w."""
    j, _ = _sbli_data(runs)
    xs, pw, cf = np.array(j["x_star"]), np.array(j["pw_norm"]), np.array(j["cf"])
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 4.0), constrained_layout=True)
    ax = axs[0]
    _sbli_refs(ax)
    ax.plot(xs, pw, "-", color="C3", lw=1.4, label=rf"FLUME, wall model, $t \geq$ {j['t'][0]:.0f} ({len(j['t'])} checkpoints)")
    ax.axvline(-1.0, color="0.6", ls=":", lw=0.8)
    ax.axvline(0.0, color="0.6", ls="--", lw=0.8)
    ax.set_xlim(-2.0, 3.0)
    ax.set_xlabel(r"$x^* = (x - x_{imp}) / L_{int}$")
    ax.set_ylabel(r"$(p_w - p_\infty) / (p_2 - p_\infty)$")
    ax.set_title(rf"$L_{{int}}/\delta_0$ = {j['l_int'] / j['delta0']:.2f} (Volpiani et al.: {j['volpiani'].get('b', float('nan')):.2f})", fontsize=9)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    ax = axs[1]
    ax.plot(xs, 1e3 * cf, "-", color="C3", lw=1.4, label=r"FLUME, from the wall model's $\tau_w$")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.axvline(-1.0, color="0.6", ls=":", lw=0.8, label="apparent origin of the reflected shock")
    ax.axvline(0.0, color="0.6", ls="--", lw=0.8, label="inviscid impingement $x_{imp}$")
    ax.set_xlim(-2.0, 3.0)
    ax.set_xlabel(r"$x^*$")
    ax.set_ylabel(r"$10^3 C_f$")
    sep = "no separation" if j["l_sep"] == 0.0 else rf"$L_{{sep}}/\delta_0$ = {j['l_sep'] / j['delta0']:.2f}"
    ax.set_title(rf"{sep} (Volpiani et al., adiabatic, Re$_\theta$ 1050: {j['volpiani'].get('a', float('nan')):.2f})", fontsize=9)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.savefig(out / "sbli.png", dpi=DPI)
    plt.close(fig)


def fig_sbli_fields(out: Path, runs: Path) -> None:
    """#121 S4b: the interaction's flow field (data as fig_sbli, plus the planes of turbulence/field_slices.py of one checkpoint in
    <runs>/sbli/sbli-m2p28-8-slices.npz). From the top: numerical schlieren of the x-y plane at mid-span; the spanwise-averaged pressure of the same
    checkpoint with the sonic line and the shock fits of sbli_oracle (the mid-pressure crossings above the layer and their lines extrapolated to the
    wall); the streamwise velocity in the wall-parallel plane near y = 0.15 delta_0; the cross-flow plane at x_imp."""
    _sbli_fields(out, *_sbli_data(runs), "sbli-fields.png")


def _sbli_fields(out: Path, j: dict, s: dict, name: str) -> None:
    """The panels of fig_sbli_fields for one run (its oracle JSON and its field_slices planes), written to <out>/<name>. On a grid with refined
    blocks (field_slices' xy_dx plane holds two spacings) the 2:1 box is outlined on the x-y panels."""
    x, y, z = s["x"], s["y"], s["z"]
    d0, x_imp = j["delta0"], j["x_imp"]
    xm = (x > x_imp - 25.0) & (x < x_imp + 25.0)
    ym = y < 8.0
    fig = plt.figure(figsize=(12.0, 11.5), constrained_layout=True)
    gs = fig.add_gridspec(4, 2, height_ratios=[1.0, 1.0, 0.8, 1.0], width_ratios=[1.0, 0.45])
    ext = [x[xm][0], x[xm][-1], y[ym][0], y[ym][-1]]
    ax = fig.add_subplot(gs[0, :])
    sch = _schlieren(s["xy_r"].astype(float), x[1] - x[0], y[1] - y[0])
    ax.imshow(sch[np.ix_(xm, ym)].T, origin="lower", extent=ext, cmap="gray", aspect="equal", vmin=0.0, vmax=1.0)
    ax.set_title(f"numerical schlieren, $x$-$y$ plane at $z$ = {float(s['cut'][2]):.2f}, $t$ = {float(s['time']):.0f}", fontsize=9)
    ax.set_ylabel(r"$y$")
    levels = np.unique(s["xy_dx"][np.isfinite(s["xy_dx"])]) if "xy_dx" in s else np.array([])
    if len(levels) > 1:  # the 2:1 box: the contour between the two spacings
        ax.contour(x[xm], y[ym], s["xy_dx"][np.ix_(xm, ym)].T.astype(float), levels=[levels.mean()], colors="C1", linewidths=1.0)
    ax = fig.add_subplot(gs[1, :])
    p_inf = 1.0 / (float(s["gamma"]) * 2.28**2)
    im = ax.imshow((s["avg_p"][np.ix_(xm, ym)] / p_inf).T, origin="lower", extent=ext, cmap="viridis", aspect="equal")
    fig.colorbar(im, ax=ax, label=r"$p/p_\infty$", shrink=0.9, pad=0.01)
    ax.contour(x[xm], y[ym], _mach(s, "avg")[np.ix_(xm, ym)].T, levels=[1.0], colors="w", linewidths=1.0)
    ax.contour(x[xm], y[ym], s["avg_u"][np.ix_(xm, ym)].T, levels=[0.0], colors="r", linewidths=1.0)
    sr = j["shock_rows"]
    yy = np.linspace(0.0, 8.0, 20)
    for xs_, ys_, lab in ((sr["xi"], sr["yi"], "incident"), (sr["xr"], sr["yr"], "reflected")):
        if len(ys_) > 3:
            c = np.polyfit(ys_, xs_, 1)
            ax.plot(xs_, ys_, ".", color="C1", ms=3)
            ax.plot(np.polyval(c, yy), yy, "--", color="C1", lw=0.9)
    ax.plot([], [], "w-", label="sonic line")
    ax.plot([], [], "r-", label="$u = 0$")
    ax.plot([], [], "--", color="C1", label="shock fits (oracle)")
    ax.axvline(x_imp, color="w", ls=":", lw=0.8)
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.legend(fontsize=7, loc="upper left", framealpha=0.6)
    ax.set_title("spanwise average of the same checkpoint", fontsize=9)
    ax.set_ylabel(r"$y$")
    ax = fig.add_subplot(gs[2, :])
    im = ax.imshow(s["xz_u"][xm].T, origin="lower", extent=[ext[0], ext[1], z[0], z[-1]], cmap="RdBu_r", aspect="equal")
    fig.colorbar(im, ax=ax, label=r"$u/U_\infty$", shrink=0.9, pad=0.01)
    ax.axvline(x_imp, color="k", ls=":", lw=0.8)
    ax.axvline(j["x_ref"], color="k", ls="--", lw=0.8)
    ax.set_title(rf"streamwise velocity, wall-parallel plane $y$ = {float(s['cut'][1]):.2f} ({float(s['cut'][1]) / d0:.2f} $\delta_0$); "
                 "dashed: the reflected shock's apparent origin, dotted: $x_{imp}$", fontsize=9)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$z$")
    ax = fig.add_subplot(gs[3, 0])
    y4 = y < 4.0
    im = ax.imshow(s["yz_u"][y4], origin="lower", extent=[z[0], z[-1], y[y4][0], y[y4][-1]], cmap="RdBu_r", aspect="equal")
    fig.colorbar(im, ax=ax, label=r"$u/U_\infty$", shrink=0.9, pad=0.01)
    ax.set_title(f"cross-flow plane $x$ = {float(s['cut'][0]):.1f}", fontsize=9)
    ax.set_xlabel(r"$z$")
    ax.set_ylabel(r"$y$")
    ax = fig.add_subplot(gs[3, 1])
    i0 = int(np.argmin(np.abs(x - (x_imp - 10.0))))
    for i, lab in ((i0, f"$x$ = {x[i0]:.0f}"), (int(np.argmin(np.abs(x - x_imp))), f"$x$ = {x_imp:.0f}"), (int(np.argmin(np.abs(x - (x_imp + 10.0)))), f"$x$ = {x_imp + 10:.0f}")):
        ax.plot(s["avg_u"][i, ym], y[ym] / d0, lw=1.2, label=lab)
    ax.set_xlabel(r"$\bar u/U_\infty$")
    ax.set_ylabel(r"$y/\delta_0$")
    ax.set_title("spanwise-averaged profiles", fontsize=9)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
    fig.savefig(out / name, dpi=DPI)
    plt.close(fig)


def fig_sbli_refined(out: Path, runs: Path) -> None:
    """#121 S4c: the interaction of S4b with a static 2:1 box under it (x 25-75, y < 3: the near-wall grid and the wall model's matching height
    halved), against S4b. Data: the sbli_oracle JSONs <runs>/sbli/sbli-m2p28-8.json (S4b) and sbli-m2p28-8-r2.json (S4c). Left: the wall pressure
    against x* with the DNS and the IUSTI points; right: C_f against x, the box shaded."""
    import json  # noqa: PLC0415

    jb = json.loads((runs / "sbli" / "sbli-m2p28-8.json").read_text())
    jc = json.loads((runs / "sbli" / "sbli-m2p28-8-r2.json").read_text())
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 4.0), constrained_layout=True)
    ax = axs[0]
    _sbli_refs(ax)
    for j, c, lab in ((jb, "C0", r"S4b, $\delta_i/12$"), (jc, "C3", r"S4c, 2:1 box, $\delta_i/24$ at the wall")):
        ax.plot(j["x_star"], j["pw_norm"], "-", color=c, lw=1.3,
                label=rf"{lab}: $L_{{int}}/\delta_0$ {j['l_int'] / j['delta0']:.2f}")
    ax.axvline(-1.0, color="0.6", ls=":", lw=0.8)
    ax.axvline(0.0, color="0.6", ls="--", lw=0.8)
    ax.set_xlim(-2.0, 3.0)
    ax.set_xlabel(r"$x^* = (x - x_{imp}) / L_{int}$")
    ax.set_ylabel(r"$(p_w - p_\infty) / (p_2 - p_\infty)$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    ax = axs[1]
    ax.axvspan(25.0, 75.0, color="C3", alpha=0.07, lw=0, label="the 2:1 box of S4c")
    for j, c, lab in ((jb, "C0", "S4b"), (jc, "C3", "S4c")):
        x, cf = np.array(j["x"]), np.array(j["cf"])
        m = (x > 35.0) & (x < 85.0)
        i = int(np.argmin(np.where(m, cf, np.inf)))
        ax.plot(x[m], 1e3 * cf[m], "-", color=c, lw=1.3, label=rf"{lab}: minimum {1e3 * cf[i]:.2f} at $x$ = {x[i]:.1f}")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.axvline(jb["x_imp"], color="0.6", ls="--", lw=0.8)
    ax.set_xlim(35.0, 85.0)
    ax.set_xlabel(r"$x/\delta_i$")
    ax.set_ylabel(r"$10^3 C_f$ (the wall model's $\tau_w$)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    fig.savefig(out / "sbli-refined.png", dpi=DPI)
    plt.close(fig)


def fig_sbli_fixed_h(out: Path, runs: Path) -> None:
    """#121 S4k: the 2:1 box of S4c with the matching height fixed at S4b's, 5/24 delta_i (5 fine cells below it), restarted from S4c at t = 550,
    against S4b and S4c (h halved with the cells). Data: the sbli_oracle JSONs <runs>/sbli/sbli-m2p28-8.json (S4b), -r2.json (S4c), -r2h.json
    (S4k), -r2hv.json (S4l: S4k restarted at t = 850 with wall_model_coupling = viscosity, #126; its C_f is the applied stress, negative where
    the first cell reverses). Left: the wall pressure against x* with the DNS and the IUSTI points; right: C_f against x, the box and the zero-gradient stretch
    35 <= x <= 48 shaded, each run's mean over that stretch against S4b's in the legend, the stretch where the time-mean u of the first cell is
    negative hatched (the JSON's l_sep_u1, when present)."""
    import json  # noqa: PLC0415

    runs_ = [("sbli-m2p28-8", "C0", r"S4b, $\delta_i/12$, $h = 5/24\,\delta_i$"), ("sbli-m2p28-8-r2", "C3", r"S4c, 2:1 box, $h$ halved in it"),
             ("sbli-m2p28-8-r2h", "k", r"S4k, 2:1 box, $h = 5/24\,\delta_i$ fixed"),
             ("sbli-m2p28-8-r2hv", "C2", r"S4l, S4k with the viscosity coupling")]
    runs_ = [r for r in runs_ if (runs / "sbli" / f"{r[0]}.json").exists()]
    js = {name: json.loads((runs / "sbli" / f"{name}.json").read_text()) for name, _, _ in runs_}

    def zpg(j: dict) -> float:
        x, cf = np.array(j["x"]), np.array(j["cf"])
        return float(cf[(x >= 35.0) & (x <= 48.0)].mean())

    ref = zpg(js["sbli-m2p28-8"])
    fig, axs = plt.subplots(1, 2, figsize=(13.0, 4.4), constrained_layout=True)
    ax = axs[0]
    _sbli_refs(ax)
    for name, c, lab in runs_:
        j = js[name]
        ax.plot(j["x_star"], j["pw_norm"], "-", color=c, lw=1.3, label=rf"{lab}: $L_{{int}}/\delta_0$ {j['l_int'] / j['delta0']:.2f}")
    ax.axvline(-1.0, color="0.6", ls=":", lw=0.8)
    ax.axvline(0.0, color="0.6", ls="--", lw=0.8)
    ax.set_xlim(-2.0, 3.0)
    ax.set_xlabel(r"$x^* = (x - x_{imp}) / L_{int}$")
    ax.set_ylabel(r"$(p_w - p_\infty) / (p_2 - p_\infty)$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="lower right")
    ax = axs[1]
    ax.axvspan(25.0, 75.0, color="C3", alpha=0.06, lw=0, label="the 2:1 box")
    ax.axvspan(35.0, 48.0, color="0.5", alpha=0.12, lw=0, label=r"zero-gradient stretch $35 \leq x \leq 48$")
    for name, c, lab in runs_:
        j = js[name]
        x, cf = np.array(j["x"]), np.array(j["cf"])
        m = (x > 20.0) & (x < 85.0)
        sep = rf"$\tau_w<0$ over {j['l_sep'] / j['delta0']:.2f} $\delta_0$" if j["l_sep"] > 0.0 else r"$\tau_w>0$"
        l1 = j.get("l_sep_u1", 0.0)
        if l1 > 0.0:  # the resolved flow's mean reversal: the first cell's time-mean u < 0, which tau_w misses below the sample
            sep += rf", first cell $u<0$ over {l1 / j['delta0']:.2f} $\delta_0$"
            ax.axvspan(j["x_sep_u1"], j["x_att_u1"], color=c, alpha=0.18, lw=0, hatch="///", fill=False)
        ax.plot(x[m], 1e3 * cf[m], "-", color=c, lw=1.2, label=f"{lab.split(',')[0]}: stretch {100.0 * (zpg(j) / ref - 1.0):+.1f} %, {sep}")
        if j["l_sep"] > 0.0:
            ax.axvspan(j["x_sep"], j["x_att"], color=c, alpha=0.15, lw=0)
    ax.axhline(0.0, color="k", lw=0.8)
    ax.axvline(js["sbli-m2p28-8"]["x_imp"], color="0.6", ls="--", lw=0.8)
    ax.set_xlim(20.0, 85.0)
    ax.set_xlabel(r"$x/\delta_i$")
    ax.set_ylabel(r"$10^3 C_f$ (the wall model's $\tau_w$)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="upper left")
    fig.savefig(out / "sbli-fixed-h.png", dpi=DPI)
    plt.close(fig)


def fig_sbli_apriori(out: Path, runs: Path) -> None:
    """#121 S4d P0: the equilibrium wall model applied a priori to the mean samples of S4b and S4c (sbli_oracle.py apriori), without and with the
    mean pressure gradient in its momentum balance, against the C_f of the runs' wall history. Data: <runs>/sbli/sbli-m2p28-8-apriori.json (S4b)
    and sbli-m2p28-8-r2-apriori.json (S4c). Bottom: dp/dx of the mean wall pressure."""
    import json  # noqa: PLC0415

    fig, axs = plt.subplots(2, 2, figsize=(12.0, 6.0), sharex=True, gridspec_kw={"height_ratios": [2.2, 1.0]}, constrained_layout=True)
    for col, (name, lab) in enumerate((("sbli-m2p28-8", r"S4b, $h = 0.208\,\delta_i$"), ("sbli-m2p28-8-r2", r"S4c, $h = 0.104\,\delta_i$ in the box"))):
        j = json.loads((runs / "sbli" / f"{name}-apriori.json").read_text())
        x = np.array(j["x"])
        m = (x > 45.0) & (x < 72.0)
        ax = axs[0, col]
        ax.plot(x[m], 1e3 * np.array(j["cf_history"])[m], "-", color="0.3", lw=1.3, label="the run (wall history)")
        ax.plot(x[m], 1e3 * np.array(j["cf_model"])[m], "--", color="C0", lw=1.2, label="model on the mean sample")
        cfp = np.array(j["cf_dpdx"])
        neg = np.nonzero((cfp < 0.0) & m)[0]
        lsep = (x[neg[-1]] - x[neg[0]]) / j["delta0"] if len(neg) else 0.0
        ax.plot(x[m], 1e3 * cfp[m], "-", color="C3", lw=1.3, label=rf"model with $dp/dx$: $C_f<0$ over {lsep:.2f} $\delta_0$")
        if len(neg):
            ax.axvspan(x[neg[0]], x[neg[-1]], color="C3", alpha=0.08, lw=0)
        ax.axhline(0.0, color="k", lw=0.8)
        ax.axvline(j["x_imp"], color="0.6", ls="--", lw=0.8)
        ax.set_title(lab, fontsize=10)
        ax.set_ylabel(r"$10^3 C_f$")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, loc="lower right")
        ax = axs[1, col]
        ax.plot(x[m], np.array(j["dpdx"])[m], "-", color="C2", lw=1.1)
        ax.axhline(0.0, color="k", lw=0.8)
        ax.set_xlabel(r"$x/\delta_i$")
        ax.set_ylabel(r"$dp_w/dx$")
        ax.grid(alpha=0.3)
    axs[0, 0].set_xlim(45.0, 72.0)
    fig.savefig(out / "sbli-apriori.png", dpi=DPI)
    plt.close(fig)


def fig_sbli_onset(out: Path, runs: Path) -> None:
    """#121: where the compression of the interaction starts. Left: the wall-pressure references, the STREAmS 2021 Fig. 7a DNS and IUSTI points
    as digitised (dotted, open) and shifted by one (solid, filled: their x* is measured from the reflected shock), against the STREAmS DNS at
    Re_theta 6882 (Bernardini et al. 2022, Fig. 4a, x* from x_imp), and the runs (the JSONs of sbli_oracle.py compare in <runs>/sbli). Right: the
    mean Mach number of the incoming layer at x_imp - 5 delta_0 against the DNS profile the inflow is made from (reference/tbl_m2p28_profile.txt),
    y / delta, from the span and time averages of sbli_oracle.py fields (<runs>/sbli/<case>-fields.npz)."""
    import json  # noqa: PLC0415

    sys.path.insert(0, str(HERE / "turbulence"))
    sys.path.insert(0, str(HERE / "boundary"))
    import sbli_oracle as so

    p21 = so.shocks(2.28, 8.0)["incident"]["p21"]
    refs = so.references(p21)
    root = runs / "sbli"
    cases = (("sbli-m2p28-8", "S4b", "C0"), ("sbli-m2p28-8-r2", "S4c, 2:1 box", "C2"), ("sbli-m2p28-8-pg", "S4d, with $dp/dx$", "C3"))
    if not (root / "sbli-m2p28-8-fields.npz").exists():
        raise FileNotFoundError(root / "sbli-m2p28-8-fields.npz")
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 4.2), constrained_layout=True, gridspec_kw={"width_ratios": [1.6, 1.0]})
    ax = axs[0]
    ax.plot(refs["dns"][:, 0] + so.SHIFT_FIG7, refs["dns"][:, 1], "k:", lw=1.0, label="DNS (STREAmS 2021, Fig. 7a), as printed")
    ax.plot(refs["iusti"][:, 0] + so.SHIFT_FIG7, refs["iusti"][:, 1], "^", ms=4, mfc="none", color="0.55", label="IUSTI, as printed")
    ax.plot(refs["dns"][:, 0], refs["dns"][:, 1], "k-", lw=1.1, label=r"the same, $x^*-1$")
    ax.plot(refs["iusti"][:, 0], refs["iusti"][:, 1], "^", ms=4, color="0.35", label=r"IUSTI, $x^*-1$")
    ax.plot(refs["dns_hre"][:, 0], refs["dns_hre"][:, 1], "k--", lw=1.1, label=r"DNS, Re$_\theta$ 6882 (Bernardini et al. 2022)")
    for case, lab, c in cases:
        js = root / f"{case}.json"
        if js.exists():
            j = json.loads(js.read_text())
            ax.plot(j["x_star"], j["pw_norm"], "-", color=c, lw=1.3, label=lab)
    ax.axvline(-1.0, color="0.6", ls=":", lw=0.8)
    ax.axvline(0.0, color="0.6", ls="--", lw=0.8)
    ax.set_xlim(-2.0, 2.0)
    ax.set_xlabel(r"$x^* = (x - x_{imp}) / L_{int}$")
    ax.set_ylabel(r"$(p_w - p_\infty) / (p_2 - p_\infty)$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper left", ncol=1)
    ax = axs[1]
    ref = np.loadtxt(HERE / "turbulence" / "reference" / "tbl_m2p28_profile.txt")
    ax.plot(ref[:, 1] / np.sqrt(ref[:, 2]) * 2.28, ref[:, 0], "k-", lw=1.1, label=r"DNS profile (Zhang et al. M2p5, Re$_\tau$ 510, at Mach 2.28)")
    for case, lab, c in cases:
        f = root / f"{case}-fields.npz"
        if not f.exists():
            continue
        d = np.load(f)
        i = int(np.argmin(np.abs(d["x"] - (float(d["x_imp"]) - 5.0 * float(d["delta0"])))))
        m = d["ru"][i] / d["r"][i] / np.sqrt(1.4 * d["t"][i])
        ax.plot(m, d["y"] / d["delta"][i], "o-", color=c, ms=2.5, lw=1.0, label=rf"{lab}, $x_{{imp}}-5\delta_0$")
    ax.axvline(1.0, color="0.6", ls=":", lw=0.8)
    ax.set_yscale("log")
    ax.set_ylim(5e-3, 1.5)
    ax.set_xlim(0.0, 2.4)
    ax.set_xlabel(r"$\bar{u} / \sqrt{\gamma \bar{T}}$")
    ax.set_ylabel(r"$y / \delta$")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7.5, loc="upper left")
    fig.savefig(out / "sbli-onset.png", dpi=DPI)
    plt.close(fig)


def fig_sbli_nonu(out: Path, runs: Path) -> None:
    """#121 P0: S4b restarted at t = 1200 without the wall model's eddy viscosity below the matching height (wall_model_eddy_viscosity off),
    statistics t >= 1300, against S4b and S4d. Data: the sbli_oracle compare JSONs <runs>/sbli/sbli-m2p28-8{,-pg,-nonu}.json and the fields
    of S4b and S4e (<runs>/sbli/<case>-fields.npz). Left: the mean wall pressure against x* with the DNS at Re_theta 6882; middle: C_f against
    x; right: the mean Mach number of the incoming layer at x_imp - 5 delta_0 against the DNS profile the inflow is made from."""
    import json  # noqa: PLC0415

    runs_ = [("sbli-m2p28-8", "C0", "S4b"), ("sbli-m2p28-8-pg", "C3", "S4d, with $dp/dx$"),
             ("sbli-m2p28-8-nonu", "C1", r"S4e, no $\nu_t$ below $h$")]
    js = {name: json.loads((runs / "sbli" / f"{name}.json").read_text()) for name, _, _ in runs_}
    fig, axs = plt.subplots(1, 3, figsize=(15.0, 4.2), constrained_layout=True, gridspec_kw={"width_ratios": [1.3, 1.3, 1.0]})
    ax = axs[0]
    _sbli_refs(ax)
    for name, c, lab in runs_:
        j = js[name]
        ax.plot(j["x_star"], j["pw_norm"], "-", color=c, lw=1.3, label=rf"{lab}: $L_{{int}}/\delta_0$ {j['l_int'] / j['delta0']:.2f}")
    ax.axvline(-1.0, color="0.6", ls=":", lw=0.8)
    ax.axvline(0.0, color="0.6", ls="--", lw=0.8)
    ax.set_xlim(-2.0, 3.0)
    ax.set_xlabel(r"$x^* = (x - x_{imp}) / L_{int}$")
    ax.set_ylabel(r"$(p_w - p_\infty) / (p_2 - p_\infty)$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7.5, loc="lower right")
    ax = axs[1]
    for name, c, lab in runs_:
        j = js[name]
        x, cf = np.array(j["x"]), np.array(j["cf"])
        m = (x > 45.0) & (x < 75.0)
        sep = rf"$L_{{sep}}/\delta_0$ {j['l_sep'] / j['delta0']:.2f}" if j["l_sep"] > 0.0 else "no separation"
        ax.plot(x[m], 1e3 * cf[m], "-", color=c, lw=1.3, label=f"{lab}: {sep}")
        if j["l_sep"] > 0.0:
            ax.axvspan(j["x_sep"], j["x_att"], color=c, alpha=0.12, lw=0)
    ax.axhline(0.0, color="k", lw=0.8)
    ax.axvline(js["sbli-m2p28-8"]["x_imp"], color="0.6", ls="--", lw=0.8)
    ax.set_xlim(45.0, 75.0)
    ax.set_xlabel(r"$x/\delta_i$")
    ax.set_ylabel(r"$10^3 C_f$ (the wall model's $\tau_w$)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7.5, loc="lower right")
    ax = axs[2]
    ref = np.loadtxt(HERE / "turbulence" / "reference" / "tbl_m2p28_profile.txt")
    ax.plot(ref[:, 1] / np.sqrt(ref[:, 2]) * 2.28, ref[:, 0], "k-", lw=1.1, label="DNS profile (Zhang et al. M2p5, at Mach 2.28)")
    for name, c, lab in (runs_[0], runs_[2]):
        d = np.load(runs / "sbli" / f"{name}-fields.npz")
        i = int(np.argmin(np.abs(d["x"] - (float(d["x_imp"]) - 5.0 * float(d["delta0"])))))
        m = d["ru"][i] / d["r"][i] / np.sqrt(1.4 * d["t"][i])
        ax.plot(m, d["y"] / d["delta"][i], "o-", color=c, ms=2.5, lw=1.0, label=lab)
    ax.axvline(1.0, color="0.6", ls=":", lw=0.8)
    ax.set_yscale("log")
    ax.set_ylim(5e-3, 1.5)
    ax.set_xlim(0.0, 2.4)
    ax.set_xlabel(r"$\bar{u} / \sqrt{\gamma \bar{T}}$ at $x_{imp}-5\delta_0$")
    ax.set_ylabel(r"$y / \delta$")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7.5, loc="upper left")
    fig.savefig(out / "sbli-nonu.png", dpi=DPI)
    plt.close(fig)


def fig_sbli_pg(out: Path, runs: Path) -> None:
    """#121 S4d: S4b restarted at t = 1200 with the pressure gradient in the equilibrium wall model (wall_model_pressure_gradient, filtered over
    T_p = 10), statistics t >= 1300, against S4b and S4c. Data: the sbli_oracle JSONs <runs>/sbli/sbli-m2p28-8.json (S4b), -r2.json (S4c),
    -pg.json (S4d). Left: the mean wall pressure against x* with the DNS and the experiment; right: C_f against x, the reversed stretch shaded."""
    import json  # noqa: PLC0415

    runs_ = [("sbli-m2p28-8", "C0", "S4b, equilibrium model"), ("sbli-m2p28-8-r2", "C2", "S4c, 2:1 box"),
             ("sbli-m2p28-8-pg", "C3", "S4d, with $dp/dx$")]
    js = {name: json.loads((runs / "sbli" / f"{name}.json").read_text()) for name, _, _ in runs_}
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 4.0), constrained_layout=True)
    ax = axs[0]
    jb = js["sbli-m2p28-8"]
    _sbli_refs(ax)
    for name, c, lab in runs_:
        j = js[name]
        ax.plot(j["x_star"], j["pw_norm"], "-", color=c, lw=1.3, label=rf"{lab}: $L_{{int}}/\delta_0$ {j['l_int'] / j['delta0']:.2f}")
    ax.axvline(-1.0, color="0.6", ls=":", lw=0.8)
    ax.axvline(0.0, color="0.6", ls="--", lw=0.8)
    ax.set_xlim(-2.0, 3.0)
    ax.set_xlabel(r"$x^* = (x - x_{imp}) / L_{int}$")
    ax.set_ylabel(r"$(p_w - p_\infty) / (p_2 - p_\infty)$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    ax = axs[1]
    for name, c, lab in runs_:
        j = js[name]
        x, cf = np.array(j["x"]), np.array(j["cf"])
        m = (x > 45.0) & (x < 75.0)
        sep = rf"$L_{{sep}}/\delta_0$ {j['l_sep'] / j['delta0']:.2f}" if j["l_sep"] > 0.0 else "no separation"
        ax.plot(x[m], 1e3 * cf[m], "-", color=c, lw=1.3, label=f"{lab}: {sep}")
        if j["l_sep"] > 0.0:
            ax.axvspan(j["x_sep"], j["x_att"], color=c, alpha=0.12, lw=0)
    ax.axhline(0.0, color="k", lw=0.8)
    ax.axvline(jb["x_imp"], color="0.6", ls="--", lw=0.8)
    ax.set_xlim(45.0, 75.0)
    ax.set_xlabel(r"$x/\delta_i$")
    ax.set_ylabel(r"$10^3 C_f$ (the wall model's $\tau_w$)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    fig.savefig(out / "sbli-pg.png", dpi=DPI)
    plt.close(fig)




def fig_sbli_pg_runs(out: Path, runs: Path) -> None:
    """#121 P1, P2: the pressure-gradient runs restarted from S4b at t = 1200, statistics t >= 1300: S4d (dp/dx), S4g (dp/dx, Bernoulli-consistent,
    y*_pg 4), S4f (dp/dx without the eddy viscosity below h), S4h (fed with the resolved convection), S4i (and the resolved stress
    removed, the velocity scale from tau_w), each when its JSON exists, with S4b and S4e (no
    eddy viscosity, no dp/dx). Data: the sbli_oracle compare JSONs
    <runs>/sbli/sbli-m2p28-8{,-pg,-pgb,-pgnu,-nonu,-pgc,-pgr,-pgs}.json. Left: the mean wall pressure against x* with the DNS and the experiment; right: C_f against x,
    the reversed stretches shaded."""
    import json  # noqa: PLC0415

    runs_ = [("sbli-m2p28-8", "C0", "S4b"), ("sbli-m2p28-8-nonu", "C1", r"S4e, no $\nu_t$ below $h$"), ("sbli-m2p28-8-pg", "C3", "S4d, $dp/dx$"),
             ("sbli-m2p28-8-pgb", "C4", "S4g, $dp/dx$ Bernoulli-consistent"), ("sbli-m2p28-8-pgnu", "C2", r"S4f, $dp/dx$, no $\nu_t$ below $h$"),
             ("sbli-m2p28-8-pgc", "k", "S4h, fed with the resolved convection"), ("sbli-m2p28-8-pgr", "C6", "S4i, and the resolved stress removed"),
             ("sbli-m2p28-8-pgs", "C8", "S4j, the slow forcing")]
    runs_ = [r for r in runs_ if (runs / "sbli" / f"{r[0]}.json").exists()]
    js = {name: json.loads((runs / "sbli" / f"{name}.json").read_text()) for name, _, _ in runs_}
    fig, axs = plt.subplots(1, 2, figsize=(13.0, 4.4), constrained_layout=True)
    ax = axs[0]
    _sbli_refs(ax)
    for name, c, lab in runs_:
        j = js[name]
        ax.plot(j["x_star"], j["pw_norm"], "-", color=c, lw=1.3, label=rf"{lab}: $L_{{int}}/\delta_0$ {j['l_int'] / j['delta0']:.2f}")
    ax.axvline(-1.0, color="0.6", ls=":", lw=0.8)
    ax.axvline(0.0, color="0.6", ls="--", lw=0.8)
    ax.set_xlim(-2.0, 3.0)
    ax.set_xlabel(r"$x^* = (x - x_{imp}) / L_{int}$")
    ax.set_ylabel(r"$(p_w - p_\infty) / (p_2 - p_\infty)$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="lower right")
    ax = axs[1]
    for name, c, lab in runs_:
        j = js[name]
        x, cf = np.array(j["x"]), np.array(j["cf"])
        m = (x > 45.0) & (x < 75.0)
        sep = rf"$L_{{sep}}/\delta_0$ {j['l_sep'] / j['delta0']:.2f}" if j["l_sep"] > 0.0 else "no separation"
        ax.plot(x[m], 1e3 * cf[m], "-", color=c, lw=1.3, label=f"{lab}: {sep}")
        if j["l_sep"] > 0.0:
            ax.axvspan(j["x_sep"], j["x_att"], color=c, alpha=0.12, lw=0)
    ax.axhline(0.0, color="k", lw=0.8)
    ax.axvline(js["sbli-m2p28-8"]["x_imp"], color="0.6", ls="--", lw=0.8)
    ax.set_xlim(45.0, 75.0)
    ax.set_xlabel(r"$x/\delta_i$")
    ax.set_ylabel(r"$10^3 C_f$ (the wall model's $\tau_w$)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="lower right")
    fig.savefig(out / "sbli-pg-runs.png", dpi=DPI)
    plt.close(fig)


def fig_sbli_reversal(out: Path, runs: Path) -> None:
    """#121: the instantaneous reversed flow of the runs near the interaction (turbulence/sbli_oracle.py reversal, the JSONs
    <runs>/sbli/rev2-<run>.json): per checkpoint the area with u < 0 per unit span (window x_imp - 4.5 delta_0 .. x_imp + delta_0, y < 1.5 delta_0)
    and the fraction of the first and of the third cells (the wall model's sample) reversed. Left: the area against time; right: the two fractions,
    the mean over the checkpoints per run."""
    import json  # noqa: PLC0415

    runs_ = [("s4b", "S4b", "C0"), ("s4c", "S4c, 2:1 box", "C2"), ("s4d", "S4d, $dp/dx$", "C3"), ("s4e", r"S4e, no $\nu_t$ below $h$", "C1"),
             ("s4f", r"S4f, $dp/dx$, no $\nu_t$", "C5"), ("s4g", "S4g, Bernoulli-consistent", "C4"), ("s4h", "S4h, convection-fed", "k"),
             ("s4i", "S4i, resolved stress removed", "C6"),
             ("s4j", "S4j, the slow forcing", "C8"), ("s4k", r"S4k, 2:1 box, $h$ fixed", "C9"),
             ("s4l", "S4l, viscosity coupling", "C7")]
    runs_ = [r for r in runs_ if (runs / "sbli" / f"rev2-{r[0]}.json").exists()]
    fig, axs = plt.subplots(1, 2, figsize=(13.0, 4.2), constrained_layout=True, gridspec_kw={"width_ratios": [1.6, 1.0]})
    first, third, labels, colors = [], [], [], []
    for key, lab, c in runs_:
        j = json.loads((runs / "sbli" / f"rev2-{key}.json").read_text())
        a = np.array(j["rows"])
        axs[0].plot(a[:, 0], a[:, 1], "o-", color=c, ms=2.5, lw=0.9, label=lab)
        first.append(100.0 * a[:, 5].mean())
        third.append(100.0 * a[:, 7].mean())
        labels.append(lab.split(",")[0])
        colors.append(c)
    axs[0].set_xlabel(r"$t\,U_\infty/\delta_i$")
    axs[0].set_ylabel(r"area with $u<0$ per unit span $[\delta_0^2]$")
    axs[0].grid(alpha=0.3)
    axs[0].legend(fontsize=7.5, loc="upper left", ncol=2)
    xs = np.arange(len(labels))
    axs[1].bar(xs - 0.2, first, 0.4, color=colors, label="first cell")
    axs[1].bar(xs + 0.2, third, 0.4, color=colors, alpha=0.45, hatch="//", label="third cell (the sample)")
    axs[1].set_xticks(xs, labels)
    axs[1].set_ylabel("cells reversed in the window [%]")
    axs[1].grid(alpha=0.3, axis="y")
    axs[1].legend(fontsize=7.5, loc="upper left")
    fig.savefig(out / "sbli-reversal.png", dpi=DPI)
    plt.close(fig)


def fig_sbli_convective(out: Path, runs: Path) -> None:
    """#121: the wall model a priori on the mean fields of S4b and S4e (turbulence/sbli_oracle.py convective, <runs>/sbli/<case>-convective.json):
    C_f of the equilibrium model, with the pressure gradient alone, Bernoulli-consistent, fed with the convection of the resolved cells below
    the sample, and that with the velocity scale from tau_w (wall_model_resolved_stress, when the JSON holds it); the mean u of the first cell on the
    right axis."""
    import json  # noqa: PLC0415

    fig, axs = plt.subplots(1, 2, figsize=(13.0, 4.2), constrained_layout=True, sharey=True)
    for ax, (case, lab) in zip(axs, (("sbli-m2p28-8", "S4b"), ("sbli-m2p28-8-nonu", r"S4e, no $\nu_t$ below $h$")), strict=True):
        j = json.loads((runs / "sbli" / f"{case}-convective.json").read_text())
        x = np.array(j["x"])
        for key, c, name in (("cf_eq", "C0", "equilibrium"), ("cf_pg", "C3", "$dp/dx$ alone"), ("cf_bernoulli", "C4", "Bernoulli-consistent"),
                             ("cf_convective", "C2", "fed with the resolved convection"),
                             ("cf_convective_tau", "C6", r"and the velocity scale $\sqrt{|\tau_w|/\rho}$")):
            if key in j:
                ax.plot(x, 1e3 * np.array(j[key]), "-", color=c, lw=1.3, label=name)
        ax.axhline(0.0, color="k", lw=0.8)
        ax.axvline(j["x_imp"], color="0.6", ls="--", lw=0.8)
        ax.set_xlim(48.0, 66.0)
        ax.set_xlabel(r"$x/\delta_i$")
        ax.set_title(lab, fontsize=10)
        ax.grid(alpha=0.3)
        tw = ax.twinx()
        tw.plot(x, j["u1"], ":", color="0.4", lw=1.1)
        tw.axhline(0.0, color="0.4", lw=0.5, ls=":")
        tw.set_ylim(-0.2, 0.8)
        tw.set_ylabel(r"mean $u$ of the first cell (dotted)", fontsize=8)
    axs[0].set_ylabel(r"$10^3 C_f$ a priori")
    axs[0].legend(fontsize=7.5, loc="lower left")
    fig.savefig(out / "sbli-convective.png", dpi=DPI)
    plt.close(fig)


def fig_sbli_scales(out: Path, runs: Path) -> None:
    """#121 P4a: the convection-fed wall model a priori on the mean fields of S4b, S4e and S4i with four velocity scales of its eddy viscosity
    (turbulence/sbli_oracle.py convective, <runs>/sbli/<case>-scales.json): sqrt((|tau| + |S|) / rho) (wall_model_convection), sqrt(|tau| / rho)
    (wall_model_resolved_stress), Duprat et al.'s (2011) mixed scale, the total stress of the slow forcing, |tau| + |dp/dx| y (the mean gradient), and the total stress with kappa matched to the
    field's slope at h; the mean u of the first cell on
    the right axis, its half incoming speed dotted."""
    import json  # noqa: PLC0415

    cases = (("sbli-m2p28-8", "S4b"), ("sbli-m2p28-8-nonu", r"S4e, no $\nu_t$ below $h$"), ("sbli-m2p28-8-pgr", "S4i"))
    cases = [c for c in cases if (runs / "sbli" / f"{c[0]}-scales.json").exists()]
    if not cases:
        raise FileNotFoundError("no <case>-scales.json")
    fig, axs = plt.subplots(1, len(cases), figsize=(4.6 * len(cases), 4.2), constrained_layout=True, sharey=True, squeeze=False)
    for ax, (case, lab) in zip(axs[0], cases, strict=True):
        j = json.loads((runs / "sbli" / f"{case}-scales.json").read_text())
        x = np.array(j["x"])
        for key, c, name in (("cf_convective", "C2", r"$|\tau_w|+|S|$"), ("cf_convective_tau", "C6", r"$|\tau_w|$"),
                             ("cf_convective_duprat", "C1", r"Duprat $u_{\tau p}$"), ("cf_convective_total", "C0", r"$|\tau_w+\bar S|$"),
                             ("cf_convective_pressure", "C3", r"$|\tau_w|+|\overline{dp/dx}|\,y$"),
                             ("cf_convective_dynamic", "C5", r"$|\tau_w+\bar S|$, dynamic $\kappa$")):
            if key in j:
                ax.plot(x, 1e3 * np.array(j[key]), "-", color=c, lw=1.2, label=name)
        ax.axhline(0.0, color="k", lw=0.8)
        ax.axvline(j["x_imp"], color="0.6", ls="--", lw=0.8)
        ax.set_xlim(52.0, 66.0)
        ax.set_xlabel(r"$x/\delta_i$")
        ax.set_title(lab, fontsize=10)
        ax.grid(alpha=0.3)
        tw = ax.twinx()
        u1 = np.array(j["u1"])
        tw.plot(x, u1, ":", color="0.35", lw=1.1)
        tw.axhline(0.5 * u1[(x >= 45.0) & (x <= 52.0)].mean(), color="0.35", lw=0.6, ls=(0, (1, 3)))
        tw.set_ylim(-0.2, 0.8)
        tw.set_ylabel(r"mean $u$ of the first cell (dotted)", fontsize=8)
    axs[0, 0].set_ylabel(r"$10^3 C_f$ a priori, the eddy viscosity's scale")
    axs[0, 0].legend(fontsize=7.5, loc="lower left")
    fig.savefig(out / "sbli-scales.png", dpi=DPI)
    plt.close(fig)


def fig_tbl_convection(out: Path, runs: Path) -> None:
    """#121 P3: the zero-gradient gate of the convection-fed wall model on the Mach 2.5 boundary layer of #119 T3.7 (m2p5-wm-l90): the baseline
    (the equilibrium model, t 180-360) and its restarts at t 360 to 540 (statistics t >= 400) fed with the resolved convection with the resolved
    shear stress removed (rs) and with the velocity scale from tau_w as well (rs2); P4b: rs restarted at t 540 to 900 (statistics t >= 720)
    with the slow forcing, the scale |tau_w| + |S| and the forcing filter 50 or 100 (f50, f100, when their JSONs exist). Data: the
    tbl_oracle.py compare JSONs <runs>/tbl/m2p5-wm-l90-{base,rs,rs2,f50,f100}-compare.json. Left: C_f (the wall model's tau_w) against x, the DNS at its station; right: the ratio
    to the baseline."""
    import json  # noqa: PLC0415

    cases = (("base", "C0", "equilibrium (the baseline)"), ("rs", "C3", "fed with the convection, resolved stress removed"),
             ("rs2", "C2", "and the velocity scale from $\\tau_w$"), ("f50", "C1", "slow forcing: $|\\tau_w|+|\\bar S|$, filter 50"),
             ("f100", "C4", "slow forcing, filter 100"))
    cases = tuple(c for c in cases if (runs / "tbl" / f"m2p5-wm-l90-{c[0]}-compare.json").exists())
    js = {k: json.loads((runs / "tbl" / f"m2p5-wm-l90-{k}-compare.json").read_text()) for k, _, _ in cases}
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 4.2), constrained_layout=True)
    xb, cb = np.array(js["base"]["x"]), np.array(js["base"]["cf"])
    for k, c, lab in cases:
        x, cf = np.array(js[k]["x"]), np.array(js[k]["cf"])
        axs[0].plot(x, 1e3 * cf, "-", color=c, lw=1.2, label=lab)
        if k != "base":
            axs[1].plot(x, 100.0 * (cf / np.interp(x, xb, cb) - 1.0), "-", color=c, lw=1.2, label=lab)
    j = js["base"]
    axs[0].plot(j["x"][j["station"]], 1e3 * j["cf_dns"], "k*", ms=10, label=rf"DNS, $Re_\theta$ {j['re_dns']:.0f} (at the baseline's station)")
    axs[0].set_xlim(10.0, 85.0)
    axs[0].set_ylim(1.5, 3.0)
    axs[0].set_xlabel(r"$x/\delta_i$")
    axs[0].set_ylabel(r"$10^3 C_f$ (the wall model's $\tau_w$)")
    axs[0].grid(alpha=0.3)
    axs[0].legend(fontsize=7.5, loc="upper right")
    axs[1].axhline(0.0, color="k", lw=0.8)
    axs[1].axvspan(45.0, 80.0, color="0.85", alpha=0.5, lw=0)
    axs[1].set_xlim(10.0, 85.0)
    axs[1].set_xlabel(r"$x/\delta_i$")
    axs[1].set_ylabel(r"$C_f$ against the baseline [%]")
    axs[1].set_ylim(-20.0, 20.0)
    axs[1].grid(alpha=0.3)
    axs[1].legend(fontsize=7.5, loc="upper right")
    fig.savefig(out / "tbl-convection.png", dpi=DPI)
    plt.close(fig)

def _tbl_recovery(j: dict, mach: float = 2.5, tw_te: float = 2.1037, mu_ratio: float = 2.1037**0.76) -> tuple[np.ndarray, np.ndarray, float, float]:
    """#121 S5: C_f of a tbl_oracle.py compare JSON over van Driest II at the run's own Re_theta(x) (make_tbl.cf_van_driest, the Mach 2.5 wall), its
    mean over the developed stretch 45 <= x <= 75, and the recovery length: the first x beyond which the ratio stays within 3 % of that mean up to x = 75
    (the outflow end excluded). Returns x, the ratio, the mean, the recovery length."""
    sys.path.insert(0, str(HERE / "turbulence"))
    import make_tbl as mt  # noqa: PLC0415

    x = np.array(j["x"])
    cf = np.array([np.nan if c is None else c for c in j["cf"]])
    r = cf / np.array([mt.cf_van_driest(v, mach, tw_te, mu_ratio) for v in j["re_theta"]])
    ref = float(np.nanmean(r[(x >= 45.0) & (x <= 75.0)]))
    bad = np.nonzero((np.abs(r / ref - 1.0) > 0.03) & (x <= 75.0))[0]
    return x, r, ref, float(x[bad[-1] + 1] if len(bad) else x[0])


def fig_tbl_recycling(out: Path, runs: Path) -> None:
    """#121 S5: the recycling-rescaling inflow against the digital filter on the Mach 2.5 layer: rs's state at t = 540 restarted to 900 with the plain
    equilibrium model and its eddy viscosity below h, the digital filter (#126's ctrl) or the recycling face (rr, station 20); statistics t >= 720; the
    baseline (the digital filter, t 180-360). Data: <runs>/tbl/m2p5-wm-l90-{base,ctrl,rr}-compare.json. Left: C_f against x, the DNS at each run's station;
    middle: C_f over van Driest II at the run's own Re_theta, the band 3 % around its mean over 45-75 and the recovery length; right: the van Driest
    velocity at the station against the DNS."""
    import json  # noqa: PLC0415

    cases = (("base", "C0", "digital filter, the baseline (t 180-360)"), ("ctrl", "k", "digital filter (ctrl)"), ("rr", "C3", "recycling, station 20"))
    cases = tuple(c for c in cases if (runs / "tbl" / f"m2p5-wm-l90-{c[0]}-compare.json").exists())
    js = {k: json.loads((runs / "tbl" / f"m2p5-wm-l90-{k}-compare.json").read_text()) for k, _, _ in cases}
    sys.path.insert(0, str(HERE / "turbulence"))
    import tbl_oracle as to  # noqa: PLC0415

    _, d = to.read_stat(HERE / "turbulence" / "reference" / "M2p5_Stat.txt")
    fig, axs = plt.subplots(1, 3, figsize=(16.0, 4.4), constrained_layout=True)
    for k, c, lab in cases:
        j = js[k]
        x, cf = np.array(j["x"]), np.array([np.nan if v is None else v for v in j["cf"]])
        ist = j["station"]
        axs[0].plot(x, 1e3 * cf, "-", color=c, lw=1.2, label=f"{lab}: {100.0 * (cf[ist] / j['cf_dns'] - 1.0):+.1f} % at the station")
        axs[0].plot(x[ist], 1e3 * cf[ist], "o", color=c, ms=5)
        xr, r, ref, xrec = _tbl_recovery(j)
        axs[1].plot(xr, r, "-", color=c, lw=1.2, label=f"{lab.split(',')[0].split(' (')[0]}: recovered at x = {xrec:.0f}")
        axs[1].axhspan(0.97 * ref, 1.03 * ref, xmin=0.0, xmax=1.0, color=c, alpha=0.06, lw=0)
        axs[1].axvline(xrec, color=c, ls=":", lw=1.0)
        axs[2].semilogx(j["yplus"], j["uvd"], "o-", color=c, ms=2.5, lw=1.0, label=lab)
    if "rr" in js:
        for ax in axs[:2]:
            ax.axvline(20.0, color="C3", ls="--", lw=0.8, alpha=0.6)
        axs[1].text(20.5, 1.13, "recycling station", color="C3", fontsize=7.5)
    j = js[cases[0][0]]
    axs[0].axhline(1e3 * j["cf_dns"], color="0.4", ls=":", lw=1.0, label=rf"DNS, $Re_\theta$ {j['re_dns']:.0f}")
    axs[0].set_xlim(0.0, 85.0)
    axs[0].set_ylim(1.4, 3.2)
    axs[0].set_xlabel(r"$x/\delta_i$")
    axs[0].set_ylabel(r"$10^3 C_f$ (the wall model's $\tau_w$)")
    axs[0].legend(fontsize=7.5, loc="upper right")
    axs[1].set_xlim(0.0, 85.0)
    axs[1].set_ylim(0.75, 1.15)
    axs[1].set_xlabel(r"$x/\delta_i$")
    axs[1].set_ylabel(r"$C_f$ over van Driest II at the run's $Re_\theta$")
    axs[1].legend(fontsize=7.5, loc="lower right")
    axs[2].semilogx(d[1:, 2], d[1:, 24], "-", color="0.4", lw=1.0, label="DNS")
    axs[2].set_xlim(5.0, 3000.0)
    axs[2].set_xlabel(r"$y^+$ (the cell centres)")
    axs[2].set_ylabel(r"$u^+_{VD}$ at the station")
    axs[2].legend(fontsize=7.5, loc="upper left")
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.savefig(out / "tbl-recycling.png", dpi=DPI)
    plt.close(fig)


def fig_tbl_coupling(out: Path, runs: Path) -> None:
    """#126: the zero-gradient gate of the viscosity coupling on the Mach 2.5 boundary layer (m2p5-wm-l90): rs's state at t = 540 restarted to
    900 with the plain equilibrium model and its eddy viscosity below h (the baseline's setting), wall_model_coupling = viscosity (vc) and the
    default flux (ctrl); statistics t >= 720. Data: the tbl_oracle.py compare JSONs <runs>/tbl/m2p5-wm-l90-{base,ctrl,vc}-compare.json and,
    when present, <runs>/tbl/m2p5-wm-l90-coupling-history.json (C_f over 45 <= x <= 80 against t, from tbl-wall_y_min_history.dat, every 10
    rows averaged). Top left: C_f (the stress applied) against x, the DNS at each run's station; top right: vc against ctrl; bottom left: the
    van Driest velocity at the station against the DNS; bottom right: C_f over the developed stretch against t."""
    import json  # noqa: PLC0415

    cases = (("base", "C0", "flux, the baseline (t 180-360)"), ("ctrl", "k", "flux, restarted (ctrl)"), ("vc", "C3", "viscosity coupling (vc)"))
    cases = tuple(c for c in cases if (runs / "tbl" / f"m2p5-wm-l90-{c[0]}-compare.json").exists())
    js = {k: json.loads((runs / "tbl" / f"m2p5-wm-l90-{k}-compare.json").read_text()) for k, _, _ in cases}
    sys.path.insert(0, str(HERE / "turbulence"))
    import tbl_oracle as to  # noqa: PLC0415

    _, d = to.read_stat(HERE / "turbulence" / "reference" / "M2p5_Stat.txt")
    fig, axs = plt.subplots(2, 2, figsize=(12.0, 7.6), constrained_layout=True)
    for k, c, lab in cases:
        j = js[k]
        x, cf = np.array(j["x"]), np.array(j["cf"])
        ist = j["station"]
        axs[0, 0].plot(x, 1e3 * cf, "-", color=c, lw=1.2, label=f"{lab}: {100.0 * (cf[ist] / j['cf_dns'] - 1.0):+.1f} % at the station")
        axs[0, 0].plot(x[ist], 1e3 * cf[ist], "o", color=c, ms=5)
        axs[1, 0].semilogx(j["yplus"], j["uvd"], "o-", color=c, ms=2.5, lw=1.0, label=lab)
    j = js["ctrl"]
    axs[0, 0].axhline(1e3 * j["cf_dns"], color="0.4", ls=":", lw=1.0, label=rf"DNS, $Re_\theta$ {j['re_dns']:.0f}")
    axs[0, 0].set_xlim(10.0, 85.0)
    axs[0, 0].set_ylim(1.4, 3.0)
    axs[0, 0].set_xlabel(r"$x/\delta_i$")
    axs[0, 0].set_ylabel(r"$10^3 C_f$ (the stress applied)")
    axs[0, 0].legend(fontsize=7.5, loc="upper right")
    xc, cc = np.array(j["x"]), np.array(j["cf"])
    xv, cv = np.array(js["vc"]["x"]), np.array(js["vc"]["cf"])
    axs[0, 1].plot(xv, 100.0 * (cv / np.interp(xv, xc, cc) - 1.0), "-", color="C3", lw=1.2, label="vc against ctrl")
    axs[0, 1].axhline(0.0, color="k", lw=0.8)
    axs[0, 1].axhspan(-2.0, 2.0, color="C2", alpha=0.12, lw=0, label=r"the gate, $\pm2$ %")
    axs[0, 1].axvspan(45.0, 80.0, color="0.85", alpha=0.5, lw=0)
    axs[0, 1].set_xlim(10.0, 85.0)
    axs[0, 1].set_ylim(-20.0, 10.0)
    axs[0, 1].set_xlabel(r"$x/\delta_i$")
    axs[0, 1].set_ylabel(r"$C_f$ against ctrl [%]")
    axs[0, 1].legend(fontsize=7.5, loc="lower right")
    axs[1, 0].semilogx(d[1:, 2], d[1:, 24], "-", color="0.4", lw=1.0, label="DNS")
    axs[1, 0].set_xlim(5.0, 3000.0)
    axs[1, 0].set_xlabel(r"$y^+$ (the cell centres)")
    axs[1, 0].set_ylabel(r"$u^+_{VD}$ at the station")
    axs[1, 0].legend(fontsize=7.5, loc="upper left")
    hist = runs / "tbl" / "m2p5-wm-l90-coupling-history.json"
    if hist.exists():
        h = json.loads(hist.read_text())
        for k, c, lab in cases:
            if k in h:
                axs[1, 1].plot(h[k]["t"], 1e3 * np.array(h[k]["cf"]), "-", color=c, lw=1.0, label=lab)
        axs[1, 1].axvspan(720.0, 900.0, color="0.85", alpha=0.5, lw=0, label="the statistics")
        axs[1, 1].set_xlabel(r"$t\,U_\infty/\delta_i$")
        axs[1, 1].set_ylabel(r"$10^3 C_f$ over $45\leq x\leq80$")
        axs[1, 1].legend(fontsize=7.5, loc="upper right")
    for ax in axs.flat:
        ax.grid(alpha=0.3)
    fig.savefig(out / "tbl-coupling.png", dpi=DPI)
    plt.close(fig)


def fig_sbli_cells(out: Path, runs: Path) -> None:
    """#121 P1: the near-wall cells of the incoming layer at x_imp - 5 delta_0 against the DNS profile the inflow is made from
    (reference/tbl_m2p28_profile.txt), from the span and time averages of sbli_oracle.py fields (<runs>/sbli/<case>-fields.npz; S4c's on the
    fine grid of its box). Left: u / u_e of the first 8 cells (centres) against y / delta, the DNS line; right: the relative difference of each
    cell from the DNS at its centre, by cell index counted from the wall."""
    cases = (("sbli-m2p28-8", "S4b", "C0", 1), ("sbli-m2p28-8-r2", "S4c, 2:1 box", "C2", 1), ("sbli-m2p28-8-pg", "S4d, with $dp/dx$", "C3", 1),
             ("sbli-m2p28-8-nonu", r"S4e, no $\nu_t$ below $h$", "C1", 1))
    ref = np.loadtxt(HERE / "turbulence" / "reference" / "tbl_m2p28_profile.txt")
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 4.2), constrained_layout=True)
    axs[0].plot(ref[:, 1], ref[:, 0], "k-", lw=1.1, label="DNS profile (Zhang et al. M2p5, at Mach 2.28)")
    for case, lab, c, _ in cases:
        d = np.load(runs / "sbli" / f"{case}-fields.npz")
        i = int(np.argmin(np.abs(d["x"] - (float(d["x_imp"]) - 5.0 * float(d["delta0"])))))
        de = float(d["delta"][i])
        ue = float(d["u"][i][int(np.argmin(np.abs(d["y"] - de)))])
        y, u = d["y"][:8], d["u"][i][:8] / ue
        axs[0].plot(u, y / de, "o-", color=c, ms=3.5, lw=1.0, label=lab)
        dns = np.interp(y / de, ref[:, 0], ref[:, 1])
        axs[1].plot(np.arange(1, 9), 100.0 * (u - dns) / dns, "o-", color=c, ms=3.5, lw=1.0, label=lab)
    axs[0].set_ylim(0.0, 0.3)
    axs[0].set_xlim(0.2, 0.9)
    axs[0].set_xlabel(r"$\bar{u} / u_e$ at $x_{imp}-5\delta_0$")
    axs[0].set_ylabel(r"$y / \delta$")
    axs[0].grid(alpha=0.3)
    axs[0].legend(fontsize=7.5, loc="upper left")
    axs[1].axhline(0.0, color="k", lw=0.8)
    axs[1].set_xlabel("cell from the wall")
    axs[1].set_ylabel(r"$(\bar{u} - u_{DNS}) / u_{DNS}$ at the cell centre [%]")
    axs[1].grid(alpha=0.3)
    axs[1].legend(fontsize=7.5, loc="upper right")
    fig.savefig(out / "sbli-cells.png", dpi=DPI)
    plt.close(fig)

def fig_sbli_pg_fields(out: Path, runs: Path) -> None:
    """#121 S4d: the panels of fig_sbli_fields for S4b with the pressure gradient in the wall model (<runs>/sbli/sbli-m2p28-8-pg.json and
    -slices.npz, the last checkpoint, t = 1450)."""
    _sbli_fields(out, *_sbli_data(runs, "sbli-m2p28-8-pg"), "sbli-pg-fields.png")


def fig_sbli_refined_fields(out: Path, runs: Path) -> None:
    """#121 S4c: the panels of fig_sbli_fields for the run with the 2:1 box (<runs>/sbli/sbli-m2p28-8-r2.json and -slices.npz, field_slices on the
    fine grid, the box outlined in the schlieren panel)."""
    _sbli_fields(out, *_sbli_data(runs, "sbli-m2p28-8-r2"), "sbli-refined-fields.png")


def _box_view(ax, s: dict, key: str, cmap: str, vlim: tuple[float, float], xr: tuple[float, float], ymax: float, label: str) -> None:  # noqa: ANN001
    """Draw the three orthogonal planes of a field_slices npz, cropped to x in xr and y < ymax, as the faces of a 3-D cutaway (x-y at the z cut,
    x-z at the y cut, y-z at the x cut, which must lie in xr); y is drawn stretched twice."""
    norm = mpl.colors.Normalize(*vlim)
    cm = mpl.colormaps[cmap]
    x, y, z = s["x"], s["y"], s["z"]
    ix, iy = (x >= xr[0]) & (x <= xr[1]), y <= ymax
    cx, cy, cz = (float(v) for v in s["cut"])
    kw = {"shade": False, "rstride": 1, "cstride": 1, "linewidth": 0, "antialiased": False}
    xx, yy = np.meshgrid(x[ix], y[iy], indexing="ij")
    ax.plot_surface(xx, np.full_like(xx, cz), yy, facecolors=cm(norm(s[f"xy_{key}"][np.ix_(ix, iy)])), **kw)
    xx, zz = np.meshgrid(x[ix], z, indexing="ij")
    ax.plot_surface(xx, zz, np.full_like(xx, cy), facecolors=cm(norm(s[f"xz_{key}"][ix])), **kw)
    yy, zz = np.meshgrid(y[iy], z, indexing="ij")
    ax.plot_surface(np.full_like(yy, cx), zz, yy, facecolors=cm(norm(s[f"yz_{key}"][iy])), **kw)
    ax.set_box_aspect((xr[1] - xr[0], np.ptp(z), 2.0 * ymax), zoom=1.45)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$z$")
    ax.set_zlabel(r"$y$")
    ax.view_init(elev=42.0, azim=-66.0)
    ax.set_zticks([0.0, ymax / 2.0, ymax])
    ax.set_yticks([0.0, 3.0, 6.0])
    box = ax.get_position()
    cax = ax.figure.add_axes((box.x0 + 0.08 * box.width, box.y0 + 0.16 * box.height, 0.25 * box.width, 0.015))
    ax.figure.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cm), cax=cax, label=label, orientation="horizontal")


def fig_tbl_3d(out: Path, runs: Path) -> None:
    """#119 T3.7 and #121 S4b in 3-D: cutaways of the instantaneous streamwise velocity of the Mach 2.5 boundary layer (x in [15, 45], the y-z face
    at x = 45) and of the interaction (x in [35, 60], the y-z face at x_imp = 60): the three orthogonal planes of turbulence/field_slices.py drawn as
    the faces of the box (data as fig_tbl_fields and fig_sbli_fields), y up to 2.5, drawn stretched twice."""
    s1 = _slices(runs / "tbl" / "tbl-m2p5-slices.npz")
    _, s2 = _sbli_data(runs)
    fig = plt.figure(figsize=(12.0, 9.0))
    lab = r"$u/U_\infty$"
    ax = fig.add_axes((-0.08, 0.5, 1.0, 0.5), projection="3d")
    c1 = float(s1["cut"][0])
    _box_view(ax, s1, "u", "RdBu_r", (0.0, 1.1), (c1 - 30.0, c1 + 0.05), 2.5, lab)
    ax.set_title(f"Mach 2.5 boundary layer, $t$ = {float(s1['time']):.0f}", fontsize=9, y=0.88)
    ax = fig.add_axes((-0.08, 0.0, 1.0, 0.5), projection="3d")
    c2 = float(s2["cut"][0])
    _box_view(ax, s2, "u", "RdBu_r", (-0.1, 1.1), (c2 - 25.0, c2 + 0.05), 2.5, lab)
    ax.set_title(f"Mach 2.28 interaction, deflection 8$^\\circ$, $t$ = {float(s2['time']):.0f}", fontsize=9, y=0.88)
    fig.savefig(out / "tbl-3d.png", dpi=DPI)
    plt.close(fig)


def fig_tbl_fields(out: Path, runs: Path) -> None:
    """#119 T3.7: instantaneous fields of the two wall-modelled boundary layers (Mach 2.5 adiabatic, 90 delta_i box, and Mach 5.86 cold wall, their
    last checkpoint), from the planes of turbulence/field_slices.py in <runs>/tbl/{tbl-m2p5,tbl-m6}-slices.npz. Per case, top to bottom: the
    streamwise velocity in the x-y plane at mid-span over the whole box with the 99 % line of the spanwise average; in the wall-parallel plane near
    y = 0.25 (the streaks of the logarithmic layer: the wall model takes the layer below its matching height, so there are no viscous-sublayer
    streaks to see); a 20 delta_i window of the x-y plane around the cross-flow cut, and the temperature in the cross-flow plane."""
    cases = (("tbl-m2p5-slices.npz", "Mach 2.5, adiabatic", 2.5), ("tbl-m6-slices.npz", "Mach 5.86, $T_w/T_r$ = 0.76", 5.86))
    data = [(_slices(runs / "tbl" / f), lab, m) for f, lab, m in cases]
    fig = plt.figure(figsize=(13.0, 6.2 * len(data)), constrained_layout=True)
    sub = fig.subfigures(len(data), 1, hspace=0.04)
    for sf, (s, lab, mach) in zip(np.atleast_1d(sub), data, strict=True):
        x, y, z = s["x"], s["y"], s["z"]
        g = float(s["gamma"])
        ym = y < 4.0
        gs = sf.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 2.2], width_ratios=[2.2, 1.0])
        kw = {"origin": "lower", "cmap": "RdBu_r", "aspect": "equal", "vmin": 0.0, "vmax": 1.1}
        ax = sf.add_subplot(gs[0, :])
        im = ax.imshow(s["xy_u"][:, ym].T, extent=[x[0], x[-1], y[ym][0], y[ym][-1]], **kw)
        ax.contour(x, y[ym], s["avg_u"][:, ym].T, levels=[0.99], colors="k", linewidths=0.8)
        ax.set_title(f"{lab}, $t$ = {float(s['time']):.0f}: $x$-$y$ plane at $z$ = {float(s['cut'][2]):.2f}; black: 99 % of the spanwise average",
                     fontsize=9)
        ax.set_ylabel(r"$y$")
        sf.colorbar(im, ax=ax, label=r"$u/U_\infty$", shrink=0.8, pad=0.01)
        ax = sf.add_subplot(gs[1, :])
        lo, hi = np.nanpercentile(s["xz_u"], [1.0, 99.0])
        im = ax.imshow(s["xz_u"].T, extent=[x[0], x[-1], z[0], z[-1]], **(kw | {"vmin": lo, "vmax": hi}))
        ax.set_title(f"wall-parallel plane $y$ = {float(s['cut'][1]):.2f} (its own colour range)", fontsize=9)
        ax.set_xlabel(r"$x$")
        ax.set_ylabel(r"$z$")
        sf.colorbar(im, ax=ax, label=r"$u/U_\infty$", shrink=0.8, pad=0.01)
        xc = float(s["cut"][0])
        xw = (x > xc - 10.0) & (x < xc + 10.0)
        ax = sf.add_subplot(gs[2, 0])
        im = ax.imshow(s["xy_u"][np.ix_(xw, ym)].T, extent=[x[xw][0], x[xw][-1], y[ym][0], y[ym][-1]], **kw)
        ax.contour(x[xw], y[ym], s["avg_u"][np.ix_(xw, ym)].T, levels=[0.99], colors="k", linewidths=0.8)
        ax.axvline(xc, color="k", ls=":", lw=0.8)
        ax.set_title(f"$x$-$y$ plane, window around $x$ = {xc:.0f}", fontsize=9)
        ax.set_xlabel(r"$x$")
        ax.set_ylabel(r"$y$")
        sf.colorbar(im, ax=ax, label=r"$u/U_\infty$", shrink=0.8, pad=0.01)
        ax = sf.add_subplot(gs[2, 1])
        t = g * mach**2 * s["yz_p"][ym] / s["yz_r"][ym]
        im = ax.imshow(t, origin="lower", extent=[z[0], z[-1], y[ym][0], y[ym][-1]], cmap="inferno", aspect="equal")
        sf.colorbar(im, ax=ax, label=r"$T/T_\infty$", shrink=0.8, pad=0.02)
        ax.set_title(f"cross-flow plane $x$ = {xc:.0f}", fontsize=9)
        ax.set_xlabel(r"$z$")
        ax.set_ylabel(r"$y$")
    fig.savefig(out / "tbl-fields.png", dpi=DPI)
    plt.close(fig)


def _plane_vorticity(s: dict, plane: str) -> np.ndarray:
    """The vorticity component normal to a plane of field_slices: omega_z on x-y, omega_y on x-z, omega_x on y-z (central differences)."""
    a, b, ua, ub = {"xy": ("x", "y", "u", "v"), "xz": ("z", "x", "w", "u"), "yz": ("y", "z", "v", "w")}[plane]
    va, vb = s[f"{plane}_{ub}"].astype(float), s[f"{plane}_{ua}"].astype(float)
    if plane == "xz":  # arrays are (x, z): omega_y = du/dz - dw/dx
        return np.gradient(s["xz_u"].astype(float), s["z"][1] - s["z"][0], axis=1) - np.gradient(s["xz_w"].astype(float), s["x"][1] - s["x"][0], axis=0)
    return np.gradient(va, s[a][1] - s[a][0], axis=0) - np.gradient(vb, s[b][1] - s[b][0], axis=1)


def fig_tgv_fields(out: Path, runs: Path) -> None:
    """#119 T0/T2: instantaneous vorticity of the Taylor-Green vortex (Re 1600, Mach 0.1, 128^3, hybrid-kep-weno; tgv_cases_vis.txt) and of the
    decaying isotropic turbulence (Mach_t 0.6, Re_lambda 100, k0 4, 128^3), from the planes of turbulence/field_slices.py in
    <runs>/tgv/{tgv-t4,tgv-t9,hit}-slices.npz: omega_x on the face x = 0 of the periodic box at t ~ 4 and ~ 9 (the time of the peak dissipation, the
    plane of the High-Order CFD Workshop figures, which show the vorticity norm), omega_z in the x-y plane at z = pi at t ~ 9, and omega_z of the
    isotropic case at its last checkpoint."""
    tg4, tg9, hit = (_slices(runs / "tgv" / f"{n}-slices.npz") for n in ("tgv-t4", "tgv-t9", "hit"))
    fig, axs = plt.subplots(1, 4, figsize=(16.0, 4.3), constrained_layout=True)
    panels = ((tg4, "yz", r"$\omega_x$", f"Taylor-Green, $x$ = {float(tg4['cut'][0]):.2f}, $t$ = {float(tg4['time']):.2f}", ("z", "y")),
              (tg9, "yz", r"$\omega_x$", f"Taylor-Green, $x$ = {float(tg9['cut'][0]):.2f}, $t$ = {float(tg9['time']):.2f}", ("z", "y")),
              (tg9, "xy", r"$\omega_z$", f"Taylor-Green, $z$ = {float(tg9['cut'][2]):.2f}, $t$ = {float(tg9['time']):.2f}", ("x", "y")),
              (hit, "xy", r"$\omega_z$", f"isotropic turbulence, $z$ = {float(hit['cut'][2]):.2f}, $t$ = {float(hit['time']):.2f}", ("x", "y")))
    for ax, (s, plane, lab, title, (h, v)) in zip(axs, panels, strict=True):
        w = _plane_vorticity(s, plane)
        img = w if plane == "yz" else w.T  # yz arrays are (y, z): rows y
        lim = float(np.nanpercentile(np.abs(w), 99.5))
        im = ax.imshow(img, origin="lower", extent=[s[h][0], s[h][-1], s[v][0], s[v][-1]], cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="equal")
        fig.colorbar(im, ax=ax, label=lab, shrink=0.8, pad=0.02)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel(f"${h}$")
        ax.set_ylabel(f"${v}$")
    fig.savefig(out / "tgv-fields.png", dpi=DPI)
    plt.close(fig)


def fig_channel_fields(out: Path, runs: Path) -> None:
    """#119 T3: instantaneous fields of the wall-modelled channel (bulk Mach 1.5, 128 x 64 x 64, h = 0.15, semi-local damping, and bulk Mach 3, the
    eddy viscosity below h), from turbulence/field_slices.py planes in <runs>/channel/{channel,channel-m3}-slices.npz: the streamwise velocity in the
    x-y plane, in the wall-parallel plane at the matching height above the lower wall (y = -1 + 0.15) and in the cross-flow plane."""
    cases = (("channel-slices.npz", "bulk Mach 1.5"), ("channel-m3-slices.npz", "bulk Mach 3, the eddy viscosity below $h$"))
    data = [(_slices(runs / "channel" / f), lab) for f, lab in cases]
    fig, axs = plt.subplots(len(data), 3, figsize=(14.0, 3.6 * len(data)), constrained_layout=True, gridspec_kw={"width_ratios": [1.0, 1.0, 0.75]})
    for row, (s, lab) in zip(np.atleast_2d(axs), data, strict=True):
        x, y, z = s["x"], s["y"], s["z"]
        ub = np.nanmean(s["avg_u"])
        for ax, key, ext, xl, yl, title in ((row[0], "xy_u", [x[0], x[-1], y[0], y[-1]], "$x$", "$y$", f"{lab}: $x$-$y$ plane, $t$ = {float(s['time']):.0f}"),
                                             (row[1], "xz_u", [x[0], x[-1], z[0], z[-1]], "$x$", "$z$", f"wall-parallel plane $y$ = {float(s['cut'][1]):.3f} (wall at $-1$)"),
                                             (row[2], "yz_u", [z[0], z[-1], y[0], y[-1]], "$z$", "$y$", f"$x$ = {float(s['cut'][0]):.2f}")):
            im = ax.imshow((s[key] if key == "yz_u" else s[key].T) / ub, origin="lower", extent=ext, cmap="RdBu_r", aspect="equal")
            fig.colorbar(im, ax=ax, label=r"$u/U_b$", shrink=0.8, pad=0.01)
            ax.set_title(title, fontsize=9)
            ax.set_xlabel(xl)
            ax.set_ylabel(yl)
    fig.savefig(out / "channel-fields.png", dpi=DPI)
    plt.close(fig)


def fig_nrbc(out: Path, runs: Path) -> None:
    """#121 S2: the non-reflecting boundary (boundary/check.sh). Left: |p - p_inf| along x once the packet of leg nr2 has left the box at
    rest, over its pressure amplitude: non-reflecting at sigma 0.28 and 0.07, extrapolation. Right: leg nr3, the box-mean overpressure
    over its initial 2 %, from the box integrals of the conservation history (V p = (gamma - 1) (E - (rho u)^2 / (2 rho)), the state
    near uniform), non-reflecting against extrapolation, and exp(-K t) with K = sigma (1 - M^2) c / L."""
    sys.path.insert(0, str(HERE / "boundary"))
    import h5py  # noqa: PLC0415
    import nrbc_oracle as no  # noqa: PLC0415

    base = runs / "boundary"
    tag = "adam_flume_cpu-np2"
    fig, axs = plt.subplots(1, 2, figsize=(11.0, 3.8), constrained_layout=True)
    ax = axs[0]
    for name, lab, c in (("nr2-s28", r"non-reflecting, $\sigma$ = 0.28", "C0"), ("nr2-s07", r"non-reflecting, $\sigma$ = 0.07", "C1"),
                         ("nr2-ex", "extrapolation", "k")):
        work = base / f"work-{tag}-{name}"
        if not work.exists():
            raise FileNotFoundError(work)
        it = no.last_checkpoint(work)
        xs, ps = [], []
        for f5 in sorted(work.glob(f"nrbc-{it}-proc*.h5")):
            with h5py.File(f5, "r") as h:
                for blk in {k.rsplit("-", 1)[0] for k in h if k.endswith("-origin")}:
                    sl = (slice(no.NGC, -no.NGC),) * 3
                    r, ru, rv, rw, re_ = (h[f"{blk}-{v}"][()][sl] for v in ("r", "ru", "rv", "rw", "rE"))
                    p = (no.GAMMA - 1.0) * (re_ - 0.5 * (ru**2 + rv**2 + rw**2) / r)
                    o, d = h[blk + "-origin"][()], h[blk + "-dxdydz"][()]  # (z, y, x)
                    x = o[2] + (np.arange(p.shape[2]) + no.NGC + 0.5) * d[2]
                    xs.append(x)
                    ps.append(np.abs(p - no.P_INF).max(axis=(0, 1)))
        x = np.concatenate(xs)
        y = np.concatenate(ps) / (no.GAMMA * no.P_INF * 1.0e-3)
        k = np.argsort(x)
        ax.semilogy(x[k], np.maximum(y[k], 1e-12), color=c, lw=1.0, label=lab)
    ax.set_xlabel("x")
    ax.set_ylabel(r"$|p - p_\infty| / (\gamma p_\infty A)$ at $t$ = 1.5")
    ax.set_title("nr2: what is left of the packet (at rest)", fontsize=9)
    ax = axs[1]
    for name, lab, c in (("nr3-nr", r"non-reflecting, $\sigma$ = 0.28", "C0"), ("nr3-ex", "extrapolation", "k")):
        hist = np.loadtxt(base / f"work-{tag}-{name}" / "nrbc-conservation_history.dat", skiprows=1)
        t, rho, ru, re_ = hist[:, 1], hist[:, 2], hist[:, 3], hist[:, 6]
        p = (no.GAMMA - 1.0) * (re_ - 0.5 * ru**2 / rho)
        ax.semilogy(t, np.abs(p / p[0] * 1.02 - 1.0) / 0.02, color=c, lw=1.2, label=lab)
    t = np.linspace(0.0, 20.0, 50)
    ax.semilogy(t, np.exp(-0.28 * 0.75 / 2.0 * t), "k:", lw=0.8, label=r"$e^{-Kt}$, $K = \sigma(1-M^2)c/L$")
    ax.set_ylim(1e-3, 2.0)
    ax.set_xlabel("t")
    ax.set_ylabel("box-mean overpressure / initial")
    ax.set_title("nr3: the pressure anchor (Mach 0.5)", fontsize=9)
    for ax in axs:
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.savefig(out / "nrbc.png", dpi=DPI)
    plt.close(fig)


def fig_barotropic_eos(out: Path, runs: Path) -> None:
    """EO barotropic (issue #100, P3): the piecewise polytrope (CPU). Top left: the eb1 tube on the convex table POLY
    (densities 2, 8; exponents 1, 1.4, 5/3) at t = 0.15, 1600 cells, against the exact solution (eos_oracle.py): the
    left fan splits at the break rho = 8 into two fans with a plateau (inset). Top right: the eb7 collision under HLL in
    two Galilean frames, each against its exact solution: the slow-shock frame (the left shock at 0.134 relative to the
    grid) sheds post-shock noise into the layer, the frame shifted by -0.6 does not. Bottom left: the eb3 acoustic wave
    on rho0 = 5 (the Gamma = 1.4 segment), the L1 error after one period, slope 5 dashed. Bottom right: the eb6 tube on
    the default table (Mathew & Federrath 2021, cgs), N = 200 to 1600, its fan crossing the non-convex break 3.84e-8
    g cm^-3 (dotted), and, inset, the L1 distance to the N = 1600 run."""
    sys.path.insert(0, str(HERE / "eos"))
    import eos_oracle as eo  # noqa: PLC0415

    fig, axs = plt.subplots(2, 2, figsize=(12.5, 9.0), constrained_layout=True)
    ax = axs[0, 0]
    work = runs / "bo-tube"
    eos, (left, right) = eo.eos_of(work), eo.states_of(work)
    sol = eo.Solution(eos, left, right)
    it = eo.checkpoints(work)[-1]
    t = eo.checkpoint_time(work, it)
    x, q = eo.checkpoint_line(work, it)
    xs = np.linspace(0.0, 1.0, 4001)
    exact = np.array([sol.sample((xi - 0.5) / t).rho for xi in xs])
    ax.plot(x[::4], q["r"][::4], "o", ms=2.5, mfc="none", label="run (every 4th cell)")
    ax.plot(xs, exact, "-", color="0.3", lw=1.0, label="exact")
    for b in eos.breaks:
        ax.axhline(b, color="tab:red", ls=":", lw=0.8)
    ax.set_xlabel("x")
    ax.set_ylabel("rho")
    ax.legend(fontsize=8, loc="upper right")
    ax.set_title(f"tube across the breaks (dotted), 1600 cells, t = {t:.2f}", fontsize=10)
    inset = ax.inset_axes([0.42, 0.42, 0.3, 0.3])
    zoom = (x > 0.26) & (x < 0.37)
    inset.plot(x[zoom], q["r"][zoom], "o", ms=2.0, mfc="none")
    zx = (xs > 0.26) & (xs < 0.37)
    inset.plot(xs[zx], exact[zx], "-", color="0.3", lw=0.8)
    inset.axhline(8.0, color="tab:red", ls=":", lw=0.8)
    inset.set_title("the fan plateau at rho = 8", fontsize=8)
    inset.tick_params(labelsize=7)
    ax = axs[0, 1]
    for name, label, color in (
        ("bo-collide-hll-slow", "HLL, slow-shock frame", "tab:orange"),
        ("bo-collide-hll", "HLL, frame shifted by -0.6", "tab:blue"),
    ):
        work = runs / name
        left, right = eo.states_of(work)
        sol = eo.Solution(eo.eos_of(work), left, right)
        it = eo.checkpoints(work)[-1]
        t = eo.checkpoint_time(work, it)
        x, q = eo.checkpoint_line(work, it)
        # each run against its own layer: the deviation from rho* measured from the layer's left shock
        x0 = 0.5 + t * sol.shock_speed("left")
        ax.plot(x - x0, q["r"] / sol.rho_star - 1.0, "-", lw=0.9, color=color, label=label)
    ax.axhline(0.0, color="0.5", lw=0.6)
    ax.set_xlim(-0.05, 0.35)
    ax.set_ylim(-0.08, 0.08)
    ax.set_xlabel("x - x_left shock")
    ax.set_ylabel("rho / rho* - 1")
    ax.legend(fontsize=8)
    ax.set_title("the collision rho* = 8.056 behind the left shock: slowly moving shock noise", fontsize=10)
    ax = axs[1, 0]
    ns, errs = [], []
    for n in (12, 24, 48):
        work = runs / f"bo-wave-{n}"
        it = eo.checkpoints(work)[-1]
        x, q = eo.checkpoint_line(work, it)
        rho_ex, _ = eo.linear_wave(eo.eos_of(work), 5.0, 1.0e-6, 2.0 * np.pi, x, eo.checkpoint_time(work, it))
        ns.append(x.size)
        errs.append(float(np.mean(np.abs(q["r"] - rho_ex))))
    ns, errs = np.array(ns), np.array(errs)
    ax.loglog(ns, errs, "o-", label="L1 density error")
    ax.loglog(ns, errs[-1] * (ns / ns[-1]) ** -5.0, "--", color="0.5", label="slope 5")
    for k in range(1, ns.size):
        order = np.log(errs[k - 1] / errs[k]) / np.log(ns[k] / ns[k - 1])
        ax.annotate(f"{order:.2f}", (np.sqrt(ns[k - 1] * ns[k]), np.sqrt(errs[k - 1] * errs[k])), fontsize=8)
    ax.set_xticks(ns, [str(n) for n in ns])
    ax.minorticks_off()
    ax.set_xlabel("N")
    ax.set_ylabel("L1")
    ax.legend(fontsize=8)
    ax.set_title("acoustic wave on rho0 = 5 (Gamma = 1.4), c^2 = P'(rho0): one period", fontsize=10)
    ax = axs[1, 1]
    curves = []
    for n in (200, 400, 800, 1600):
        work = runs / f"bo-mf2021-{n}"
        x, q = eo.checkpoint_line(work, eo.checkpoints(work)[-1])
        ax.semilogy(x, q["r"], "-", lw=0.9, label=f"N = {n}")
        curves.append((n, x, q["r"]))
    ax.axhline(3.84e-8, color="tab:red", ls=":", lw=0.8, label="non-convex break")
    ax.set_xlabel("x [cm]")
    ax.set_ylabel("rho [g cm^-3]")
    ax.legend(fontsize=8, loc="lower left")
    ax.set_title("the default table (Mathew & Federrath 2021): no exact solution", fontsize=10)
    _, ref_x, ref_r = curves[-1]
    pts = []
    for n, x, r in curves[:-1]:
        coarse = ref_r.reshape(x.size, ref_x.size // x.size).mean(axis=1)
        pts.append((n, float(np.mean(np.abs(r - coarse)) / float(np.mean(coarse)))))
    inset = ax.inset_axes([0.62, 0.62, 0.35, 0.33])
    inset.loglog([p[0] for p in pts], [p[1] for p in pts], "o-")
    inset.set_xticks([p[0] for p in pts], [str(p[0]) for p in pts])
    inset.minorticks_off()
    inset.set_title("L1 to N = 1600", fontsize=8)
    inset.tick_params(labelsize=7)
    fig.suptitle("EO: the barotropic equation of state, a piecewise polytrope P = K_k rho^G_k (CPU)")
    fig.savefig(out / "barotropic-eos.png", dpi=DPI)
    plt.close(fig)


def _column_density(work: Path, it: int) -> tuple[np.ndarray, tuple[float, float, float, float], float]:
    """The column density along z of a 3-D FLUME checkpoint on its composite grid, sampled at the finest spacing: the
    image, its extent and the checkpoint time."""
    sys.path.insert(0, str(HERE / "eos"))
    import eos_oracle as eo  # noqa: PLC0415

    ngc = eo.run_ngc(work)
    blocks, h = [], math.inf
    for path in sorted(work.glob(f"*-{it:09d}-proc*.h5")):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                r = h5[f"{blk}-r"][()].transpose(2, 1, 0)[ngc:-ngc, ngc:-ngc, ngc:-ngc]
                blocks.append((origin + ngc * dxyz, dxyz, r.sum(axis=2) * dxyz[2]))
                h = min(h, float(dxyz[0]))
    lo = np.min([b[0][:2] for b in blocks], axis=0)
    hi = np.max([b[0][:2] + np.array(b[2].shape) * b[1][:2] for b in blocks], axis=0)
    n = np.rint((hi - lo) / h).astype(int)
    img = np.zeros(n)
    for o, d, col in blocks:
        f = int(round(d[0] / h))
        i0, j0 = np.rint((o[:2] - lo) / h).astype(int)
        img[i0 : i0 + col.shape[0] * f, j0 : j0 + col.shape[1] * f] += np.kron(col, np.ones((f, f)))
    return img, (lo[0], hi[0], lo[1], hi[1]), eo.checkpoint_time(work, it)


def fig_barotropic_gravity(out: Path, runs: Path) -> None:
    """EO P4 (issue #100): the barotropic gases under gravity (CPU, FFT executable). Top left: the stable Jeans wave
    (eg2, eg4), the L1 error of rho over the mode amplitude after one period against the cells, isothermal, barotropic
    (rho0 = 5, c^2 = dP/drho) and isothermal across the 2:1 seams of the refined box; slope 2 dashed. Top centre: the
    unstable mode (eg3), its amplitude against exp(sigma t), sigma = sqrt(5/4) c k (dashed), both gases. Top right: the
    Bonnor-Ebert spheres (eg7), the central density over its initial value: sub-critical xi = 3 and 6 oscillate, the
    super-critical xi = 9 departs. Bottom left: the overdense singular isothermal sphere (eg6, 32^3): the sink's mass
    against Shu's rate m_0(A) a^3 / G (dashed, fitted offset). Bottom centre and right: the Boss-Bodenheimer cloud,
    the column density along z (log) at two times, with the sinks (white crosses)."""
    jo = oracle_module("selfgravity", "jeans_oracle")
    so = oracle_module("selfgravity", "star_oracle")
    sio = oracle_module("sinks", "si_oracle")
    fig, axs = plt.subplots(2, 3, figsize=(17.0, 10.0), constrained_layout=True)
    ax = axs[0, 0]
    for tag, label, mk in (("isothermal", "isothermal", "o-"), ("barotropic", "barotropic, rho0 = 5", "s-"),
                           ("box", "isothermal, 2:1 box", "^-")):
        cells = [32, 64, 128]
        errs = [jo.wave_error(runs / f"eg-jeans-{tag}-{n}")[1] for n in (8, 16, 32)]
        ax.loglog(cells, errs, mk, ms=5, label=label)
        for k in (1, 2):
            ax.annotate(f"{math.log2(errs[k - 1] / errs[k]):.2f}", (cells[k], errs[k]), fontsize=7,
                        textcoords="offset points", xytext=(4, 4))
    ax.loglog([32, 128], [errs[0], errs[0] / 16], "k--", lw=0.8, label="slope 2")
    ax.set_xlabel("cells per side")
    ax.set_ylabel("L1 rho / (rho0 A)")
    ax.legend(fontsize=8)
    ax.set_title("stable Jeans wave, one period: w^2 = c^2 k^2 - 4 pi G rho0", fontsize=10)
    ax = axs[0, 1]
    for eos, color in (("isothermal", "tab:blue"), ("barotropic", "tab:orange")):
        work = runs / f"eg-jeansu-{eos}"
        jm = jo.Jeans(jo.read_ini(work))
        ta = np.array(jo.mode_amplitudes(work))
        ax.semilogy(ta[:, 0], ta[:, 1], "o", ms=3, color=color, label=f"{eos}, sigma = {jm.rate:.3f}")
        ax.semilogy(ta[:, 0], jm.amp * np.exp(jm.rate * ta[:, 0]), "--", color=color, lw=0.8)
    ax.set_xlabel("t")
    ax.set_ylabel("mode amplitude")
    ax.legend(fontsize=8)
    ax.set_title("unstable Jeans mode, 64^2: amplitude against exp(sigma t)", fontsize=10)
    ax = axs[0, 2]
    for xi, color in ((3, "tab:green"), (6, "tab:blue"), (9, "tab:red")):
        rows = np.array(so.star_rows(runs / f"eg-be-{xi}"))
        ax.plot(rows[:, 0], rows[:, 1] / rows[0, 1], "-", color=color,
                label=f"xi = {xi} ({'sub' if xi < 6.45 else 'super'}-critical)")
    ax.axhline(1.0, color="0.5", lw=0.6)
    ax.set_xlabel("t")
    ax.set_ylabel("central density / initial")
    ax.legend(fontsize=8)
    ax.set_title("Bonnor-Ebert spheres in a closed cube, 32^3", fontsize=10)
    ax = axs[1, 0]
    work = runs / "eg-shu"
    col = sio.read_history(next(work.glob("*-sinks_history.dat")))
    ini = jo.read_ini(work)
    a2 = float(ini["eos"]["sound_speed"].split(";")[0]) ** 2
    rate = sio.shu_m0(float(ini["initial_conditions"]["sis_overdensity"].split(";")[0])) * a2**1.5 / \
        float(ini["gravity"]["G"].split(";")[0])
    tt, mm = col["time"], col["m"]
    w = tt >= 0.4 * tt[-1]
    off = float(np.mean(mm[w] - rate * tt[w]))
    ax.plot(tt, mm, "-", label="sink mass")
    ax.plot(tt, off + rate * tt, "k--", lw=0.8, label="Shu: m_0(A) a^3 / G")
    ax.set_xlabel("t")
    ax.set_ylabel("sink mass")
    ax.legend(fontsize=8)
    ax.set_title("overdense singular isothermal sphere (A = 29.3), 32^3", fontsize=10)
    work = runs / "eg-bb"
    sys.path.insert(0, str(HERE / "eos"))
    import eos_oracle as eo  # noqa: PLC0415

    its = eo.checkpoints(work)
    times = [eo.checkpoint_time(work, it) for it in its]
    pick = [its[int(np.argmin(np.abs(np.array(times) - 0.8 * times[-1])))], its[-1]]
    sk_path = next(work.glob("*-sinks_history.dat"), None)
    sk = sio.read_history(sk_path) if sk_path and len(sk_path.read_text().splitlines()) > 1 else None
    for ax, it in zip(axs[1, 1:], pick, strict=True):
        img, ext, tc = _column_density(work, it)
        im = ax.imshow(np.log10(img.T), origin="lower", extent=ext, cmap="magma")
        fig.colorbar(im, ax=ax, shrink=0.85, label="log10 column density")
        if sk is not None and sk["time"].size:
            now = np.isclose(sk["time"], tc)
            ax.plot(sk["x"][now], sk["y"][now], "wx", ms=8)
        ax.set_xlim(-1.2, 1.2)
        ax.set_ylim(-1.2, 1.2)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title(f"Boss-Bodenheimer, t = {tc:.3f}", fontsize=10)
    fig.suptitle("EO P4: the isothermal and barotropic gases under self-gravity (CPU)", fontsize=12)
    fig.savefig(out / "barotropic-gravity.png", dpi=110)
    plt.close(fig)


def fig_barotropic_mhd(out: Path, runs: Path) -> None:
    """EO P5 (issue #100): the isothermal and barotropic MHD (CPU, make_doc_runs.sh eosmhd). Top left: the linear waves
    along x (em1), the error after one period against the cells, the three families, isothermal (c0 = 1) and
    barotropic (rho0 = 5, c^2 = dP/drho = 2.0198), the order of the finest pair in the legend; slope 5 dotted. Top right: Mignone's tube 1 (em4), rho at 400 cells
    against the 3200-cell reference. Bottom left: tube 2 (em4, em6), B_y at 400 cells with HLLD and HLL against the
    reference: the rotational discontinuities. Bottom right: tube 3 (em4), the two Mach-5 streams with B_x = 0, rho."""
    mo = oracle_module("eos", "mhd_oracle")
    lw = oracle_module("mhd/linear-wave", "linear_wave_oracle")
    fig, axs = plt.subplots(2, 2, figsize=(12.5, 9.0), constrained_layout=True)
    ax = axs[0, 0]
    cells = np.array([16, 32, 64])
    for gas, mk in (("iso", "o-"), ("baro", "s--")):
        for wv, color in (("fast", "tab:blue"), ("alfven", "tab:orange"), ("slow", "tab:green")):
            errs = []
            for n in cells:
                work = runs / f"em-wave-{gas}-{wv}-{n}"
                errs.append(lw.error(work, int(read_ini(work / "input.ini")["grid"]["ngc"])) / lw.amplitude(work))
            label = f"{wv}, {'isothermal' if gas == 'iso' else 'barotropic, rho0 = 5'}: {math.log2(errs[-2] / errs[-1]):.2f}"
            ax.loglog(cells, errs, mk, color=color, ms=5, label=label)
    ax.loglog(cells, 0.5 * errs[0] * (cells / cells[0]) ** -5.0, ":", color="0.4", label="slope 5")
    ax.set_xticks(cells, [str(n) for n in cells])
    ax.minorticks_off()
    ax.set_xlabel("N")
    ax.set_ylabel("error / amplitude")
    ax.legend(fontsize=7, ncol=2)
    ax.set_title("linear waves along x, one period (finest-pair order in the legend)", fontsize=10)
    for ax, t, var, ylabel, title in ((axs[0, 1], 1, "r", "rho", "tube 1: fast and slow rarefactions and shocks"),
                                      (axs[1, 1], 3, "r", "rho", "tube 3: two Mach-5 streams, B_x = 0")):
        xr, fr, _ = mo.tube_line(runs / f"em-tube{t}-hlld-3200")
        x, f, _ = mo.tube_line(runs / f"em-tube{t}-hlld-400")
        ax.plot(xr, fr[var], "-", color="0.3", lw=1.0, label="HLLD, 3200 cells")
        ax.plot(x, f[var], "o", ms=2.5, mfc="none", label="HLLD, 400 cells")
        ax.set_xlabel("x")
        ax.set_ylabel(ylabel)
        ax.legend(fontsize=8)
        ax.set_title(title, fontsize=10)
    ax = axs[1, 0]
    xr, fr, _ = mo.tube_line(runs / "em-tube2-hlld-3200")
    ax.plot(xr, fr["by"], "-", color="0.3", lw=1.0, label="HLLD, 3200 cells")
    for name, label, mk in (("hlld", "HLLD, 400 cells", "o"), ("hll", "HLL, 400 cells", "x")):
        x, f, _ = mo.tube_line(runs / f"em-tube2-{name}-400")
        ax.plot(x, f["by"], mk, ms=2.5, mfc="none", label=label)
    ax.set_xlabel("x")
    ax.set_ylabel("B_y")
    ax.legend(fontsize=8)
    ax.set_title("tube 2: rotational discontinuities, HLLD against HLL", fontsize=10)
    fig.suptitle("EO P5: ideal MHD with the isothermal and barotropic gases (Mignone 2007 tubes, a = 1; CPU)",
                 fontsize=12)
    fig.savefig(out / "barotropic-mhd.png", dpi=DPI)
    plt.close(fig)


def _ini(work: Path) -> configparser.ConfigParser:
    """Read the input.ini of a run."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(work / "input.ini")
    return ini


def fig_selfgravity_jeans(out: Path, runs: Path) -> None:
    """SV-3 and SV-4 (issue #81, M8-P3): the Jeans modes of selfgravity/make_jeans.py (rho_0 = 1, c = 1,
    k = 2 pi (1, 1), periodic, CPU, 2 ranks). Top left: SV-3, the L1 error of the stable wave (lambda = lambda_J / 2)
    after one period against N, 2-D and 3-D. Top right: SV-4, the amplitude of the unstable mode (lambda = 1.5
    lambda_J, N = 64) against the exact e^(sigma t). Bottom left: the collapse (amplitude 1e-2, N = 64), the drift of
    E + W at CFL 0.4, 0.2, 0.1, with E and W alone. Bottom right: the collapse density at t = 0.4."""
    sys.path.insert(0, str(HERE / "selfgravity"))
    import jeans_oracle  # noqa: PLC0415

    fig, axs = plt.subplots(2, 2, figsize=(12.5, 9.0), constrained_layout=True)
    ax = axs[0, 0]
    for label, tag, cells, side, color, mk in (("2-D", "2d", (8, 16, 32), 4, "tab:blue", "o"),
                                               ("3-D", "3d", (8, 16), 2, "tab:red", "s")):
        works = [runs / f"sv3-{tag}-{c}" for c in cells]
        n = np.array([side * c for c in cells], dtype=float)
        err = np.array([jeans_oracle.wave_error(w)[1] for w in works])
        order = math.log2(err[-2] / err[-1])
        ax.loglog(n, err, f"{mk}-", color=color, mfc="none", ms=8,
                  label=f"{label}: L1 rho / (rho_0 A), order {order:.2f}")
    ns = np.array([16.0, 128.0])
    ax.loglog(ns, 2e-3 * (32.0 / ns) ** 2, "-", color="0.6", lw=0.8)
    ax.annotate("dx^2", (64.0, 2e-3 * (32.0 / 64.0) ** 2), xytext=(0, -12), textcoords="offset points", fontsize=8,
                color="0.4")
    ax.set_xlabel("N (cells per side)")
    ax.set_ylabel("L1 error after one period")
    ax.legend(fontsize=8)
    ax.set_title("SV-3: the stable Jeans wave, w = pi sqrt(6)", fontsize=10)
    ax = axs[0, 1]
    lin = runs / "sv4-linear"
    jm = jeans_oracle.Jeans(jeans_oracle.read_ini(lin))
    rows = jeans_oracle.mode_amplitudes(lin)
    t = np.array([r[0] for r in rows])
    a = np.array([r[1] for r in rows])
    sel = (t >= 0.1) & (t <= 0.5)
    sigma = float(np.polyfit(t[sel], np.log(a[sel]), 1)[0])
    ax.semilogy(t, a, "o", ms=3, color="tab:blue", label=f"measured, fit sigma = {sigma:.4f}")
    ax.semilogy(t, jm.amp * np.exp(jm.rate * t), "-", color="0.3", label=f"exact, sigma = pi sqrt(10) = {jm.rate:.4f}")
    ax.set_xlabel("t")
    ax.set_ylabel("mode amplitude")
    ax.legend(fontsize=8)
    ax.set_title("SV-4: the unstable mode, lambda = 1.5 lambda_J", fontsize=10)
    ax = axs[1, 0]
    for cfl, color in (("0.4", "tab:blue"), ("0.2", "tab:orange"), ("0.1", "tab:green")):
        h = jeans_oracle.history(runs / f"sv4-collapse-{cfl}")
        ew0 = h["E_plus_W"][0]
        ax.semilogy(h["time"][1:], np.maximum(np.abs(h["E_plus_W"][1:] - ew0) / abs(ew0), FLOOR), "-", color=color,
                    label=f"E + W, CFL {cfl}")
        if cfl == "0.1":
            ax.semilogy(h["time"][1:], np.abs(h["int_rE"][1:] - h["int_rE"][0]) / abs(ew0), "--", color="0.4",
                        label="E alone")
            ax.semilogy(h["time"][1:], np.abs(h["W"][1:] - h["W"][0]) / abs(ew0), ":", color="0.4", label="W alone")
    ax.set_xlabel("t")
    ax.set_ylabel("relative change")
    ax.legend(fontsize=8)
    ax.set_title("SV-4: the collapse, E + W drifts at the time integration's order", fontsize=10)
    ax = axs[1, 1]
    col = runs / "sv4-collapse-0.1"
    ini = jeans_oracle.read_ini(col)
    cps = jeans_oracle.checkpoints(col)
    tc, paths = cps[max(cps)]
    cells = [(c, q["r"]) for c, _, q in jeans_oracle.interior(ini, paths)]
    xs = sorted({round(float(c[0]), 10) for c, _ in cells})
    ys = sorted({round(float(c[1]), 10) for c, _ in cells})
    img = np.zeros((len(xs), len(ys)))
    ix = {x: i for i, x in enumerate(xs)}
    iy = {y: j for j, y in enumerate(ys)}
    for c, r in cells:
        img[ix[round(float(c[0]), 10)], iy[round(float(c[1]), 10)]] = r
    lo = float(ini["grid"]["emin_x"])
    im = ax.imshow(img.T, origin="lower", extent=(lo, lo + 1.0, lo, lo + 1.0), cmap="magma")
    fig.colorbar(im, ax=ax, shrink=0.85)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"the collapse density at t = {tc:.2f} (max {img.max():.3f})", fontsize=10)
    fig.suptitle("SV-3, SV-4: Jeans modes under the self-gravity of the FFT solver (CPU, 2 ranks)")
    fig.savefig(out / "selfgravity-jeans.png", dpi=DPI)
    plt.close(fig)


def fig_selfgravity_amr_jeans(out: Path, runs: Path) -> None:
    """SV-10 (issue #81, M8-P5b): self-gravity on a static AMR grid, the Jeans cases of selfgravity/make_jeans.py with
    `--box` (the central box refined once: 2:1 seams the wave crosses; the multigrid solver, the seam gravity work in the
    reflux; CPU, 2 ranks). Left: the L1 error of the stable wave after one period against the base N (the box has twice
    the resolution), and the same wave on the uniform grid of the base N. Middle: the collapse (amplitude 1e-2,
    base 64^2), the drift of E + W at CFL 0.4, 0.2, 0.1 with the end-of-step reflux (solid) and the per-stage one
    (dashed, `reflux_cadence = stage`, P5c), with E and W alone. Right: the collapse density at t = 0.4 on
    the composite grid, the block outlines drawn."""
    sys.path.insert(0, str(HERE / "selfgravity"))
    import jeans_oracle  # noqa: PLC0415

    fig, axs = plt.subplots(1, 3, figsize=(16.0, 4.9), constrained_layout=True, width_ratios=(1.0, 1.0, 1.1))
    ax = axs[0]
    for label, tag, color, mk in (("AMR, box refined once", "sv10-2d", "tab:blue", "o"),
                                  ("uniform", "sv10-uniform", "0.5", "s")):
        works = [runs / f"{tag}-{c}" for c in (8, 16, 32)]
        if not all(w.is_dir() for w in works):
            continue
        n = np.array([32.0, 64.0, 128.0])
        err = np.array([jeans_oracle.wave_error(w)[1] for w in works])
        ax.loglog(n, err, f"{mk}-", color=color, mfc="none", ms=8,
                  label=f"{label}: order {math.log2(err[-2] / err[-1]):.2f}")
    ns = np.array([32.0, 128.0])
    ax.loglog(ns, 8e-4 * (32.0 / ns) ** 2, "-", color="0.6", lw=0.8)
    ax.annotate("dx^2", (64.0, 8e-4 * 0.25), xytext=(0, -12), textcoords="offset points", fontsize=8, color="0.4")
    ax.set_xlabel("base N (cells per side)")
    ax.set_ylabel("L1 rho / (rho_0 A) after one period")
    ax.legend(fontsize=8)
    ax.set_title("the stable wave across the 2:1 seams: second order", fontsize=10)
    ax = axs[1]
    for cfl, color in (("0.4", "tab:blue"), ("0.2", "tab:orange"), ("0.1", "tab:green")):
        h = jeans_oracle.history(runs / f"sv10-collapse-{cfl}")
        ew0 = h["E_plus_W"][0]
        ax.semilogy(h["time"][1:], np.maximum(np.abs(h["E_plus_W"][1:] - ew0) / abs(ew0), FLOOR), "-", color=color,
                    label=f"E + W, CFL {cfl}, reflux each step")
        hs = jeans_oracle.history(runs / f"sv10-stage-{cfl}")
        ax.semilogy(hs["time"][1:], np.maximum(np.abs(hs["E_plus_W"][1:] - hs["E_plus_W"][0]) / abs(ew0), FLOOR),
                    "--", color=color, label=f"E + W, CFL {cfl}, reflux each stage")
        if cfl == "0.1":
            ax.semilogy(h["time"][1:], np.abs(h["int_rE"][1:] - h["int_rE"][0]) / abs(ew0), "--", color="0.4",
                        label="E alone")
            ax.semilogy(h["time"][1:], np.abs(h["W"][1:] - h["W"][0]) / abs(ew0), ":", color="0.4", label="W alone (on E alone)")
    ax.set_xlabel("t")
    ax.set_ylabel("relative change")
    ax.legend(fontsize=6)
    ax.set_title("E + W: first order in dt (step reflux), third (stage reflux)", fontsize=10)
    ax = axs[2]
    _draw_composite_density(fig, ax, runs / "sv10-collapse-0.1")
    fig.suptitle("SV-10: Jeans modes under self-gravity on a static AMR grid, the multigrid solver (CPU, 2 ranks)")
    fig.savefig(out / "selfgravity-amr-jeans.png", dpi=DPI)
    plt.close(fig)


def _draw_composite_density(fig: plt.Figure, ax: plt.Axes, work: Path, step: int | None = None) -> None:
    """The density of one checkpoint of a 2-D FLUME run (the last, or `step`) on its composite grid, block by block,
    the block outlines drawn."""
    sys.path.insert(0, str(HERE / "selfgravity"))
    import jeans_oracle  # noqa: PLC0415

    ini = jeans_oracle.read_ini(work)
    ngc = int(ini["grid"]["ngc"])
    cps = jeans_oracle.checkpoints(work)
    tc, paths = cps[max(cps) if step is None else step]
    rmin, rmax = math.inf, -math.inf
    blocks = []
    for path in paths:
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                r = h5[f"{blk}-r"][()].transpose(2, 1, 0)[ngc:-ngc, ngc:-ngc, 0]
                rmin, rmax = min(rmin, float(r.min())), max(rmax, float(r.max()))
                x0, y0 = origin[0] + ngc * dxyz[0], origin[1] + ngc * dxyz[1]
                blocks.append((x0, y0, r.shape[0] * dxyz[0], r.shape[1] * dxyz[1], r))
    for x0, y0, wx, wy, r in blocks:
        im = ax.imshow(r.T, origin="lower", extent=(x0, x0 + wx, y0, y0 + wy), cmap="magma", vmin=rmin, vmax=rmax)
        ax.add_patch(Rectangle((x0, y0), wx, wy, fill=False, lw=0.4, ec="w", alpha=0.6))
    lo = float(ini["grid"]["emin_x"])
    ax.set_xlim(lo, lo + 1.0)
    ax.set_ylim(lo, lo + 1.0)
    fig.colorbar(im, ax=ax, shrink=0.85)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"the density at t = {tc:.2f}, {len(blocks)} blocks (max {rmax:.3f})", fontsize=10)


def fig_selfgravity_amr_regrid(out: Path, runs: Path) -> None:
    """SV-11 (issue #81, M8-P5c): the collapse of make_jeans.py (base 32^2) under runtime AMR, regridded every 5 steps by
    a Loehner estimator on the density, with the per-stage reflux (CPU, 2 ranks). Left: the change of E + W (relative)
    against t, the regrid steps that changed the grid marked, and the number of blocks of every checkpoint. Right: the
    density at the end on the composite grid."""
    sys.path.insert(0, str(HERE / "selfgravity"))
    import jeans_oracle  # noqa: PLC0415

    work = runs / "sv11-regrid"
    h = jeans_oracle.history(work)
    ew = h["E_plus_W"]
    d = np.diff(ew) / abs(ew[0])
    big = np.abs(d) > 100.0 * np.median(np.abs(d))
    fig, axs = plt.subplots(1, 2, figsize=(13.0, 4.9), constrained_layout=True, width_ratios=(1.2, 1.0))
    ax = axs[0]
    ax.semilogy(h["time"][1:], np.maximum(np.abs(ew[1:] - ew[0]) / abs(ew[0]), FLOOR), "-", color="tab:blue",
                label="|E + W - (E + W)(0)|")
    for i in np.nonzero(big)[0]:
        ax.axvline(h["time"][i + 1], color="tab:red", lw=0.8, ls=":")
        ax.annotate(f"regrid, {d[i]:+.1e}", (h["time"][i + 1], 1e-6), rotation=90, fontsize=7, color="tab:red",
                    xytext=(3, 0), textcoords="offset points")
    ax.set_xlabel("t")
    ax.set_ylabel("relative change of E + W")
    ax.legend(fontsize=8, loc="upper left")
    cps = jeans_oracle.checkpoints(work)
    times = [cps[k][0] for k in sorted(cps)]
    nblk = [jeans_oracle.checkpoint_blocks(cps[k][1]) for k in sorted(cps)]
    ax2 = ax.twinx()
    ax2.step(times, nblk, where="post", color="tab:green", lw=1.0, ls="--", alpha=0.7, label="blocks")
    ax2.set_ylabel("blocks (dashed)", color="tab:green")
    ax2.set_ylim(0, 1.25 * max(nblk))
    ax2.legend(fontsize=8, loc="center left")
    ax.set_title("E + W changes only at the regrids that change the grid", fontsize=10)
    _draw_composite_density(fig, axs[1], work)
    fig.suptitle("SV-11: self-gravity under runtime AMR, the collapse regridded on the density (CPU, 2 ranks)")
    fig.savefig(out / "selfgravity-amr-regrid.png", dpi=DPI)
    plt.close(fig)


def _rank_blocks(paths: list[Path]) -> dict[int, int]:
    """Blocks of each rank in one checkpoint (rank -> count), from the per-rank files."""
    out = {}
    for path in paths:
        with h5py.File(path, "r") as h5:
            out[int(path.stem.rsplit("-proc", 1)[1])] = len({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")})
    return out

def fig_viscous_ladders(out: Path, runs: Path) -> None:  # noqa: ARG001
    """VV-1, VV-2 and VV-5 (issue #85, R1): the absolute RMS error of every wave leg against the resolution, CPU (filled,
    solid) and FNL (open, dotted), and the Ohmic decay: the measured amplitude of the mode over the exact one."""
    sys.path.insert(0, str(HERE / "viscous"))
    import waves  # noqa: PLC0415

    vdir = HERE / "viscous"
    fnl = "work-adam_flume_fnl-np2"
    navier = (("VV-1 shear x, order 4", "o", "shear-x-o4", (32, 64, 128)),
              ("VV-1 shear x, order 2", "s", "shear-x-o2", (32, 64, 128)),
              ("VV-1 shear 45°, order 4", "d", "shear-xy-o4", (24, 48, 96)),
              ("VV-2 acoustic, order 4", "^", "acoustic-x-o4", (32, 64, 128)))
    ohmic = (("VV-5 Ohmic x, order 4", "o", "ohmic-x-o4", (32, 64, 128)),
             ("VV-5 Ohmic x, order 2", "s", "ohmic-x-o2", (32, 64, 128)),
             ("VV-5 Ohmic 45°, order 4", "d", "ohmic-xy-o4", (24, 48, 96)),
             ("VV-5 Alfvén, $\\mu$ and $\\eta$, order 4", "^", "alfven-x-o4", (32, 64, 128)),
             ("VV-5 acoustic on MHD, B = 0, order 4", "v", "acoustic-mhd-x-o4", (32, 64, 128)))
    fig, axs = plt.subplots(1, 3, figsize=(17, 4.8), constrained_layout=True)
    for ax, legs, title in ((axs[0], navier, "VV-1, VV-2: Navier-Stokes waves"),
                            (axs[1], ohmic, "VV-5: Ohmic and visco-resistive waves")):
        for i, (lab, mk, name, ns) in enumerate(legs):
            for tag, solid in ((TAG, True), (fnl, False)):
                res = [waves.run_error(vdir / f"{tag}-{name}-n{n}") for n in ns]
                ax.loglog([r[0] for r in res], [r[1] for r in res], mk + ("-" if solid else ":"), color=f"C{i}",
                          mfc=f"C{i}" if solid else "none", ms=5 if solid else 8,
                          label=f"{lab}, {'CPU' if solid else 'FNL'}")
            if name == legs[0][2]:
                e0, n0 = res[0][1], res[0][0]
        n = np.array([24.0, 128.0])
        ax.loglog(n, e0 * 3 * (n0 / n) ** 4, "k:", lw=0.8, label="order 4")
        ax.loglog(n, e0 * 3 * (n0 / n) ** 2, "k--", lw=0.8, label="order 2")
        ax.set_xlabel("cells along the wave")
        ax.set_ylabel("RMS error")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=6.5, ncol=2)
        ax.set_title(title)
    for i, (lab, mk, name, ns) in enumerate(ohmic[:3]):
        for tag, solid in ((TAG, True), (fnl, False)):
            res = [waves.run_error(vdir / f"{tag}-{name}-n{n}") for n in ns]
            axs[2].loglog([r[0] for r in res], [abs(r[2] / r[3] - 1.0) for r in res], mk + ("-" if solid else ":"),
                          color=f"C{i}", mfc=f"C{i}" if solid else "none", ms=5 if solid else 8,
                          label=f"{lab}, {'CPU' if solid else 'FNL'}")
    axs[2].set_xlabel("cells along the wave")
    axs[2].set_ylabel(r"$|A_\mathrm{measured} / A_\mathrm{exact} - 1|$")
    axs[2].grid(alpha=0.3, which="both")
    axs[2].legend(fontsize=6.5)
    axs[2].set_title(r"VV-5: Ohmic decay against the exact rate $e^{-\eta k^2 t}$")
    fig.savefig(out / "viscous-ladders.png", dpi=DPI)
    plt.close(fig)


def proto2d() -> object:
    """Import amr-proto/proto2d.py, the NumPy prototype of #68 Phase B."""
    sys.path.insert(0, str(HERE / "amr-proto"))
    import proto2d as module  # noqa: PLC0415

    return module


def fig_seam_proto_b1(out: Path, runs: Path) -> None:  # noqa: ARG001
    """B1 (#68, issue #85 R1): the 2-D prototype, linear advection across a 2:1 box, N = 32 / 64 / 128. L1 and Linf
    against N per arm (restriction, prolongation, reflux), and where the finest Linf error lives (corner, edge,
    interior of the box seam)."""
    pr = proto2d()
    cells = (32, 64, 128)
    arms = [("uniform", None), ("mean-cubic-on", pr.ARMS["mean-cubic-on"]),
            ("mean-cubic-off", pr.ARMS["mean-cubic-off"]), ("lag6-cubic-off", pr.ARMS["lag6-cubic-off"]),
            ("lag6-quintic-on", pr.ARMS["lag6-quintic-on"]), ("lag6-quintic-off", pr.ARMS["lag6-quintic-off"])]
    res = {name: [pr.run(n, arm, (1.0, 1.0)) for n in cells] for name, arm in arms}
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6), constrained_layout=True)
    for ax, norm, label in ((axs[0], "l1", "$L_1$"), (axs[1], "linf", r"$L_\infty$")):
        for i, (name, _) in enumerate(arms):
            e = [r[norm] for r in res[name]]
            ax.loglog(cells, e, "o-" if name != "uniform" else "k*-", color=None if name == "uniform" else f"C{i}",
                      mfc="none", label=f"{name} ({math.log2(e[-2] / e[-1]):.2f})")
        n = np.array(cells, dtype=float)
        top = res["mean-cubic-on"][0][norm]
        ax.loglog(n, top * (32 / n) ** 2, "k--", lw=0.8, label="order 2")
        ax.loglog(n, top * 0.1 * (32 / n) ** 5, "k:", lw=0.8, label="order 5")
        ax.set_xlabel("coarse cells per side N")
        ax.set_ylabel(label)
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=7, title="arm (finest-pair order)", title_fontsize=7)
        ax.set_title(f"{label} error at t = 1")
    names = [name for name, _ in arms[1:]]
    x = np.arange(len(names))
    for j, (region, color) in enumerate((("corner", "C3"), ("edge", "C1"), ("interior", "C2"))):
        axs[2].bar(x + (j - 1) * 0.27, [res[name][-1][f"linf_{region}"] for name in names], 0.27, color=color,
                   label=region)
    axs[2].set_yscale("log")
    axs[2].set_xticks(x, names, rotation=25, fontsize=7)
    axs[2].set_ylabel(r"$L_\infty$ at N = 128")
    axs[2].legend(fontsize=7)
    axs[2].grid(alpha=0.3, axis="y")
    axs[2].set_title("where the error lives (within 3 coarse cells of the seam)")
    fig.suptitle(r"B1: $u_t + u_x + u_y = 0$, the box $[0.25, 0.75]^2$ refined 2:1, 5th-order linear upwind, RK4")
    fig.savefig(out / "seam-proto-b1.png", dpi=DPI)
    plt.close(fig)


def fig_seam_proto_b2(out: Path, runs: Path) -> None:  # noqa: ARG001
    """B2 (#68, issue #85 R1): WENO5-JS on the 2-D prototype, the reflux policies always, troubled, never. The smooth
    order (N = 32 / 64 / 128), and on the Burgers pulses at N = 64 the mean shock position error and the mass defect."""
    pr = proto2d()
    cells = (32, 64, 128)
    arms = [("uniform", None), *pr.B2_SMOOTH.items()]
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6), constrained_layout=True)
    for i, (name, arm) in enumerate(arms):
        e = [pr.run(n, arm, (1.0, 1.0), scheme="weno")["l1"] for n in cells]
        axs[0].loglog(cells, e, "o-" if arm else "k*-", color=f"C{i}" if arm else None, mfc="none",
                      label=f"{name} ({math.log2(e[-2] / e[-1]):.2f})")
    n = np.array(cells, dtype=float)
    axs[0].loglog(n, 2e-3 * (32 / n) ** 5, "k:", lw=0.8, label="order 5")
    axs[0].set_xlabel("coarse cells per side N")
    axs[0].set_ylabel("$L_1$")
    axs[0].grid(alpha=0.3, which="both")
    axs[0].legend(fontsize=7, title="arm (finest-pair order)", title_fontsize=7)
    axs[0].set_title("smooth advection: the order of each policy")
    cases = list(pr.PULSES)
    pols = [("uniform", None), *pr.B2_SMOOTH.items()]
    shock = {(c, name): pr.run_shock(64, arm, c) for c in cases for name, arm in pols}
    x = np.arange(len(cases))
    w = 0.8 / len(pols)
    for j, (name, _) in enumerate(pols):
        axs[1].bar(x + (j - 2) * w, [shock[(c, name)]["shock_mean"] for c in cases], w, label=name,
                   color="k" if name == "uniform" else f"C{j}")
        axs[2].bar(x + (j - 2) * w, [max(abs(shock[(c, name)]["mass"]), 1e-17) for c in cases], w, label=name,
                   color="k" if name == "uniform" else f"C{j}")
    for ax in axs[1:]:
        ax.set_xticks(x, ["c2f (x = 0.25)", "f2c (x = 0.75)", "weak (1e-3)"])
        ax.grid(alpha=0.3, axis="y")
        ax.legend(fontsize=7)
    axs[1].axhline(0.0, color="k", lw=0.6)
    axs[1].set_ylabel("mean shock position error (local cells)")
    axs[1].set_title("Burgers shocks crossing the box face, N = 64")
    axs[2].set_yscale("log")
    axs[2].axhline(1e-3, color="k", ls="--", lw=0.8)
    axs[2].set_ylabel("|mass defect| / pulse mass (floor 1e-17)")
    axs[2].set_title("mass defect (dashed: the 1e-3 criterion)")
    fig.suptitle("B2: the reflux policies on WENO5-JS (Lax-Friedrichs splitting), lag6 restriction, quintic fill")
    fig.savefig(out / "seam-proto-b2.png", dpi=DPI)
    plt.close(fig)


def fig_seam_proto_b3(out: Path, runs: Path) -> None:  # noqa: ARG001
    """B3 (#68, issue #85 R1): the footprint of the 6-point restriction against the fine block size, reflux off: Linf
    against N for shift-inward (lag6) at 6 and 8 fine cells per block and for the whole box, and the centred two-pass
    lag6c, with the cubic and the quintic prolongation."""
    pr = proto2d()
    cells = (24, 48, 96)
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), constrained_layout=True, sharey=True)
    for ax, prol in zip(axs, ("cubic", "quintic"), strict=True):
        for i, (kind, block) in enumerate((("lag6", 6), ("lag6", 8), ("lag6", 0), ("lag6c", 0))):
            label = "lag6c (centred, fine ghosts)" if kind == "lag6c" else \
                f"lag6, {block} fine cells per block" if block else "lag6, one block (the whole box)"
            e = [pr.run(n, (kind, prol, False), (1.0, 1.0), block=block)["linf"] for n in cells]
            ax.loglog(cells, e, "o-", color=f"C{i}", mfc="none", label=f"{label} ({math.log2(e[-2] / e[-1]):.2f})")
        n = np.array(cells, dtype=float)
        ax.loglog(n, e[0] * (24 / n) ** (4 if prol == "cubic" else 5), "k:", lw=0.8,
                  label=f"order {4 if prol == 'cubic' else 5}")
        ax.set_xlabel("coarse cells per side N")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=7, title="restriction (finest-pair order)", title_fontsize=7)
        ax.set_title(f"{prol} prolongation")
    axs[0].set_ylabel(r"$L_\infty$ at t = 1")
    fig.suptitle("B3: the 6-point restriction footprint against the fine block size (reflux off; 4 fine cells per "
                 "block is infeasible for shift-inward)")
    fig.savefig(out / "seam-proto-b3.png", dpi=DPI)
    plt.close(fig)


# E0 (#68): the plateau density defect behind the shock after it crossed a static 2:1 face, FNL, N = 200, the table of
# docs/applications/flume/verification/seams-studies/capturing-error.md (the runs keep no checkpoint)
E0_DEFECT = {"compatible + mean": (2.32e-2, 1.82e-2, 1.97e-2, 1.83e-2),
             "compatible + lagrange6": (2.32e-2, 1.85e-2, 1.98e-2, 1.84e-2),
             "tricubic + mean": (2.46e-2, 3.10e-2, 1.41e-2, 1.68e-2),
             "tricubic + lagrange6": (2.46e-2, 3.17e-2, 1.41e-2, 1.68e-2)}


def fig_capturing_error(out: Path, runs: Path) -> None:  # noqa: ARG001
    """E0 (#68, issue #85 R1): the plateau density defect against fill x restriction x reflux, Sod and RJ2a."""
    fig, ax = plt.subplots(figsize=(9, 4.4), constrained_layout=True)
    cols = ("Sod, reflux on", "Sod, reflux off", "RJ2a, reflux on", "RJ2a, reflux off")
    x = np.arange(len(cols))
    w = 0.8 / len(E0_DEFECT)
    for j, (arm, vals) in enumerate(E0_DEFECT.items()):
        ax.bar(x + (j - 1.5) * w, vals, w, label=arm, color=f"C{j}")
    ax.set_xticks(x, cols)
    ax.set_ylabel("plateau density defect")
    ax.grid(alpha=0.3, axis="y")
    ax.legend(fontsize=8, title="coarse-to-fine fill + restriction", title_fontsize=8)
    ax.set_title("E0: the defect behind a shock that crossed a 2:1 face (FNL); no operator removes it")
    fig.savefig(out / "capturing-error.png", dpi=DPI)
    plt.close(fig)

def fig_multirealm(out: Path, runs: Path) -> None:
    """Multi-realm legs 1 and 4 (issue #85, R2a): Sod split at the diaphragm into two realms glued by a mirror seam,
    and the refined Sod split at its 2:1 face into a coarse and a fine realm (coupling = refined), each union over its
    single-realm twin; the maximum difference of every cell is in the legend (the check asserts bitwise)."""
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.4), constrained_layout=True)
    legs = (("sod-2realm", "sod-x", "mirror seam, 1:1, x = 0.5", "realm 1", "realm 2"),
            ("sod-amr-refined", "sod-amr", "refined seam, 2:1, x = 0.75", "realm 1 (coarse)", "realm 2 (fine)"))
    for ax, (multi, single, title, lab1, lab2) in zip(axs, legs, strict=True):
        w, ws = runs / multi, runs / single
        ngc = int(read_ini(next(ws.glob("*.ini")))["grid"]["ngc"])
        _, xs, q = profile(ws, ngc, EULER)
        ax.plot(xs, q[0], "k-", lw=1.0, label=f"single realm ({single})")
        worst = 0.0
        ref = dict(zip(np.round(xs, 12), q[0], strict=True))
        for prefix, lab, mk in ((f"{multi}-r1", lab1, "o"), (f"{multi}-r2", lab2, "s")):
            _, xr, qr = profile(w, ngc, EULER, prefix)
            ax.plot(xr, qr[0], mk, ms=3, mfc="none", label=lab)
            worst = max(worst, max(abs(ref[x] - r) for x, r in zip(np.round(xr, 12), qr[0], strict=True)))
        seam = 0.5 if multi == "sod-2realm" else 0.75
        ax.axvline(seam, color="C3", ls="--", lw=0.8, label="seam")
        ax.set_xlabel("x")
        ax.set_ylabel(r"$\rho$")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, title=f"max |union - single| = {worst:.1e}", title_fontsize=8)
        ax.set_title(f"Sod at t = 0.2, {title}")
    fig.suptitle("Multi-realm runs: the union of the realms against the single-realm run (CPU, 2 ranks)")
    fig.savefig(out / "multirealm.png", dpi=DPI)
    plt.close(fig)


def fig_multirealm_amr(out: Path, runs: Path) -> None:
    """Multi-realm runtime AMR (issue #110 P3, multirealm/check.sh leg 12): the vortex moving along a coupling = auto
    seam in a closed box, both realms regridding by a Loehner marker. Top, the density of both realms with their blocks
    at three checkpoints: the refined patch moves along the seam, whose two sides hold several levels. Bottom, the mass
    of each realm and the drift of their sum (the box is closed), and the blocks of every level in each realm."""
    work = runs / "mr-vortex"
    if not work.is_dir():
        raise FileNotFoundError(f"no run in {work} (make_doc_runs.sh <runs> multirealm-amr)")
    ngc = int(read_ini(work / "vortex-r1.ini")["grid"]["ngc"])
    steps = sorted({int(p.name.split("-")[-2]) for p in work.glob("vortex-r1-[0-9]*-proc*.h5")})
    shown = (steps[0], steps[len(steps) // 2], steps[-1])
    fig = plt.figure(figsize=(16, 9.6), constrained_layout=True)
    grid = fig.add_gridspec(2, 6)
    lo = hi = None
    snaps = []
    for it in shown:
        bl = [b for prefix in ("vortex-r1-", "vortex-r2-") for b in first_plane(blocks(work, ngc, EULER, prefix, it))]
        snaps.append((it, bl))
        vals = [b["f"]["r"][:, :, 0] for b in bl]
        lo = min(float(v.min()) for v in vals) if lo is None else min(lo, min(float(v.min()) for v in vals))
        hi = max(float(v.max()) for v in vals) if hi is None else max(hi, max(float(v.max()) for v in vals))
    for n, (it, bl) in enumerate(snaps):
        ax = fig.add_subplot(grid[0, 2 * n : 2 * n + 2])
        im = None
        for b in bl:
            v = b["f"]["r"][:, :, 0]
            xe = b["lo"][0] + np.arange(v.shape[0] + 1) * b["d"][0]
            ye = b["lo"][1] + np.arange(v.shape[1] + 1) * b["d"][1]
            im = ax.pcolormesh(xe, ye, v.T, cmap="viridis", vmin=lo, vmax=hi, shading="flat")
            ax.add_patch(Rectangle((xe[0], ye[0]), xe[-1] - xe[0], ye[-1] - ye[0], fill=False, lw=0.3, ec="w"))
        ax.axvline(0.5, color="C3", ls="--", lw=1.0)
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title(f"step {it}: {len(bl)} blocks in the z = 0 layer")
        if n == 2:
            fig.colorbar(im, ax=ax, label=r"$\rho$", shrink=0.85)
    hist = [np.loadtxt(work / f"vortex-r{r}-conservation_history.dat", skiprows=1, ndmin=2) for r in (1, 2)]
    nrow = min(len(h) for h in hist)
    it_h, m1, m2 = hist[0][:nrow, 0], hist[0][:nrow, 2], hist[1][:nrow, 2]
    total = m1 + m2
    ax = fig.add_subplot(grid[1, 0:3])
    ax.plot(it_h, m1 / total[0], label="realm 1 (x < 0.5)")
    ax.plot(it_h, m2 / total[0], label="realm 2 (x > 0.5)")
    ax.set_xlabel("step")
    ax.set_ylabel("mass / initial mass of the forest")
    ax.grid(alpha=0.3)
    drift = np.abs(total - total[0]) / total[0]
    ax2 = ax.twinx()
    ax2.semilogy(it_h[1:], np.maximum(drift[1:], 1e-18), "k:", lw=0.8, label="|drift of the sum|")
    ax2.set_ylabel("relative drift of the sum")
    ax2.set_ylim(1e-18, 1e-10)
    lines = ax.get_legend_handles_labels()
    lines2 = ax2.get_legend_handles_labels()
    ax.legend(lines[0] + lines2[0], lines[1] + lines2[1], fontsize=8, loc="center left")
    ax.set_title(f"mass exchanged across the seam, the sum conserved (largest drift {drift.max():.1e})")
    ax = fig.add_subplot(grid[1, 3:6])
    base_d = None
    counts: dict[tuple[int, int], list[int]] = {}
    for it in steps:
        for r in (1, 2):
            bl = blocks(work, ngc, ("r",), f"vortex-r{r}-", it)
            if base_d is None:
                ini = read_ini(work / "vortex-r1.ini")
                base_d = (float(ini["grid"]["emax_x"]) - float(ini["grid"]["emin_x"])) / int(ini["grid"]["ni"])
                base_level = int(ini["amr"]["iu_ref_levels"])
                base_d /= 2**base_level
            for b in bl:
                level = base_level + round(math.log2(base_d / b["d"][0]))
                counts.setdefault((r, level), [0] * len(steps))[steps.index(it)] += 1
    for (r, level), c in sorted(counts.items()):
        ax.plot(steps, c, ("-o" if r == 1 else "--s"), ms=3, mfc="none", label=f"realm {r}, level {level}")
    ax.set_xlabel("step")
    ax.set_ylabel("blocks")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, ncol=2)
    ax.set_title("blocks per level (a checkpoint every 20 steps)")
    fig.suptitle("Runtime AMR on a forest: a vortex moving along a coupling = auto seam (x = 0.5), both realms "
                 "regridding every 5 steps (CPU, 2 ranks)")
    fig.savefig(out / "multirealm-amr.png", dpi=DPI)
    plt.close(fig)


def fig_rotated_shock_tube(out: Path, runs: Path) -> None:
    """MV-8 (issue #85, R2a): the rotated shock tube at N = 256. Left, the deviation of the normal field from its exact
    uniform value 5/sqrt(4 pi); right, every cell's density and tangential field against s = n.x, over the 1-D
    reference run (the same problem along x, 4 times finer along the normal)."""
    sys.path.insert(0, str(HERE / "mhd" / "rotated-shock-tube"))
    import rotated_shock_tube_oracle as rst  # noqa: PLC0415

    b0 = 5.0 / math.sqrt(4.0 * math.pi)
    fig, axs = plt.subplots(2, 3, figsize=(16, 8.4), constrained_layout=True)
    for row, angle in enumerate((63, 45)):
        w, wr = runs / f"rst-{angle}-256", runs / f"rst-{angle}-ref"
        nx, ny, _, gamma = rst.setup(w)
        nn = math.hypot(nx, ny)
        nx, ny = nx / nn, ny / nn  # setup returns the normal unnormalised, (1, 2) or (1, 1)
        ngc = int(read_ini(next(w.glob("*.ini")))["grid"]["ngc"])
        bl = first_plane(blocks(w, ngc, MHD))
        im = field_map(axs[row, 0], bl, lambda b, nx=nx, ny=ny: (nx * b["f"]["bx"][:, :, 0] +
                                                                  ny * b["f"]["by"][:, :, 0]) / b0 - 1.0,
                       cmap="RdBu_r")
        fig.colorbar(im, ax=axs[row, 0], label=r"$B_\parallel / B_0 - 1$", shrink=0.85)
        axs[row, 0].set_title(f"normal at {math.degrees(math.atan2(ny, nx)):.1f}°: $B_\\parallel$ deviation")
        s2, p2 = rst.primitives(w, ngc)
        sr, pr = rst.primitives(wr, ngc)
        order = np.argsort(sr)
        for col, k, lab in ((1, 0, r"$\rho$"), (2, 5, r"$B_\perp$")):
            axs[row, col].plot(s2, p2[:, k], ".", ms=1, alpha=0.3, color="C0", label="2-D cells, N = 256")
            axs[row, col].plot(sr[order], pr[order, k], "k-", lw=0.9, label="1-D reference")
            axs[row, col].set_xlabel(r"$s = \mathbf{n}\cdot\mathbf{x}$")
            axs[row, col].set_title(lab)
            axs[row, col].grid(alpha=0.3)
            axs[row, col].legend(fontsize=8, markerscale=6)
    fig.suptitle(r"Rotated shock tube (Ryu-Jones 1a), $256^2$, GLM: every 2-D cell against the 1-D reference")
    fig.savefig(out / "rotated-shock-tube.png", dpi=DPI)
    plt.close(fig)


def fig_weno_riemann(out: Path, runs: Path) -> None:
    """RV-5 (issue #85, R2a): Ryu-Jones 2a at 256 cells on the splitting scheme and on weno-riemann HLLD with
    characteristic and with primitive interpolation, over the exact solution."""
    sys.path.insert(0, str(HERE / "mhd" / "rj2a"))
    import rj2a_oracle  # noqa: PLC0415

    def rj2a_exact(xs: np.ndarray) -> dict[str, np.ndarray]:
        q = rj2a_oracle.exact(xs)
        kin = 0.5 * (q[1] ** 2 + q[2] ** 2 + q[3] ** 2) / q[0]
        mag = 0.5 * (q[5] ** 2 + q[6] ** 2 + q[7] ** 2)
        return {"r": q[0], "u": q[1] / q[0], "p": (rj2a_oracle.GAMMA - 1.0) * (q[4] - kin - mag), "bt1": q[6],
                "bt2": q[7]}

    mhd_profile_figure(out, "weno-riemann", runs / "rj2a", "Ryu-Jones 2a, 256 cells: the splitting scheme and HLLD",
                       rj2a_exact, label="weno (split)",
                       extra=(("HLLD, characteristic", runs / "rj2a-hlld", "s"),
                              ("HLLD, primitive", runs / "rj2a-hlld-prim", "^")))


def fig_quadtree(out: Path, runs: Path) -> None:
    """MV-15 (issue #85, R2a): Orszag-Tang 32^2 with [0.25, 0.75]^2 refined 2:1, t = 0.2: the density on the quadtree
    (nk = 1) with its blocks, and the per-cell difference against the octree with a null z axis (first z layer),
    density map and the maximum per variable."""
    def cells(work: Path) -> dict[tuple[float, float], dict[str, float]]:
        ngc = int(read_ini(next(work.glob("*.ini")))["grid"]["ngc"])
        out_: dict[tuple[float, float], dict[str, float]] = {}
        for b in first_plane(blocks(work, ngc, (*MHD, "psi"))):
            nx, ny = b["f"]["r"].shape[:2]
            for i in range(nx):
                for j in range(ny):
                    key = (round(b["lo"][0] + (i + 0.5) * b["d"][0], 10), round(b["lo"][1] + (j + 0.5) * b["d"][1], 10))
                    out_[key] = {v: float(a[i, j, 0]) for v, a in b["f"].items()}
        return out_

    wq, wo = runs / "ot-quad-nk1", runs / "ot-octree"
    cq, co = cells(wq), cells(wo)
    ngc = int(read_ini(next(wq.glob("*.ini")))["grid"]["ngc"])
    fig, axs = plt.subplots(1, 3, figsize=(16.5, 4.8), constrained_layout=True)
    bl = first_plane(blocks(wq, ngc, (*MHD, "psi")))
    gamma = gamma_of(read_ini(next(wq.glob("*.ini"))))
    im = field_map(axs[0], bl, lambda b: plane(b, gamma, "r"), cmap="magma", outline=True)
    fig.colorbar(im, ax=axs[0], label=r"$\rho$", shrink=0.85)
    axs[0].set_title("quadtree (nk = 1): density and blocks")
    keys = sorted(cq)
    xs, ys = np.array([k[0] for k in keys]), np.array([k[1] for k in keys])
    d = np.array([abs(cq[k]["r"] - co[k]["r"]) for k in keys])
    sc = axs[1].scatter(xs, ys, c=np.log10(np.maximum(d, 1e-17)), s=4, marker="s", cmap="viridis")
    fig.colorbar(sc, ax=axs[1], label=r"$\log_{10}|\rho_\mathrm{quad} - \rho_\mathrm{oct}|$ (floor -17)", shrink=0.85)
    axs[1].set_aspect("equal")
    axs[1].set_title("quadtree against octree, density")
    names = ("r", "ru", "rv", "rw", "rE", "bx", "by", "bz", "psi")
    worst = [max(abs(cq[k][v] - co[k][v]) / max(max(abs(co[c][v]) for c in keys), 1e-300) for k in keys)
             for v in names]
    axs[2].bar(range(len(names)), np.maximum(worst, 1e-17), color="C0")
    axs[2].set_yscale("log")
    axs[2].set_xticks(range(len(names)), names)
    axs[2].set_ylabel("max |quadtree - octree| / max |octree|")
    axs[2].grid(alpha=0.3, axis="y")
    axs[2].set_title("per variable: round-off, not structure")
    fig.suptitle(r"Quadtree AMR (MV-15): Orszag-Tang, $32^2$ + $[0.25, 0.75]^2$ refined 2:1, t = 0.2, CPU")
    fig.savefig(out / "quadtree.png", dpi=DPI)
    plt.close(fig)


def fig_regrid_runtime(out: Path, runs: Path) -> None:
    """RG rg3 (issue #85, R2a): the isentropic vortex crossing a periodic quadtree, a regrid every 5 steps. The density
    and the blocks at three steps, and the relative drift of the volume integrals per step, conservative against
    linear prolongation (the regrid steps marked)."""
    wc, wl = runs / "regrid-vortex-conservative", runs / "regrid-vortex-linear"
    ini = read_ini(wc / "input.ini")
    ngc = int(ini["grid"]["ngc"])
    its = sorted({int(p.name.split("-")[-2]) for p in wc.glob("*-proc*.h5")})
    picks = (its[0], its[len(its) // 2], its[-1])
    fig, axs = plt.subplots(1, 4, figsize=(20, 4.6), constrained_layout=True)
    for ax, it in zip(axs[:3], picks, strict=True):
        bl = first_plane(blocks(wc, ngc, EULER, it=it))
        im = field_map(ax, bl, lambda b: b["f"]["r"][:, :, 0], cmap="viridis", outline=True)
        ax.set_title(f"step {it}: {len(bl)} blocks")
    fig.colorbar(im, ax=axs[2], label=r"$\rho$", shrink=0.85)
    freq = int(ini["amr"]["frequency"])
    for w, lab, ls in ((wc, "conservative", "-"), (wl, "linear", "--")):
        lines = next(w.glob("*-conservation_history.dat")).read_text().splitlines()
        names = [v.strip('"').removeprefix("int_") for v in lines[0].split("=", 1)[1].split()][2:]
        rows = np.array([[float(v) for v in line.split()] for line in lines[1:] if line.split()])
        for i, v in enumerate(names):
            if v in ("r", "rE"):
                drift = np.abs(rows[:, 2 + i] - rows[0, 2 + i]) / abs(rows[0, 2 + i])
                axs[3].semilogy(rows[:, 0], np.maximum(drift, 1e-17), ls, label=f"{lab}, {v}")
    for k in range(freq, int(rows[-1, 0]) + 1, freq):
        axs[3].axvline(k, color="0.85", lw=0.5, zorder=0)
    axs[3].set_xlabel("step (grey: regrid steps)")
    axs[3].set_ylabel("relative drift (floor 1e-17)")
    axs[3].grid(alpha=0.3)
    axs[3].legend(fontsize=8)
    axs[3].set_title("volume integrals through the regrids")
    fig.suptitle("Runtime regridding (rg3): the vortex on a periodic quadtree, levels 1-3, a regrid every 5 steps")
    fig.savefig(out / "regrid-runtime.png", dpi=DPI)
    plt.close(fig)


def fig_seam_conservation(out: Path, runs: Path) -> None:  # noqa: ARG001
    """VV-7 (issue #85, R2a): the drift of the volume integrals per step with the dissipative fluxes across 2:1 seams
    (reflux on, off, and the ideal twin without dissipation) and across forest seams (mirror 1:1, refined 2:1), from
    the kept histories of viscous/check.sh --leg vv7 (CPU)."""
    vdir = HERE / "viscous"

    def history(path: Path) -> tuple[list[str], np.ndarray]:
        lines = path.read_text().splitlines()
        names = [v.strip('"').removeprefix("int_") for v in lines[0].split("=", 1)[1].split()][2:]
        return names, np.array([[float(v) for v in line.split()] for line in lines[1:] if line.split()])

    def drift(work: Path, var: str) -> tuple[np.ndarray, np.ndarray]:
        """The drift of one integral per step; a forest sums the histories of its realms (one file per realm)."""
        hs = [history(f) for f in sorted(work.glob("*-conservation_history.dat"))]
        names, rows = hs[0][0], sum(h[1] for h in hs)
        i = names.index(var)
        rows[:, 0] /= len(hs)
        scale = np.abs(rows[:, 2 + i]).max() or 1.0
        return rows[:, 0], np.maximum(np.abs(rows[:, 2 + i] - rows[0, 2 + i]) / scale, 1e-17)

    fig, axs = plt.subplots(1, 3, figsize=(17, 4.6), constrained_layout=True)
    for ax, model, var in ((axs[0], "euler", "rE"), (axs[1], "mhd", "rE")):
        for suffix, lab, ls in (("", "reflux on", "-"), ("-off", "reflux off", "--"), ("-ideal", "ideal twin", ":")):
            for v, c in (("r", "C0"), (var, "C3")):
                it, d = drift(vdir / f"{TAG}-conserve-{model}-quadtree{suffix}", v)
                ax.semilogy(it, d, ls, color=c, label=f"{lab}, {v}")
        ax.set_title(f"{'Euler, acoustic' if model == 'euler' else 'MHD-GLM, Alfvén'} wave across a 2:1 box")
    for kind, ls in (("mirror", "-"), ("refined", "--")):
        hf = [history(f) for f in sorted((vdir / f"{TAG}-forest-euler-{kind}-forest").glob("*-conservation_history.dat"))]
        names, rows = hf[0][0], sum(h[1] for h in hf)
        single = history(next((vdir / f"{TAG}-forest-euler-{kind}-single").glob("*-conservation_history.dat")))[1]
        n = min(len(rows), len(single))
        for v, c in (("r", "C0"), ("rE", "C3")):
            i = 2 + names.index(v)
            d = np.abs(rows[:n, i] - single[:n, i]) / np.abs(single[:n, i]).max()
            axs[2].semilogy(single[:n, 0], np.maximum(d, 1e-17), ls, color=c, label=f"{kind} forest, {v}")
    axs[2].set_title("Euler across forest seams: union against the single realm")
    axs[2].set_ylabel("|I_forest - I_single| / max |I_single| (floor 1e-17)")
    for ax in axs[:2]:
        ax.set_ylabel("|I(t) - I(0)| / max |I| (floor 1e-17)")
    for ax in axs:
        ax.set_xlabel("step")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.suptitle("VV-7: conservation with the dissipative fluxes across seams (CPU, 2 ranks)")
    fig.savefig(out / "seam-conservation.png", dpi=DPI)
    plt.close(fig)

def oracle_module(sub: str, name: str) -> object:
    """Import a verification oracle module from its case directory."""
    sys.path.insert(0, str(HERE / sub))
    return __import__(name)


AO = HERE / "amr-order"
AO_TAG = "work-adam_flume_cpu-np2"
AO_BOX = [0.5, 0.5, 1.0, 1.0]


def ao_ladder(leg: str, uniform: bool = False) -> tuple[list[int], list[dict]]:
    """Return the base cells and the region errors (amr_order_oracle.region_errors) of an AO Euler ladder."""
    ao = oracle_module("amr-order", "amr_order_oracle")
    ns, errs = [], []
    for n in (64, 128, 256):
        work = AO / f"{AO_TAG}-{leg}{'-uniform' if uniform else ''}-n{n}"
        cells, e = ao.region_errors("euler", work, None if uniform else AO_BOX)
        ns.append(cells)
        errs.append(e)
    return ns, errs


def ao_axes(ax_l1, ax_linf, legs: tuple[tuple[str, str, str], ...]) -> None:  # noqa: ANN001
    """Draw the L1 (all cells) and Linf (seam band) ladders of AO legs, with the uniform control."""
    ns, eu = ao_ladder("euler", uniform=True)
    ax_l1.loglog(ns, [e["all"][0] for e in eu], "k*-", label="uniform (coarse)")
    ax_linf.loglog(ns, [e["all"][1] for e in eu], "k*-", label="uniform (coarse)")
    for leg, lab, fmt in legs:
        ns, er = ao_ladder(leg)
        for ax, region, k in ((ax_l1, "all", 0), (ax_linf, "band", 1)):
            v = [e[region][k] for e in er]
            ax.loglog(ns, v, fmt, mfc="none", label=f"{lab} ({math.log2(v[-2] / v[-1]):.2f})")
    n = np.array([64.0, 256.0])
    for ax, top in ((ax_l1, eu[0]["all"][0]), (ax_linf, eu[0]["all"][1])):
        ax.loglog(n, top * 3 * (64 / n) ** 2, "k--", lw=0.8, label="order 2")
        ax.loglog(n, top * (64 / n) ** 5, "k:", lw=0.8, label="order 5")
        ax.set_xlabel("base cells per side N")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=7, title="(128 → 256 order)", title_fontsize=7)
    ax_l1.set_ylabel(r"$L_1(\rho)$, all cells")
    ax_linf.set_ylabel(r"$L_\infty(\rho)$, seam band")


def fig_order_across_seams(out: Path, runs: Path) -> None:  # noqa: ARG001
    """AO (#68, issue #85 R2b): the Euler vortex across the static 2:1 quadrant [0.5, 1]^2, CPU, from the kept work
    directories of amr-order/check.sh. L1 and Linf ladders of today's operators (mean + tricubic, reflux on), the
    6-point restriction without reflux and with the quintic fill, against the uniform coarse control; and the density
    error maps at N = 128 of today's operators and of lagrange6 + quintic."""
    ao = oracle_module("amr-order", "amr_order_oracle")
    fig, axs = plt.subplots(1, 4, figsize=(21, 4.8), constrained_layout=True)
    ao_axes(axs[0], axs[1], (("euler", "mean + tricubic, reflux", "o-"), ("euler-l6", "lagrange6, no reflux", "s-"),
                             ("euler-q6", "lagrange6 + quintic, no reflux", "d-")))
    axs[0].set_title("all cells")
    axs[1].set_title("the seam band")
    maps = [(leg, lab) for leg, lab in (("euler", "mean + tricubic, reflux"), ("euler-q6", "lagrange6 + quintic"))]
    errs = []
    for leg, _ in maps:
        work = AO / f"{AO_TAG}-{leg}-n128"
        xy, h, q = ao.last_cells(work, ("r",))
        errs.append((xy, h, np.abs(q[:, 0] - ao.exact_density(xy[:, 0], xy[:, 1], ao.read_ini(work)))))
    lo = np.log10(max(min(float(e[2].max()) for e in errs) * 1e-4, 1e-14))
    hi = np.log10(max(float(e[2].max()) for e in errs))
    for ax, (leg, lab), (xy, h, e) in zip(axs[2:], maps, errs, strict=True):
        sc = ax.scatter(xy[:, 0], xy[:, 1], c=np.log10(np.maximum(e, 10**lo)), s=(h[:, 0] / h.max()) * 6, marker="s",
                        cmap="viridis", vmin=lo, vmax=hi)
        ax.add_patch(Rectangle((0.5, 0.5), 0.5, 0.5, fill=False, ec="w", lw=0.8))
        ax.set_aspect("equal")
        ax.set_title(f"N = 128, {lab}: max {e.max():.1e}")
    fig.colorbar(sc, ax=axs[3], label=r"$\log_{10}|\rho - \rho_\mathrm{exact}|$", shrink=0.85)
    fig.suptitle("AO: the isentropic vortex across the static 2:1 quadrant (white), CPU, 2 ranks")
    fig.savefig(out / "order-across-seams.png", dpi=DPI)
    plt.close(fig)


def sod_columns(work: Path) -> tuple[np.ndarray, np.ndarray, object]:
    """Return the cell centres, the density and the exact Problem of an AS Sod run."""
    ash = oracle_module("amr-shock", "amr_shock_oracle")
    ini = ash.read_ini(work)
    prob = ash.Problem(ini)
    xs, _, q, _ = ash.load(work, ash.EULER, int(ini["grid"]["ngc"]))
    return xs, q[0], prob


def sod_zoom(ax, runs: Path, cases: tuple[tuple[str, str, str], ...], title: str, plateau: bool = True) -> None:  # noqa: ANN001
    """Draw the density behind the Sod shock (the plateau) of several AS runs, the exact value and the face x = 0.75."""
    for case, lab, mk in cases:
        xs, rho, prob = sod_columns(runs / case)
        ax.plot(xs, rho, mk, ms=3, mfc="none", label=lab)
    xe = np.linspace(prob.x_left - 0.05, prob.x_shock + 0.05, 2001)
    ax.plot(xe, prob.density(xe), "k-", lw=0.9, label="exact")
    ax.axvline(0.75, color="C3", ls="--", lw=0.8, label="2:1 face")
    if plateau:
        ax.set_xlim(prob.x_left - 0.03, prob.x_shock + 0.03)
        ax.set_ylim(prob.q2[0] - 0.03, prob.q2[0] + 0.03)
    ax.set_xlabel("x")
    ax.set_ylabel(r"$\rho$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
    ax.set_title(title)


def fig_shock_crossing(out: Path, runs: Path) -> None:
    """AS (#68, issue #85 R2b): the Sod shock crossing the static 2:1 face at x = 0.75, coarse to fine and fine to
    coarse (today's operators), N = 200, t = 0.2, CPU: the density against the exact solution, and the plateau behind
    the shock with the uniform controls at the coarse and the fine spacing."""
    fig, axs = plt.subplots(1, 3, figsize=(17, 4.6), constrained_layout=True)
    for case, lab, mk in (("as-c2f", "c2f (x > 0.75 refined)", "o"), ("as-f2c", "f2c (x < 0.75 refined)", "s")):
        xs, rho, prob = sod_columns(runs / case)
        axs[0].plot(xs, rho, mk, ms=2.5, mfc="none", label=lab)
    xe = np.linspace(0.0, 1.0, 2001)
    axs[0].plot(xe, prob.density(xe), "k-", lw=0.9, label="exact")
    axs[0].axvline(0.75, color="C3", ls="--", lw=0.8, label="2:1 face")
    axs[0].set_xlabel("x")
    axs[0].set_ylabel(r"$\rho$")
    axs[0].grid(alpha=0.3)
    axs[0].legend(fontsize=8)
    axs[0].set_title("Sod at t = 0.2, N = 200")
    sod_zoom(axs[1], runs, (("as-c2f", "c2f", "o"), ("as-uniform-200", "uniform, N = 200", "^"),
                            ("as-uniform-400", "uniform, N = 400", "v")), "the plateau, coarse to fine")
    sod_zoom(axs[2], runs, (("as-f2c", "f2c", "s"), ("as-uniform-200", "uniform, N = 200", "^"),
                            ("as-uniform-400", "uniform, N = 400", "v")), "the plateau, fine to coarse")
    fig.suptitle("AS: a shock crossing a static 2:1 face (mean restriction, tricubic fill, reflux), CPU")
    fig.savefig(out / "shock-crossing.png", dpi=DPI)
    plt.close(fig)


def fig_capturing_error_sod(out: Path, runs: Path) -> None:
    """E0 (#68, issue #85 R2b): the Sod plateau after the c2f crossing, the tricubic and the restriction-compatible
    fills at N = 200 and 400, and the plateau defect (amr_shock_oracle.measure) of every fill x restriction x reflux
    arm of the CPU re-runs."""
    ash = oracle_module("amr-shock", "amr_shock_oracle")
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    sod_zoom(axs[0], runs, (("e0-tricubic-mean-on", "tricubic, N = 200", "o"),
                            ("e0-restriction-compatible-mean-on", "compatible, N = 200", "s"),
                            ("e0-tricubic-400", "tricubic, N = 400", "^"),
                            ("e0-restriction-compatible-400", "compatible, N = 400", "v")),
             "the plateau behind the shock (reflux on, mean restriction)")
    arms = [(f, r) for f in ("restriction-compatible", "tricubic") for r in ("mean", "lagrange6")]
    x = np.arange(len(arms))
    for j, (refl, color) in enumerate((("on", "C0"), ("off", "C1"))):
        d = [ash.measure(runs / f"e0-{f}-{r}-{refl}", 0.75, 0.03)["plateau_r"] for f, r in arms]  # check.sh margin
        axs[1].bar(x + (j - 0.5) * 0.38, d, 0.38, color=color, label=f"reflux {refl}")
    axs[1].set_xticks(x, [f"{'compatible' if f.startswith('restriction') else f} + {r}" for f, r in arms], fontsize=8)
    axs[1].set_ylabel("plateau density defect / jump")
    axs[1].grid(alpha=0.3, axis="y")
    axs[1].legend(fontsize=8)
    axs[1].set_title("Sod, c2f, N = 200 (CPU re-runs)")
    fig.suptitle("E0: the defect behind a shock that crossed a 2:1 face does not converge away and no operator removes it")
    fig.savefig(out / "capturing-error-sod.png", dpi=DPI)
    plt.close(fig)


def fig_quintic_fill(out: Path, runs: Path) -> None:
    """D1 (#68, issue #85 R2b): the ghost probe on a degree-5 polynomial field (box3d, octree, and channel2d, quadtree;
    2 ranks), the largest error per ghost group of today's operators (mean + tricubic: exact to degree 1 and 3) and of
    lagrange6 + quintic (exact to degree 5); and the AO ladder of lagrange6 with the tricubic and the quintic fill."""
    gp = oracle_module("ghosts", "ghost_probe")
    fig, axs = plt.subplots(1, 3, figsize=(20, 6.0), constrained_layout=True, width_ratios=(2.2, 1.1, 1.0))
    for ax, case in zip(axs[:2], ("box3d", "channel2d"), strict=True):
        res = {arm: gp.probe(runs / f"gp5-{arm}-{case}") for arm in ("default", "q6")}
        keys = sorted(set(res["default"]) | set(res["q6"]), key=lambda k: (k[0], k[1]))
        keys = [k for k in keys if k[0] != "solid"]
        x = np.arange(len(keys))
        for j, (arm, lab, color) in enumerate((("default", "mean + tricubic", "C3"), ("q6", "lagrange6 + quintic", "C2"))):
            v = [max((r[0] for r in res[arm].get(k, [])), default=0.0) for k in keys]
            ax.bar(x + (j - 0.5) * 0.4, np.maximum(v, 1e-17), 0.4, color=color, label=lab)
        ax.set_yscale("log")
        ax.set_xticks(x, [f"{c}: {b}" for c, b in keys], rotation=90, fontsize=5.5)
        ax.set_ylabel("largest ghost error / field scale (floor 1e-17)")
        ax.grid(alpha=0.3, axis="y")
        ax.legend(fontsize=8)
        ax.set_title(f"ghost probe, degree-5 field, {case}")
    ns, eu = ao_ladder("euler", uniform=True)
    axs[2].loglog(ns, [e["all"][0] for e in eu], "k*-", label="uniform (coarse)")
    for leg, lab, fmt in (("euler-l6", "lagrange6 + tricubic", "s-"), ("euler-q6", "lagrange6 + quintic", "d-")):
        nn, er = ao_ladder(leg)
        v = [e["all"][0] for e in er]
        axs[2].loglog(nn, v, fmt, mfc="none", label=f"{lab} ({math.log2(v[-2] / v[-1]):.2f})")
    axs[2].set_xlabel("base cells per side N")
    axs[2].set_ylabel(r"$L_1(\rho)$, all cells")
    axs[2].grid(alpha=0.3, which="both")
    axs[2].legend(fontsize=8, title="reflux off (128 → 256 order)", title_fontsize=7)
    axs[2].set_title("AO vortex: the quintic fill removes the tricubic error")
    fig.suptitle("D1: the quintic coarse-to-fine fill, in situ (ghost probe) and on the AO vortex (CPU)")
    fig.savefig(out / "quintic-fill.png", dpi=DPI)
    plt.close(fig)


def fig_limited_fills(out: Path, runs: Path) -> None:
    """D2 (#68, issue #85 R2b): the Sod plateau after the crossing with the 6-point fills on lagrange6 (quintic, weno6,
    quintic-mp) against the tricubic fill, coarse to fine and fine to coarse, N = 200, CPU."""
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    for ax, side in zip(axs, ("c2f", "f2c"), strict=True):
        base = (("e0-tricubic-lagrange6-on", "tricubic", "o"),) if side == "c2f" else ()
        sod_zoom(ax, runs, (*base, (f"d-quintic-{side}", "quintic", "s"), (f"d-weno6-{side}", "weno6", "^"),
                            (f"d-quintic-mp-{side}", "quintic-mp", "v")),
                 f"{side}: the plateau behind the shock (lagrange6, reflux on)")
    fig.suptitle("D2: the limited coarse-to-fine fills do not remove the plateau defect (CPU)")
    fig.savefig(out / "limited-fills.png", dpi=DPI)
    plt.close(fig)


def fig_reflux_policy(out: Path, runs: Path) -> None:
    """E2 (#68, issue #85 R2b): reflux_policy = troubled against always. The AO ladder (lagrange6 + quintic) under
    troubled, without reflux and today's operators; and the Sod shock after the crossing, always against troubled."""
    fig, axs = plt.subplots(1, 3, figsize=(17, 4.6), constrained_layout=True)
    ns, eu = ao_ladder("euler", uniform=True)
    axs[0].loglog(ns, [e["all"][0] for e in eu], "k*-", label="uniform (coarse)")
    for leg, lab, fmt in (("euler", "mean + tricubic, reflux always", "o-"),
                          ("euler-q6", "lagrange6 + quintic, no reflux", "d-"),
                          ("euler-tq", "lagrange6 + quintic, reflux troubled", "x-")):
        nn, er = ao_ladder(leg)
        v = [e["all"][0] for e in er]
        axs[0].loglog(nn, v, fmt, mfc="none", label=f"{lab} ({math.log2(v[-2] / v[-1]):.2f})")
    axs[0].set_xlabel("base cells per side N")
    axs[0].set_ylabel(r"$L_1(\rho)$, all cells")
    axs[0].grid(alpha=0.3, which="both")
    axs[0].legend(fontsize=7, title="(128 → 256 order)", title_fontsize=7)
    axs[0].set_title("AO vortex: troubled keeps the 6th order")
    for ax, side in zip(axs[1:], ("c2f", "f2c"), strict=True):
        sod_zoom(ax, runs, ((f"d-quintic-{side}", "always", "o"), (f"e2-troubled-{side}", "troubled", "x")),
                 f"Sod {side}: the shock, lagrange6 + quintic", plateau=False)
        _, _, prob = sod_columns(runs / f"d-quintic-{side}")
        ax.set_xlim(prob.x_shock - 0.04, prob.x_shock + 0.03)
        ax.set_ylim(0.1, 0.3)
    fig.suptitle("E2: the reflux policy troubled against always (CPU)")
    fig.savefig(out / "reflux-policy.png", dpi=DPI)
    plt.close(fig)


def fig_integral_drift(out: Path, runs: Path) -> None:  # noqa: ARG001
    """AL (#68, issue #85 R2b): the relative drift of the domain integrals per step, reflux on, off and troubled, on
    the AO vortex and the AS Sod, from the kept work directories of amr-log/check.sh (CPU)."""
    adir = HERE / "amr-log"
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    for ax, leg, vars_ in ((axs[0], "vortex", ("r", "rE")), (axs[1], "sod", ("r", "rE"))):
        for run_, lab, ls in (("reflux", "reflux always", "-"), ("noreflux", "reflux off", "--"),
                              ("reflux-troubled", "reflux troubled", ":")):
            path = next((adir / f"{AO_TAG}-{leg}-{run_}").glob("*-conservation_history.dat"))
            lines = path.read_text().splitlines()
            header = lines[0].split("=", 1)[1].replace('"', "").split()
            data = np.array([[float(v) for v in ln.split()] for ln in lines[1:] if ln.strip()])
            for v, c in zip(vars_, ("C0", "C3"), strict=True):
                col = data[:, header.index(f"int_{v}")]
                ax.semilogy(data[:, 0], np.maximum(np.abs(col - col[0]) / abs(col[0]), 1e-17), ls, color=c,
                            label=f"{lab}, {v}")
        ax.set_xlabel("step")
        ax.set_ylabel("relative drift (floor 1e-17)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    axs[0].set_title("AO vortex, N = 64, t = 1 (periodic)")
    axs[1].set_title("AS Sod c2f, N = 200, t = 0.2")
    fig.suptitle("AL: the domain integrals across static 2:1 seams (CPU, 2 ranks)")
    fig.savefig(out / "integral-drift.png", dpi=DPI)
    plt.close(fig)

def divb_history(work: Path) -> tuple[list[str], np.ndarray]:
    """Return the column names and the rows of the div(B) history of a run (`[diagnostics] divb_flux`)."""
    lines = next(work.glob("*-divb_history.dat")).read_text().splitlines()
    names = [v.strip('"') for v in lines[0].split("=", 1)[1].split()]
    return names, np.array([[float(v) for v in ln.split()] for ln in lines[1:] if ln.strip()])


def fig_divergence_across_seams(out: Path, runs: Path) -> None:
    """AD (#68, issue #85 R3): the divergence the cleaning acts on (D_flux, from the psi face fluxes) across static 2:1
    seams, FNL: the seam maximum against time on the source-free CPAW (refined N = 64 and 128, the uniform N = 128
    global maximum for scale), and on the A2 field loop under GLM and EGLM (refined N = 64 against uniform N = 128)."""
    adir = HERE / "amr-divb"
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    for run_, col, lab, ls in (("cpaw-n64", "seam_max_dflux", "refined N = 64, seam", "-"),
                               ("cpaw-n128", "seam_max_dflux", "refined N = 128, seam", "-"),
                               ("cpaw-uniform-n128", "max_dflux", "uniform N = 128, global", "--")):
        names, rows = divb_history(adir / f"work-adam_flume_fnl-np2-{run_}")
        axs[0].semilogy(rows[1:, 1], rows[1:, names.index(col)], ls, lw=0.8, label=lab)
    axs[0].set_xlabel("t (wave periods)")
    axs[0].set_title("source-free CPAW, GLM: the seam floor stays bounded")
    for cl, c in (("glm", "C0"), ("eglm", "C3")):
        for run_, col, lab, ls in ((f"loop-{cl}-n64", "seam_max_dflux", "refined N = 64, seam", "-"),
                                   (f"loop-{cl}-uniform-n128", "max_dflux", "uniform N = 128, global", ":")):
            names, rows = divb_history(runs / run_)
            axs[1].semilogy(rows[1:, 1], rows[1:, names.index(col)], ls, color=c, lw=0.8, label=f"{cl.upper()}, {lab}")
    axs[1].set_xlabel("t")
    axs[1].set_title("field loop (A2): GLM and EGLM")
    for ax in axs:
        ax.set_ylabel("max |D_flux|")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.suptitle("AD: the divergence the cleaning acts on, across static 2:1 seams (FNL, 2 ranks)")
    fig.savefig(out / "divergence-across-seams.png", dpi=DPI)
    plt.close(fig)


def fig_glm_damping(out: Path, runs: Path) -> None:
    """G2 (#68, issue #85 R3): the seam D_flux of the source-free CPAW against time for three GLM damping lengths, the
    domain-scale 1.0 (the AD runs), the coarse spacing and min-cell, N = 64 and 128, FNL."""
    adir = HERE / "amr-divb"
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True, sharey=True)
    for ax, n in zip(axs, (64, 128), strict=True):
        for work, lab in ((adir / f"work-adam_flume_fnl-np2-cpaw-n{n}", "1.0 (A2)"),
                          (runs / f"g2-cpaw-coarse-{n}", r"coarse spacing $L_x/N$"),
                          (runs / f"g2-cpaw-mincell-{n}", "min-cell (finest spacing)")):
            names, rows = divb_history(work)
            ax.semilogy(rows[1:, 1], rows[1:, names.index("seam_max_dflux")], lw=0.8, label=lab)
        ax.set_xlabel("t (wave periods)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, title="glm_damping_length", title_fontsize=8)
        ax.set_title(f"refined N = {n}")
    axs[0].set_ylabel("seam max |D_flux|")
    fig.suptitle("G2: the GLM damping length on the source-free CPAW across 2:1 seams (FNL)")
    fig.savefig(out / "glm-damping.png", dpi=DPI)
    plt.close(fig)


def fig_field_loop_seams(out: Path, runs: Path) -> None:
    """G3a and G3b (#68, issue #85 R3): the A2 field loop across the 2:1 box under GLM and EGLM, reflux on and off,
    against the uniform N = 128 run, FNL, today's code: the magnetic energy and <|B_z|>/A0 per checkpoint (every 20
    steps)."""
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    for cl, c in (("glm", "C0"), ("eglm", "C3")):
        for suffix, lab, ls in (("n64", "refined, reflux", "-"), ("n64-noreflux", "refined, no reflux", "--"),
                                ("uniform-n128", "uniform N = 128", ":")):
            work = runs / f"loop-{cl}-{suffix}"
            ini = read_ini(next(work.glob("*.ini")))
            ngc = int(ini["grid"]["ngc"])
            its = sorted({int(p.name.split("-")[-2]) for p in work.glob("*-proc*.h5")})
            ts, eb, bz = [], [], []
            for it in its:
                bl = first_plane(blocks(work, ngc, MHD, it=it))
                vol = [float(np.prod(b["d"][:2])) for b in bl]
                eb.append(sum(v * 0.5 * float(np.sum(b["f"]["bx"] ** 2 + b["f"]["by"] ** 2 + b["f"]["bz"] ** 2))
                              for v, b in zip(vol, bl, strict=True)))
                area = sum(v * b["f"]["bz"].size for v, b in zip(vol, bl, strict=True))
                bz.append(sum(v * float(np.sum(np.abs(b["f"]["bz"]))) for v, b in zip(vol, bl, strict=True)) / area)
                ts.append(it)
            a0 = 1.0e-3
            axs[0].plot(ts, np.array(eb) / eb[0], ls, color=c, label=f"{cl.upper()}, {lab}")
            axs[1].semilogy(ts, np.maximum(np.array(bz) / a0, 1e-17), ls, color=c, label=f"{cl.upper()}, {lab}")
    axs[0].set_ylabel("magnetic energy / initial")
    axs[1].set_ylabel(r"$\langle|B_z|\rangle / A_0$")
    for ax in axs:
        ax.set_xlabel("step")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    axs[0].set_title("the loop's magnetic energy")
    axs[1].set_title(r"$B_z$ generated by the divergence error ($w = 1$)")
    fig.suptitle("G3a, G3b: the field loop across a 2:1 box, GLM and EGLM, reflux on and off (FNL, today's code)")
    fig.savefig(out / "field-loop-seams.png", dpi=DPI)
    plt.close(fig)


def fig_shock_crossing_rj2a(out: Path, runs: Path) -> None:
    """AS RJ2a (#68, issue #85 R3): the RJ2a fast shock crossing the static 2:1 face at x = 0.75, N = 256, t = 0.2, FNL:
    the density against the exact solution, c2f and f2c, and the plateau behind the shock with the uniform control."""
    ash = oracle_module("amr-shock", "amr_shock_oracle")

    def cols(work: Path) -> tuple[np.ndarray, np.ndarray, object]:
        ini = ash.read_ini(work)
        prob = ash.Problem(ini)
        xs, _, q, _ = ash.load(work, ash.MHD, int(ini["grid"]["ngc"]))
        return xs, q[0], prob

    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    for case, lab, mk in (("as-rj2a-c2f", "c2f", "o"), ("as-rj2a-f2c", "f2c", "s"),
                          ("as-rj2a-uniform", "uniform", "^")):
        xs, rho, prob = cols(runs / case)
        for ax in axs:
            ax.plot(xs, rho, mk, ms=2.5, mfc="none", label=lab)
    xe = np.linspace(0.0, 1.0, 4001)
    for ax in axs:
        ax.plot(xe, prob.density(xe), "k-", lw=0.9, label="exact")
        ax.axvline(0.75, color="C3", ls="--", lw=0.8, label="2:1 face")
        ax.set_xlabel("x")
        ax.set_ylabel(r"$\rho$")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    axs[1].set_xlim(prob.x_left - 0.02, prob.x_shock + 0.02)
    axs[1].set_ylim(prob.q2[0] - 0.03, prob.q2[0] + 0.03)
    axs[0].set_title("Ryu-Jones 2a at t = 0.2, N = 256")
    axs[1].set_title("the plateau behind the fast shock")
    fig.suptitle("AS: the RJ2a fast shock crossing a static 2:1 face (mean restriction, tricubic fill, reflux), FNL")
    fig.savefig(out / "shock-crossing-rj2a.png", dpi=DPI)
    plt.close(fig)


def fig_blast_symmetry(out: Path, runs: Path) -> None:
    """#77 (issue #85 R3): the Balsara-Spicer MHD blast (EGLM, positivity limiter), uniform N = 128, FNL: the density at
    t = 0.01, the map of its point-symmetry defect about the centre on the splitting scheme, and the defect of density
    and B_y against the step for the splitting scheme and weno-riemann HLLD."""
    def grid(work: Path, it: int | None, name: str) -> np.ndarray:
        ini = read_ini(next(work.glob("*.ini")))
        ngc = int(ini["grid"]["ngc"])
        bl = first_plane(blocks(work, ngc, MHD, it=it))
        d = min(float(b["d"][0]) for b in bl)
        n = round(1.0 / d)
        g = np.zeros((n, n))
        for b in bl:
            i0, j0 = round(b["lo"][0] / d), round(b["lo"][1] / d)
            a = b["f"][name][:, :, 0]
            g[i0:i0 + a.shape[0], j0:j0 + a.shape[1]] = a
        return g

    def defect(g: np.ndarray, parity: float) -> np.ndarray:
        return np.abs(g - parity * g[::-1, ::-1]) / np.abs(g).max()

    fig, axs = plt.subplots(1, 3, figsize=(17, 4.8), constrained_layout=True)
    ws = runs / "blast77-split"
    rho = grid(ws, None, "r")
    im = axs[0].imshow(rho.T, origin="lower", extent=(0, 1, 0, 1), cmap="magma")
    fig.colorbar(im, ax=axs[0], label=r"$\rho$", shrink=0.85)
    axs[0].set_title("splitting scheme, density at t = 0.01")
    dmap = defect(rho, 1.0)
    im = axs[1].imshow(np.log10(np.maximum(dmap, 1e-17)).T, origin="lower", extent=(0, 1, 0, 1), cmap="viridis")
    fig.colorbar(im, ax=axs[1], label=r"$\log_{10}$ point-symmetry defect of $\rho$", shrink=0.85)
    axs[1].set_title(f"splitting: the defect map (max {dmap.max():.1e})")
    for scheme, c in (("split", "C0"), ("hlld", "C3")):
        work = runs / f"blast77-{scheme}"
        its = sorted({int(p.name.split("-")[-2]) for p in work.glob("*-proc*.h5")})
        for name, parity, ls in (("r", 1.0, "-"), ("by", 1.0, "--")):
            dd = [float(defect(grid(work, it, name), parity).max()) for it in its]
            axs[2].semilogy(its, np.maximum(dd, 1e-17), ls, color=c,
                            label=f"{'splitting' if scheme == 'split' else 'HLLD'}, {'density' if name == 'r' else '$B_y$'}")
    axs[2].axhline(1e-10, color="k", ls=":", lw=0.8, label="av3c bound (HLLD)")
    axs[2].set_xlabel("step")
    axs[2].set_ylabel("max point-symmetry defect (floor 1e-17)")
    axs[2].grid(alpha=0.3)
    axs[2].legend(fontsize=8)
    axs[2].set_title("the defect against the step")
    fig.suptitle(r"#77: the MHD blast ($\beta = 2.5\cdot10^{-4}$, EGLM, limiter) loses its point symmetry on the "
                 "flux-splitting path (FNL, N = 128)")
    fig.savefig(out / "mhd-blast-symmetry.png", dpi=DPI)
    plt.close(fig)

def fig_mhd_conservation(out: Path, runs: Path) -> None:  # noqa: ARG001
    """MV-11 (issue #85, R4): MHD conservation across 2:1 AMR faces, the periodic box with the refined octant, from the
    kept conservation histories of mhd/conservation/check.sh (CPU): the relative drift of every volume integral per
    step for GLM with reflux, damped GLM with reflux, GLM without reflux and no cleaning with reflux."""
    cdir = HERE / "mhd" / "conservation"
    variants = (("glm-reflux", "GLM, reflux"), ("glm-damped-reflux", "damped GLM, reflux"),
                ("glm-noreflux", "GLM, no reflux"), ("none-reflux", "no cleaning, reflux"))
    fig, axs = plt.subplots(1, 4, figsize=(20, 4.6), constrained_layout=True, sharey=True)
    for ax, (run_, title) in zip(axs, variants, strict=True):
        path = next((cdir / f"{TAG}-{run_}").glob("*-conservation_history.dat"))
        lines = path.read_text().splitlines()
        names = [v.strip('"').removeprefix("int_") for v in lines[0].split("=", 1)[1].split()][2:]
        rows = np.array([[float(v) for v in ln.split()] for ln in lines[1:] if ln.strip()])
        for i, v in enumerate(names):
            col = rows[:, 2 + i]
            scale = max(abs(col[0]), np.abs(rows[0, 2:]).max() * 1e-12) if v != "psi" else 1.0
            ax.semilogy(rows[:, 0], np.maximum(np.abs(col - col[0]) / scale, 1e-17), label=v)
        ax.set_xlabel("step")
        ax.grid(alpha=0.3)
        ax.set_title(title)
    axs[0].set_ylabel("|I(t) - I(0)| / |I(0)| (psi: absolute; floor 1e-17)")
    axs[0].legend(fontsize=7, ncol=2)
    fig.suptitle("MV-11: the MHD volume integrals across the 2:1 faces of the refined octant (CPU, 2 ranks)")
    fig.savefig(out / "mhd-conservation.png", dpi=DPI)
    plt.close(fig)


def _slip_modules():  # noqa: ANN202
    """Import slip_cases and cylinder_budget of ib-slip (issue #178)."""
    sys.path.insert(0, str(HERE / "ib-slip"))
    import cylinder_budget  # noqa: PLC0415
    import slip_cases  # noqa: PLC0415

    return slip_cases, cylinder_budget


def _cylinder_series(work: Path) -> dict[str, np.ndarray]:
    """Per checkpoint of an IV-7a run: time, stand-off, largest fluid speed, fluid mass and the box's net inflow."""
    sc, cb = _slip_modules()
    if (work / "series.txt").is_file():  # cylinder_budget.py --series, where the checkpoints were not copied
        a = np.loadtxt(work / "series.txt", ndmin=2)
        return {"t": a[:, 1], "standoff": a[:, 2], "speed": a[:, 3], "mass": a[:, 4], "net": a[:, 5]}
    base = next(work.glob("cylinder-*.ini")).stem
    hist = np.loadtxt(next(work.glob("*conservation_history.dat")), skiprows=1, usecols=(0, 1), ndmin=2)
    steps = sorted({int(f.name.split("-")[-2]) for f in work.glob(f"{base}-*-proc000000.h5")})
    rows = []
    for it in steps:
        t = float(np.interp(it, hist[:, 0], hist[:, 1]))
        h, _, x, rho, ext = sc.cylinder_line(work, it)
        d = sc.standoff(x, rho) if it > 0 else math.nan
        c = cb.checkpoint_row(cb.read_blocks(work, base, it)) if it > 0 else None
        rows.append((t, d, ext["max_speed"], c["mass"] if c else math.nan,
                     (c["f_in"] - c["f_out"]) if c else math.nan))
    a = np.array(rows)
    return {"t": a[:, 0], "standoff": a[:, 1], "speed": a[:, 2], "mass": a[:, 3], "net": a[:, 4]}


def fig_ib_slip_start(out: Path, runs: Path) -> None:
    """IV-7a, the impulsive start (issue #178 3.5): the largest speed in the fluid against time at CFL 0.5, h = 1/40, for
    the extrapolations `linear`, `mr-weno` and `hybrid` (the default), with the stream's unsteady escape speed (the
    gate) and its steady-expansion limit (the runs `ib-slip-start-<extrapolation>` in --runs)."""
    sc, _ = _slip_modules()
    names = ("linear", "mr-weno", "hybrid")
    dirs = {e: runs / f"ib-slip-start-{e}" for e in names}
    if not all(d.is_dir() for d in dirs.values()):
        print("ib-slip-start: runs missing, skipped")
        return
    fig, ax = plt.subplots(figsize=(7.5, 4.6), constrained_layout=True)
    for e, fmt in zip(names, (":", "--", "-"), strict=True):
        s = _cylinder_series(dirs[e])
        ax.semilogy(s["t"], s["speed"], fmt, label=f"{e}: peak {np.nanmax(s['speed']):.3g}")
    ax.axhline(sc.UNSTEADY_ESCAPE_SPEED, color="k", lw=0.9, label="escape speed $u + 2c/(\\gamma - 1)$ = 8 (the gate)")
    ax.axhline(sc.STEADY_EXPANSION_SPEED, color="0.5", lw=0.8, ls="-.", label="steady-expansion limit 3.74")
    ax.set_xlabel("t")
    ax.set_ylabel("largest speed in the fluid (log)")
    ax.set_ylim(2.5, 1000.0)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    ax.set_title("Mach 3 cylinder, impulsive start, CFL 0.5, h = 1/40 (linear stopped at its time limit)")
    fig.savefig(out / "ib-slip-start.png", dpi=DPI)
    plt.close(fig)


def _switch_points(work: Path, step: int) -> np.ndarray:
    """The ghost points of an `ADAM_SILW_SWITCH_STEPS` report: x, y, switched, closure applied."""
    rows = [np.loadtxt(f, ndmin=2) for f in sorted(work.glob(f"silw-switches-{step:09d}-proc*.txt"))]
    rows = [r for r in rows if r.size]
    return np.vstack(rows)[:, [0, 1, 3, 4]] if rows else np.zeros((0, 4))


def fig_ib_slip_switches(out: Path, runs: Path) -> None:
    """IV-7a (issue #178 3.5): where the hybrid extrapolation takes the nonlinear weights, in the impulsive start (the
    run `ib-slip-start-hybrid`, its reported steps) and at steady state (`ib-slip-iv7a-h040`, its reported step): the
    ghost points of the cylinder, coloured by the closure's choice."""
    start, steady = runs / "ib-slip-start-hybrid", runs / "ib-slip-iv7a-h040"
    reps = []
    for work in (start, steady):
        steps = sorted({int(f.name.split("-")[2]) for f in work.glob("silw-switches-*-proc*.txt")}) if work.is_dir() else []
        reps.append((work, steps))
    if not reps[0][1] or not reps[1][1]:
        print("ib-slip-switches: reports missing, skipped")
        return
    panels = [(start, reps[0][1][1]), (start, reps[0][1][-1]), (steady, reps[1][1][-1])]
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.8), constrained_layout=True)
    for ax, (work, step) in zip(axs, panels, strict=True):
        pts = _switch_points(work, step)
        hist = np.loadtxt(next(work.glob("*conservation_history.dat")), skiprows=1, usecols=(0, 1), ndmin=2)
        t = float(np.interp(step, hist[:, 0], hist[:, 1]))
        lin = (pts[:, 2] == 0) & (pts[:, 3] == 1)
        nl = (pts[:, 2] == 1) & (pts[:, 3] == 1)
        fb = pts[:, 3] == 0
        ax.scatter(pts[lin, 0], pts[lin, 1], s=3, c="0.6", label=f"linear weights ({lin.sum()})")
        ax.scatter(pts[nl, 0], pts[nl, 1], s=5, c="C3", label=f"nonlinear weights ({nl.sum()})")
        ax.scatter(pts[fb, 0], pts[fb, 1], s=9, c="k", marker="x", label=f"fallback ({fb.sum()})")
        ax.add_patch(Circle((0.0, 0.0), 1.0, fill=False, ec="0.3", lw=0.6))
        ax.set_aspect("equal")
        ax.set_xlim(-1.3, 1.3)
        ax.set_ylim(-1.3, 1.3)
        ax.set_title(f"t = {t:.2f} (step {step})")
        ax.legend(fontsize=7, loc="lower left")
    fig.suptitle("Mach 3 cylinder, h = 1/40: the ghost points of the hybrid extrapolation")
    fig.savefig(out / "ib-slip-switches.png", dpi=DPI)
    plt.close(fig)


def fig_ib_slip_budget(out: Path, runs: Path) -> None:
    """IV-7a (issue #178 3.6): the stand-off and the wall's mass budget against time, with and without the conservative
    wall fluxes (E1, `silw_conservative`), at h = 1/40 and 1/80. The wall source is the fluid mass minus the box's net
    inflow integrated in time, over the stream through the frontal width (its slope is the leak, a fraction of the
    stream, which cylinder_budget.py reports; the checkpoint budget is good to about 0.1 %). Runs `ib-slip-iv7a[-e1]-h040`, `-h080` in --runs."""
    sc, cb = _slip_modules()
    cases = [(f"ib-slip-iv7a-h{h:03d}", f"h = 1/{h}, E1 off", fmt) for h, fmt in ((40, "C0-"), (80, "C1-"))]
    cases += [(f"ib-slip-iv7a-e1-h{h:03d}", f"h = 1/{h}, E1 on", fmt) for h, fmt in ((40, "C0--"), (80, "C1--"))]
    cases = [c for c in cases if (runs / c[0]).is_dir()]
    if not cases:
        print("ib-slip-budget: runs missing, skipped")
        return
    stream = cb.RHO * cb.U * 2.0
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    for name, lab, fmt in cases:
        s = _cylinder_series(runs / name)
        ok = np.isfinite(s["mass"])
        t, m, net = s["t"][ok], s["mass"][ok], s["net"][ok]
        inflow = np.concatenate([[0.0], np.cumsum(0.5 * (net[1:] + net[:-1]) * np.diff(t))])
        w = (m - m[0] - inflow) / stream
        axs[0].plot(s["t"][ok], s["standoff"][ok], fmt, label=lab)
        axs[1].plot(t, w, fmt, label=lab)
    axs[0].axhline(sc.STANDOFF_REF, color="k", lw=0.9, label="body-fitted reference 0.6993")
    axs[0].axhspan(sc.STANDOFF_REF * 0.99, sc.STANDOFF_REF * 1.01, color="0.85", lw=0, label="1 % tolerance")
    axs[0].set_ylim(0.66, 0.74)
    axs[0].set_xlabel("t")
    axs[0].set_ylabel("stand-off $\\Delta / R$")
    axs[0].grid(alpha=0.3)
    axs[0].legend(fontsize=8)
    axs[0].set_title("the bow shock's stand-off")
    axs[1].set_xlabel("t")
    axs[1].set_ylabel("mass through the wall / ($\\rho U \\cdot 2R$)")
    axs[1].grid(alpha=0.3)
    axs[1].legend(fontsize=8)
    axs[1].set_title("the wall's mass budget (> 0: a source)")
    fig.savefig(out / "ib-slip-budget.png", dpi=DPI)
    plt.close(fig)


def fig_annulus_conservation(out: Path, runs: Path) -> None:
    """IV-0 (issue #178 3.6): the fluid cells' mass and energy against time on the closed annulus, relative to t = 0,
    with and without the conservative wall fluxes (E1), N = 64 .. 512 (runs `annulus-silw[-e1]-nNNN` in --runs)."""
    levels = (64, 128, 256, 512)
    have = [(n, e) for n in levels for e in ("", "-e1") if (runs / f"annulus-silw{e}-n{n:03d}").is_dir()]
    if not have:
        print("annulus-conservation: runs missing, skipped")
        return
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    for n, e in have:
        h = np.loadtxt(next((runs / f"annulus-silw{e}-n{n:03d}").glob("*conservation_history.dat")), skiprows=1, ndmin=2)
        for ax, col in zip(axs, (2, 6), strict=True):
            ax.semilogy(h[:, 1], np.maximum(np.abs(h[:, col] / h[0, col] - 1.0), 1e-17), "-" if e else "--",
                        color=f"C{levels.index(n)}", lw=0.6 if e else 1.4, label=f"N = {n}, E1 {'on' if e else 'off'}")
    for ax, what in zip(axs, ("mass", "total energy"), strict=True):
        ax.set_xlabel("t")
        ax.set_ylabel(f"|{what}(t) / {what}(0) - 1| of the fluid cells")
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=7, ncol=2)
        ax.set_title(f"closed annulus: {what}")
    fig.savefig(out / "annulus-conservation.png", dpi=DPI)
    plt.close(fig)


FIGURES = {"sod": fig_sod, "lax": fig_lax, "shu-osher": fig_shu_osher, "vortex": fig_vortex,
           "annulus-vortex": fig_annulus, "ib-slip-cylinder": fig_ib_slip_cylinder, "ib-slip-octree": fig_ib_slip_octree,
           "ib-slip-channel": fig_ib_slip_channel, "ib-slip-dmr": fig_ib_slip_dmr, "ib-slip-dmr-stem": fig_ib_slip_dmr_stem, "ib-closure-switch": fig_ib_closure_switch, "ib-share": fig_ib_share, "ib-monitors": fig_ib_monitors, "ib-conservation-order": fig_ib_conservation_order, "ib-noslip-conduction": fig_ib_noslip_conduction, "ib-slip-start": fig_ib_slip_start, "ib-slip-switches": fig_ib_slip_switches,
           "ib-slip-budget": fig_ib_slip_budget, "annulus-conservation": fig_annulus_conservation,
           "shock-cylinder": fig_cylinder, "step": fig_step, "step-trees": fig_step_trees, "ghosts": fig_ghosts,
           "fossil-bodies": fig_fossil_bodies, "fossil-flow": fig_fossil_flow, "wedge-oblique": fig_wedge_oblique,
           "taylor-maccoll-cone": fig_taylor_maccoll_cone,
           "album-fig241": fig_album_fig241,
           "conservation": fig_conservation,
           "reflux-cells": fig_reflux_cells,
           "orszag-tang": fig_orszag_tang,
           "rotor": fig_rotor, "field-loop": fig_field_loop, "mhd-riemann": fig_mhd_riemann, "glm-pulse": fig_glm_pulse,
           "blast": fig_blast, "near-vacuum": fig_vacuum, "eglm-energy": fig_eglm_energy, "order": fig_order,
           "viscous": fig_viscous, "viscous-fields": fig_viscous_fields, "couette": fig_couette,
           "regrid": fig_regrid, "gravity-atmospheres": fig_gravity_atmospheres, "gravity-force": fig_gravity_force,
           "gravity-order": fig_gravity_order, "gravity-balance": fig_gravity_balance,
           "gravity-rt-linear": fig_gravity_rt_linear, "gravity-rt": fig_gravity_rt,
           "gravity-rt-symmetry": fig_gravity_rt_symmetry, "ranks": fig_ranks,
           "selfgravity-potential": fig_selfgravity_potential,
           "selfgravity-jeans": fig_selfgravity_jeans,
           "selfgravity-star": fig_selfgravity_star,
           "selfgravity-amr-jeans": fig_selfgravity_amr_jeans,
           "selfgravity-amr-regrid": fig_selfgravity_amr_regrid,
           "selfgravity-star-amr": fig_selfgravity_star_amr,
           "selfgravity-star-regrid": fig_selfgravity_star_regrid,
           "dual-energy": fig_dual_energy,
           "passive-scalars": fig_passive_scalars,
           "radiative-cooling": fig_radiative_cooling, "isothermal-eos": fig_isothermal_eos,
           "barotropic-eos": fig_barotropic_eos,
           "tgv-iles": fig_tgv_iles, "tgv-models": fig_tgv_models, "hit": fig_hit, "tgv-hybrid": fig_tgv_hybrid, "channel-wm": fig_channel_wm,
           "channel-m3": fig_channel_m3, "channel-m3-ev": fig_channel_m3_ev, "tbl-m2p5": fig_tbl_m2p5, "tbl-m6": fig_tbl_m6, "tbl-m2p5-res": fig_tbl_m2p5_res, "tbl-m2p5-hdef": fig_tbl_hdef, "tbl-edge": fig_tbl_edge, "nrbc": fig_nrbc, "shockgen": fig_shockgen, "shockgen-reflect": fig_shockgen_reflect,
           "sbli": fig_sbli, "sbli-fields": fig_sbli_fields, "sbli-refined": fig_sbli_refined, "sbli-fixed-h": fig_sbli_fixed_h,"sbli-apriori": fig_sbli_apriori, "sbli-pg": fig_sbli_pg, "sbli-onset": fig_sbli_onset, "sbli-nonu": fig_sbli_nonu, "sbli-cells": fig_sbli_cells, "tbl-convection": fig_tbl_convection, "tbl-coupling": fig_tbl_coupling, "tbl-recycling": fig_tbl_recycling, "sbli-reversal": fig_sbli_reversal, "sbli-convective": fig_sbli_convective, "sbli-scales": fig_sbli_scales, "sbli-pg-runs": fig_sbli_pg_runs, "sbli-pg-fields": fig_sbli_pg_fields, "sbli-refined-fields": fig_sbli_refined_fields, "tbl-fields": fig_tbl_fields, "tbl-3d": fig_tbl_3d, "channel-fields": fig_channel_fields, "tgv-fields": fig_tgv_fields,
           "barotropic-gravity": fig_barotropic_gravity,
           "barotropic-mhd": fig_barotropic_mhd,
           "sink-particles": fig_sink_particles,
           "viscous-ladders": fig_viscous_ladders, "seam-proto-b1": fig_seam_proto_b1,
           "seam-proto-b2": fig_seam_proto_b2, "seam-proto-b3": fig_seam_proto_b3,
           "capturing-error": fig_capturing_error, "multirealm": fig_multirealm,
           "multirealm-amr": fig_multirealm_amr,
           "rotated-shock-tube": fig_rotated_shock_tube, "weno-riemann": fig_weno_riemann, "quadtree": fig_quadtree,
           "regrid-runtime": fig_regrid_runtime, "seam-conservation": fig_seam_conservation,
           "order-across-seams": fig_order_across_seams, "shock-crossing": fig_shock_crossing,
           "capturing-error-sod": fig_capturing_error_sod, "quintic-fill": fig_quintic_fill,
           "limited-fills": fig_limited_fills, "reflux-policy": fig_reflux_policy, "integral-drift": fig_integral_drift,
           "divergence-across-seams": fig_divergence_across_seams, "glm-damping": fig_glm_damping,
           "field-loop-seams": fig_field_loop_seams, "shock-crossing-rj2a": fig_shock_crossing_rj2a,
           "mhd-blast-symmetry": fig_blast_symmetry, "mhd-conservation": fig_mhd_conservation,
           "step-3d": fig_step3d}


# The paper-only figures of issue #144: the results figures of the ADAM paper that combine fields and line plots, drawn
# for the printed page (one savefig per figure, one gridspec so the panel labels follow reading order). They read the
# same data as their docs counterparts (fig_gravity_rt, fig_tgv_fields + fig_tgv_hybrid, fig_channel_fields +
# fig_channel_m3_ev, fig_tbl_fields + fig_tbl_m2p5_res, fig_sbli_fields), which stay as they are; they are not in
# FIGURES, only in paper_figures(). Titles carry nothing: what a docs title said goes to fig.paper_notes (the manifest).


def _paper_size(height: float, scale: float = 1.0) -> tuple[float, float]:
    """The figure size at the text width of the paper page (figure_theme.PAGE_WIDTHS) times `scale`."""
    return (PAGE_WIDTHS["text"] * scale, height)


def _paper_marked(ax, x: np.ndarray, y: np.ndarray, color: str, marker: str, label: str, ls: str = "-") -> None:  # noqa: ANN001
    """A labelled line with open markers every eighth of its points (set here, so figure legends show them too)."""
    ax.plot(x, y, color=color, ls=ls, lw=1.0, marker=marker, markevery=max(1, len(x) // 8), ms=3.0, mfc="white",
            label=label)


def fig_paper_rt(out: Path, runs: Path) -> None:
    """Paper figure (issue #144): the single-mode Rayleigh-Taylor instability of fig_gravity_rt, density at the
    checkpoints nearest t = 2, 3, 4, 5, hydrodynamics (rt2d-nl, top) and MHD with B_x = 0.1 (rt2d-mhd, bottom), one
    colour scale and one colour bar per row."""
    ao = gravity_oracle()
    times = (2.0, 3.0, 4.0, 5.0)
    fig = plt.figure(figsize=_paper_size(3.05), layout="constrained")
    gs = fig.add_gridspec(2, len(times))
    notes: dict = {}
    for row, case in enumerate(("rt2d-nl", "rt2d-mhd")):
        work = runs / case
        ini = ao.read_ini(work)
        ngc = int(ini["grid"]["ngc"])
        box = [float(ini["grid"][k]) for k in ("emin_x", "emax_x", "emin_y", "emax_y")]
        cps = ao.checkpoints(work)
        steps = [min(cps, key=lambda s, t=t: abs(cps[s][0] - t)) for t in times]
        panels = []
        for step in steps:
            bl = []
            for path in cps[step][1]:
                with h5py.File(path, "r") as h5:
                    for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                        origin, d = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                        a = h5[f"{blk}-r"][()].transpose(2, 1, 0)[ngc:-ngc, ngc:-ngc, 0]
                        bl.append((origin + ngc * d, d, a))
            panels.append(bl)
        lo = min(float(a.min()) for bl in panels for _, _, a in bl)
        hi = max(float(a.max()) for bl in panels for _, _, a in bl)
        axs = []
        for col, bl in enumerate(panels):
            ax = fig.add_subplot(gs[row, col])
            for o, d, a in bl:
                xe = o[0] + np.arange(a.shape[0] + 1) * d[0]
                ye = o[1] + np.arange(a.shape[1] + 1) * d[1]
                im = ax.pcolormesh(xe, ye, a.T, cmap="magma", vmin=lo, vmax=hi, shading="flat")
            ax.set_aspect("equal")
            ax.set_xlim(box[0], box[1])
            ax.set_ylim(box[2], box[3])
            last = col == len(panels) - 1  # the end tick of x is labelled once: it would touch the next panel's 0
            ax.set_xticks([box[0], 0.5 * (box[0] + box[1]), box[1]], [f"{box[0]:g}", f"{0.5 * (box[0] + box[1]):g}",
                                                                      f"{box[1]:g}" if last else ""])
            ax.set_yticks([box[2], 0.5 * (box[2] + box[3]), box[3]], [f"{v:g}" for v in
                                                                      (box[2], 0.5 * (box[2] + box[3]), box[3])])
            if row == 1:
                ax.set_xlabel("$x$")
            else:
                ax.set_xticklabels([])
            if col == 0:
                ax.set_ylabel("$y$")
            else:
                ax.set_yticklabels([])
            axs.append(ax)
        fig.colorbar(im, ax=axs, label=r"$\rho$", shrink=0.9, pad=0.01)
        notes[case] = {"times": [round(cps[s][0], 3) for s in steps], "steps": steps, "density_range": [lo, hi]}
    fig.paper_notes = {"panels": notes}
    fig.savefig(out / "paper-rt.png")
    plt.close(fig)


def fig_paper_tgv(out: Path, runs: Path) -> None:
    """Paper figure (issue #144): the Taylor-Green vortex at Re 1600 (the planes of fig_tgv_fields, the histories of
    fig_tgv_hybrid, top row). (a, b) omega_x on the face x ~ 0 at t ~ 4.2 and 9.4, (c) omega_z in the plane z ~ pi at
    t ~ 9.4, hybrid 128^3; (d) -dK/dt and (e) the enstrophy against t: hybrid 64^3 and 128^3, WENO5 128^3 and 256^3,
    the 512^3 DNS dashed; the legend in the third cell of the bottom row (the columns of the two rows aligned: a panel
    spanning the colour bar of another made constrained layout collapse)."""
    root = runs / "tgv"
    tg4, tg9 = (_slices(root / f"{n}-slices.npz") for n in ("tgv-t4", "tgv-t9"))
    fig = plt.figure(figsize=_paper_size(3.6), layout="constrained")
    gs = fig.add_gridspec(2, 3)
    ticks, names = [0.0, np.pi, 2.0 * np.pi], ["0", r"$\pi$", r"$2\pi$"]
    panels = ((tg4, "yz", r"$\omega_x$", ("z", "y")), (tg9, "yz", r"$\omega_x$", ("z", "y")),
              (tg9, "xy", r"$\omega_z$", ("x", "y")))
    notes = []
    for i, (s, plane_, lab, (h, v)) in enumerate(panels):
        ax = fig.add_subplot(gs[0, i])
        w = _plane_vorticity(s, plane_)
        img = w if plane_ == "yz" else w.T
        lim = float(np.nanpercentile(np.abs(w), 99.5))
        im = ax.imshow(img, origin="lower", extent=[s[h][0], s[h][-1], s[v][0], s[v][-1]], cmap="RdBu_r", vmin=-lim,
                       vmax=lim, aspect="equal", interpolation="nearest")
        fig.colorbar(im, ax=ax, label=lab, pad=0.02, shrink=0.8)
        ax.set_xticks(ticks, names)
        ax.set_yticks(ticks, names)
        ax.set_xlabel(f"${h}$")
        ax.set_ylabel(f"${v}$")
        cut = {"yz": ("x", 0), "xy": ("z", 2)}[plane_]
        notes.append({"component": lab, "plane": f"{cut[0]} = {float(s['cut'][cut[1]]):.4f}",
                      "time": round(float(s["time"]), 3), "range_99.5pc": lim})
    axd, axe = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    path = HERE / "turbulence" / "reference" / "spectral_Re1600_512.gdiag"
    t, _, d, z = np.loadtxt(path, comments="#").T
    axd.plot(t, d, color="k", ls="--", lw=1.0, label="DNS $512^3$")
    axe.plot(t, z, color="k", ls="--", lw=1.0)
    cases = (("m0.1-hybrid-n64", "hybrid, $64^3$"), ("m0.1-hybrid-n128", "hybrid, $128^3$"),
             ("m0.1-weno-5-n128", "WENO5, $128^3$"), ("m0.1-weno-5-n256", "WENO5, $256^3$"))
    for k, (name, label) in enumerate(cases):
        hist = _turbulence_history(root / name)
        color, marker = f"C{k}", ("o", "s", "^", "D")[k]
        _paper_marked(axd, hist[:, 1], -np.gradient(hist[:, 2], hist[:, 1]), color, marker, label)
        _paper_marked(axe, hist[:, 1], hist[:, 3], color, marker, "_" + label)
    axd.set_ylabel(r"$-dK/dt$")
    axe.set_ylabel(r"$Z$")
    for ax in (axd, axe):
        ax.set_xlabel("$t$")
        ax.set_xlim(0.0, 20.0)
        ax.set_ylim(bottom=0.0)
        ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(4))
        ax.grid(alpha=0.3)
    fig.legend(*axd.get_legend_handles_labels(), loc="center", bbox_to_anchor=gs[1, 2].get_position(fig),
               bbox_transform=fig.transFigure, frameon=False, handlelength=2.2)
    fig.paper_notes = {"fields": notes, "re": 1600, "mach": 0.1, "dns": "spectral 512^3, High-Order CFD Workshop C3.5"}
    fig.savefig(out / "paper-tgv.png")
    plt.close(fig)


def fig_paper_sbli(out: Path, runs: Path) -> None:
    """Paper figure (issue #144), qualitative: the S4b interaction at Mach 2.28 and 8 deg (the planes of
    fig_sbli_fields, run sbli-m2p28-8 at t = 934, and its oracle JSON over 310 <= t <= 934). (a) numerical schlieren of
    the x-y plane at mid-span, (b) the streamwise velocity in the wall-parallel plane near 0.16 delta_0 with the
    reflected shock's apparent origin (dashed) and the inviscid impingement x_imp (dotted)."""
    import json  # noqa: PLC0415

    root = runs / "sbli"
    j = json.loads((root / "sbli-t300.json").read_text())
    s = _slices(root / "sbli-slices.npz")
    x, y, z = s["x"], s["y"], s["z"]
    d0, x_imp = j["delta0"], j["x_imp"]
    xm = (x > x_imp - 25.0) & (x < x_imp + 25.0)
    ym = y < 8.0
    fig = plt.figure(figsize=_paper_size(2.05), layout="constrained")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 0.025], height_ratios=[8.0, float(z[-1] - z[0]) + 0.1])
    ax = fig.add_subplot(gs[0, 0])
    sch = _schlieren(s["xy_r"].astype(float), x[1] - x[0], y[1] - y[0])
    ax.imshow(sch[np.ix_(xm, ym)].T, origin="lower", extent=[x[xm][0], x[xm][-1], y[ym][0], y[ym][-1]], cmap="gray",
              aspect="equal", vmin=0.0, vmax=1.0, interpolation="nearest")
    ax.set_ylabel("$y$")
    ax.tick_params(labelbottom=False)
    ax = fig.add_subplot(gs[1, 0], sharex=ax)
    im = ax.imshow(s["xz_u"][xm].T, origin="lower", extent=[x[xm][0], x[xm][-1], z[0], z[-1]], cmap="cividis",
                   aspect="equal", interpolation="nearest")
    fig.colorbar(im, cax=fig.add_subplot(gs[1, 1]), label=r"$u/U_\infty$")
    ax.axvline(x_imp, color="C1", ls=":", lw=1.2)
    ax.axvline(j["x_ref"], color="C1", ls="--", lw=1.2)
    ax.set_xlabel("$x$")
    ax.set_ylabel("$z$")
    fig.paper_notes = {"time": round(float(s["time"]), 2), "plane_xy_z": round(float(s["cut"][2]), 4),
                       "plane_xz_y": round(float(s["cut"][1]), 4),
                       "plane_xz_y_over_delta0": round(float(s["cut"][1]) / d0, 3), "delta0": d0, "x_imp": x_imp,
                       "x_ref": j["x_ref"], "l_int_over_delta0": j["l_int"] / d0,
                       "oracle_window": [round(j["t"][0], 1), round(j["t"][-1], 1)], "oracle_checkpoints": len(j["t"]),
                       "lengths": "x, y, z in units of the inflow delta_i (delta_0 = 1.81 delta_i at x_imp)"}
    fig.savefig(out / "paper-sbli.png")
    plt.close(fig)


def _channel_ev_series(work: Path, tw: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """The three series of fig_channel_m3_ev for one run, computed as there: (t, Re_tau) from the driving force smoothed
    over ~1/400 of the history with the wall density of each checkpoint interpolated in time; the checkpoints' (t,
    rho_w, T_1/T_w); the 50-unit windows' (t, Q_w/W) of the total-energy budget."""
    sys.path.insert(0, str(HERE / "turbulence"))
    import channel_wall_cells as cw  # noqa: PLC0415

    f, c = cw.history(work / "channel-forcing_history.dat"), cw.history(work / "channel-conservation_history.dat")
    rows, ratio = [], 1.0
    for t, tag in cw.checkpoints(work):
        lay, _, _, _ = cw.layers(work, tag)
        r1, _, _, t1 = lay[min(lay)]
        rows.append((t, float((r1 * t1).mean()) / tw, float((r1 * t1).mean() / r1.mean()) / tw))
        ratio = sum(float(u.sum()) for _, u, _, _ in lay.values()) / sum(float((r * u).sum()) for r, u, _, _ in lay.values())
    a = np.array(rows)
    w = max(1, len(f) // 400)
    sm = np.convolve(f[:, 2], np.ones(w) / w, "valid")
    ts = f[w // 2 : w // 2 + len(sm), 1]
    re_tau = np.column_stack([ts[::w], 4880.0 * np.sqrt(sm[::w] * np.interp(ts[::w], a[:, 0], a[:, 1]))])
    work_rate = np.interp(c[:, 1], f[:, 1], f[:, 2]) * c[:, 3] * ratio
    win = []
    for lo in range(0, int(c[-1, 1] + 1e-9), 50):
        m = (c[:, 1] > lo) & (c[:, 1] <= lo + 50.0)
        if m.sum() > 3:
            wr = float(work_rate[m].mean())
            win.append((lo + 25.0, (wr - np.polyfit(c[m, 1], c[m, 6], 1)[0]) / wr))
    return re_tau, a, np.array(win), f


def fig_paper_channel(out: Path, runs: Path) -> None:
    """Paper figure (issue #144): the Mach 3 channel with the wall model's eddy viscosity below h, 128 x 64 x 64, to
    t = 800 (the runs of fig_channel_m3_ev, the planes of fig_channel_fields, bottom row). (a-c) u/U_b at the last
    checkpoint of the h = 0.15 semi-local run: the x-y plane at mid-span, the wall-parallel plane at the matching height
    above the lower wall, the cross-flow plane, one colour scale; (d) Re_tau, (e) the first-cell T/T_w, (f) Q_w/W in
    50-unit windows against t for the three settings, the DNS dashed in (d); the legend below the plots."""
    root = runs / "channel"
    s = _slices(root / "channel-m3-slices.npz")
    x, y, z = s["x"], s["y"], s["z"]
    ub = np.nanmean(s["avg_u"])
    planes = ((s["xy_u"].T / ub, [x[0], x[-1], y[0], y[-1]], ("x", "y")),
              (s["xz_u"].T / ub, [x[0], x[-1], z[0], z[-1]], ("x", "z")),
              (s["yz_u"] / ub, [z[0], z[-1], y[0], y[-1]], ("z", "y")))
    lo, hi = np.nanpercentile(np.concatenate([p[0].ravel() for p in planes]), [0.5, 99.5])
    fig = plt.figure(figsize=_paper_size(4.5), layout="constrained")
    gs = fig.add_gridspec(3, 4, width_ratios=[1.0, 1.0, 1.0, 0.035], height_ratios=[0.8, 1.15, 1.5])
    for cell, (img, ext, (h, v)) in zip((gs[0, 0:3], gs[1, 0:2], gs[1, 2]), planes, strict=True):
        ax = fig.add_subplot(cell)
        im = ax.imshow(img, origin="lower", extent=ext, cmap="cividis", vmin=lo, vmax=hi, aspect="equal",
                       interpolation="nearest")
        ax.set_xlabel(f"${h}$")
        ax.set_ylabel(f"${v}$")
        if v == "y":
            ax.set_yticks([-1.0, 0.0, 1.0])
    fig.colorbar(im, cax=fig.add_subplot(gs[0:2, 3]), label=r"$u/U_b$")
    tw = 1.0 / (1.4 * 9.0)
    cases = (("m3-wm-g3-h15-sl-ev", "$h = 0.15$, semi-local", "o"), ("m3-wm-g3-ev", "3rd cell, classical", "s"),
             ("m3-wm-g3-h15-ev", "$h = 0.15$, classical", "^"))
    axd, axe, axf = fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[2, 1]), fig.add_subplot(gs[2, 2])
    notes = {}
    for k, (name, label, marker) in enumerate(cases):
        re_tau, a, win, f = _channel_ev_series(root / name, tw)
        color = f"C{k}"
        _paper_marked(axd, re_tau[:, 0], re_tau[:, 1], color, marker, label)
        _paper_marked(axe, a[:, 0], a[:, 2], color, marker, "_" + label)
        _paper_marked(axf, win[:, 0], win[:, 1], color, marker, "_" + label)
        notes[name] = {"t_last": float(a[-1, 0]), "rho_w_last": float(a[-1, 1]), "t1_tw_last": float(a[-1, 2]),
                       "qw_w_last_window": float(win[-1, 1]), "checkpoints": len(a)}
    axd.axhline(451.0, color="k", ls="--", lw=0.8, label="DNS")
    axe.axhline(1.0, color="k", lw=0.6)
    axf.axhline(1.0, color="k", lw=0.6)
    axd.set_ylabel(r"$Re_\tau$")
    axe.set_ylabel(r"$T_1/T_w$")
    axf.set_ylabel(r"$Q_w/W$")
    for ax in (axd, axe, axf):
        ax.set_xlabel("$t$")
        ax.set_xlim(0.0, 800.0)
        ax.xaxis.set_major_locator(mpl.ticker.MultipleLocator(200.0))
        ax.grid(alpha=0.3)
    fig.legend(*axd.get_legend_handles_labels(), loc="outside lower center", ncols=4, frameon=False, handlelength=1.8,
               columnspacing=1.0, handletextpad=0.4)
    fig.paper_notes = {"fields": {"case": "m3-wm-g3-h15-sl-ev", "time": round(float(s["time"]), 2),
                                  "plane_xy_z": round(float(s["cut"][2]), 4), "plane_xz_y": round(float(s["cut"][1]), 4),
                                  "plane_yz_x": round(float(s["cut"][0]), 4), "u_b": float(ub),
                                  "range_0.5_99.5pc": [float(lo), float(hi)]},
                       "runs": notes, "t_w": tw, "dns_re_tau": 451.0}
    fig.savefig(out / "paper-channel.png")
    plt.close(fig)


def _tbl_compare(runs: Path, case: str, stat: Path) -> dict:
    """tbl_oracle.py compare of one boundary-layer run over 180 < t <= 360 (as fig_tbl_m2p5_res), as a dict."""
    import json  # noqa: PLC0415

    sys.path.insert(0, str(HERE / "turbulence"))
    import tbl_oracle as to  # noqa: PLC0415

    work = runs / "tbl" / case
    if not work.exists():
        raise FileNotFoundError(work)
    with tempfile.TemporaryDirectory() as tmp:
        js = Path(tmp) / "tbl.json"
        to.compare(str(work), str(stat), 180.0001, str(js))
        return json.loads(js.read_text())


def fig_paper_tbl(out: Path, runs: Path) -> None:
    """Paper figure (issue #144): the Mach 2.5 boundary layer. (a) u/U_inf in the x-y plane at mid-span with the 99 %
    line of the spanwise average, (b) in the wall-parallel plane y = 0.29 delta_i (the planes of fig_tbl_fields: the
    60 delta_i box, t = 360); (c) C_f from the wall model's tau_w against x at delta_i/12 and delta_i/16 with the DNS at
    its station, (d) u+_VD against y+ at that station with the DNS (fig_tbl_m2p5_res: the 90 delta_i box,
    180 < t <= 360)."""
    sys.path.insert(0, str(HERE / "turbulence"))
    import tbl_oracle as to  # noqa: PLC0415

    s = _slices(runs / "tbl" / "tbl-m2p5-slices.npz")
    stat = HERE / "turbulence" / "reference" / "M2p5_Stat.txt"
    res = {lab: _tbl_compare(runs, case, stat) for case, lab in (("m2p5-wm-l90", r"$\delta_i/12$"),
                                                                 ("m2p5-wm-r16", r"$\delta_i/16$"))}
    _, d = to.read_stat(stat)
    x, y, z = s["x"], s["y"], s["z"]
    ym = y < 4.0
    lx = float(x[-1] - x[0])
    fig = plt.figure(figsize=_paper_size(3.55), layout="constrained")
    gs = fig.add_gridspec(3, 3, width_ratios=[1.0, 1.0, 0.025], height_ratios=[0.42, 0.55, 2.0])
    ax = fig.add_subplot(gs[0, 0:2])
    im = ax.imshow(s["xy_u"][:, ym].T, origin="lower", extent=[x[0], x[-1], y[ym][0], y[ym][-1]], cmap="cividis",
                   vmin=0.0, vmax=1.1, aspect="equal", interpolation="nearest")
    cs = ax.contour(x, y[ym], s["avg_u"][:, ym].T, levels=[0.99])  # drawn as lines: a contour set gets a colour map
    for seg in cs.allsegs[0]:
        ax.plot(seg[:, 0], seg[:, 1], color="w", lw=0.8)
    cs.remove()
    fig.colorbar(im, cax=fig.add_subplot(gs[0, 2]), label=r"$u/U_\infty$", ticks=[0.0, 1.0])
    ax.set_ylabel("$y$")
    ax.set_yticks([0.0, 4.0])
    ax.tick_params(labelbottom=False)
    ax = fig.add_subplot(gs[1, 0:2], sharex=ax)
    lo, hi = np.nanpercentile(s["xz_u"], [1.0, 99.0])
    im = ax.imshow(s["xz_u"].T, origin="lower", extent=[x[0], x[-1], z[0], z[-1]], cmap="cividis", vmin=lo, vmax=hi,
                   aspect="equal", interpolation="nearest")
    fig.colorbar(im, cax=fig.add_subplot(gs[1, 2]), label=r"$u/U_\infty$")
    ax.set_xlabel("$x$")
    ax.set_ylabel("$z$")
    ax.set_xlim(x[0] - 0.5 * (x[1] - x[0]), x[0] + lx + 0.5 * (x[1] - x[0]))
    axc, axd = fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[2, 1:3])
    facts = {}
    for k, (lab, j) in enumerate(res.items()):
        xs = np.array(j["x"])
        cf = np.array([np.nan if c is None else c for c in j["cf"]])
        ist = j["station"]
        ls = ("--", "-")[k]
        marker = ("s", "o")[k]
        _paper_marked(axc, xs, cf * 1e3, "C0", marker, lab, ls=ls)
        axd.semilogx(j["yplus"], j["uvd"], color="C0", ls=ls, lw=1.0, marker=marker, ms=2.5, mfc="white",
                     markevery=3, label=lab)
        facts[lab] = {"cf_station": cf[ist], "x_station": xs[ist], "re_theta_station": j["re_theta"][ist],
                      "cf_dns": j["cf_dns"], "re_theta_dns": j["re_dns"]}
    j = next(iter(res.values()))
    axc.plot([j["x"][j["station"]]], [j["cf_dns"] * 1e3], "ks", ms=4.0, label="DNS")
    axd.semilogx(d[1:, 2], d[1:, 24], "k-", lw=1.0, label="DNS")
    axc.set_xlabel(r"$x/\delta_i$")
    axc.set_ylabel(r"$C_f\times10^3$")
    axc.set_ylim(0.0, 3.5)
    axc.set_xlim(0.0, 90.0)
    axc.legend(loc="lower right", frameon=False)
    axd.set_xlim(1.0, 3000.0)
    axd.set_xlabel(r"$y^+$")
    axd.set_ylabel(r"$u^+_{VD}$")
    axd.legend(loc="upper left", frameon=False)
    for ax in (axc, axd):
        ax.grid(alpha=0.3)
    fig.paper_notes = {"fields": {"time": round(float(s["time"]), 2), "plane_xy_z": round(float(s["cut"][2]), 4),
                                  "plane_xz_y": round(float(s["cut"][1]), 4), "range_b_1_99pc": [lo, hi],
                                  "box": "60 x 6 x 6 delta_i at delta_i/12 (720 x 72 x 72)"},
                       "statistics": facts, "window": "180 < t <= 360"}
    fig.savefig(out / "paper-tbl.png")
    plt.close(fig)


def paper_figures() -> list:
    """The figures of the ADAM paper (issue #142, Part B), as `--style paper` draws them: the physical file name, the
    figure function (a docs figure, restyled, or a paper-only one), the docs file stem it saves, the page width, the
    height in inches, the panel titles and the colorbar labels (paper_style.Spec)."""
    from paper_style import Spec  # noqa: PLC0415

    rho = r"$\rho$"
    return [
        Spec("order-vortex", fig_vortex, "vortex", "text", 2.3,
             note="isentropic vortex: density (128^2, HLLC) and L1 error of four WENO5 schemes"),
        Spec("order-linear-waves", fig_order, "linear-wave-order", "text", 2.4,
             titles=["WENO5, flux splitting", "WENO5, HLLD"], note="MHD linear waves, one period"),
        Spec("orszag-tang", fig_orszag_tang_merged, "orszag-tang-merged", "full", 2.15,
             titles=[r"$\rho$, $128^2$", r"$p$, $128^2$", r"$\rho$, $32^2$ + refined box"],
             note="uniform 128^2 density and pressure; 32^2 + refined box density with blocks"),
        Spec("rotor", fig_rotor, "rotor", "text", 2.45),
        Spec("shock-cylinder-ib", fig_cylinder, "shock-cylinder", "text", 2.3),
        Spec("step-3d-amr", fig_step3d, "step-3d", "text", 2.9, scale=0.72,
             note="3-D Mach 3 forward-facing step, three realms, mid-z plane; run <runs>/step-3d",
             traced={"runs": ["medooza:/ifs/hpc/home/szaghi/adam-tests/i133/j8-3d-runtime-l0-l2-weno7 (final "
                              "checkpoint 000020304, t = 4)"],
                     "jobs": ["1369369 (st-J8, prod-gn, 2026-11-23 00:30-01:10)"], "run_commit": "0bcdf870",
                     "recorded_at": "b713f555 (#133 leg 1, #142 3-D step), paper text 95ffd728 (#142 Part C)",
                     "toolchain": "nvfortran 26.9, CUDA 12.9, HPC-X Open MPI (flume-fnl-nvf, iac_nvf fastlink)",
                     "device": "4 x NVIDIA A30", "scheme": "WENO7 flux splitting",
                     "caption": "t = 4; mid-z plane; runtime AMR h = 1/80 to 1/320; (a) density with blocks, "
                                "(b) log10|grad rho|"}),
        Spec("regrid-vortex", fig_regrid_runtime, "regrid-runtime", "full", 1.95, titles="keep",
             labels={"volume integrals through the regrids": ""}),
        Spec("blast-symmetry", fig_blast_symmetry, "mhd-blast-symmetry", "full", 2.3,
             legend={"loc": "center left", "bbox_to_anchor": (1.0, 0.5)},
             labels={"flux splitting, density": r"splitting, $\rho$", "flux splitting, $B_y$": "splitting, $B_y$",
                     "HLLD, density": r"HLLD, $\rho$", "bound of the HLLD run": "HLLD bound"},
             note="FNL runs"),
        Spec("star-isolated", fig_selfgravity_star, "selfgravity-star", "text", 4.4, cbar_labels=[rho]),
        Spec("star-isolated-amr", fig_selfgravity_star_amr, "selfgravity-star-amr", "text", 4.4, cbar_labels=[rho]),
        Spec("sink-particles", fig_sink_particles, "sink-particles", "text", 4.6),
        *paper_figures_144(),
    ]


# the n3f rerun of the Mach 3 channel (issue #144, Fig. 4): the build and the three runs, 2026-11-24
N3F_JOBS = ["1369653 (n3f-build: flume-fnl-nvf, plain iac_nvf; also the Mach 1.5 planes of channel-fields)",
            "1369654 (n3f-h15sl, m3-wm-g3-h15-sl-ev, and its planes)", "1369655 (n3f-3rd, m3-wm-g3-ev)",
            "1369658 (n3f-h15, m3-wm-g3-h15-ev)"]
N3F_COMMIT = "95ffd728 (develop; the tree of the working copy at 2026-11-23 23:39, no local Fortran change)"


def paper_figures_144() -> list:
    """The results figures of the paper regenerated in issue #144 (paper-only functions, fig_paper_*), with the
    provenance traced by hand: the run directories on medooza, their Slurm jobs, the commit that recorded the numbers the
    paper quotes, the toolchain and the device. The validation runs predate the reruns of #142 Part C."""
    from paper_style import Spec  # noqa: PLC0415

    t0camp = "medooza:/ifs/hpc/home/szaghi/adam-tests/i110/t0camp"
    oracle = "medooza:/ifs/hpc/home/szaghi/adam-tests/i121-s4/oracle"
    a30 = "4 x NVIDIA A30 (medooza)"
    nvf = "nvfortran 26.9, HPC-X Open MPI (FLUME FNL, flume-fnl-nvf)"
    return [
        Spec("rayleigh-taylor", fig_paper_rt, "paper-rt", "text", 3.05,
             note="single-mode Rayleigh-Taylor, density, top hydro (rt2d-nl), bottom MHD B_x = 0.1 (rt2d-mhd)",
             traced={"runs": ["<runs>/rt2d-nl", "<runs>/rt2d-mhd (make_doc_runs.sh group rt, re-run 2026-11-23 on "
                              "the WSL box: the runs behind the docs figure were not kept; run.info in each)"],
                     "recorded_at": "72202ab4 (the page gravity/rayleigh-taylor.md; growth rates of the N = 32, 64 "
                                    "runs, not of these)",
                     "toolchain": "gfortran 16.2.0 + Open MPI 5.0.11 (CPU, 2 ranks)", "device": "CPU",
                     "caption": "layers 2:1, interface width 0.01, g = 1, wavelength 0.5, seed 1e-2, N = 128, WENO5 "
                                "flux splitting, MHD with EGLM; times in paper_notes"}),
        Spec("taylor-green", fig_paper_tgv, "paper-tgv", "text", 3.6,
             note="Taylor-Green vortex Re 1600: vorticity of hybrid 128^3 (a-c); -dK/dt (d), enstrophy (e)",
             traced={"runs": [f"{t0camp}/runs-t2/m0.1-hybrid-n64", f"{t0camp}/runs-t2/m0.1-hybrid-n128",
                              f"{t0camp}/runs/m0.1-weno-5-n128", f"{t0camp}/runs/m0.1-weno-5-n256",
                              "medooza:/ifs/hpc/home/szaghi/adam-tests/i121-s4/runs-tgv/m0.1-hybrid-n128 (the "
                              "planes: tgv_cases_vis.txt, checkpoints at t ~ 4.2 and 9.4)",
                              f"{oracle}/tgv-t4-slices.npz, tgv-t9-slices.npz (field_slices.py, 2026-11-08)"],
                     "jobs": ["1359559 (WENO5 128^3)", "1359577-1359607 (WENO5 256^3, dev-gn chain)",
                              "1359595, 1359597 (hybrid 64^3, 128^3)", "1363453 (the planes' run)"],
                     "recorded_at": "f0dad436 (L2 errors against the DNS; histories); planes 8cedad8f",
                     "toolchain": nvf, "device": a30, "dates": "2026-10-30/31 (histories), 2026-11-08 (planes)",
                     "caption": "Mach 0.1; (a) omega_x at x ~ 0, t = 4.22; (b) omega_x at x ~ 0, t = 9.36; "
                                "(c) omega_z at z ~ pi, t = 9.36; each map its own symmetric range (99.5th "
                                "percentile); DNS 512^3 spectral (Wang et al. 2013)"}),
        Spec("channel", fig_paper_channel, "paper-channel", "text", 4.5,
             note="Mach 3 channel, eddy viscosity below h: u fields of the h = 0.15 semi-local run (a-c); Re_tau (d), "
                  "first-cell T/T_w (e), Q_w/W (f) of the three settings",
             traced={"runs": ["medooza:/ifs/hpc/home/szaghi/adam-tests/n3f/runs/m3-wm-g3-{h15-sl-ev,ev,h15-ev} "
                              "(channel_cases_t3_mach3_ev.txt to t = 200, then channel_cases_t3_mach3_ev800.txt to "
                              "t = 800, in one job each; rerun for #144, the runs of c40585e8 were not kept)",
                              "medooza:/ifs/hpc/home/szaghi/adam-tests/n3f/channel-m3-slices.npz (field_slices.py "
                              "--y -0.85, last checkpoint of m3-wm-g3-h15-sl-ev)"],
                     "jobs": N3F_JOBS, "run_commit": N3F_COMMIT,
                     "recorded_at": "the page turbulence/channel.md, rerun numbers (the first run was recorded at "
                                    "c40585e8)",
                     "toolchain": "nvfortran 26.9, CUDA 12.9, HPC-X Open MPI (flume-fnl-nvf, plain iac_nvf: device LTO)",
                     "device": a30,
                     "caption": "bulk Mach 3, Re 4880, 128 x 64 x 64; (a) x-y plane at mid-span, (b) wall-parallel "
                                "plane at the matching height h = 0.15 above the lower wall, (c) cross-flow plane, one "
                                "colour scale; (d) Re_tau with the wall density of each checkpoint, DNS 451 dashed; "
                                "(e) first-cell Favre T/T_w; (f) Q_w/W in 50-unit windows"}),
        Spec("boundary-layer", fig_paper_tbl, "paper-tbl", "text", 3.55,
             note="Mach 2.5 boundary layer: u fields (a, b), C_f (c), u+_VD (d)",
             traced={"runs": ["medooza:/ifs/hpc/home/szaghi/adam-tests/i119-tauw/runs/m2p5-wm-l90 (delta_i/12)",
                              "medooza:/ifs/hpc/home/szaghi/adam-tests/i119-r16/runs/m2p5-wm-r16 (delta_i/16)",
                              "medooza:/ifs/hpc/home/szaghi/adam-tests/i119-tbl/runs/m2p5-wm (the planes, 60 "
                              f"delta_i box, t = 360) via {oracle}/tbl-m2p5-slices.npz"],
                     "jobs": ["1361350, 1361353, 1361355, 1361356 (delta_i/12, i119-tauw)",
                              "1361853, 1361916, 1361965, 1362012, 1362077, 1362110, 1362169, 1362234, 1362292, "
                              "1362319 (delta_i/16)", "1361315-1361344 (the 60 delta_i box)"],
                     "recorded_at": "3e42957a (delta_i/16, C_f 2.306e-3 against 2.310e-3; delta_i/12 2.208e-3); "
                                    "planes 0e3fc60a",
                     "toolchain": nvf, "device": a30, "dates": "2026-11-05/06",
                     "caption": "(a) x-y plane at mid-span with the 99 % line of the spanwise average; (b) "
                                "wall-parallel plane y = 0.29 delta_i, its own colour range (1st-99th percentile); "
                                "(c) C_f from the wall model's tau_w, delta_i/12 dashed, delta_i/16 solid, DNS square "
                                "at its Re_theta; (d) u+_VD at that station; statistics over 180 < t <= 360"}),
        Spec("sbli", fig_paper_sbli, "paper-sbli", "text", 2.05,
             note="shock/boundary-layer interaction Mach 2.28, 8 deg, qualitative: schlieren (a), u near the wall (b)",
             traced={"runs": ["medooza:/ifs/hpc/home/szaghi/adam-tests/i121-s4/runs/sbli-m2p28-8 (checkpoint 73000, "
                              "t = 934.4)", f"{oracle}/sbli-slices.npz, sbli-t300.json (sbli_oracle.py compare, 50 "
                              "checkpoints 310 <= t <= 934)"],
                     "jobs": ["1362696 (S4b, prod-gn, 4 A30)"], "recorded_at": "0e3fc60a (S4b, L_int/delta_0 3.15)",
                     "toolchain": nvf, "device": a30, "dates": "2026-11-07/08",
                     "caption": "t = 934; (a) numerical schlieren, x-y plane at mid-span; (b) u/U_inf in the "
                                "wall-parallel plane y = 0.29 delta_i = 0.16 delta_0, dashed the reflected shock's "
                                "apparent origin x_ref, dotted x_imp = 60"}),
    ]


def main_paper(a: argparse.Namespace) -> int:
    """Draw the paper figures (`--style paper`): PDF and PNG per figure, and the manifest figures.json."""
    import paper_style  # noqa: PLC0415

    specs = paper_figures()
    if a.only and "paper" not in a.only:
        specs = [s for s in specs if s.name in a.only or s.saves in a.only or s.draw.__name__ in a.only]
    entries, skipped = [], {}
    for spec in specs:
        try:
            entries.append(paper_style.render(spec, a.out, a.runs, usetex=a.usetex))
            left = entries[-1].get("audit", [])
            print(f"{spec.name}: done" + (f" (audit: {'; '.join(left)})" if left else ""))
        except (FileNotFoundError, StopIteration, KeyError, IndexError, ValueError) as err:  # missing or partial runs
            print(f"{spec.name}: skipped ({err!r})")
            skipped[spec.name] = repr(err)
    path = paper_style.manifest(a.out, entries, HERE.parents[3], Path(__file__).resolve(), skipped)
    print(f"manifest: {path}")
    return 1 if skipped else 0


def main() -> int:
    """Draw the requested figures; report the missing data."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, required=True, help="output directory of the PNG files")
    ap.add_argument("--runs", type=Path, default=HERE, help="directory of the re-run MHD cases")
    ap.add_argument("--only", nargs="*", default=None, help="figures to draw (default: all)")
    ap.add_argument(
        "--theme",
        choices=THEMES,
        default="light",
        help="light: <name>.png on washi; dark: <name>-dark.png on silver ink; both (default: light)",
    )
    ap.add_argument(
        "--style",
        choices=("docs", "paper"),
        default="docs",
        help="docs: the documentation figures (default); paper: the paper's figures (PDF, PNG, figures.json)",
    )
    ap.add_argument("--usetex", action="store_true", help="paper: LaTeX text if latex, dvipng and gs are available")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    if a.style == "paper":
        return main_paper(a)
    only = a.only
    if only and "paper" in only:  # the docs versions of the paper's figures
        only = [n for n in only if n != "paper"] + [s.saves for s in paper_figures()] + ["orszag-tang"]
    status = 0
    for name, fn in FIGURES.items():
        if only and name not in only:
            continue
        for t in themes(a.theme):
            try:
                with theme(t):
                    fn(a.out, a.runs)
                print(f"{name}: done" + ("" if t == "light" else f" ({t})"))
            except (FileNotFoundError, StopIteration, KeyError) as err:
                print(f"{name}: skipped ({err!r})")
                status = 1
                break
    return status


if __name__ == "__main__":
    sys.exit(main())
