#!/usr/bin/env python3
"""Render barotropic RSW biharmonic hyperviscosity decay figure for FLUME docs (#186, 1.2).

Reads the checkpoint time series measured by `check_step12.py --json-out <file>` and writes
`<out>/baro-hypervisc-decay.png` (plus `<out>/baro-hypervisc-decay-dark.png` with `--theme both`,
via `docs/scripts/figure_theme.py`), showing:
  (a) normalised Fourier shear-mode amplitude `A(t) / A(0)` versus scaled hyperviscous time
      `tau = nu_4 * |k|^4 * t` for 1-D wavenumbers `k = 4, 8, 16` and the 45-deg 2-D diagonal
      mode `(k_x, k_y) = (4, 4)` collapsing onto `exp(-tau)`;
  (b) measured numerical damping rate `gamma_num(|k|)` versus `|k|` across the 256x dynamic range
      at fixed `nu_4 = 1e-4` (with relative error `< 0.7%`, well inside the `1%` gate).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
mpl.rcParams["figure.facecolor"] = "#f3ede1"
mpl.rcParams["savefig.facecolor"] = "#f3ede1"
import matplotlib.pyplot as plt  # noqa: E402

DOCS_SCRIPTS = Path(__file__).resolve().parents[4] / "docs" / "scripts"
sys.path.insert(0, str(DOCS_SCRIPTS))
from figure_theme import PAPER_PALETTE, theme, themes  # noqa: E402

DPI = 150


def draw(data: dict[str, Any], out: Path) -> None:
    """Render the two-panel biharmonic hyperviscosity verification figure."""
    hv = data["hyperviscosity"]
    nu4 = float(hv["nu4"])
    modes = hv["modes"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.3))

    tau_grid = np.linspace(0.0, 1.05, 300)
    ax1.plot(
        tau_grid,
        np.exp(-tau_grid),
        lw=1.8,
        color=PAPER_PALETTE[0],
        label=r"exact $\exp(-\nu_4 |\mathbf{k}|^4 t)$",
    )

    style_specs = (
        ("k4", "o", PAPER_PALETTE[1], r"1-D $k = 4$ ($|\mathbf{k}|^4 = 256$)"),
        (
            "k2d_4_4",
            "D",
            PAPER_PALETTE[3],
            r"2-D $(k_x,k_y)=(4,4)$ ($|\mathbf{k}|^4 = 1024$)",
        ),
        ("k8", "s", PAPER_PALETTE[2], r"1-D $k = 8$ ($|\mathbf{k}|^4 = 4096$)"),
        ("k16", "^", PAPER_PALETTE[4], r"1-D $k = 16$ ($|\mathbf{k}|^4 = 65536$)"),
    )

    kmags: list[float] = []
    gammas: list[float] = []
    rel_errs_pct: list[float] = []

    for key, marker, color, label in style_specs:
        m = modes[key]
        k4 = float(m["k4"])
        times = np.asarray(m["times"], dtype=float)
        ratios = np.asarray(m["ratios"], dtype=float)
        tau = nu4 * k4 * times
        ax1.plot(
            tau,
            ratios,
            linestyle="none",
            marker=marker,
            ms=5.6,
            mfc="none",
            mew=1.5,
            mec=color,
            label=label,
        )
        kmags.append(float(m["k_mag"]))
        gammas.append(float(m["gamma_num"]))
        rel_errs_pct.append(float(m["rate_rel_err"]) * 100.0)

    ax1.set_xlim(-0.03, 1.05)
    ax1.set_ylim(0.32, 1.04)
    ax1.set_xlabel(
        r"scaled hyperviscous time $\tau = \nu_4 |\mathbf{k}|^4 t$", fontsize=8.5
    )
    ax1.set_ylabel(
        r"normalised shear amplitude $\hat{u}(t) / \hat{u}(0)$", fontsize=8.5
    )
    ax1.set_title(
        r"(a) Universal collapse onto $\exp(-\nu_4 |\mathbf{k}|^4 t)$", fontsize=9.5
    )
    ax1.legend(fontsize=7.3, frameon=False, loc="upper right")
    ax1.grid(True, alpha=0.3)

    k_line = np.geomspace(3.3, 19.0, 200)
    ax2.loglog(
        k_line,
        nu4 * (k_line**4),
        lw=1.8,
        color=PAPER_PALETTE[0],
        label=rf"exact $\gamma = \nu_4 |\mathbf{{k}}|^4$ ($\nu_4 = {nu4:.0e}$)",
    )
    for (key, marker, color, _), km, gm, err_pct in zip(
        style_specs, kmags, gammas, rel_errs_pct, strict=True
    ):
        tag = f"{key}: {err_pct:.2f}% err"
        ax2.loglog(
            [km],
            [gm],
            linestyle="none",
            marker=marker,
            ms=6.5,
            mfc=color,
            mec=color,
            label=tag,
        )

    ax2.set_xlim(3.3, 19.5)
    ax2.set_ylim(8.0e-3, 1.3e1)
    ax2.set_xlabel(r"wavenumber magnitude $|\mathbf{k}|$", fontsize=8.5)
    ax2.set_ylabel(
        r"measured decay rate $\gamma_{\mathrm{num}}$ ($\mathrm{s}^{-1}$)", fontsize=8.5
    )
    ax2.set_title(
        r"(b) $k^4$ scaling and 2-D rotational isotropy ($< 0.7\%$ err)", fontsize=9.5
    )
    ax2.legend(fontsize=7.3, frameon=False, loc="upper left")
    ax2.grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def main() -> int:
    """Parse arguments and render light/dark hyperviscosity decay PNGs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json",
        type=Path,
        required=True,
        help="JSON file written by check_step12.py --json-out",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parents[4] / "docs" / "public" / "flume",
        help="output directory (default: docs/public/flume)",
    )
    parser.add_argument(
        "--theme",
        choices=("light", "dark", "both"),
        default="both",
        help="theme to render (default: both)",
    )
    args = parser.parse_args()
    data = json.loads(args.json.read_text(encoding="utf-8"))
    args.out.mkdir(parents=True, exist_ok=True)
    target = args.out / "baro-hypervisc-decay.png"
    for t in themes(args.theme):
        with theme(t):
            draw(data, target)
    print(f"plot_hypervisc: wrote {target} (theme={args.theme})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
