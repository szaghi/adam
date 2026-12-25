#!/usr/bin/env python3
"""Render 3-D quadtree column AMR (`ratio = 4, nk = 120`) seam & reflux figure (#186, 3.1).

Reads the JSON summary produced by `check_step31.py --json-out <file>` and renders
`<out>/quadtree-column-seam-check.png` (plus `-dark.png` with `--theme both` via
`docs/scripts/figure_theme.py`), showing:
  (a) Horizontal mid-column slice `T(x, y, z_mid) - T_eq` at step 200 after the
      stratified thermal bubble has crossed the `2:1` horizontal seam corner
      `(x, y) = (3.2, 3.2)`, overlaid with the `ratio = 4` block mesh (`dx/dz = 20`
      coarse, `10` fine) and initial `t = 0` contour;
  (b) Diagonal vertical `(s, z)` cross-section across all `nk = 120` layers showing
      smooth `1:1` vertical continuity across the `2:1` horizontal seam at `x = y = 3.2`;
  (c) 200-step relative mass-conservation drift `|M(t) - M(0)| / M(0)` comparing
      `reflux = .true.` + `reflux_check = .true.` (round-off `<= 1e-14`),
      `reflux = .false.` negative control (`~1e-4`), and runtime regrid/coarsen
      (`frequency = 10`).
"""

from __future__ import annotations

import argparse
import importlib
import json
import sys
from pathlib import Path
from typing import Any

import matplotlib as mpl
from matplotlib import patches
import matplotlib.pyplot as plt
import numpy as np

DPI = 150


def _load_figure_theme() -> Any:
    """Import `docs/scripts/figure_theme.py` dynamically."""
    docs_scripts = Path(__file__).resolve().parents[4] / "docs" / "scripts"
    if str(docs_scripts) not in sys.path:
        sys.path.insert(0, str(docs_scripts))
    return importlib.import_module("figure_theme")


def draw(data: dict[str, Any], out: Path, palette: list[str]) -> None:
    """Render the three-panel 3-D quadtree column AMR verification figure."""
    seam = data["seam"]
    rg = data["regrid"]
    s0 = seam["slice_step0"]
    s200 = seam["slice_step200"]

    xg = np.asarray(s200["xg"], dtype=float)
    yg = np.asarray(s200["yg"], dtype=float)
    zc = np.asarray(s200["zc"], dtype=float)
    dt_xy_0 = np.asarray(s0["dT_xy"], dtype=float)
    dt_xy_200 = np.asarray(s200["dT_xy"], dtype=float)
    dt_diag_200 = np.asarray(s200["dT_diag"], dtype=float)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.2, 4.3))

    vmax_xy = max(float(np.max(np.abs(dt_xy_200))), 1.0e-3)
    im1 = ax1.pcolormesh(
        xg,
        yg,
        dt_xy_200.T,
        shading="nearest",
        cmap="RdBu_r",
        vmin=-vmax_xy,
        vmax=vmax_xy,
    )
    peak0 = float(np.max(dt_xy_0))
    if peak0 > 0.0:
        ax1.contour(
            xg,
            yg,
            dt_xy_0.T,
            levels=[0.25 * peak0, 0.65 * peak0],
            colors=[palette[4]],
            linestyles="--",
            linewidths=1.1,
        )
    dx_fine = min(b[4] for b in s200["boxes"])
    for bx in s200["boxes"]:
        is_fine = abs(bx[4] - dx_fine) < 1.0e-9
        rect = patches.Rectangle(
            (bx[0], bx[1]),
            bx[2],
            bx[3],
            fill=False,
            edgecolor=palette[0] if is_fine else palette[2],
            lw=1.35 if is_fine else 0.95,
            alpha=0.88,
        )
        ax1.add_patch(rect)
    cb1 = fig.colorbar(im1, ax=ax1, fraction=0.046, pad=0.03)
    cb1.set_label(r"$T - T_{\mathrm{eq}}$ (mid-z)", fontsize=7.8)
    cb1.ax.tick_params(labelsize=7.2)
    ax1.set_aspect("equal")
    ax1.set_xlim(0.0, float(data["grid"]["lx"]))
    ax1.set_ylim(0.0, float(data["grid"]["ly"]))
    ax1.set_xlabel("x", fontsize=8.5)
    ax1.set_ylabel("y", fontsize=8.5)
    ax1.set_title(
        f"(a) Horizontal slice z={s200['z_mid']:.2f} across 2:1 seam (step 200)",
        fontsize=8.9,
    )

    vmax_dz = max(float(np.max(np.abs(dt_diag_200))), 1.0e-3)
    im2 = ax2.pcolormesh(
        xg,
        zc,
        dt_diag_200.T,
        shading="nearest",
        cmap="RdBu_r",
        vmin=-vmax_dz,
        vmax=vmax_dz,
    )
    ax2.axvline(
        3.2,
        ls="-.",
        lw=1.4,
        color=palette[0],
        label="2:1 horizontal seam (dx/dz: 20 -> 10)",
    )
    cb2 = fig.colorbar(im2, ax=ax2, fraction=0.046, pad=0.03)
    cb2.set_label(r"$T - T_{\mathrm{eq}}$ (diagonal x=y)", fontsize=7.8)
    cb2.ax.tick_params(labelsize=7.2)
    ax2.set_xlim(1.2, 5.4)
    ax2.set_ylim(0.0, float(data["grid"]["lz"]))
    ax2.set_xlabel("diagonal coordinate x = y", fontsize=8.5)
    ax2.set_ylabel("z (nk = 120, 1:1 along seam)", fontsize=8.5)
    ax2.set_title(
        "(b) Vertical (x=y, z) column slice across 2:1 seam",
        fontsize=8.9,
    )
    ax2.legend(loc="upper left", fontsize=7.1, framealpha=0.9)

    steps = np.asarray(seam["steps"], dtype=float)
    m_on = np.maximum(np.asarray(seam["rel_mass_series"], dtype=float), 1.0e-17)
    m_off = np.maximum(
        np.asarray(seam["rel_mass_no_reflux_series"], dtype=float), 1.0e-17
    )
    m_rg = np.maximum(np.asarray(rg["rel_mass_series"], dtype=float), 1.0e-17)

    ax3.semilogy(
        steps,
        m_off,
        "--",
        lw=1.8,
        color=palette[3],
        label="static 2:1 seam, reflux = off",
    )
    ax3.semilogy(
        steps,
        m_on,
        "-",
        lw=2.0,
        color=palette[1],
        label=(
            f"static 2:1, reflux + cell check "
            f"(max {seam['reflux_check']['max_ulp']:.2f} ULP)"
        ),
    )
    ax3.semilogy(
        steps[: m_rg.size],
        m_rg,
        "-.",
        lw=1.8,
        color=palette[0],
        label=(
            f"runtime regrid/coarsen "
            f"(+{rg['total_refined']}/-{rg['total_coarsened']} blks)"
        ),
    )
    ax3.axhline(
        1.0e-13,
        ls=":",
        lw=1.2,
        color=palette[4],
        label="gate bound 1e-13",
    )
    ax3.set_ylim(3.0e-18, 1.0e-2)
    ax3.set_xlabel("step", fontsize=8.5)
    ax3.set_ylabel(r"relative mass drift $|M(t) - M_0| / M_0$", fontsize=8.5)
    ax3.set_title(
        "(c) 3-D quadtree column mass conservation & regrid",
        fontsize=8.9,
    )
    ax3.grid(True, which="major", alpha=0.32)
    ax3.legend(loc="center right", fontsize=6.9, framealpha=0.9)

    fig.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def main() -> int:
    """CLI entry point for rendering light/dark Step 3.1 figures."""
    mpl.use("Agg", force=True)
    mpl.rcParams["figure.facecolor"] = "#f3ede1"
    mpl.rcParams["savefig.facecolor"] = "#f3ede1"
    ft = _load_figure_theme()

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json",
        type=Path,
        required=True,
        help="Path to JSON summary from check_step31.py.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        required=True,
        help="Output directory (e.g. docs/public/flume).",
    )
    parser.add_argument(
        "--theme",
        choices=("light", "dark", "both"),
        default="both",
        help="Color theme variant(s) to render.",
    )
    args = parser.parse_args()

    data = json.loads(args.json.read_text(encoding="utf-8"))
    base = args.out_dir.resolve() / "quadtree-column-seam-check.png"
    for th in ft.themes(args.theme):
        with ft.theme(th):
            draw(data, base, list(ft.PAPER_PALETTE))
    print(f"plot_quadtree_column: wrote {base} (theme={args.theme})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
