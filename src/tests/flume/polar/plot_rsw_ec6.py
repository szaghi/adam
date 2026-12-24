#!/usr/bin/env python3
"""Render shallow-water `rsw-ec6` energy conservation & convergence figure (#186, 2.1).

Reads the JSON summary written by `check_step21.py --json-out <file>` and writes
`<out>/rsw-ec6-energy-convergence.png` (plus `-dark.png` with `--theme both`, via
`docs/scripts/figure_theme.py`), showing:
  (a) 1,000-step inviscid shallow-water co-rotating vortex-merging pair mechanical
      energy drift `|E(t) - E(0)| / E(0)` comparing `scheme_space = rsw-ec6`
      against 5th-order upwind `scheme_space = weno` (`weno-u-5` characteristic);
  (b) smooth traveling shallow-water Gaussian vortex L2 error convergence across
      `64^2 -> 128^2 -> 256^2` against the exact `O(dx^6)` slope.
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
import matplotlib.pyplot as plt

DOCS_SCRIPTS = Path(__file__).resolve().parents[4] / "docs" / "scripts"
sys.path.insert(0, str(DOCS_SCRIPTS))
from figure_theme import PAPER_PALETTE, theme, themes

DPI = 150


def draw(data: dict[str, Any], out: Path) -> None:
    """Render the two-panel `rsw-ec6` energy conservation and convergence figure."""
    vp = data["vortex_pair"]["schemes"]
    ec6 = vp["rsw-ec6"]
    weno = vp["weno"]
    conv_rows = data["convergence"]["rows"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.8, 4.3))

    steps_ec6 = np.asarray(ec6["steps"], dtype=float)
    de_ec6 = np.maximum(
        np.abs(np.asarray(ec6["rel_energy_signed"], dtype=float)), 1.0e-16
    )
    steps_weno = np.asarray(weno["steps"], dtype=float)
    de_weno = np.maximum(
        np.abs(np.asarray(weno["rel_energy_signed"], dtype=float)), 1.0e-16
    )
    dm_ec6 = np.maximum(np.asarray(ec6["rel_mass_abs"], dtype=float), 1.0e-16)

    ax1.semilogy(
        steps_weno[1:],
        de_weno[1:],
        "-s",
        lw=1.7,
        ms=4.8,
        color=PAPER_PALETTE[3],
        label=r"weno (weno-u-5 upwind): $|\Delta E_{\mathrm{mech}}|/E_0$",
    )
    ax1.semilogy(
        steps_ec6[1:],
        de_ec6[1:],
        "-o",
        lw=1.9,
        ms=5.2,
        color=PAPER_PALETTE[1],
        label=r"rsw-ec6 (split EC6): $|\Delta E_{\mathrm{mech}}|/E_0$",
    )
    ax1.semilogy(
        steps_ec6[1:],
        dm_ec6[1:],
        "--^",
        lw=1.4,
        ms=4.5,
        color=PAPER_PALETTE[2],
        label=r"rsw-ec6 mass drift $|\Delta M|/M_0$",
    )
    ax1.axhline(
        1.0e-11,
        ls=":",
        lw=1.3,
        color=PAPER_PALETTE[0],
        label=r"Step 2.1 energy gate ($10^{-11}$)",
    )
    ax1.set_xlim(0.0, 1030.0)
    ax1.set_ylim(3.0e-17, 1.0e-2)
    ax1.set_xlabel("time step (co-rotating RSW vortex merger)", fontsize=8.5)
    ax1.set_ylabel("relative conservation drift", fontsize=8.5)
    ax1.set_title(
        "(a) 1,000-step inviscid shallow-water energy conservation", fontsize=9.4
    )
    ax1.legend(fontsize=7.1, frameon=False, loc="center right")
    ax1.grid(True, which="both", alpha=0.3)

    n_arr = np.asarray([r["N"] for r in conv_rows], dtype=float)
    l2_h = np.asarray([r["l2_h"] for r in conv_rows], dtype=float)
    l2_q = np.asarray([r["l2_state"] for r in conv_rows], dtype=float)
    p_h = data["convergence"]["p_obs_h"]
    p_q = data["convergence"]["p_obs_state"]

    n_ref = np.geomspace(56.0, 288.0, 100)
    ref_line = l2_h[0] * 1.45 * ((n_ref / n_arr[0]) ** (-6.0))
    ax2.loglog(
        n_ref,
        ref_line,
        "--",
        lw=1.6,
        color=PAPER_PALETTE[0],
        label=r"reference slope $\mathcal{O}(\Delta x^6)$",
    )
    ax2.loglog(
        n_arr,
        l2_q,
        "-s",
        lw=1.8,
        ms=5.8,
        color=PAPER_PALETTE[2],
        label=rf"$L_2(h, hu, hv)$ ($p = {p_q[0]:.2f},\ {p_q[1]:.2f}$)",
    )
    ax2.loglog(
        n_arr,
        l2_h,
        "-o",
        lw=1.9,
        ms=5.8,
        color=PAPER_PALETTE[1],
        label=rf"$L_2(h)$ ($p = {p_h[0]:.2f},\ {p_h[1]:.2f}$)",
    )
    ax2.set_xticks([64.0, 128.0, 256.0])
    ax2.set_xticklabels([r"$64^2$", r"$128^2$", r"$256^2$"])
    ax2.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax2.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax2.set_xlim(54.0, 300.0)
    ax2.set_xlabel(r"grid resolution $N \times N$", fontsize=8.5)
    ax2.set_ylabel(r"$L_2$ error after one periodic transit ($T = 1$)", fontsize=8.5)
    ax2.set_title("(b) Traveling RSW vortex 6th-order accuracy (rsw-ec6)", fontsize=9.4)
    ax2.legend(fontsize=7.3, frameon=False, loc="upper right")
    ax2.grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def main() -> int:
    """Parse CLI arguments and render light/dark `rsw-ec6` verification PNGs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json",
        type=Path,
        required=True,
        help="JSON summary written by check_step21.py --json-out",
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
    target = args.out / "rsw-ec6-energy-convergence.png"
    for t in themes(args.theme):
        with theme(t):
            draw(data, target)
    print(f"plot_rsw_ec6: wrote {target} (theme={args.theme})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
