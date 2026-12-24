#!/usr/bin/env python3
"""Render low-Mach isentropic vortex dissipation & KE-retention figure (#186, 2.3).

Reads the JSON summary written by `check_step23.py --json-out <file>` and writes
`<out>/lowmach-vortex-compare.png` (plus `-dark.png` with `--theme both`, via
`docs/scripts/figure_theme.py`), showing:
  (a) Perturbation kinetic-energy retention `E_K(T) / E_K(0)` after 1 full
      advection period (`T = 1 / Ma`) on `64^2` vs. Mach number `Ma` for
      `hllc`, `hllc-thornber`, `hllc-apc` (with `teno-6` & `teno-5`), and
      `hybrid-kep-weno` (`teno-6`);
  (b) Normalized velocity-peak dissipation `(V_peak(0) - V_peak(T)) / V_peak(0)`
      vs. Mach number `Ma`, highlighting the `O(1/Ma)` acoustic damping of
      standard `hllc` against the Mach-uniform low-dissipation `hllc-apc` and
      `hllc-thornber` solvers.
"""

from __future__ import annotations

import argparse
import importlib
import json
import sys
from pathlib import Path
from typing import Any

import matplotlib as mpl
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
    """Render the two-panel low-Mach vortex comparison figure."""
    sweep = data["lowmach_vortex_sweep"]
    mkeys = sorted(sweep.keys(), key=lambda k: float(sweep[k]["mach"]), reverse=True)
    machs = np.asarray([float(sweep[k]["mach"]) for k in mkeys], dtype=float)

    series = [
        (
            "hllc_weno5",
            "weno-riemann: WENO5 + HLLC",
            "-s",
            palette[3],
            1.8,
        ),
        (
            "hllc_teno5",
            "weno-riemann: TENO5 + HLLC",
            "--v",
            palette[5] if len(palette) > 5 else palette[3],
            1.6,
        ),
        (
            "hllc_thornber_weno5",
            "weno-riemann: WENO5 + HLLC-Thornber",
            "--^",
            palette[2],
            1.8,
        ),
        (
            "hllc_apc_teno5",
            "weno-riemann: TENO5 + HLLC-APC",
            ":d",
            palette[4],
            1.7,
        ),
        (
            "hllc_apc_teno6",
            "weno-riemann: TENO6 + HLLC-APC",
            "-o",
            palette[1],
            2.1,
        ),
        (
            "hybrid_kep_teno6",
            "hybrid-kep-weno: KEEP-PE6 / TENO6",
            "-.*",
            palette[0],
            1.6,
        ),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 4.35))

    for key, label, style, color, lw in series:
        ke_ret = np.asarray(
            [100.0 * sweep[mk]["schemes"][key]["ke_retention"] for mk in mkeys],
            dtype=float,
        )
        vp_dis = np.maximum(
            np.asarray(
                [
                    100.0 * abs(sweep[mk]["schemes"][key]["vpeak_dissipation"])
                    for mk in mkeys
                ],
                dtype=float,
            ),
            1.0e-3,
        )
        ax1.semilogx(machs, ke_ret, style, lw=lw, ms=5.5, color=color, label=label)
        ax2.loglog(machs, vp_dis, style, lw=lw, ms=5.5, color=color, label=label)

    ax1.invert_xaxis()
    ax1.set_ylim(0.0, 103.0)
    ax1.set_xlabel(r"vortex & free-stream Mach number $\mathrm{Ma}$", fontsize=8.6)
    ax1.set_ylabel(r"perturbation KE retained $E_K(T)/E_K(0)$ [%]", fontsize=8.6)
    ax1.set_title(
        r"(a) Kinetic-energy retention after 1 period ($64^2$, $T = 1/\mathrm{Ma}$)",
        fontsize=9.3,
    )
    ax1.legend(fontsize=7.2, frameon=False, loc="lower left")
    ax1.grid(True, which="both", alpha=0.3)

    ax2.invert_xaxis()
    ax2.set_xlabel(r"vortex & free-stream Mach number $\mathrm{Ma}$", fontsize=8.6)
    ax2.set_ylabel(
        r"peak-velocity error $|V_0 - V_T|/V_0$ [%]", fontsize=8.6
    )
    ax2.set_title(
        r"(b) Velocity-peak dissipation scaling ($\geq 5\times$ gate)", fontsize=9.3
    )
    if "0.01" in sweep and "vpeak_dissipation_reduction_teno5_same_stencil" in sweep["0.01"]:
        red_t5 = sweep["0.01"]["vpeak_dissipation_reduction_teno5_same_stencil"]
        red_t6 = sweep["0.01"]["vpeak_dissipation_reduction_apc"]
        ax2.text(
            0.04,
            0.31,
            (
                rf"$\mathrm{{Ma}}=0.01$ reductions:"
                "\n"
                rf"• TENO5 APC vs TENO5 HLLC: {red_t5:.1f}$\times$"
                "\n"
                rf"• TENO6 APC vs WENO5 HLLC: {red_t6:.0f}$\times$"
            ),
            transform=ax2.transAxes,
            fontsize=7.3,
        )
    ax2.grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def main() -> int:
    """Parse CLI arguments and render light/dark low-Mach vortex PNGs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json",
        type=Path,
        required=True,
        help="JSON summary written by check_step23.py --json-out",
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
    mpl.use("Agg")
    ft = _load_figure_theme()
    data = json.loads(args.json.read_text(encoding="utf-8"))
    args.out.mkdir(parents=True, exist_ok=True)
    target = args.out / "lowmach-vortex-compare.png"
    for t in ft.themes(args.theme):
        with ft.theme(t):
            draw(data, target, list(ft.PAPER_PALETTE))
    print(f"plot_lowmach_vortex: wrote {target} (theme={args.theme})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
