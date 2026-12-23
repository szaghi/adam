#!/usr/bin/env python3
"""Render the 1.5-layer cyclogeostrophic polar-jet balance figure for FLUME docs (#186, 1.3).

Reads the JSON summary produced by `check_step13.py --json-out <file>` and writes
`<out>/polar-jet-ic-balance.png` (and `<out>/polar-jet-ic-balance-dark.png` with `--theme both`,
via `docs/scripts/figure_theme.py`), showing:
  (a) Saturn North `78.33 deg N` hexagon jet + North Polar Vortex zonal wind `U(phi_pg)`
      (t=0 FLUME cells, 1-D spectral oracle, and t = 10 Saturn rotations) together with
      balanced layer thickness `H(phi_pg)`;
  (b) shallow-water potential vorticity `Q(phi_pg) = (f + zeta) / H` (highlighting the
      Rayleigh-Kuo inflection across 78.3 deg N) and radial-velocity residual
      `RMS(u_r) / U_0` over 10 Saturn rotations (`<< 5e-4` gate).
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
    """Render the three-panel polar-jet initial balance, PV profile, and 10-rotation figure."""
    prof = data["initial_oracle"]["profile_sample"]
    bal = data["balance_10rot"]
    fw = bal["final_wind_sample"]

    phi = np.asarray(prof["phi_deg"], dtype=float)
    ell = np.asarray(prof["ell_Mm"], dtype=float)
    u_fl = np.asarray(prof["u_flume"], dtype=float)
    u_or = np.asarray(prof["u_oracle"], dtype=float)
    h_fl = np.asarray(prof["h_flume_km"], dtype=float)
    h_or = np.asarray(prof["h_oracle_km"], dtype=float)
    pv_fl = np.asarray(prof["pv_flume"], dtype=float)

    phi_10 = np.asarray(fw["phi_deg"], dtype=float)
    u_10 = np.asarray(fw["u_10rot"], dtype=float)

    mask = (phi >= 66.0) & (phi <= 89.6) & (ell >= 0.6)
    mask10 = (phi_10 >= 66.0) & (phi_10 <= 89.6)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.4, 4.15))

    ax1.plot(
        phi[mask],
        u_or[mask],
        lw=1.8,
        color=PAPER_PALETTE[0],
        label=r"1-D oracle $U(\varphi_{\mathrm{pg}})$",
    )
    ax1.plot(
        phi[mask][::8],
        u_fl[mask][::8],
        linestyle="none",
        marker="o",
        ms=4.3,
        mfc="none",
        mew=1.2,
        mec=PAPER_PALETTE[2],
        label=r"FLUME $t = 0$ ($N = 256$)",
    )
    ax1.plot(
        phi_10[mask10][::5],
        u_10[mask10][::5],
        linestyle="none",
        marker="^",
        ms=4.2,
        mfc="none",
        mew=1.2,
        mec=PAPER_PALETTE[1],
        label=r"FLUME $t = 10\,T_{\mathrm{Sat}}$",
    )
    ax1.axvline(78.33, color="0.55", lw=0.8, ls=":")
    ax1.set_xlim(90.0, 66.0)
    ax1.set_ylim(-15.0, 185.0)
    ax1.set_xlabel(
        r"planetographic latitude $\varphi_{\mathrm{pg}}$ (deg N)", fontsize=8.4
    )
    ax1.set_ylabel(
        r"eastward zonal wind $U$ ($\mathrm{m\,s^{-1}}$)",
        fontsize=8.4,
        color=PAPER_PALETTE[0],
    )
    ax1.set_title("(a) Cyclogeostrophic wind & thickness", fontsize=9.1)
    ax1.grid(True, alpha=0.3)

    ax1_r = ax1.twinx()
    ax1_r.plot(
        phi[mask],
        h_or[mask],
        "--",
        lw=1.5,
        color=PAPER_PALETTE[3],
        label=r"balanced $H(\varphi_{\mathrm{pg}})$",
    )
    ax1_r.plot(
        phi[mask][::10],
        h_fl[mask][::10],
        linestyle="none",
        marker="s",
        ms=3.5,
        mfc=PAPER_PALETTE[3],
        mec=PAPER_PALETTE[3],
    )
    ax1_r.set_ylabel(r"layer thickness $H$ (km)", fontsize=8.4, color=PAPER_PALETTE[3])
    h_span = float(np.max(h_fl[mask]) - np.min(h_fl[mask]))
    ax1_r.set_ylim(
        float(np.min(h_fl[mask])) - 0.25 * h_span,
        float(np.max(h_fl[mask])) + 0.50 * h_span,
    )

    l1, lb1 = ax1.get_legend_handles_labels()
    l2, lb2 = ax1_r.get_legend_handles_labels()
    ax1.legend(l1 + l2, lb1 + lb2, fontsize=6.8, frameon=False, loc="upper right")

    ax2.plot(
        phi[mask],
        pv_fl[mask],
        lw=1.8,
        color=PAPER_PALETTE[2],
        label=r"FLUME $Q = (f_{\mathrm{cor}} + \zeta)/H$",
    )
    ax2.axvline(
        78.33,
        color="0.55",
        lw=0.9,
        ls=":",
        label=r"jet core $78.33^\circ\mathrm{N}$",
    )
    ax2.set_xlim(90.0, 66.0)
    pv_min = float(np.min(pv_fl[mask]))
    pv_max = float(np.max(pv_fl[mask]))
    pv_span = max(pv_max - pv_min, 1.0e-3)
    ax2.set_ylim(pv_min - 0.12 * pv_span, pv_max + 0.18 * pv_span)
    ax2.set_xlabel(
        r"planetographic latitude $\varphi_{\mathrm{pg}}$ (deg N)", fontsize=8.4
    )
    ax2.set_ylabel(
        r"potential vorticity $Q$ ($10^{-9}\,\mathrm{m^{-1}\,s^{-1}}$)",
        fontsize=8.4,
    )
    ax2.set_title("(b) Rayleigh-Kuo PV staircase", fontsize=9.1)
    ax2.legend(fontsize=7.1, frameon=False, loc="upper right")
    ax2.grid(True, alpha=0.3)

    rots = np.asarray(bal["rotations"], dtype=float)
    ur_rms = np.maximum(np.asarray(bal["ur_rms_over_u0"], dtype=float), 1.0e-16)
    ax3.semilogy(
        rots,
        ur_rms,
        "-o",
        lw=1.7,
        ms=4.3,
        color=PAPER_PALETTE[0],
        label=r"FLUME $\mathrm{RMS}(u_r) / U_0$ ($384^2$)",
    )
    ax3.axhline(
        5.0e-4,
        ls="--",
        lw=1.2,
        color=PAPER_PALETTE[1],
        label=r"Step 1.3 gate ($5\times 10^{-4}\,U_0$)",
    )
    ax3.set_xlim(-0.3, 10.4)
    ax3.set_ylim(1.0e-7, 2.5e-3)
    ax3.set_xlabel(r"elapsed Saturn rotations $t / T_{\mathrm{Sat}}$", fontsize=8.4)
    ax3.set_ylabel(r"radial velocity residual $\mathrm{RMS}(u_r) / U_0$", fontsize=8.4)
    ax3.set_title("(c) 10-rotation balance residual", fontsize=9.1)
    ax3.legend(fontsize=7.1, frameon=False, loc="lower right")
    ax3.grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def main() -> int:
    """Parse arguments and render light/dark polar-jet balance PNGs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json",
        type=Path,
        required=True,
        help="JSON written by check_step13.py --json-out",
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
    target = args.out / "polar-jet-ic-balance.png"
    for t in themes(args.theme):
        with theme(t):
            draw(data, target)
    print(f"plot_polar_jet_ic: wrote {target} (theme={args.theme})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
