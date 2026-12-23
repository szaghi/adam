#!/usr/bin/env python3
"""Render the Phase-1 Milestone G1 polar-frame verification figure (`polar-frame.png`).

Reads the CPU (and optional FNL) JSON summaries written by `check_g1.py --json-out` and writes
`<out>/polar-frame.png` (plus `<out>/polar-frame-dark.png` under `--theme both` via
`docs/scripts/figure_theme.py`), showing:
  (a) 20-Saturn-rotation nonlinear `m = 6` polar hexagon potential-vorticity planform `Q(x, y)`
      in `Omega_hex` with overlaid rotated `Omega_int` PV contour showing phase coincidence;
  (b) Exponential growth of the `m = 6` radial-velocity harmonic `|u_{r,6}(t)|` across
      `Omega_hex` and `Omega_int` (CPU & FNL);
  (c) Raw vs System-III-translated `m = 6` vertex azimuth `theta_6(t)` over 20 Saturn rotations,
      demonstrating exact Galilean rotational covariance (`|Delta c_p| <= 0.05 m/s`).
"""

from __future__ import annotations

import argparse
import json
import math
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


def draw(cpu_data: dict[str, Any], fnl_data: dict[str, Any] | None, out: Path) -> None:
    """Render the three-panel G1 polar-frame invariance and m=6 hexagon figure."""
    hex_c = cpu_data["hex_frame"]
    int_c = cpu_data["int_frame"]
    snap_hex = hex_c["snapshot_end"]
    snap_int = int_c["snapshot_end"]

    x_mm = np.asarray(snap_hex["x_Mm"], dtype=float)
    y_mm = np.asarray(snap_hex["y_Mm"], dtype=float)
    xx, yy = np.meshgrid(x_mm, y_mm, indexing="ij")
    pv_hex = np.asarray(snap_hex["pv_1e9"], dtype=float)
    pv_int = np.asarray(snap_int["pv_1e9"], dtype=float)

    # Rotate Omega_int coordinates forward to Omega_hex at t_end:
    # theta_hex = theta_int + (Omega_int - Omega_hex) * t_end
    dtheta = (int_c["omega_frame"] - hex_c["omega_frame"]) * float(int_c["time_end_s"])
    c_rot = math.cos(dtheta)
    s_rot = math.sin(dtheta)
    xx_int_rot = c_rot * xx - s_rot * yy
    yy_int_rot = s_rot * xx + c_rot * yy

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.8, 4.25))

    r_mm = np.hypot(xx, yy)
    pv_plot = np.where(r_mm <= 21.5, pv_hex, np.nan)
    ring_vals = pv_hex[(r_mm >= 8.0) & (r_mm <= 17.5)]
    vmin = float(np.percentile(ring_vals, 3.0))
    vmax = float(np.percentile(ring_vals, 97.0))

    pcm = ax1.pcolormesh(
        xx,
        yy,
        np.clip(pv_plot, vmin, vmax),
        shading="auto",
        cmap="viridis",
        vmin=vmin,
        vmax=vmax,
    )
    q_jet_level = float(np.median(pv_hex[(r_mm >= 11.8) & (r_mm <= 13.2)]))
    ax1.contour(
        xx,
        yy,
        np.where(r_mm <= 20.0, pv_hex, np.nan),
        levels=[q_jet_level],
        colors=["white"],
        linewidths=1.5,
    )
    r_int = np.hypot(xx_int_rot, yy_int_rot)
    ax1.contour(
        xx_int_rot,
        yy_int_rot,
        np.where(r_int <= 20.0, pv_int, np.nan),
        levels=[q_jet_level],
        colors=[PAPER_PALETTE[1]],
        linestyles=["--"],
        linewidths=1.35,
    )
    cb = fig.colorbar(pcm, ax=ax1, fraction=0.046, pad=0.03)
    cb.set_label(r"$Q$ ($10^{-9}\,\mathrm{m^{-1}\,s^{-1}}$)", fontsize=7.8)
    cb.ax.tick_params(labelsize=7.3)
    ax1.set_aspect("equal")
    ax1.set_xlim(-19.5, 19.5)
    ax1.set_ylim(-19.5, 19.5)
    ax1.set_xlabel(r"stereographic $x$ (Mm)", fontsize=8.4)
    ax1.set_ylabel(r"stereographic $y$ (Mm)", fontsize=8.4)
    ax1.set_title(
        r"(a) $t = 20\,T_{\mathrm{Sat}}$ PV ($\Omega_{\mathrm{hex}}$ white, rot. $\Omega_{\mathrm{int}}$ dashed)",
        fontsize=8.7,
    )

    rot_h = np.asarray(hex_c["rotations"], dtype=float)
    rot_i = np.asarray(int_c["rotations"], dtype=float)
    ur_h = np.asarray(hex_c["amp_ur6_mps"], dtype=float)
    ur_i = np.asarray(int_c["amp_ur6_mps"], dtype=float)

    ax2.semilogy(
        rot_h,
        ur_h,
        "-",
        lw=1.9,
        color=PAPER_PALETTE[0],
        label=rf"CPU $\Omega_{{\mathrm{{hex}}}}$ ($\gamma_6={hex_c['gamma_per_day']:.3f}\,\mathrm{{d^{{-1}}}}$)",
    )
    ax2.semilogy(
        rot_i,
        ur_i,
        "o",
        ms=4.3,
        mfc="none",
        mew=1.25,
        mec=PAPER_PALETTE[1],
        label=rf"CPU $\Omega_{{\mathrm{{int}}}}$ ($\gamma_6={int_c['gamma_per_day']:.3f}\,\mathrm{{d^{{-1}}}}$)",
    )
    if fnl_data is not None:
        fh = fnl_data["hex_frame"]
        ax2.semilogy(
            np.asarray(fh["rotations"], dtype=float),
            np.asarray(fh["amp_ur6_mps"], dtype=float),
            "--",
            lw=1.4,
            color=PAPER_PALETTE[2],
            label=rf"FNL $\Omega_{{\mathrm{{hex}}}}$ ($\gamma_6={fh['gamma_per_day']:.3f}\,\mathrm{{d^{{-1}}}}$)",
        )
    t_fit = np.asarray(hex_c["time_s"], dtype=float)
    fit_mask = (rot_h >= 1.5) & (
        rot_h <= min(11.5, 0.65 * float(cpu_data["rotations"]))
    )
    if np.any(fit_mask):
        y_fit = np.exp(
            float(hex_c["gamma_fit_intercept"])
            + float(hex_c["gamma_per_s"]) * t_fit[fit_mask]
        )
        ax2.semilogy(
            rot_h[fit_mask],
            y_fit,
            ":",
            lw=1.4,
            color=PAPER_PALETTE[3],
            label="exponential fit window",
        )
    ax2.set_xlim(-0.4, float(cpu_data["rotations"]) + 0.6)
    ax2.set_ylim(
        0.5 * float(np.min(ur_h)),
        2.4 * float(np.max(ur_h)),
    )
    ax2.set_xlabel(r"elapsed Saturn rotations $t / T_{\mathrm{Sat}}$", fontsize=8.4)
    ax2.set_ylabel(
        r"$m = 6$ radial wind amplitude $|u_{r,6}|$ ($\mathrm{m\,s^{-1}}$)",
        fontsize=8.4,
    )
    ax2.set_title(r"(b) $m = 6$ normal-mode growth & saturation", fontsize=8.9)
    ax2.legend(fontsize=6.9, frameon=False, loc="lower right")
    ax2.grid(True, which="both", alpha=0.3)

    th_hex = np.asarray(hex_c["theta6_frame_deg"], dtype=float)
    th_int_raw = np.asarray(int_c["theta6_frame_deg"], dtype=float)
    th_int_tr = np.asarray(int_c["theta6_hex_translated_deg"], dtype=float)

    ax3.plot(
        rot_h,
        th_hex,
        "-",
        lw=1.9,
        color=PAPER_PALETTE[0],
        label=rf"$\Omega_{{\mathrm{{hex}}}}$ ($c_p={hex_c['cp_hex_translated_mps']:+.2f}\,\mathrm{{m\,s^{{-1}}}}$)",
    )
    ax3.plot(
        rot_i,
        th_int_raw,
        "--",
        lw=1.5,
        color=PAPER_PALETTE[3],
        label=rf"$\Omega_{{\mathrm{{int}}}}$ raw ($c_p={int_c['cp_frame_mps']:+.2f}\,\mathrm{{m\,s^{{-1}}}}$)",
    )
    ax3.plot(
        rot_i,
        th_int_tr,
        "o",
        ms=4.3,
        mfc="none",
        mew=1.25,
        mec=PAPER_PALETTE[1],
        label=rf"$\Omega_{{\mathrm{{int}}}}\to\Omega_{{\mathrm{{hex}}}}$ ($|\Delta c_p|={cpu_data['cp_abs_diff_mps']:.3f}$)",
    )
    if fnl_data is not None:
        fi = fnl_data["int_frame"]
        ax3.plot(
            np.asarray(fi["rotations"], dtype=float)[::2],
            np.asarray(fi["theta6_hex_translated_deg"], dtype=float)[::2],
            "^",
            ms=4.0,
            mfc="none",
            mew=1.15,
            mec=PAPER_PALETTE[2],
            label=r"FNL $\Omega_{\mathrm{int}}\to\Omega_{\mathrm{hex}}$",
        )
    all_th = np.concatenate([th_hex, th_int_raw, th_int_tr])
    th_span = max(float(np.max(all_th) - np.min(all_th)), 5.0)
    ax3.set_xlim(-0.4, float(cpu_data["rotations"]) + 0.6)
    ax3.set_ylim(
        float(np.min(all_th)) - 0.12 * th_span,
        float(np.max(all_th)) + 0.25 * th_span,
    )
    ax3.set_xlabel(r"elapsed Saturn rotations $t / T_{\mathrm{Sat}}$", fontsize=8.4)
    ax3.set_ylabel(r"$m = 6$ vertex azimuth $\theta_6(t)$ (deg)", fontsize=8.4)
    ax3.set_title(r"(c) Frame-translated vertex drift covariance", fontsize=8.9)
    ax3.legend(fontsize=6.8, frameon=False, loc="upper left")
    ax3.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def main() -> int:
    """Parse CLI arguments and render light/dark polar-frame verification figures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cpu-json",
        type=Path,
        required=True,
        help="CPU JSON summary written by check_g1.py",
    )
    parser.add_argument(
        "--fnl-json",
        type=Path,
        default=None,
        help="optional FNL JSON summary written by check_g1.py",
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
    cpu_data = json.loads(args.cpu_json.read_text(encoding="utf-8"))
    fnl_data = (
        json.loads(args.fnl_json.read_text(encoding="utf-8"))
        if args.fnl_json is not None and args.fnl_json.exists()
        else None
    )
    args.out.mkdir(parents=True, exist_ok=True)
    target = args.out / "polar-frame.png"
    for t in themes(args.theme):
        with theme(t):
            draw(cpu_data, fnl_data, target)
    print(f"plot_g1_polar_frame: wrote {target} (theme={args.theme})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
