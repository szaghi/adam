#!/usr/bin/env python3
"""Render the Phase-2 Milestone G2 Saturn M0 shallow-water verification figures.

Reads the JSON summary written by `check_g2.py --json-out` (plus optional cross-backend JSON) and
writes light and dark figures (`--theme both` via `docs/scripts/figure_theme.py`):
  1. `<out>/saturn-m0-linear-growth.png` (+ `-dark.png`):
       (a) T2 spectral Chebyshev linear growth curves `gamma_m` (`c_gw = 1024 m/s`) vs FLUME M0
           `rsw-ec6` and `TENO6 + HLLC` growth rates at `m = 6` (`78.33N`) and `m = 10` (`60.50S`);
       (b) `north_hexagon_78N` (`m = 6`) >3 e-folding exponential growth fit;
       (c) `south_decagon_60S` (`m = 10`) >3 e-folding exponential growth fit.
  2. `<out>/saturn-m0-coarsening.png` (+ `-dark.png`):
       3-panel 100-Saturn-rotation wavenumber-vs-time modal FFT evolution `|u_{r,m}(t)|`
       (`m = 2..18`) for `north_hexagon_78N`, `south_decagon_60S`, and `south_subpolar_74S`,
       showing inverse-cascade coarsening from the fastest linear modes (`m = 9/10` north,
       `m = 15/16` south) to the saturated polygons (`m_sat`) and lack of low-`m` polygonal
       locking at `73.85 deg S`.
  3. `<out>/saturn-m0-polygons.png` (+ `-dark.png`):
       Top row (a-c): 100-Saturn-rotation potential-vorticity planforms `Q(x, y)` for
           `north_hexagon_78N`, `south_decagon_60S`, and `south_subpolar_74S` (`rsw-ec6` field with
           `rsw-ec6` solid and `TENO6 + HLLC` dashed jet-core PV contours);
       Bottom row (d-f): Early linear vs `[75, 100] T_Sat` saturated modal RMS amplitude spectra
           across `rsw-ec6` and `TENO6 + HLLC`, annotating `m_early -> m_sat` and `|Delta c_p|`.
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


def draw_linear(primary: dict[str, Any], secondary: dict[str, Any] | None, out: Path) -> None:
    """Render the 3-panel Milestone G2-L linear-stability benchmark figure."""
    t2 = primary["t2_linear_oracle"]
    lin = primary["linear"]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.0, 4.2))

    # Panel (a): T2 linear spectrum across m for the 3 presets + FLUME M0 symbols
    preset_meta = (
        ("north_hexagon_78N", r"North $78.33^\circ\mathrm{N}$ (T2)", PAPER_PALETTE[0]),
        ("south_decagon_60S", r"South $60.50^\circ\mathrm{S}$ (T2)", PAPER_PALETTE[1]),
        ("south_subpolar_74S", r"South $73.85^\circ\mathrm{S}$ (T2)", PAPER_PALETTE[3]),
    )
    for pname, lbl, col in preset_meta:
        spec_map = t2[pname]["spectrum_gamma_per_day"]
        ms = sorted(int(k) for k in spec_map)
        gs = [float(spec_map[str(m)]) for m in ms]
        ax1.plot(ms, gs, "-", lw=1.65, color=col, label=lbl)

    for pname, col, m_tar in (
        ("north_hexagon_78N", PAPER_PALETTE[0], 6),
        ("south_decagon_60S", PAPER_PALETTE[1], 10),
    ):
        if pname in lin and "rsw-ec6" in lin[pname]:
            r_ec = lin[pname]["rsw-ec6"]
            ax1.plot(
                m_tar,
                r_ec["gamma_per_day"],
                "o",
                ms=7.0,
                mfc="none",
                mew=1.8,
                mec=col,
                label=rf"RSW-EC6 ($m={m_tar}$: {100.0 * r_ec['gamma_rel_err']:.2f}%)",
            )
        wriem_k = "teno6-hllc" if "teno6-hllc" in lin.get(pname, {}) else "teno6-apc"
        if pname in lin and wriem_k in lin[pname]:
            r_te = lin[pname][wriem_k]
            ax1.plot(
                m_tar,
                r_te["gamma_per_day"],
                "^",
                ms=6.8,
                mfc="none",
                mew=1.6,
                mec=PAPER_PALETTE[2],
                label=rf"TENO6+HLLC ($m={m_tar}$: {100.0 * r_te['gamma_rel_err']:.2f}%)",
            )

    ax1.set_xlim(1.5, 20.5)
    ax1.set_ylim(-0.04, 1.38)
    ax1.set_xlabel(r"azimuthal wavenumber $m$", fontsize=8.4)
    ax1.set_ylabel(r"growth rate $\gamma_m$ ($\mathrm{day^{-1}}$)", fontsize=8.4)
    ax1.set_title(
        r"(a) Oblate RSW linear dispersion ($c_{\mathrm{gw}} = 1024\,\mathrm{m\,s^{-1}}$)",
        fontsize=8.7,
    )
    ax1.legend(fontsize=6.3, frameon=False, loc="upper right", ncol=1)
    ax1.grid(True, alpha=0.3)

    # Panels (b) and (c): >3 e-folding exponential fits for North m=6 and South m=10
    panel_specs = (
        (
            ax2,
            "north_hexagon_78N",
            6,
            (5.0, 14.5),
            r"(b) North $78.33^\circ\mathrm{N}$ ($m = 6$, $> 3$ $e$-foldings)",
        ),
        (
            ax3,
            "south_decagon_60S",
            10,
            (5.5, 19.5),
            r"(c) South $60.50^\circ\mathrm{S}$ ($m = 10$, $> 3$ $e$-foldings)",
        ),
    )
    for ax, pname, m_tar, (flo, fhi), title in panel_specs:
        p_lin = lin[pname]
        r_ec = p_lin["rsw-ec6"]
        rot_ec = np.asarray(r_ec["rotations"], dtype=float)
        t_ec = np.asarray(r_ec["time_s"], dtype=float)
        amp_ec = np.asarray(r_ec["amp_urm_mps"], dtype=float)
        lbl_ec = (
            rf"RSW-EC6 ($\gamma_{{{m_tar}}}={r_ec['gamma_per_day']:.4f}\,"
            r"\mathrm{d^{-1}}$)"
        )
        ax.semilogy(
            rot_ec,
            amp_ec,
            "-",
            lw=1.9,
            color=PAPER_PALETTE[0],
            label=lbl_ec,
        )
        wriem_k = "teno6-hllc" if "teno6-hllc" in p_lin else "teno6-apc"
        if wriem_k in p_lin:
            r_te = p_lin[wriem_k]
            lbl_te = (
                rf"TENO6+HLLC ($\gamma_{{{m_tar}}}={r_te['gamma_per_day']:.4f}\,"
                r"\mathrm{d^{-1}}$)"
            )
            ax.semilogy(
                np.asarray(r_te["rotations"], dtype=float)[::2],
                np.asarray(r_te["amp_urm_mps"], dtype=float)[::2],
                "o",
                ms=4.3,
                mfc="none",
                mew=1.3,
                mec=PAPER_PALETTE[1],
                label=lbl_te,
            )
        if (
            secondary is not None
            and pname in secondary.get("linear", {})
            and "rsw-ec6" in secondary["linear"][pname]
        ):
            r_sec = secondary["linear"][pname]["rsw-ec6"]
            lbl_sec = (
                rf"CPU RSW-EC6 ($\gamma_{{{m_tar}}}={r_sec['gamma_per_day']:.4f}\,"
                r"\mathrm{d^{-1}}$)"
            )
            ax.semilogy(
                np.asarray(r_sec["rotations"], dtype=float)[1::3],
                np.asarray(r_sec["amp_urm_mps"], dtype=float)[1::3],
                "^",
                ms=4.1,
                mfc="none",
                mew=1.15,
                mec=PAPER_PALETTE[2],
                label=lbl_sec,
            )
        fmask = (rot_ec >= flo) & (rot_ec <= fhi)
        if np.any(fmask):
            g_t2_s = float(t2[pname]["gamma_per_s"])
            t0_f = float(t_ec[fmask][0])
            a0_f = float(amp_ec[fmask][0])
            y_t2 = a0_f * np.exp(g_t2_s * (t_ec[fmask] - t0_f))
            ax.semilogy(
                rot_ec[fmask],
                y_t2,
                "--",
                lw=1.5,
                color=PAPER_PALETTE[3],
                label=(
                    rf"T2 oracle ($\gamma_{{{m_tar}}}^{{\mathrm{{T2}}}}="
                    rf"{t2[pname]['gamma_per_day']:.4f}\,\mathrm{{d^{{-1}}}}$)"
                ),
            )
        ax.axvspan(flo, fhi, color=PAPER_PALETTE[3], alpha=0.09)
        ax.set_xlim(-0.3, float(rot_ec[-1]) + 0.5)
        ax.set_ylim(0.45 * float(np.min(amp_ec)), 3.2 * float(np.max(amp_ec)))
        ax.set_xlabel(r"elapsed Saturn rotations $t / T_{\mathrm{Sat}}$", fontsize=8.4)
        ax.set_ylabel(
            rf"$m = {m_tar}$ radial wind $|u_{{r,{m_tar}}}|$ ($\mathrm{{m\,s^{{-1}}}}$)",
            fontsize=8.4,
        )
        ax.set_title(title, fontsize=8.7)
        ax.legend(fontsize=6.6, frameon=False, loc="lower right")
        ax.grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def draw_coarsening(data: dict[str, Any], out: Path) -> None:
    """Render the 3-panel 100-rotation modal FFT coarsening Hovmoller evolution."""
    nl = data["nonlinear"]
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.25))

    panels = (
        ("north_hexagon_78N", r"(a) North $78.33^\circ\mathrm{N}$ modal evolution"),
        ("south_decagon_60S", r"(b) South $60.50^\circ\mathrm{S}$ modal evolution"),
        ("south_subpolar_74S", r"(c) South $73.85^\circ\mathrm{S}$ modal evolution"),
    )
    m_vals = np.arange(2, 19, dtype=int)

    for ax, (pname, title) in zip(axes, panels, strict=True):
        p_nl = nl[pname]
        r_ec = p_nl["rsw-ec6"]
        r_te = p_nl.get("teno6-hllc") or p_nl.get("teno6-apc")
        rots = np.asarray(r_ec["rotations"], dtype=float)
        amp_mat = np.asarray([r_ec["amp_modes_mps"][str(m)] for m in m_vals], dtype=float)
        amp_norm = amp_mat / np.maximum(np.max(amp_mat, axis=0, keepdims=True), 1.0e-12)

        pcm = ax.pcolormesh(
            rots,
            m_vals,
            amp_norm,
            shading="auto",
            cmap="magma",
            vmin=0.0,
            vmax=1.0,
        )
        ax.plot(
            rots,
            np.asarray(r_ec["m_dom_traj"], dtype=float),
            "-",
            lw=1.7,
            color="white",
            label=rf"RSW-EC6 $m_{{\mathrm{{dom}}}}(t)$ ($\to {r_ec['m_sat']}$)",
        )
        if r_te is not None:
            ax.plot(
                np.asarray(r_te["rotations"], dtype=float)[::2],
                np.asarray(r_te["m_dom_traj"], dtype=float)[::2],
                "o",
                ms=3.6,
                mfc="none",
                mew=1.2,
                mec=PAPER_PALETTE[1],
                label=rf"TENO6+HLLC $m_{{\mathrm{{dom}}}}(t)$ ($\to {r_te['m_sat']}$)",
            )
        cb = fig.colorbar(pcm, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(r"$|u_{r,m}(t)| / \max_k |u_{r,k}(t)|$", fontsize=7.5)
        cb.ax.tick_params(labelsize=7.0)
        ax.set_yticks(range(2, 19, 2))
        ax.set_ylim(1.5, 18.5)
        ax.set_xlim(0.0, float(rots[-1]))
        ax.set_xlabel(r"elapsed Saturn rotations $t / T_{\mathrm{Sat}}$", fontsize=8.3)
        ax.set_ylabel(r"azimuthal wavenumber $m$", fontsize=8.3)
        ax.set_title(title, fontsize=8.6)
        ax.legend(
            fontsize=6.6,
            frameon=True,
            facecolor="black",
            framealpha=0.35,
            labelcolor="white",
            loc="upper right",
        )

    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def draw_polygons(data: dict[str, Any], out: Path) -> None:
    """Render the 2x3 Milestone G2-NL 100-rotation PV planforms and modal saturation spectra."""
    nl = data["nonlinear"]
    cmp_nl = data.get("nonlinear_scheme_comparison", {})
    t_rot = float(data.get("rotations_nl", 100.0))

    fig, axes = plt.subplots(2, 3, figsize=(13.2, 8.2))

    cols = (
        (
            "north_hexagon_78N",
            r"North $78.33^\circ\mathrm{N}$ (78N hexagon)",
            20.5,
            (8.5, 17.5),
            (12.3, 14.5),
        ),
        (
            "south_decagon_60S",
            r"South $60.50^\circ\mathrm{S}$ (60.5S decagon)",
            40.0,
            (25.0, 39.5),
            (32.5, 35.8),
        ),
        (
            "south_subpolar_74S",
            r"South $73.85^\circ\mathrm{S}$ (73.9S control)",
            25.5,
            (10.0, 23.5),
            (17.5, 20.0),
        ),
    )

    for idx, (pname, label, r_lim, (r_lo, r_hi), (rc_lo, rc_hi)) in enumerate(cols):
        ax_top = axes[0, idx]
        ax_bot = axes[1, idx]
        p_nl = nl[pname]
        r_ec = p_nl["rsw-ec6"]
        r_te = p_nl.get("teno6-hllc") or p_nl.get("teno6-apc")

        snap_ec = r_ec["snapshot_end"]
        x_mm = np.asarray(snap_ec["x_Mm"], dtype=float)
        y_mm = np.asarray(snap_ec["y_Mm"], dtype=float)
        xx, yy = np.meshgrid(x_mm, y_mm, indexing="ij")
        rr = np.hypot(xx, yy)
        pv_ec = np.asarray(snap_ec["pv_1e9"], dtype=float)

        pv_vis = np.where(rr <= r_lim, pv_ec, np.nan)
        ring_vals = pv_ec[(rr >= r_lo) & (rr <= r_hi)]
        vmin = float(np.percentile(ring_vals, 3.0))
        vmax = float(np.percentile(ring_vals, 97.0))
        if vmin >= vmax:
            vmin, vmax = float(np.min(ring_vals)), float(np.max(ring_vals) + 1.0e-6)

        pcm = ax_top.pcolormesh(
            xx,
            yy,
            np.clip(pv_vis, vmin, vmax),
            shading="auto",
            cmap="viridis",
            vmin=vmin,
            vmax=vmax,
        )
        q_core = float(np.median(pv_ec[(rr >= rc_lo) & (rr <= rc_hi)]))
        ax_top.contour(
            xx,
            yy,
            np.where(rr <= 0.96 * r_lim, pv_ec, np.nan),
            levels=[q_core],
            colors=["white"],
            linewidths=1.4,
        )
        if r_te is not None:
            snap_te = r_te["snapshot_end"]
            pv_te = np.asarray(snap_te["pv_1e9"], dtype=float)
            ax_top.contour(
                xx,
                yy,
                np.where(rr <= 0.96 * r_lim, pv_te, np.nan),
                levels=[q_core],
                colors=[PAPER_PALETTE[1]],
                linestyles=["--"],
                linewidths=1.25,
            )

        cb = fig.colorbar(pcm, ax=ax_top, fraction=0.046, pad=0.03)
        cb.set_label(r"$Q$ ($10^{-9}\,\mathrm{m^{-1}\,s^{-1}}$)", fontsize=7.5)
        cb.ax.tick_params(labelsize=7.0)
        ax_top.set_aspect("equal")
        ax_top.set_xlim(-r_lim, r_lim)
        ax_top.set_ylim(-r_lim, r_lim)
        ax_top.set_xlabel(r"stereographic $x$ (Mm)", fontsize=8.2)
        ax_top.set_ylabel(r"stereographic $y$ (Mm)", fontsize=8.2)
        panel_ltr_top = chr(ord("a") + idx)
        ax_top.set_title(
            rf"({panel_ltr_top}) {label} at $t = {t_rot:.0f}\,T_{{\mathrm{{Sat}}}}$",
            fontsize=8.4,
        )

        # Bottom row: early linear vs late saturated modal RMS spectrum across both schemes
        m_vals = np.arange(2, 19, dtype=int)
        early_ec = np.asarray(
            [float(r_ec["early_rms_spectrum_mps"][str(m)]) for m in m_vals], dtype=float
        )
        sat_ec = np.asarray(
            [float(r_ec["sat_rms_spectrum_mps"][str(m)]) for m in m_vals], dtype=float
        )
        ax_bot.bar(
            m_vals - 0.18,
            sat_ec,
            width=0.34,
            color=PAPER_PALETTE[0],
            alpha=0.88,
            label=(
                rf"RSW-EC6 sat. ($m_{{\mathrm{{sat}}}}={r_ec['m_sat']}$, "
                rf"$c_p={r_ec['cp_sat_dom_east_sys3_mps']:+.1f}$)"
            ),
        )
        if r_te is not None:
            sat_te = np.asarray(
                [float(r_te["sat_rms_spectrum_mps"][str(m)]) for m in m_vals],
                dtype=float,
            )
            ax_bot.bar(
                m_vals + 0.18,
                sat_te,
                width=0.34,
                color=PAPER_PALETTE[1],
                alpha=0.85,
                label=(
                    rf"TENO6+HLLC sat. ($m_{{\mathrm{{sat}}}}={r_te['m_sat']}$, "
                    rf"$c_p={r_te['cp_sat_dom_east_sys3_mps']:+.1f}$)"
                ),
            )
            ymax = float(max(np.max(sat_ec), np.max(sat_te), np.max(early_ec)))
        else:
            ymax = float(max(np.max(sat_ec), np.max(early_ec)))

        ax_bot.plot(
            m_vals,
            early_ec,
            "o--",
            ms=3.8,
            lw=1.3,
            color=PAPER_PALETTE[3],
            label=rf"early linear ($m_{{\mathrm{{lin}}}}={r_ec['m_early_dom']}$)",
        )
        if pname in cmp_nl:
            dcp = float(cmp_nl[pname]["cp_diff_at_m_ec6_mps"])
            ax_bot.text(
                0.97,
                0.70,
                rf"$|\Delta c_p| = {dcp:.2f}\,\mathrm{{m\,s^{{-1}}}}$",
                transform=ax_bot.transAxes,
                ha="right",
                va="top",
                fontsize=7.8,
            )

        panel_ltr_bot = chr(ord("d") + idx)
        ax_bot.set_xticks(range(2, 19, 2))
        ax_bot.set_xlim(1.3, 18.7)
        ax_bot.set_ylim(0.0, 1.46 * max(ymax, 0.1))
        ax_bot.set_xlabel(r"azimuthal wavenumber $m$", fontsize=8.2)
        ax_bot.set_ylabel(r"modal RMS $|u_{r,m}|$ ($\mathrm{m\,s^{-1}}$)", fontsize=8.2)
        ax_bot.set_title(
            rf"({panel_ltr_bot}) Modal coarsening: $m_{{\mathrm{{lin}}}}={r_ec['m_early_dom']} "
            rf"\to m_{{\mathrm{{sat}}}}={r_ec['m_sat']}$",
            fontsize=8.4,
        )
        ax_bot.legend(fontsize=6.5, frameon=False, loc="upper right")
        ax_bot.grid(True, axis="y", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def main() -> int:
    """Parse CLI arguments and render light/dark Saturn M0 Milestone G2 figures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--primary-json",
        type=Path,
        required=True,
        help="primary G2 JSON summary (e.g. FNL A30 full linear + nonlinear run)",
    )
    parser.add_argument(
        "--secondary-json",
        type=Path,
        default=None,
        help="optional secondary backend G2 JSON summary (e.g. CPU)",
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

    primary = json.loads(args.primary_json.read_text(encoding="utf-8"))
    secondary = (
        json.loads(args.secondary_json.read_text(encoding="utf-8"))
        if args.secondary_json is not None and args.secondary_json.exists()
        else None
    )
    args.out.mkdir(parents=True, exist_ok=True)
    out_lin = args.out / "saturn-m0-linear-growth.png"
    out_coarse = args.out / "saturn-m0-coarsening.png"
    out_poly = args.out / "saturn-m0-polygons.png"

    for t in themes(args.theme):
        with theme(t):
            if primary.get("linear"):
                draw_linear(primary, secondary, out_lin)
            if primary.get("nonlinear"):
                draw_coarsening(primary, out_coarse)
                draw_polygons(primary, out_poly)

    print(
        f"plot_g2_saturn_m0: wrote {out_lin.name}, {out_coarse.name} & "
        f"{out_poly.name} in {args.out} (theme={args.theme})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
