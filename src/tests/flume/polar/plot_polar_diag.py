#!/usr/bin/env python3
"""Render light/dark Step 4.1 in-situ polar diagnostic verification figures (#186 4.1).

Reads `step41_cpu.json` and `step41_fnl.json` produced by `check_step41.py` and
renders `polar-fft-diagnostic-test.png` and `polar-fft-diagnostic-test-dark.png`
following ADAM's sumi washi light / silver-ink dark visual identity (`docs/BRAND.md`):
  (a) Azimuthal wavenumber spectrum `|u_theta,m|` (`m = 1..14`) at `78.33 deg N`
      showing exact `m = 6` and `m = 10` modal recovery and `< 10^-7` leakage floor;
  (b) Radial ring profile of `m = 6` and `m = 10` wave amplitudes across `7` rings
      vs exact analytic Gaussian wave envelope (CPU + NVIDIA A30 FNL);
  (c) Simultaneous vertex phase speeds `c_{p,6}(r)` and `c_{p,10}(r)` in `Omega_hex`
      and `Omega_int` across the polar annulus vs exact analytic curves;
  (d) Relative error audit across all Step 4.1 acceptance gates (`m = 6/10` amplitude,
      dual-frame phase speed, 3-D baroclinic Ertel PV `Q_E`, and 50-step GPU overhead).
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

THEMES: dict[str, dict[str, Any]] = {
    "light": {
        "suffix": "",
        "bg": "#F5F0E6",
        "panel": "#FAF7F0",
        "fg": "#1C1B19",
        "grid": "#D8D0C0",
        "spine": "#5C564E",
        "c_m6": "#B8332A",
        "c_m10": "#1F6E8C",
        "c_cpu": "#5C564E",
        "c_gate": "#8A3B12",
    },
    "dark": {
        "suffix": "-dark",
        "bg": "#121417",
        "panel": "#1A1D22",
        "fg": "#E6E8EC",
        "grid": "#2C313A",
        "spine": "#8C93A0",
        "c_m6": "#F26B5B",
        "c_m10": "#4FC3F7",
        "c_cpu": "#A0AEC0",
        "c_gate": "#F6AD55",
    },
}


def exact_envelope(
    r_m: np.ndarray, r_ref: float, w_r: float, z_m: float
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate exact analytic `m = 6` and `m = 10` azimuthal amplitudes at `(r_m, z_m)`."""
    l_z = 2.40e5
    rc2 = (0.20 * r_ref) ** 2
    r2 = r_m * r_m
    tap = (r2 / (r2 + rc2)) ** 6
    g_env = tap * np.exp(-(((r_m - r_ref) / w_r) ** 2))
    a6 = 18.0 * g_env * (1.0 + 0.25 * (z_m / l_z))
    a10 = 9.5 * g_env * (1.0 - 0.15 * (z_m / l_z))
    return a6, a10


def render_theme(
    cpu_data: dict[str, Any],
    fnl_data: dict[str, Any],
    out_path: Path,
    theme_name: str,
) -> None:
    """Render one theme variant of the 2x2 Step 4.1 verification figure."""
    th = THEMES[theme_name]
    fnl_u = fnl_data["unit"]
    cpu_u = cpu_data["unit"]
    summ_fnl = fnl_u["summary"]
    summ_cpu = cpu_u["summary"]
    rows_fnl = fnl_u["final_ik1_rows"]
    rows_cpu = cpu_u["final_ik1_rows"]

    fig, axes = plt.subplots(2, 2, figsize=(13.4, 8.8), dpi=180)
    fig.patch.set_facecolor(th["bg"])
    for ax in axes.ravel():
        ax.set_facecolor(th["panel"])
        for spine in ax.spines.values():
            spine.set_color(th["spine"])
        ax.tick_params(colors=th["fg"], which="both", labelsize=8.8)
        ax.grid(True, color=th["grid"], linewidth=0.6, alpha=0.75)

    # Panel (a): Modal spectrum at central ring ir == 4 (78.33 deg N)
    ax0 = axes[0, 0]
    ir_mid = 4
    m_vals = np.array(
        [int(r["m"]) for r in rows_fnl if int(r["ir"]) == ir_mid and int(r["m"]) >= 1]
    )
    amp_fnl = np.array(
        [r["amp_utheta"] for r in rows_fnl if int(r["ir"]) == ir_mid and int(r["m"]) >= 1]
    )
    amp_cpu = np.array(
        [r["amp_utheta"] for r in rows_cpu if int(r["ir"]) == ir_mid and int(r["m"]) >= 1]
    )
    z_ik1 = float(next(r["z"] for r in rows_fnl if int(r["ir"]) == ir_mid))
    r_mid = float(next(r["r"] for r in rows_fnl if int(r["ir"]) == ir_mid))
    ex6_mid, ex10_mid = exact_envelope(
        np.array([r_mid]), summ_fnl["r_ref_m"], summ_fnl["w_r_m"], z_ik1
    )

    ax0.semilogy(
        m_vals,
        np.maximum(amp_cpu, 1.0e-12),
        "s",
        ms=7.0,
        mfc="none",
        mec=th["c_cpu"],
        mew=1.5,
        label="CPU (gfortran 16.2)",
    )
    ax0.semilogy(
        m_vals,
        np.maximum(amp_fnl, 1.0e-12),
        "o",
        ms=5.2,
        color=th["c_m6"],
        label="FNL GPU (A30 OpenACC)",
    )
    ax0.semilogy(
        [6, 10], [ex6_mid[0], ex10_mid[0]], "*", ms=11.0, color=th["c_m10"], label="Exact analytic"
    )
    ax0.set_xticks(m_vals)
    ax0.set_ylim(1.0e-10, 1.0e2)
    ax0.set_xlabel("Azimuthal wavenumber $m$", color=th["fg"], fontsize=9.5)
    ax0.set_ylabel(
        r"Modal amplitude $|\hat{u}_{\lambda,m}|$ [$\mathrm{m\,s^{-1}}$]",
        color=th["fg"],
        fontsize=9.5,
    )
    ax0.set_title(
        r"(a) Azimuthal Fourier spectrum at $78.33^\circ\mathrm{N}$",
        color=th["fg"],
        fontsize=10.2,
        fontweight="bold",
    )
    leg0 = ax0.legend(loc="upper right", fontsize=8.1, facecolor=th["panel"], edgecolor=th["spine"])
    for txt in leg0.get_texts():
        txt.set_color(th["fg"])

    # Panel (b): Radial envelope recovery across rings
    ax1 = axes[0, 1]
    r_rings = np.array([r["r"] for r in rows_fnl if int(r["m"]) == 6])
    a6_fnl = np.array([r["amp_utheta"] for r in rows_fnl if int(r["m"]) == 6])
    a10_fnl = np.array([r["amp_utheta"] for r in rows_fnl if int(r["m"]) == 10])
    r_fine = np.linspace(float(r_rings.min()) * 0.98, float(r_rings.max()) * 1.02, 200)
    ex6_f, ex10_f = exact_envelope(r_fine, summ_fnl["r_ref_m"], summ_fnl["w_r_m"], z_ik1)

    ax1.plot(r_fine * 1.0e-6, ex6_f, "-", lw=2.0, color=th["c_m6"], label="Exact $m = 6$ envelope")
    ax1.plot(r_rings * 1.0e-6, a6_fnl, "o", ms=6.0, color=th["c_m6"], label="FNL GPU $m = 6$")
    ax1.plot(
        r_fine * 1.0e-6, ex10_f, "--", lw=2.0, color=th["c_m10"], label="Exact $m = 10$ envelope"
    )
    ax1.plot(r_rings * 1.0e-6, a10_fnl, "D", ms=5.5, color=th["c_m10"], label="FNL GPU $m = 10$")
    ax1.set_xlabel(r"Stereographic radius $r$ [$10^3\ \mathrm{km}$]", color=th["fg"], fontsize=9.5)
    ax1.set_ylabel(
        r"Recovered $|\hat{u}_{\lambda,m}(r)|$ [$\mathrm{m\,s^{-1}}$]", color=th["fg"], fontsize=9.5
    )
    ax1.set_title(
        "(b) Multi-ring modal amplitude recovery", color=th["fg"], fontsize=10.2, fontweight="bold"
    )
    leg1 = ax1.legend(
        loc="lower center", fontsize=8.0, ncol=2, facecolor=th["panel"], edgecolor=th["spine"]
    )
    for txt in leg1.get_texts():
        txt.set_color(th["fg"])

    # Panel (c): Dual-frame vertex phase speed c_p in Omega_hex and Omega_int
    ax2 = axes[1, 0]
    s_rings = np.array([r["s_cyl"] for r in rows_fnl if int(r["m"]) == 6])
    cp6_hex = np.array([r["cp_hex_utheta"] for r in rows_fnl if int(r["m"]) == 6])
    cp6_int = np.array([r["cp_int_utheta"] for r in rows_fnl if int(r["m"]) == 6])
    cp10_hex = np.array([r["cp_hex_utheta"] for r in rows_fnl if int(r["m"]) == 10])
    cp10_int = np.array([r["cp_int_utheta"] for r in rows_fnl if int(r["m"]) == 10])

    om6 = summ_fnl["cp6_ref_hex_ms"] / summ_fnl["s_ref_m"]
    om10 = summ_fnl["cp10_ref_hex_ms"] / summ_fnl["s_ref_m"]
    d_om = (2.0 * math.pi / 38363.01) - (2.0 * math.pi / 38018.0)

    ax2.plot(r_rings * 1.0e-6, om6 * s_rings, "-", lw=1.8, color=th["c_m6"])
    ax2.plot(
        r_rings * 1.0e-6,
        cp6_hex,
        "o",
        ms=5.8,
        color=th["c_m6"],
        label=r"$m=6$ in $\Omega_{\mathrm{hex}}$",
    )
    ax2.plot(r_rings * 1.0e-6, (om6 + d_om) * s_rings, ":", lw=1.8, color=th["c_m6"])
    ax2.plot(
        r_rings * 1.0e-6,
        cp6_int,
        "^",
        ms=6.0,
        color=th["c_m6"],
        label=r"$m=6$ in $\Omega_{\mathrm{int}}$",
    )

    ax2.plot(r_rings * 1.0e-6, om10 * s_rings, "-", lw=1.8, color=th["c_m10"])
    ax2.plot(
        r_rings * 1.0e-6,
        cp10_hex,
        "s",
        ms=5.5,
        color=th["c_m10"],
        label=r"$m=10$ in $\Omega_{\mathrm{hex}}$",
    )
    ax2.plot(r_rings * 1.0e-6, (om10 + d_om) * s_rings, ":", lw=1.8, color=th["c_m10"])
    ax2.plot(
        r_rings * 1.0e-6,
        cp10_int,
        "v",
        ms=6.0,
        color=th["c_m10"],
        label=r"$m=10$ in $\Omega_{\mathrm{int}}$",
    )

    ax2.axhline(0.0, color=th["spine"], lw=0.8, ls="--")
    ax2.set_xlabel(r"Stereographic radius $r$ [$10^3\ \mathrm{km}$]", color=th["fg"], fontsize=9.5)
    ax2.set_ylabel(
        r"Vertex phase speed $c_{p,m}$ [$\mathrm{m\,s^{-1}}$]", color=th["fg"], fontsize=9.5
    )
    ax2.set_title(
        r"(c) Dual-frame phase drift ($\Omega_{\mathrm{hex}}$ & $\Omega_{\mathrm{int}}$)",
        color=th["fg"],
        fontsize=10.2,
        fontweight="bold",
    )
    leg2 = ax2.legend(
        loc="center right", fontsize=7.8, ncol=2, facecolor=th["panel"], edgecolor=th["spine"]
    )
    for txt in leg2.get_texts():
        txt.set_color(th["fg"])

    # Panel (d): Gate error margin audit (normalized by gate ceiling, log scale)
    ax3 = axes[1, 1]
    labels = [
        r"$|\hat{u}_6|$ rel. err." + "\n" + r"($\leq 10^{-6}$)",
        r"$|\hat{u}_{10}|$ rel. err." + "\n" + r"($\leq 10^{-6}$)",
        r"$|\Delta c_{p,6}|$ [$\mathrm{m\,s^{-1}}$]" + "\n" + r"($\leq 10^{-4}$)",
        r"$|\Delta c_{p,10}|$ [$\mathrm{m\,s^{-1}}$]" + "\n" + r"($\leq 10^{-4}$)",
        r"Ertel $Q_E$ ($m=6$)" + "\n" + r"($\leq 10^{-6}$)",
    ]
    cpu_vals = [
        summ_cpu["err_amp_m6"],
        summ_cpu["err_amp_m10"],
        max(summ_cpu["err_cp6_hex_ms"], summ_cpu["err_cp6_int_ms"]),
        max(summ_cpu["err_cp10_hex_ms"], summ_cpu["err_cp10_int_ms"]),
        summ_cpu["err_pv6"],
    ]
    fnl_vals = [
        summ_fnl["err_amp_m6"],
        summ_fnl["err_amp_m10"],
        max(summ_fnl["err_cp6_hex_ms"], summ_fnl["err_cp6_int_ms"]),
        max(summ_fnl["err_cp10_hex_ms"], summ_fnl["err_cp10_int_ms"]),
        summ_fnl["err_pv6"],
    ]
    gates = [1.0e-6, 1.0e-6, 1.0e-4, 1.0e-4, 1.0e-6]
    xpos = np.arange(len(labels))
    width = 0.34

    ax3.bar(
        xpos - width / 2,
        cpu_vals,
        width,
        color=th["c_cpu"],
        alpha=0.88,
        label="CPU (gfortran 16.2)",
    )
    ax3.bar(
        xpos + width / 2,
        fnl_vals,
        width,
        color=th["c_m6"],
        alpha=0.90,
        label="FNL GPU (A30 OpenACC)",
    )
    for idx, g_lim in enumerate(gates):
        ax3.hlines(g_lim, idx - 0.42, idx + 0.42, colors=th["c_gate"], linestyles="--", lw=1.8)

    ov_fnl = fnl_data["overhead"]["overhead_pct"]
    ax3.set_yscale("log")
    ax3.set_ylim(1.0e-10, 1.0e-2)
    ax3.set_xticks(xpos)
    ax3.set_xticklabels(labels, fontsize=8.0, color=th["fg"])
    ax3.set_ylabel("Measured error (dashed = gate limit)", color=th["fg"], fontsize=9.5)
    ax3.set_title(
        f"(d) Step 4.1 verification margins (A30 50-step overhead: {ov_fnl:+.2f}% "
        + r"$\leq 1\%$)",
        color=th["fg"],
        fontsize=10.0,
        fontweight="bold",
    )
    leg3 = ax3.legend(loc="upper right", fontsize=8.1, facecolor=th["panel"], edgecolor=th["spine"])
    for txt in leg3.get_texts():
        txt.set_color(th["fg"])

    fig.suptitle(
        "FLUME Step 4.1: In-Situ Polar Azimuthal FFT, Dual-Frame Phase Speed "
        "& 3-D Ertel PV Verification",
        color=th["fg"],
        fontsize=11.8,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.962))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    """CLI entry point for rendering light and dark Step 4.1 figures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-json", type=Path, required=True)
    parser.add_argument("--fnl-json", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--theme", choices=("light", "dark", "both"), default="both")
    args = parser.parse_args()

    cpu_data = json.loads(args.cpu_json.read_text(encoding="utf-8"))
    fnl_data = json.loads(args.fnl_json.read_text(encoding="utf-8"))
    themes = ("light", "dark") if args.theme == "both" else (args.theme,)
    for t_name in themes:
        suffix = THEMES[t_name]["suffix"]
        out_file = args.out_dir / f"polar-fft-diagnostic-test{suffix}.png"
        render_theme(cpu_data=cpu_data, fnl_data=fnl_data, out_path=out_file, theme_name=t_name)
        print(f"Wrote {out_file}")


if __name__ == "__main__":
    main()
