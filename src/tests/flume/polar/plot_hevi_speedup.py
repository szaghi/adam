#!/usr/bin/env python3
"""Render light/dark vertical HEVI-IMEX verification & A30 speedup figures (#186 3.3).

Reads `s33_cpu.json` and `s33_fnl.json` written by `check_step33.py` and renders
`hevi-imex-speedup.png` and `hevi-imex-speedup-dark.png` following ADAM's sumi
washi light / silver-ink dark visual identity (`docs/BRAND.md`).
"""

from __future__ import annotations

import argparse
import json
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
        "ref": "#6E665C",
        "sponge_shade": "#D95F02",
    },
    "dark": {
        "suffix": "-dark",
        "bg": "#121417",
        "panel": "#1A1D22",
        "fg": "#E6E8EC",
        "grid": "#2C313A",
        "spine": "#8C93A0",
        "ref": "#9BA3B0",
        "sponge_shade": "#F6AD55",
    },
}


def render_theme(
    cpu_data: dict[str, Any],
    fnl_data: dict[str, Any],
    out_path: Path,
    theme_name: str,
) -> None:
    """Render one theme variant of the three-panel HEVI-IMEX verification figure."""
    th = THEMES[theme_name]
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.6), dpi=180)
    fig.patch.set_facecolor(th["bg"])

    for ax in axes:
        ax.set_facecolor(th["panel"])
        ax.grid(True, which="both", color=th["grid"], linewidth=0.6, alpha=0.8)
        for spine in ax.spines.values():
            spine.set_color(th["spine"])
        ax.tick_params(colors=th["fg"], which="both", labelsize=8.8)

    # Panel (a): Stiff acoustic-gravity temporal convergence (CFL_ac,z in [1, 8])
    ax0 = axes[0]
    ord_c = cpu_data["order"]
    ord_f = fnl_data.get("order")
    dts = np.asarray(ord_c["dts"], dtype=float)
    palette_ord = {
        "ars-232": ("#D95F02", "o", 2),
        "ars-343": ("#1B9E77", "^", 3),
    }
    for sch, (color, marker, order_ref) in palette_ord.items():
        errs = np.asarray(ord_c["schemes"][sch]["errors_p"], dtype=float)
        p_obs = float(ord_c["schemes"][sch]["p_obs"])
        ax0.loglog(
            dts,
            errs,
            marker=marker,
            markersize=5.8,
            linewidth=1.8,
            color=color,
            label=f"{sch} CPU ($p={p_obs:.2f}$)",
        )
        if ord_f is not None and sch in ord_f["schemes"]:
            f_errs = np.asarray(ord_f["schemes"][sch]["errors_p"], dtype=float)
            ax0.loglog(
                dts,
                f_errs,
                linestyle="none",
                marker="o",
                markersize=8.2,
                markerfacecolor="none",
                markeredgecolor=color,
                markeredgewidth=1.1,
                label=f"{sch} A30 FNL",
            )
        y_ref = errs[-1] * 0.68 * (dts / dts[-1]) ** order_ref
        ax0.loglog(
            dts,
            y_ref,
            linestyle="-.",
            linewidth=0.95,
            color=th["ref"],
            alpha=0.8,
        )
        ax0.text(
            dts[0] * 0.96,
            y_ref[0] * 0.72,
            rf"$\mathcal{{O}}(\Delta t^{order_ref})$",
            color=th["ref"],
            fontsize=8.0,
            ha="right",
        )
    ax0.set_xticks(dts)
    ax0.set_xticklabels([f"{d:.4f}".rstrip("0").rstrip(".") for d in dts], color=th["fg"], fontsize=8.5)
    ax0.xaxis.set_minor_formatter(plt.NullFormatter())
    ax0.set_title(
        r"(a) Stiff vertical AGW order ($\mathrm{CFL}_{\mathrm{ac},z} \in [0.5, 4.0]$)",
        color=th["fg"],
        fontsize=10.0,
        pad=8,
    )
    ax0.set_xlabel(r"time step $\Delta t$", color=th["fg"], fontsize=9.2)
    ax0.set_ylabel(
        r"relative $L_\infty(p)$ error at $T = 0.20$",
        color=th["fg"],
        fontsize=9.2,
    )
    leg0 = ax0.legend(
        loc="lower right",
        fontsize=7.6,
        framealpha=0.92,
        facecolor=th["panel"],
        edgecolor=th["spine"],
    )
    for txt in leg0.get_texts():
        txt.set_color(th["fg"])

    # Panel (b): Klemp sin^2 top vertical sponge reflection
    ax1 = axes[1]
    sp = fnl_data.get("sponge", cpu_data["sponge"])
    zc = np.asarray(sp["zc"], dtype=float)
    w_init = np.asarray(sp["w_init"], dtype=float) * 1.0e4
    w_lid = np.asarray(sp["w_lid"], dtype=float) * 1.0e4
    w_sp = np.asarray(sp["w_sponge"], dtype=float) * 1.0e4
    z_sp = float(sp["z_sponge_start"])
    ax1.axvspan(z_sp, float(zc[-1]) + 0.01, color=th["sponge_shade"], alpha=0.14)
    ax1.axvline(z_sp, color=th["ref"], linestyle="--", linewidth=1.0)
    ax1.plot(zc, w_init, color=th["ref"], linestyle=":", linewidth=1.3, label=r"$t = 0$ incident")
    ax1.plot(zc, w_lid, color="#2B6CB0", linewidth=1.4, alpha=0.85, label="rigid lid ($t = t_{\\mathrm{rt}}$)")
    ax1.plot(
        zc,
        w_sp,
        color="#C53030",
        linewidth=1.8,
        label=f"Klemp sponge ($R={sp['sponge_reflection_pct']:.3f}\\%$)",
    )
    ax1.set_title(
        r"(b) Top Klemp $\sin^2$ vertical sponge ($R \leq 1\%$)",
        color=th["fg"],
        fontsize=10.0,
        pad=8,
    )
    ax1.set_xlabel(r"altitude $z$", color=th["fg"], fontsize=9.2)
    ax1.set_ylabel(r"vertical velocity $10^4\,w$", color=th["fg"], fontsize=9.2)
    leg1 = ax1.legend(
        loc="upper right",
        fontsize=7.6,
        framealpha=0.92,
        facecolor=th["panel"],
        edgecolor=th["spine"],
    )
    for txt in leg1.get_texts():
        txt.set_color(th["fg"])

    # Panel (c): Wall-clock cost per physical Saturn hour vs. dx / dz (1 A30 FNL)
    ax2 = axes[2]
    sp_f = fnl_data["speedup"]
    sweep_f = sp_f["sweep"]
    ars = np.asarray(sp_f["aspect_ratios"], dtype=float)
    tags = [f"ar{int(round(a))}" for a in ars]
    y_exp = np.asarray(
        [float(sweep_f[t]["explicit_ssp33"]["wall_s_per_saturn_hour"]) for t in tags],
        dtype=float,
    )
    ax2.loglog(
        ars,
        y_exp,
        marker="s",
        markersize=5.6,
        linewidth=1.9,
        color="#C53030",
        label="explicit ssp-33",
    )
    hevi_styles = (
        ("ars-222", "#2B6CB0", "D"),
        ("ars-232", "#D95F02", "o"),
        ("ars-343", "#1B9E77", "^"),
    )
    for sch, col, mk in hevi_styles:
        y_h = np.asarray(
            [
                float(sweep_f[t]["hevi_schemes"][sch]["wall_s_per_saturn_hour"])
                for t in tags
            ],
            dtype=float,
        )
        sp20 = float(sp_f["hevi_schemes"][sch]["physical_speedup_vs_ssp33"])
        ax2.loglog(
            ars,
            y_h,
            marker=mk,
            markersize=5.8,
            linewidth=1.8,
            color=col,
            label=f"HEVI {sch} (${sp20:.1f}\\times$ @ 20)",
        )
    ax2.axvline(20.0, color=th["ref"], linestyle="--", linewidth=0.95, alpha=0.85)
    ax2.set_xticks(ars)
    ax2.set_xticklabels([f"{int(a)}" for a in ars], color=th["fg"], fontsize=8.8)
    ax2.minorticks_off()
    ax2.set_title(
        r"(c) A30 wall-clock / Saturn hour vs $\Delta x / \Delta z$",
        color=th["fg"],
        fontsize=10.0,
        pad=8,
    )
    ax2.set_xlabel(
        r"grid aspect ratio $\Delta x / \Delta z$ ($\Delta z = 3.5\,\mathrm{km}$)",
        color=th["fg"],
        fontsize=9.2,
    )
    ax2.set_ylabel(
        "wall-clock per physical Saturn hour [s]",
        color=th["fg"],
        fontsize=9.2,
    )
    leg2 = ax2.legend(
        loc="lower left",
        fontsize=7.3,
        framealpha=0.92,
        facecolor=th["panel"],
        edgecolor=th["spine"],
    )
    for txt in leg2.get_texts():
        txt.set_color(th["fg"])

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> int:
    """CLI entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-json", type=Path, required=True)
    parser.add_argument("--fnl-json", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--theme", choices=("light", "dark", "both"), default="both")
    args = parser.parse_args()

    cpu_data = json.loads(args.cpu_json.read_text(encoding="utf-8"))
    fnl_data = (
        json.loads(args.fnl_json.read_text(encoding="utf-8"))
        if args.fnl_json is not None and args.fnl_json.is_file()
        else cpu_data
    )
    themes = ("light", "dark") if args.theme == "both" else (args.theme,)
    for tname in themes:
        suf = THEMES[tname]["suffix"]
        out_file = args.out_dir / f"hevi-imex-speedup{suf}.png"
        render_theme(cpu_data, fnl_data, out_file, tname)
        print(f"plot_hevi_speedup: wrote {out_file}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
