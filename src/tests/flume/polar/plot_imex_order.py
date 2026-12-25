#!/usr/bin/env python3
"""Render light/dark SELAH IMEX temporal convergence figures for FLUME docs (#186 3.2).

Reads `s32_cpu.json` (and optional `s32_fnl.json`) written by `check_step32.py`
and writes `selah-imex-convergence.png` and `selah-imex-convergence-dark.png`
following ADAM's sumi washi light / silver-ink dark visual identity (`docs/BRAND.md`).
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
    },
    "dark": {
        "suffix": "-dark",
        "bg": "#121417",
        "panel": "#1A1D22",
        "fg": "#E6E8EC",
        "grid": "#2C313A",
        "spine": "#8C93A0",
        "ref": "#9BA3B0",
    },
}

PALETTE: dict[str, tuple[str, str, str]] = {
    "ars-222": ("#8C6D46", "s", "--"),
    "ars-232": ("#D95F02", "o", "-"),
    "ars-343": ("#1B9E77", "^", "-"),
    "ars-443": ("#66A61E", "v", "--"),
    "kc-ark-3": ("#7570B3", "D", ":"),
    "kc-ark-4": ("#2B6CB0", "P", "-"),
    "kc-ark-5": ("#C53030", "*", "-"),
}


def render_theme(
    cpu_data: dict[str, Any],
    fnl_data: dict[str, Any] | None,
    out_path: Path,
    theme_name: str,
) -> None:
    """Render one theme variant of the two-panel IMEX convergence figure."""
    th = THEMES[theme_name]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0), dpi=180)
    fig.patch.set_facecolor(th["bg"])

    panels = [
        (
            axes[0],
            np.asarray(cpu_data["dt_ode"], dtype=float),
            cpu_data["ode_convergence"],
            fnl_data["ode_convergence"] if fnl_data is not None else None,
            r"(a) Coupled 2x2 stiff-split ODE "
            r"($\lambda_{\mathrm{fast}} = -401.3,\ |\lambda_{\mathrm{fast}}|\Delta t \in [2.0, 16.1]$)",
        ),
        (
            axes[1],
            np.asarray(cpu_data["dt_pde"], dtype=float),
            cpu_data["pde_convergence"],
            fnl_data["pde_convergence"] if fnl_data is not None else None,
            r"(b) 1-D advection-diffusion PDE "
            r"($\mathrm{CFL}_{\mathrm{adv}} \leq 0.41,\ \mathrm{CFL}_\nu \in [1.0, 8.3]$)",
        ),
    ]

    for ax, dts, c_tbl, f_tbl, title in panels:
        ax.set_facecolor(th["panel"])
        ax.grid(True, which="both", color=th["grid"], linewidth=0.6, alpha=0.8)
        for spine in ax.spines.values():
            spine.set_color(th["spine"])
        ax.tick_params(colors=th["fg"], which="both", labelsize=9)

        for scheme, (color, marker, ls) in PALETTE.items():
            errs = np.asarray(c_tbl[scheme]["errors"], dtype=float)
            p_obs = float(c_tbl[scheme]["p_obs"])
            lbl = f"{scheme} ($p={p_obs:.2f}$)"
            ax.loglog(
                dts,
                errs,
                linestyle=ls,
                marker=marker,
                 markersize=5.5,
                linewidth=1.7,
                color=color,
                label=lbl,
            )
            if f_tbl is not None and scheme in f_tbl:
                f_errs = np.asarray(f_tbl[scheme]["errors"], dtype=float)
                ax.loglog(
                    dts,
                    f_errs,
                    linestyle="none",
                    marker="o",
                    markersize=8.0,
                    markerfacecolor="none",
                    markeredgecolor=color,
                    markeredgewidth=1.0,
                    alpha=0.85,
                )

        # Reference slopes O(dt^2), O(dt^3), O(dt^4)
        dt_ref = np.array([dts[-1], dts[0]], dtype=float)
        for order, anchor_scheme, scale, label_fac in (
            (2, "ars-232", 1.85, 1.22),
            (3, "kc-ark-3", 0.52, 0.52),
            (4, "kc-ark-4", 0.45, 0.50),
        ):
            e0 = float(c_tbl[anchor_scheme]["errors"][-1]) * scale
            y_ref = e0 * (dt_ref / dt_ref[0]) ** order
            ax.loglog(
                dt_ref,
                y_ref,
                linestyle="-.",
                linewidth=0.95,
                color=th["ref"],
                alpha=0.8,
            )
            ax.text(
                dt_ref[1] * 0.90,
                y_ref[1] * label_fac,
                rf"$\mathcal{{O}}(\Delta t^{order})$",
                color=th["ref"],
                fontsize=8,
                ha="right",
            )

        ax.set_title(title, color=th["fg"], fontsize=10.5, pad=8)
        ax.set_xlabel(r"time step $\Delta t$", color=th["fg"], fontsize=9.5)
        ax.set_ylabel(
            r"relative $L_\infty$ error at $T_{\mathrm{end}}$",
            color=th["fg"],
            fontsize=9.5,
        )
        leg = ax.legend(
            loc="lower right",
            fontsize=7.8,
            framealpha=0.92,
            facecolor=th["panel"],
            edgecolor=th["spine"],
        )
        for txt in leg.get_texts():
            txt.set_color(th["fg"])

    if fnl_data is not None:
        fig.suptitle(
            "SELAH IMEX Runge-Kutta steppers: "
            "CPU (solid markers) vs A30 OpenACC FNL (open circles)",
            color=th["fg"],
            fontsize=11.0,
            y=0.99,
        )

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
        else None
    )
    themes = ("light", "dark") if args.theme == "both" else (args.theme,)
    for tname in themes:
        suf = THEMES[tname]["suffix"]
        out_file = args.out_dir / f"selah-imex-convergence{suf}.png"
        render_theme(cpu_data, fnl_data, out_file, tname)
        print(f"plot_imex_order: wrote {out_file}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
