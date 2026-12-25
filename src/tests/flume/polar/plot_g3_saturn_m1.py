#!/usr/bin/env python3
"""Render light/dark Milestone G3 Saturn M1 HEVI-IMEX verification figures (#186 G3).

Reads `g3_cpu.json` and `g3_fnl.json` produced by `check_g3.py` and renders
`saturn-m1-hevi.png` and `saturn-m1-hevi-dark.png` following ADAM's sumi
washi light / silver-ink dark visual identity (`docs/BRAND.md`):
  (a) 3-D baroclinic thermal-wind `(r, z)` cross-section (`10 bar -> 0.1 mbar`,
      `nk = 120`) at `t = 10` Saturn rotations (`v_theta(r, z)` filled contours +
      `t = 0` initial dashed contours + thermal-wind temperature anomaly);
  (b) 10-Saturn-rotation vertical velocity balance holding `w_rms(t) / U_0 <= 10^-3`
      (CPU + A30 FNL, volume-weighted and mass-weighted) at `CFL_ac,z >= 10`;
  (c) 3-level horizontal-only quadtree AMR (`ratio = 4`, `L = 2, 3, 4`, `91` blocks)
      central-face / Ducros sensor map (`0.00% <= 2%` false WENO tripping);
  (d) Explicit `runge-kutta-ssp-33` vs HEVI `ars-343` wall-clock time per Saturn
      rotation and net physical-time GPU speedup (`>= 5x`).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import matplotlib.patches as mpatches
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
        "cmap_jet": "YlOrRd",
        "contour0": "#1C1B19",
        "lvl_colors": {0: "#C7BFA8", 1: "#66A61E", 2: "#1B9E77"},
    },
    "dark": {
        "suffix": "-dark",
        "bg": "#121417",
        "panel": "#1A1D22",
        "fg": "#E6E8EC",
        "grid": "#2C313A",
        "spine": "#8C93A0",
        "ref": "#9BA3B0",
        "cmap_jet": "magma",
        "contour0": "#E6E8EC",
        "lvl_colors": {0: "#4A5568", 1: "#68D391", 2: "#38B2AC"},
    },
}


def render_theme(
    cpu_data: dict[str, Any],
    fnl_data: dict[str, Any],
    out_path: Path,
    theme_name: str,
) -> None:
    """Render one theme variant of the 2x2 Saturn M1 G3 verification figure."""
    th = THEMES[theme_name]
    primary = fnl_data if "balance" in fnl_data else cpu_data
    bal = primary["balance"]
    plt_d = bal["plot"]

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.2), dpi=180)
    fig.patch.set_facecolor(th["bg"])

    for ax in axes.ravel():
        ax.set_facecolor(th["panel"])
        for spine in ax.spines.values():
            spine.set_color(th["spine"])
        ax.tick_params(colors=th["fg"], which="both", labelsize=8.8)

    # Panel (a): (r, z) thermal-wind cross-section (10 bar -> 0.1 mbar)
    ax0 = axes[0, 0]
    r_mm = np.asarray(plt_d["r_mm"], dtype=float)
    z_km = np.asarray(plt_d["z_km"], dtype=float)
    vth0 = np.asarray(plt_d["vth0_rz_mps"], dtype=float).T
    vthf = np.asarray(plt_d["vthf_rz_mps"], dtype=float).T
    rr, zz = np.meshgrid(r_mm, z_km, indexing="xy")

    levels_v = np.linspace(0.0, max(115.0, float(np.max(vthf)) * 1.02), 17)
    cf = ax0.contourf(rr, zz, np.maximum(vthf, 0.0), levels=levels_v, cmap=th["cmap_jet"])
    c_levels = [25.0, 50.0, 75.0, 100.0]
    ax0.contour(
        rr,
        zz,
        vth0,
        levels=c_levels,
        colors=th["contour0"],
        linestyles="--",
        linewidths=0.95,
        alpha=0.85,
    )
    ax0.contour(
        rr,
        zz,
        vthf,
        levels=c_levels,
        colors="#2B6CB0" if theme_name == "light" else "#63B3ED",
        linestyles="-",
        linewidths=1.05,
    )
    ax0.axhline(0.50 * float(z_km[-1]), color="#D95F02", linestyle=":", linewidth=1.1)
    cb = fig.colorbar(cf, ax=ax0, pad=0.02, fraction=0.046)
    cb.ax.tick_params(colors=th["fg"], labelsize=8.0)
    cb.set_label(r"$v_\theta(r, z)$ [$\mathrm{m\,s^{-1}}$]", color=th["fg"], fontsize=8.8)
    ax0.set_xlabel("Stereographic radius $r$ [Mm]", color=th["fg"], fontsize=9.4)
    ax0.set_ylabel(
        "Altitude $z$ [km] ($10\\,\\mathrm{bar} \\to 0.1\\,\\mathrm{mbar}$)",
        color=th["fg"],
        fontsize=9.2,
    )
    ax0.set_title(
        "(a) 3-D thermal-wind jet ($t=0$ dashed vs $10\\,T_{\\mathrm{Sat}}$ solid)",
        color=th["fg"],
        fontsize=10.0,
        fontweight="bold",
    )

    # Panel (b): Vertical velocity RMS holding w_rms(t) / U_0 <= 10^-3
    ax1 = axes[0, 1]
    ax1.grid(True, which="both", color=th["grid"], linewidth=0.6, alpha=0.8)
    cpu_np = int(cpu_data.get("np", 32))
    for label_prefix, dataset, ls, mkr in (
        ("A30 FNL", fnl_data, "-", "o"),
        (f"{cpu_np}-rank CPU", cpu_data, "--", "s"),
    ):
        if "balance" not in dataset:
            continue
        hist = [h for h in dataset["balance"]["history"] if float(h["rotations"]) > 0.0]
        rots = np.asarray([h["rotations"] for h in hist], dtype=float)
        w_vol = np.maximum(1.0e-7, np.asarray([h["w_rms_over_u0_vol"] for h in hist], dtype=float))
        w_mass = np.maximum(
            1.0e-7, np.asarray([h["w_rms_over_u0_mass"] for h in hist], dtype=float)
        )
        ax1.semilogy(
            rots,
            w_vol,
            linestyle=ls,
            marker=mkr,
            markersize=4.2,
            linewidth=1.6,
            color="#1B9E77",
            label=f"{label_prefix} $w_{{\\mathrm{{rms,vol}}}}/U_0$",
        )
        ax1.semilogy(
            rots,
            w_mass,
            linestyle=ls,
            marker=mkr,
            markersize=4.0,
            linewidth=1.5,
            color="#D95F02",
            label=f"{label_prefix} $w_{{\\mathrm{{rms,mass}}}}/U_0$",
        )
    ax1.axhline(
        1.0e-3, color="#E53E3E", linestyle=":", linewidth=1.5, label=r"G3 gate $10^{-3}\,U_0$"
    )
    ax1.set_xlim(0.0, 10.4)
    ax1.set_ylim(4.0e-6, 3.0e-3)
    cfl_z = float(bal["cfl_ac_z"])
    ax1.set_xlabel(r"Time [$T_{\mathrm{Sat}} = 38\,363\,\mathrm{s}$]", color=th["fg"], fontsize=9.4)
    ax1.set_ylabel(
        r"Normalized vertical RMS $w_{\mathrm{rms}} / U_0$", color=th["fg"], fontsize=9.4
    )
    ax1.set_title(
        f"(b) 10-rotation balance holding "
        f"($\\mathrm{{CFL}}_{{\\mathrm{{ac}},z}} = {cfl_z:.1f} \\geq 10$)",
        color=th["fg"],
        fontsize=10.0,
        fontweight="bold",
    )
    leg1 = ax1.legend(fontsize=7.8, facecolor=th["panel"], edgecolor=th["spine"], loc="lower right")
    for txt in leg1.get_texts():
        txt.set_color(th["fg"])

    # Panel (c): 3-level quadtree AMR block map & central-face / Ducros sensor check
    ax2 = axes[1, 0]
    boxes = plt_d["amr_boxes"]
    dx_sorted = sorted({round(float(bx["dx_km"]), 2) for bx in boxes}, reverse=True)
    for bx in boxes:
        lvl_idx = min(range(len(dx_sorted)), key=lambda i: abs(bx["dx_km"] - dx_sorted[i]))
        col = th["lvl_colors"].get(lvl_idx, th["lvl_colors"][2])
        rect = mpatches.Rectangle(
            (bx["x0_mm"], bx["y0_mm"]),
            bx["wx_mm"],
            bx["wy_mm"],
            facecolor=col,
            edgecolor=th["fg"],
            linewidth=0.55,
            alpha=0.52,
        )
        ax2.add_patch(rect)
    theta = np.linspace(0.0, 2.0 * np.pi, 240)
    (jet_line,) = ax2.plot(
        13.70 * np.cos(theta),
        13.70 * np.sin(theta),
        color="#E53E3E",
        linestyle="--",
        linewidth=1.5,
        label=r"$78.33^\circ\mathrm{N}$ jet ($r=13.7\,\mathrm{Mm}$)",
    )
    xmin_mm = min(float(bx["x0_mm"]) for bx in boxes)
    xmax_mm = max(float(bx["x0_mm"] + bx["wx_mm"]) for bx in boxes)
    ymin_mm = min(float(bx["y0_mm"]) for bx in boxes)
    ymax_mm = max(float(bx["y0_mm"] + bx["wy_mm"]) for bx in boxes)
    ax2.set_xlim(xmin_mm, xmax_mm)
    ax2.set_ylim(ymin_mm, ymax_mm)
    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel("$x$ [Mm]", color=th["fg"], fontsize=9.4)
    ax2.set_ylabel("$y$ [Mm]", color=th["fg"], fontsize=9.4)
    false_pct = 100.0 * float(bal["max_false_weno_interior_face_fraction"])
    max_duc = float(bal["final"]["max_ducros"])
    ax2.set_title(
        f"(c) 3-level quadtree ({bal['final']['n_blocks']} blks, "
        f"false WENO = {false_pct:.2f}% $\\leq 2\\%$, $\\max\\phi={max_duc:.1e}$)",
        color=th["fg"],
        fontsize=9.4,
        fontweight="bold",
    )
    handles_c = [
        mpatches.Patch(
            color=th["lvl_colors"].get(idx_d, th["lvl_colors"][2]),
            alpha=0.6,
            label=f"L{idx_d + 2} ($\\Delta x={dx_v:.0f}\\,\\mathrm{{km}}$)",
        )
        for idx_d, dx_v in enumerate(dx_sorted)
    ] + [jet_line]
    leg2 = ax2.legend(
        handles=handles_c,
        fontsize=7.8,
        facecolor=th["panel"],
        edgecolor=th["spine"],
        loc="upper right",
    )
    for txt in leg2.get_texts():
        txt.set_color(th["fg"])

    # Panel (d): Explicit SSP-33 vs HEVI ARS-343 wall-clock per Saturn rotation & speedup
    ax3 = axes[1, 1]
    ax3.grid(True, axis="y", color=th["grid"], linewidth=0.6, alpha=0.8)
    bars_labels: list[str] = []
    exp_vals: list[float] = []
    hev_vals: list[float] = []
    sp_vals: list[float] = []
    for lbl, dset in ((f"CPU ({cpu_np} ranks)", cpu_data), ("NVIDIA A30 FNL", fnl_data)):
        if "speedup" not in dset:
            continue
        sp = dset["speedup"]
        bars_labels.append(lbl)
        exp_vals.append(float(sp["exp_ssp33"]["wall_s_per_saturn_rot"]))
        hev_vals.append(float(sp["hevi_ars343"]["wall_s_per_saturn_rot"]))
        sp_vals.append(float(sp["net_physical_speedup"]))

    x_idx = np.arange(len(bars_labels), dtype=float)
    width = 0.34
    b_exp = ax3.bar(
        x_idx - 0.5 * width,
        exp_vals,
        width=width,
        color="#7570B3",
        edgecolor=th["spine"],
        label="Explicit SSP-33",
    )
    b_hev = ax3.bar(
        x_idx + 0.5 * width,
        hev_vals,
        width=width,
        color="#1B9E77",
        edgecolor=th["spine"],
        label="HEVI-IMEX ARS-343",
    )
    ax3.set_yscale("log")
    ax3.set_xticks(x_idx)
    ax3.set_xticklabels(bars_labels, color=th["fg"], fontsize=9.2)
    ax3.set_ylabel("Wall-clock time per Saturn rotation [s]", color=th["fg"], fontsize=9.4)
    ax3.set_title(
        "(d) Explicit vs HEVI-IMEX physical-time cost (target $\\geq 5\\times$)",
        color=th["fg"],
        fontsize=10.0,
        fontweight="bold",
    )
    for idx_b, (be, bh, spv) in enumerate(zip(b_exp, b_hev, sp_vals, strict=True)):
        _ = be
        ax3.text(
            x_idx[idx_b] + 0.5 * width,
            bh.get_height() * 1.18,
            f"{spv:.1f}x",
            ha="center",
            va="bottom",
            color=th["fg"],
            fontsize=9.2,
            fontweight="bold",
        )
    ax3.set_ylim(top=max(exp_vals) * 2.4 if exp_vals else 100.0)
    leg3 = ax3.legend(fontsize=8.4, facecolor=th["panel"], edgecolor=th["spine"], loc="upper right")
    for txt in leg3.get_texts():
        txt.set_color(th["fg"])

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, facecolor=fig.get_facecolor(), dpi=180)
    plt.close(fig)


def main() -> int:
    """CLI entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-json", type=Path, required=True)
    parser.add_argument("--fnl-json", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, default=Path("docs/public/flume"))
    parser.add_argument("--theme", choices=("light", "dark", "both"), default="both")
    args = parser.parse_args()

    cpu_data = json.loads(args.cpu_json.read_text(encoding="utf-8"))
    fnl_data = (
        json.loads(args.fnl_json.read_text(encoding="utf-8"))
        if args.fnl_json is not None and args.fnl_json.is_file()
        else {}
    )
    themes = ("light", "dark") if args.theme == "both" else (args.theme,)
    for th_name in themes:
        suffix = THEMES[th_name]["suffix"]
        out_file = args.out_dir / f"saturn-m1-hevi{suffix}.png"
        render_theme(cpu_data, fnl_data, out_file, th_name)
        print(f"wrote {out_file}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
