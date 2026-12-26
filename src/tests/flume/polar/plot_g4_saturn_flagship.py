#!/usr/bin/env python3
"""Render light/dark Milestone G4 flagship 3-D Saturn polar-polygon figures (#186 G4).

Reads `g4_fnl.json` produced by `check_g4.py` and renders `saturn-flagship-g4.png`
and `saturn-flagship-g4-dark.png` following ADAM's sumi washi light / silver-ink
dark visual identity (`docs/BRAND.md`):
  (a) North `78.33 deg N` 3-D cloud-deck relative vorticity & `m = 6` hexagon
      planform (`hybrid-kep-weno` field + `teno6-hllc-apc` speed contour);
  (b) South `73.85 deg S` 3-D cloud-deck relative vorticity showing SPV hurricane
      and non-polygonal multi-mode variability;
  (c) South `60.50 deg S` 3-D cloud-deck relative vorticity showing higher-`m`
      decagonal meandering without a central cyclone;
  (d) Two-scheme equilibrium azimuthal wavenumber spectra (`m = 2..16`) across all
      three jets (`hybrid-kep-weno` solid vs `teno6-hllc-apc` dashed);
  (e) Upward stratospheric Charney-Drazin tracking (`5 bar -> 5 mbar`) on North
      `78.33 deg N` (`m = 6` waveguide ducting vs `m = 12` evanescence + phase tilt);
  (f) North hexagon `+25 K` convective-storm perturbation survival (`m = 6` modal
      amplitude & baroclinic buoyancy power spike across the storm outbreak).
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
        "cmap_vort": "RdBu_r",
        "c_north": "#B8332A",
        "c_s74": "#6E665C",
        "c_s60": "#1F6E8C",
        "c_storm": "#8A3B12",
        "c_cont_a": "#1C1B19",
        "c_cont_b": "#B8332A",
    },
    "dark": {
        "suffix": "-dark",
        "bg": "#121417",
        "panel": "#1A1D22",
        "fg": "#E6E8EC",
        "grid": "#2C313A",
        "spine": "#8C93A0",
        "cmap_vort": "coolwarm",
        "c_north": "#F26B5B",
        "c_s74": "#A0AEC0",
        "c_s60": "#4FC3F7",
        "c_storm": "#F6AD55",
        "c_cont_a": "#E6E8EC",
        "c_cont_b": "#F6AD55",
    },
}


def plot_planform_panel(
    ax: plt.Axes,
    run_hyb: dict[str, Any],
    run_ten: dict[str, Any],
    title: str,
    th: dict[str, Any],
    u_contour: float,
) -> Any:
    """Plot cloud-deck relative vorticity `zeta_z` with two-scheme wind-speed contours."""
    sl_h = run_hyb["slice"]
    sl_t = run_ten["slice"]
    x_mm = np.asarray(sl_h["x_Mm"], dtype=float)
    y_mm = np.asarray(sl_h["y_Mm"], dtype=float)
    xx, yy = np.meshgrid(x_mm, y_mm, indexing="ij")
    vort_h = np.asarray(sl_h["vort_1e5"], dtype=float)
    spd_h = np.hypot(np.asarray(sl_h["u_mps"]), np.asarray(sl_h["v_mps"]))
    spd_t = np.hypot(np.asarray(sl_t["u_mps"]), np.asarray(sl_t["v_mps"]))

    vmax = max(4.0, float(np.percentile(np.abs(vort_h), 98.5)))
    im = ax.pcolormesh(
        xx,
        yy,
        np.clip(vort_h, -vmax, vmax),
        cmap=th["cmap_vort"],
        vmin=-vmax,
        vmax=vmax,
        shading="auto",
    )
    ax.contour(
        xx, yy, spd_h, levels=[u_contour], colors=th["c_cont_a"], linewidths=1.25, linestyles="-"
    )
    ax.contour(
        xx, yy, spd_t, levels=[u_contour], colors=th["c_cont_b"], linewidths=1.25, linestyles="--"
    )
    ax.set_aspect("equal")
    ax.set_xlabel("$x$ [$10^3$ km]", color=th["fg"], fontsize=8.8)
    ax.set_ylabel("$y$ [$10^3$ km]", color=th["fg"], fontsize=8.8)
    ax.set_title(title, color=th["fg"], fontsize=9.5, fontweight="bold")
    return im


def render_theme(data: dict[str, Any], out_path: Path, theme_name: str) -> None:
    """Render one theme variant of the 2x3 Milestone G4 flagship verification figure."""
    th = THEMES[theme_name]
    runs = data["runs"]
    storm = data["storm_survival"]

    fig, axes = plt.subplots(2, 3, figsize=(15.2, 9.6), dpi=180)
    fig.patch.set_facecolor(th["bg"])
    for ax in axes.ravel():
        ax.set_facecolor(th["panel"])
        for spine in ax.spines.values():
            spine.set_color(th["spine"])
        ax.tick_params(colors=th["fg"], which="both", labelsize=8.4)

    # Top row (a-c): 3-D cloud-deck vorticity planforms across the 3 observed Saturn jets
    n_h = runs["north_hexagon_78N__hybrid-kep-weno"]
    n_t = runs["north_hexagon_78N__teno6-hllc-apc"]
    s74_h = runs["south_subpolar_74S__hybrid-kep-weno"]
    s74_t = runs["south_subpolar_74S__teno6-hllc-apc"]
    s60_h = runs["south_decagon_60S__hybrid-kep-weno"]
    s60_t = runs["south_decagon_60S__teno6-hllc-apc"]

    dcp_n = abs(n_h["diag"]["cp_m6_hex_mps"] - n_t["diag"]["cp_m6_hex_mps"])
    im0 = plot_planform_panel(
        axes[0, 0],
        n_h,
        n_t,
        f"(a) North $78.3^\\circ\\mathrm{{N}}$ ($m={n_h['diag']['m_dom']}$, "
        f"$|\\Delta c_p|={dcp_n:.2f}$ m/s)",
        th,
        u_contour=65.0,
    )
    im1 = plot_planform_panel(
        axes[0, 1],
        s74_h,
        s74_t,
        f"(b) South $73.9^\\circ\\mathrm{{S}}$ + SPV ($N_{{\\mathrm{{eff}}}}="
        f"{s74_h['diag']['n_eff_modes']:.1f}$, non-polygonal)",
        th,
        u_contour=58.0,
    )
    m_pair_60 = f"{s60_h['diag']['m_dom']}/{s60_t['diag']['m_dom']}"
    im2 = plot_planform_panel(
        axes[0, 2],
        s60_h,
        s60_t,
        f"(c) South $60.5^\\circ\\mathrm{{S}}$ ($m={m_pair_60}$, no central cyclone)",
        th,
        u_contour=72.0,
    )
    for ax_p, im_p in ((axes[0, 0], im0), (axes[0, 1], im1), (axes[0, 2], im2)):
        cb = fig.colorbar(im_p, ax=ax_p, fraction=0.045, pad=0.025)
        cb.ax.tick_params(colors=th["fg"], labelsize=7.6)
        cb.set_label(r"$\zeta_z$ [$10^{-5}\ \mathrm{s^{-1}}$]", color=th["fg"], fontsize=8.0)

    # Panel (d): Two-scheme saturated azimuthal wavenumber spectra (m = 2..15)
    ax3 = axes[1, 0]
    ax3.grid(True, color=th["grid"], lw=0.6, alpha=0.75)
    m_arr = np.arange(2, 16)
    series = [
        (n_h, n_t, th["c_north"], r"North $78.3^\circ\mathrm{N}$"),
        (s74_h, s74_t, th["c_s74"], r"South $73.9^\circ\mathrm{S}$"),
        (s60_h, s60_t, th["c_s60"], r"South $60.5^\circ\mathrm{S}$"),
    ]
    for r_hyb, r_ten, col, lbl in series:
        vh = [r_hyb["diag"]["sat_rms_vel_mps"][str(m)] for m in m_arr]
        vt = [r_ten["diag"]["sat_rms_vel_mps"][str(m)] for m in m_arr]
        ax3.plot(m_arr, vh, "-o", ms=4.2, lw=1.7, color=col, label=f"{lbl} (Hybrid)")
        ax3.plot(m_arr, vt, "--s", ms=3.8, lw=1.4, color=col, alpha=0.88, label=f"{lbl} (TENO6)")
    ax3.set_xticks(np.arange(2, 16, 2))
    ax3.set_ylim(0.0, 22.8)
    ax3.set_xlabel("Azimuthal wavenumber $m$", color=th["fg"], fontsize=9.0)
    ax3.set_ylabel(r"Equilibrium modal RMS [$\mathrm{m\,s^{-1}}$]", color=th["fg"], fontsize=9.0)
    ax3.set_title(
        "(d) Two-scheme equilibrium modal spectra", color=th["fg"], fontsize=9.5, fontweight="bold"
    )
    leg3 = ax3.legend(
        loc="upper left", fontsize=6.9, ncol=2, facecolor=th["panel"], edgecolor=th["spine"]
    )
    for txt in leg3.get_texts():
        txt.set_color(th["fg"])

    # Panel (e): Upward stratospheric Charney-Drazin ducting on North 78.33 deg N
    ax4 = axes[1, 1]
    ax4.grid(True, color=th["grid"], lw=0.6, alpha=0.75)
    vp_h = n_h["diag"]["vertical_profile"]
    vp_t = n_t["diag"]["vertical_profile"]
    p_mbar = np.array([v["p_mbar"] for v in vp_h])
    a6_h = np.array([v["amp_utheta_m6_mps"] for v in vp_h])
    a6_t = np.array([v["amp_utheta_m6_mps"] for v in vp_t])
    a12_h = np.array([v["amp_utheta_m12_mps"] for v in vp_h])
    u0_z = np.array([v["u_zonal_mps"] for v in vp_h])

    ax4.semilogy(
        a6_h / max(a6_h[0], 1.0e-12),
        p_mbar,
        "-o",
        ms=4.5,
        lw=1.9,
        color=th["c_north"],
        label="$m=6$ (Hybrid)",
    )
    ax4.semilogy(
        a6_t / max(a6_t[0], 1.0e-12),
        p_mbar,
        "--^",
        ms=4.2,
        lw=1.5,
        color=th["c_north"],
        label="$m=6$ (TENO6)",
    )
    ax4.semilogy(
        a12_h / max(a12_h[0], 1.0e-12),
        p_mbar,
        ":d",
        ms=4.0,
        lw=1.5,
        color=th["c_s60"],
        label="$m=12$ (evanescent)",
    )
    ax4.semilogy(
        u0_z / max(u0_z[0], 1.0e-12),
        p_mbar,
        "-.",
        lw=1.3,
        color=th["c_s74"],
        label=r"$\bar{u}_\lambda(z)/\bar{u}_\lambda(0)$",
    )
    ax4.invert_yaxis()
    ax4.axhline(34.5, color=th["c_storm"], ls=":", lw=1.1)
    ax4.set_xlabel("Normalized vertical profile", color=th["fg"], fontsize=9.0)
    ax4.set_ylabel("Reference pressure $p$ [mbar]", color=th["fg"], fontsize=9.0)
    ax4.set_title(
        r"(e) Stratospheric Charney-Drazin tracking ($5\ \mathrm{bar}\to 5\ \mathrm{mbar}$)",
        color=th["fg"],
        fontsize=9.3,
        fontweight="bold",
    )
    leg4 = ax4.legend(loc="lower left", fontsize=7.4, facecolor=th["panel"], edgecolor=th["spine"])
    for txt in leg4.get_texts():
        txt.set_color(th["fg"])

    # Panel (f): North hexagon convective-storm perturbation survival
    ax5 = axes[1, 2]
    ax5.grid(True, color=th["grid"], lw=0.6, alpha=0.75)
    h_base = n_h["diag"]["history"]
    h_st = storm["diag"]["history"]
    rot_all = np.concatenate([np.asarray(h_base["rotations"]), np.asarray(h_st["rotations"])])
    a6_all = np.concatenate(
        [np.asarray(h_base["ke_modes_mps"]["6"]), np.asarray(h_st["ke_modes_mps"]["6"])]
    )
    a10_all = np.concatenate(
        [np.asarray(h_base["ke_modes_mps"]["10"]), np.asarray(h_st["ke_modes_mps"]["10"])]
    )
    t_storm_rot = storm["storm_config"]["t_start_s"] / 38363.01
    dur_rot = storm["storm_config"]["duration_s"] / 38363.01

    ax5.axvspan(
        t_storm_rot,
        t_storm_rot + dur_rot,
        color=th["c_storm"],
        alpha=0.32,
        label="+25 K storm plume",
    )
    ax5.plot(
        rot_all,
        a6_all,
        "-",
        lw=1.8,
        color=th["c_north"],
        label=r"$|\hat{\mathbf{u}}_{6}(t)|$ ($m=6$)",
    )
    ax5.plot(
        rot_all,
        a10_all,
        "--",
        lw=1.3,
        color=th["c_s60"],
        label=r"$|\hat{\mathbf{u}}_{10}(t)|$ ($m=10$)",
    )
    ymax_f = float(max(np.max(a6_all), np.max(a10_all))) * 1.24
    ax5.set_ylim(0.0, ymax_f)
    ax5.set_xlabel(r"Time [$T_{\mathrm{Sat}}$]", color=th["fg"], fontsize=9.0)
    ax5.set_ylabel(r"Jet-band modal RMS [$\mathrm{m\,s^{-1}}$]", color=th["fg"], fontsize=9.0)
    e6_pct = storm["diag"]["m6_energy_frac"] * 100.0
    ax5.set_title(
        f"(f) North $m=6$ storm survival (post-storm $E_6/E={e6_pct:.0f}\\%$)",
        color=th["fg"],
        fontsize=9.4,
        fontweight="bold",
    )
    leg5 = ax5.legend(loc="upper right", fontsize=7.5, facecolor=th["panel"], edgecolor=th["spine"])
    for txt in leg5.get_texts():
        txt.set_color(th["fg"])

    fig.suptitle(
        "FLUME Milestone G4: 3-D Baroclinic HEVI-IMEX Saturn Polar-Polygon Verification Ensemble",
        color=th["fg"],
        fontsize=12.0,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.960))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    """CLI entry point for rendering Milestone G4 light and dark figures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--theme", choices=("light", "dark", "both"), default="both")
    args = parser.parse_args()

    data = json.loads(args.json.read_text(encoding="utf-8"))
    themes = ("light", "dark") if args.theme == "both" else (args.theme,)
    for t_name in themes:
        suffix = THEMES[t_name]["suffix"]
        out_file = args.out_dir / f"saturn-flagship-g4{suffix}.png"
        render_theme(data=data, out_path=out_file, theme_name=t_name)
        print(f"Wrote {out_file}")


if __name__ == "__main__":
    main()
