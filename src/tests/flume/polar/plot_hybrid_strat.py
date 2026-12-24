#!/usr/bin/env python3
"""Render stratified `hybrid-kep-weno` sensor & GPU kernel speedup figure (#186, 2.2).

Reads the JSON summary produced by `check_step22.py --profile-nsys --json-out <file>`
and renders `<out>/hybrid-stratified-speedup.png` (plus `-dark.png` with `--theme both`
via `docs/scripts/figure_theme.py`), showing:
  (a) Vertical density-jump sensor profiles across 5+ decades of hydrostatic
      pressure (`20 bar -> 0.08 mbar` isothermal and `10 bar -> 0.1 mbar` polytropic,
      `nk = 120`, `hybrid_jump = 0.1`), contrasting pre-fix raw density jump (`0%`
      central faces) against perturbation density jump `rho - rho_eq` (`>= 99.2%`
      central faces, `100%` non-skin);
  (b) Per-step GPU kernel timing breakdown (`nsys`, `128 x 128 x 128` 3-D stratified
      column under uniform gravity) comparing pure `weno`, pre-fix `hybrid-kep-weno`
      (raw jump / no skip under gravity), and post-fix `hybrid-kep-weno`
      (`skip_central` + perturbation jump).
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
    """Render the two-panel stratified `hybrid-kep-weno` diagnostic & speedup figure."""
    iso = data["isothermal_column"]
    poly = data["polytropic_column"]
    prof = data["gpu_profile"]
    ms = prof["per_step_ms"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.4))

    p_iso = np.asarray(iso["p_mid_bar"], dtype=float)
    raw_iso = np.maximum(np.asarray(iso["raw_jump"], dtype=float), 1.0e-16)
    pert_iso = np.maximum(np.asarray(iso["pert_jump_step100"], dtype=float), 1.0e-16)

    p_poly = np.asarray(poly["p_mid_bar"], dtype=float)
    raw_poly = np.maximum(np.asarray(poly["raw_jump"], dtype=float), 1.0e-16)
    pert_poly = np.maximum(np.asarray(poly["pert_jump_step100"], dtype=float), 1.0e-16)

    ax1.loglog(
        raw_iso,
        p_iso,
        "-",
        lw=2.0,
        color=palette[3],
        label="isothermal raw jump (0% central)",
    )
    ax1.loglog(
        raw_poly,
        p_poly,
        "--",
        lw=1.8,
        color=palette[2],
        label="polytropic raw jump (10 bar -> 0.1 mbar)",
    )
    ax1.loglog(
        pert_iso,
        p_iso,
        "-",
        lw=2.0,
        color=palette[1],
        label=r"isothermal $\rho - \rho_{\mathrm{eq}}$ (99.2% / 100% central)",
    )
    ax1.loglog(
        pert_poly,
        p_poly,
        ":",
        lw=1.8,
        color=palette[0],
        label=r"polytropic $\rho - \rho_{\mathrm{eq}}$ (step 100)",
    )
    ax1.axvline(
        0.1,
        ls="-.",
        lw=1.3,
        color=palette[4],
        label="hybrid_jump = 0.10 threshold",
    )
    ax1.set_ylim(25.0, 5.0e-5)
    ax1.set_xlim(3.0e-17, 2.0)
    ax1.set_xlabel("cell density-jump indicator (dimensionless)", fontsize=8.5)
    ax1.set_ylabel("hydrostatic pressure [bar] (top upward)", fontsize=8.5)
    ax1.set_title(
        "(a) Stratified column jump sensor (nk = 120, 5+ decades)",
        fontsize=9.3,
    )
    ax1.grid(True, which="major", alpha=0.32)
    ax1.legend(loc="lower center", fontsize=7.1, framealpha=0.9)

    cases = ["pure_weno", "hybrid_no_skip_raw", "hybrid_skip_pert"]
    x_labels = [
        "weno\n(weno-u-5)",
        "hybrid pre-fix\n(raw jump, 0% skip)",
        "hybrid post-fix\n(pert. jump + skip)",
    ]
    x = np.arange(len(cases), dtype=float)
    width = 0.52

    weno_t = np.array([ms[c]["weno_face"] for c in cases], dtype=float)
    cent_t = np.array([ms[c]["central_overwrite"] for c in cases], dtype=float)
    sens_t = np.array([ms[c]["hybrid_sensor"] for c in cases], dtype=float)
    grav_t = np.array([ms[c]["gravity_corr"] for c in cases], dtype=float)
    oth_t = np.array([ms[c]["other"] for c in cases], dtype=float)

    ax2.bar(x, weno_t, width, color=palette[3], label="WENO5 face kernels")
    ax2.bar(
        x,
        cent_t,
        width,
        bottom=weno_t,
        color=palette[1],
        label="KEEP-PE6 central overwrite",
    )
    ax2.bar(
        x,
        sens_t,
        width,
        bottom=weno_t + cent_t,
        color=palette[2],
        label="Ducros + pert. jump sensor",
    )
    ax2.bar(
        x,
        grav_t,
        width,
        bottom=weno_t + cent_t + sens_t,
        color=palette[4],
        label="4th-order gravity energy corr.",
    )
    ax2.bar(
        x,
        oth_t,
        width,
        bottom=weno_t + cent_t + sens_t + grav_t,
        color=palette[0],
        alpha=0.45,
        label="ghosts, aux, RK, sources",
    )

    sp_weno = float(prof["weno_face_speedup_vs_raw_hybrid"])
    totals = weno_t + cent_t + sens_t + grav_t + oth_t
    ymax = float(np.max(totals)) * 1.48
    ax2.set_ylim(0.0, ymax)
    ax2.set_xlim(-0.55, 2.65)
    for idx, tot in enumerate(totals):
        note = f"{tot:.2f} ms\n(WENO: {weno_t[idx]:.2f} ms)"
        if idx == 2:
            note = f"{tot:.2f} ms\n(WENO: {weno_t[idx]:.2f} ms, {sp_weno:.1f}x)"
        ax2.text(
            x[idx],
            tot + 0.018 * ymax,
            note,
            ha="center",
            va="bottom",
            fontsize=7.2,
        )

    ax2.set_xticks(x, x_labels, fontsize=8.0)
    ax2.set_ylabel("GPU kernel time per step [ms] (nsys)", fontsize=8.5)
    ax2.set_title(
        "(b) 128x128x128 3-D stratified column GPU breakdown",
        fontsize=9.3,
    )
    ax2.grid(True, axis="y", alpha=0.32)
    ax2.legend(loc="upper right", fontsize=7.2, framealpha=0.9)

    fig.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def main() -> int:
    """CLI entry point for rendering light/dark Step 2.2 figures."""
    mpl.use("Agg", force=True)
    mpl.rcParams["figure.facecolor"] = "#f3ede1"
    mpl.rcParams["savefig.facecolor"] = "#f3ede1"
    ft = _load_figure_theme()

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json",
        type=Path,
        required=True,
        help="Path to JSON summary from check_step22.py --profile-nsys.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        required=True,
        help="Output directory (e.g. docs/public/flume).",
    )
    parser.add_argument(
        "--theme",
        choices=("light", "dark", "both"),
        default="both",
        help="Color theme variant(s) to render.",
    )
    args = parser.parse_args()

    data = json.loads(args.json.read_text(encoding="utf-8"))
    base = args.out_dir.resolve() / "hybrid-stratified-speedup.png"
    for th in ft.themes(args.theme):
        with ft.theme(th):
            draw(data, base, list(ft.PAPER_PALETTE))
    print(f"plot_hybrid_strat: wrote {base} (theme={args.theme})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
