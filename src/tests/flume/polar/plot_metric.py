#!/usr/bin/env python3
"""Draw the oblate conformal polar stereographic metric figure for FLUME docs (issue #186, 1.1).

Writes `<out>/conformal-map-factor.png` (and `<out>/conformal-map-factor-dark.png` with `--theme both`,
via `docs/scripts/figure_theme.py`), showing across Saturn polar planetographic latitudes 90 -> 50 deg:
  (a) conformal map scale factor `m_map(phi_pg)` and zonal circumference distortion of a flat tangent
      f-plane (`r / s - 1`) and spherical stereographic approximation vs. Saturn's IAU 1-bar oblate spheroid
      (`a = 60,268 km`, `b = 54,364 km`);
  (b) signed Coriolis parameter `f(phi_pg) = 2 Omega sin|phi_pg|` and degree-14 Chebyshev Clenshaw
      evaluation relative error (`<= 2e-13`) over the polar chart `[35, 90] deg`.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
mpl.rcParams["figure.facecolor"] = "#f3ede1"
mpl.rcParams["savefig.facecolor"] = "#f3ede1"
import matplotlib.pyplot as plt  # noqa: E402

DOCS_SCRIPTS = Path(__file__).resolve().parents[4] / "docs" / "scripts"
sys.path.insert(0, str(DOCS_SCRIPTS))
from figure_theme import PAPER_PALETTE, theme, themes  # noqa: E402

A_SAT = 60_268_000.0
B_SAT = 54_364_000.0
T_INT = 38_018.0
OMEGA_INT = 2.0 * np.pi / T_INT
CHEB_DEG = 14
DPI = 150


def snyder_geometry(
    a: float, b: float, phi_deg: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return axis distance `s`, stereographic radius `r`, and conformal factor `m_map = r / s`."""
    phi = np.deg2rad(np.abs(phi_deg))
    e2 = max(0.0, 1.0 - (b / a) ** 2)
    e = np.sqrt(e2)
    sin_p = np.sin(phi)
    cos_p = np.cos(phi)
    s = a * cos_p / np.sqrt(1.0 - e2 * sin_p * sin_p)
    ef = (
        ((1.0 + e * sin_p) / (1.0 - e * sin_p)) ** (0.5 * e)
        if e > 0.0
        else np.ones_like(phi)
    )
    ef_pole = ((1.0 + e) / (1.0 - e)) ** (0.5 * e) if e > 0.0 else 1.0
    t = np.tan(0.25 * np.pi - 0.5 * phi) * ef
    r = (2.0 * a * a / (b * ef_pole)) * t
    m_map = np.where(cos_p > 1.0e-12, r / np.maximum(s, 1.0e-30), 1.0)
    return s, r, m_map


def chebyshev_clenshaw_fit(
    a: float, b: float, phi_min_deg: float = 35.0
) -> tuple[float, np.ndarray]:
    """Build degree-14 DCT-I Chebyshev coefficients of `m_map(xi)` on `[0, r_max]`."""
    _, r_min, _ = snyder_geometry(a, b, np.array([phi_min_deg]))
    r_max = float(r_min[0])
    j = np.arange(CHEB_DEG + 1, dtype=float)
    u_j = np.cos(np.pi * j / CHEB_DEG)
    xi_j = np.maximum(0.0, 0.5 * (u_j + 1.0))
    r_j = r_max * np.sqrt(xi_j)

    # Invert Snyder radius by fixed-point iteration
    e2 = max(0.0, 1.0 - (b / a) ** 2)
    e = np.sqrt(e2)
    ef_pole = ((1.0 + e) / (1.0 - e)) ** (0.5 * e)
    t_j = r_j * (b * ef_pole) / (2.0 * a * a)
    phi_j = 0.5 * np.pi - 2.0 * np.arctan(t_j)
    for _ in range(12):
        sin_p = np.sin(phi_j)
        ef = ((1.0 + e * sin_p) / (1.0 - e * sin_p)) ** (0.5 * e)
        phi_j = 0.5 * np.pi - 2.0 * np.arctan(t_j / ef)
    _, _, vm = snyder_geometry(a, b, np.rad2deg(phi_j))

    w = np.ones(CHEB_DEG + 1)
    w[0] = 0.5
    w[-1] = 0.5
    coeffs = np.zeros(CHEB_DEG + 1)
    for k in range(CHEB_DEG + 1):
        coeffs[k] = (2.0 / CHEB_DEG) * np.sum(w * vm * np.cos(np.pi * k * j / CHEB_DEG))
    coeffs[0] *= 0.5
    coeffs[-1] *= 0.5
    return r_max, coeffs


def clenshaw_eval(u: np.ndarray, coeffs: np.ndarray) -> np.ndarray:
    """Evaluate Chebyshev series by Clenshaw recurrence."""
    b1 = np.zeros_like(u)
    b2 = np.zeros_like(u)
    two_u = 2.0 * u
    for c in coeffs[:0:-1]:
        b0 = c + two_u * b1 - b2
        b2 = b1
        b1 = b0
    return coeffs[0] + u * b1 - b2


def draw(out: Path) -> None:
    """Render the two-panel conformal polar stereographic metric figure."""
    phi_deg = np.linspace(50.0, 90.0, 600)
    s_obl, r_obl, m_obl = snyder_geometry(A_SAT, B_SAT, phi_deg)
    r_mean = 0.5 * (A_SAT + B_SAT)
    s_sph, _, m_sph = snyder_geometry(r_mean, r_mean, phi_deg)

    # Meridional arc distance from pole for tangent-plane comparison
    e2 = 1.0 - (B_SAT / A_SAT) ** 2
    phi_rad = np.deg2rad(phi_deg)
    rc_m = A_SAT * (1.0 - e2) / (1.0 - e2 * np.sin(phi_rad) ** 2) ** 1.5
    # Integrate meridional distance from pole (phi_deg increasing to 90)
    dphi = np.diff(phi_rad)
    seg = 0.5 * (rc_m[:-1] + rc_m[1:]) * dphi
    ell_from_pole = np.zeros_like(phi_rad)
    ell_from_pole[:-1] = np.cumsum(seg[::-1])[::-1]
    tangent_circ_err = np.where(
        s_obl > 1.0, (ell_from_pole / np.maximum(s_obl, 1.0) - 1.0) * 100.0, 0.0
    )
    sphere_circ_err = np.where(
        s_obl > 1.0, (s_sph / np.maximum(s_obl, 1.0) - 1.0) * 100.0, 0.0
    )

    r_max, cm = chebyshev_clenshaw_fit(A_SAT, B_SAT, phi_min_deg=35.0)
    u_eval = 2.0 * (r_obl / r_max) ** 2 - 1.0
    m_cheb = clenshaw_eval(u_eval, cm)
    rel_err = np.maximum(np.abs(m_cheb - m_obl) / m_obl, 1.0e-16)
    f_cor = 2.0 * OMEGA_INT * np.sin(phi_rad) * 1.0e4

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.3))

    ax1.plot(
        phi_deg,
        (m_obl - 1.0) * 100.0,
        lw=1.8,
        color=PAPER_PALETTE[0],
        label=r"oblate conformal $(m_{\mathrm{map}} - 1)$",
    )
    ax1.plot(
        phi_deg,
        (m_sph - 1.0) * 100.0,
        "--",
        lw=1.5,
        color=PAPER_PALETTE[2],
        label=r"spherical stereographic $(m_{\mathrm{sph}} - 1)$",
    )
    ax1.plot(
        phi_deg,
        tangent_circ_err,
        "-.",
        lw=1.5,
        color=PAPER_PALETTE[1],
        label=r"flat tangent plane $(\ell / s - 1)$",
    )
    ax1.plot(
        phi_deg,
        np.abs(sphere_circ_err),
        ":",
        lw=1.5,
        color=PAPER_PALETTE[3],
        label=r"spherical vs. oblate circumference $|s_{\mathrm{sph}}/s - 1|$",
    )
    for lat, y_txt, tag in (
        (78.3, 8.2, "78.3°N hex"),
        (73.9, 8.2, "73.9°S jet"),
        (60.5, 2.2, "60.5°S jet"),
    ):
        ax1.axvline(lat, color="0.55", lw=0.8, ls=":")
        ax1.text(
            lat - 0.35,
            y_txt,
            tag,
            rotation=90,
            va="center",
            ha="right",
            fontsize=7.2,
            color="0.35",
        )
    ax1.set_xlim(90.0, 50.0)
    ax1.set_ylim(-0.5, 17.5)
    ax1.set_xlabel(
        r"planetographic latitude $|\varphi_{\mathrm{pg}}|$ (deg)", fontsize=8.5
    )
    ax1.set_ylabel("metric / circumference departure (%)", fontsize=8.5)
    ax1.set_title("(a) Saturn oblate polar stereographic metric", fontsize=9.5)
    ax1.legend(fontsize=7.2, frameon=False, loc="upper left")
    ax1.grid(True, alpha=0.3)

    ax2.plot(
        phi_deg,
        f_cor,
        lw=1.8,
        color=PAPER_PALETTE[0],
        label=r"$|f(\varphi_{\mathrm{pg}})| = 2\Omega\sin|\varphi_{\mathrm{pg}}|$",
    )
    ax2.set_xlim(90.0, 50.0)
    ax2.set_xlabel(
        r"planetographic latitude $|\varphi_{\mathrm{pg}}|$ (deg)", fontsize=8.5
    )
    ax2.set_ylabel(
        r"Coriolis parameter $|f|$ ($10^{-4}\ \mathrm{s}^{-1}$)",
        fontsize=8.5,
        color=PAPER_PALETTE[0],
    )
    ax2.set_title("(b) Coriolis profile and degree-14 Clenshaw error", fontsize=9.5)
    ax2.grid(True, alpha=0.3)

    ax2_r = ax2.twinx()
    ax2_r.semilogy(
        phi_deg,
        rel_err,
        lw=1.2,
        color=PAPER_PALETTE[1],
        alpha=0.85,
        label="degree-14 Clenshaw $|m_{\\mathrm{Cheb}}/m_{\\mathrm{exact}} - 1|$",
    )
    ax2_r.axhline(1.0e-12, ls="--", lw=0.9, color=PAPER_PALETTE[1], alpha=0.6)
    ax2_r.set_ylim(1.0e-16, 1.0e-10)
    ax2_r.set_ylabel("Chebyshev relative error", fontsize=8.5, color=PAPER_PALETTE[1])

    lines1, labels1 = ax2.get_legend_handles_labels()
    lines2, labels2 = ax2_r.get_legend_handles_labels()
    ax2.legend(
        lines1 + lines2,
        labels1 + labels2,
        fontsize=7.2,
        frameon=False,
        loc="center left",
    )

    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)


def main() -> int:
    """Parse arguments and generate light/dark figures."""
    parser = argparse.ArgumentParser(description=__doc__)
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
    args.out.mkdir(parents=True, exist_ok=True)
    target = args.out / "conformal-map-factor.png"
    for t in themes(args.theme):
        with theme(t):
            draw(target)
    print(f"plot_metric: wrote {target} (theme={args.theme})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
