#!/usr/bin/env python3
"""Figures of the 3-D Album runs (issue #170, 5.3/5.4) from album3d_extract.py's .npz (one checkpoint per case).

Per case:
  fig-NNN-plate.png     the line-of-sight shadowgraph in the photograph's window, grey film, grain, vignette, the
                        body's silhouette, no text; its details in fig-NNN-plate.md;
  fig-NNN-split.png     the hero image: Mach number (magma) above the axis with the AMR block outlines, numerical
                        schlieren below; no title or labels, the Mach colour bar horizontal inside the field at the
                        top left (Baskerville F);
  fig-NNN-stream.png    the flow figure's frame (the upper half, the same size): the meridian plane's shadowgraph
                        (its in-plane Laplacian of the density, rho_xx + rho_rr, grey film) with the 2-D streamlines
                        of the in-plane velocity (u_x, u_r), the style STREAM below: neon purple, seeded across the inflow
                        clustered towards the axis and, with --base, placed evenly (matplotlib's minimum-separation
                        seeding) in the wake behind the base; no text;
  fig-NNN-panels.png    with --panels only: density (viridis), pressure (viridis), Mach (magma) and the AMR levels,
                        each mirrored;
  fig-NNN-flow.png      the numerical schlieren (magma) above the axis with the flow's features annotated in
                        Baskerville F (the IRIS face), no title, legend or axes; for fig. 259 the Taylor-Maccoll
                        shock line of the cone, dashed.

Baskerville F (BaskervilleF-*.otf, Michael Sharpe; TeX Live's baskervillef package) is looked up in $IRIS_FONTS, then
with kpsewhich; without it the annotations fall back to matplotlib's serif face, with a warning.

Usage: album3d_render.py DATA_DIR OUT_DIR [--base] [--panels]   (needs matplotlib)
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Polygon  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import album3d_geometry as geo  # noqa: E402

PLATES = geo.PLATES
# The stream style (owner, 2026-12-08), the template of fig-NNN-stream.png: neon purple lines over the plane's grey
# shadowgraph; N_IN inflow lines clustered towards the axis, r_i = r_max ((i + 1/2) / N_IN)^CLUSTER; in the wake (behind
# the base, Mach < WAKE_MACH) lines placed evenly at the minimum separation WAKE_SPACING (calibres); no text.
STREAM = dict(color="#bc13fe", linewidth=0.9, n_in=24, cluster=2.0, wake_spacing=0.025, wake_mach=1.2, lattice=0.02)
XLIM_BASE = {"fig259": (-0.6, 7.0), "fig260": (-0.6, 8.5), "fig261": (-0.6, 9.85), "fig257": (-0.6, 7.0),
             "fig258": (-0.6, 5.0)}  # --base: the domains past the bases (make_album3d.py)
BASE_RUN = False  # --base: the bodies with their flat bases (make_album3d.py --base)
FONT = "serif"  # the annotations' face: Baskerville F when found (iris_font)


def iris_font():
    """The family name of Baskerville F, registered with matplotlib ($IRIS_FONTS, then kpsewhich); 'serif' without it."""
    files = ("BaskervilleF-Regular.otf", "BaskervilleF-Italic.otf")
    found = []
    if os.environ.get("IRIS_FONTS"):
        found = [Path(os.environ["IRIS_FONTS"]) / f for f in files]
    elif shutil.which("kpsewhich"):
        out = subprocess.run(["kpsewhich", *files], capture_output=True, text=True, check=False).stdout.split()
        found = [Path(f) for f in out]
    found = [f for f in found if f.is_file()]
    if not found:
        print("album3d_render.py: Baskerville F not found ($IRIS_FONTS, kpsewhich): serif instead", file=sys.stderr)
        return "serif"
    for f in found:
        font_manager.fontManager.addfont(str(f))
    return font_manager.FontProperties(fname=str(found[0])).get_name()


def profile(case):
    """The body's meridian profile of this run (album3d_geometry)."""
    return geo.profile(case, BASE_RUN)

CASES = {
    "fig259": dict(title="cone–cylinder", mach=1.84, cone=12.5, tm_beta=35.082, xlim=(-0.6, 9.0), ylim=3.0),
    "fig260": dict(title="concave-nosed body", mach=2.1, xlim=(-0.6, 8.5), ylim=4.5),
    "fig261": dict(title="ogive–cylinder", mach=1.7, xlim=(-0.6, 6.85), ylim=3.0),
    "fig257": dict(title="22.5° cone", mach=1.96, cone=22.5, tm_beta=40.655, xlim=(-0.6, 7.0), ylim=3.5),
    "fig258": dict(title="60° cone", mach=1.96, cone=60.0, xlim=(-0.6, 5.0), ylim=2.6),
}


def gauss_blur(a, sigma):
    """Separable Gaussian blur (numpy only), reflect padding."""
    if sigma <= 0:
        return a
    rad = int(3 * sigma) + 1
    k = np.exp(-0.5 * (np.arange(-rad, rad + 1) / sigma) ** 2)
    k /= k.sum()
    out = a
    for ax in (0, 1):
        pad = [(0, 0), (0, 0)]
        pad[ax] = (rad, rad)
        p = np.pad(out, pad, mode="reflect")
        out = sum(k[i] * np.take(p, range(i, i + out.shape[ax]), axis=ax) for i in range(2 * rad + 1))
    return out


def load(path):
    z = np.load(path, allow_pickle=True)
    d = {k: z[k] for k in z.files}
    for k in ("rho", "p", "mach", "grad", "lap", "u", "v", "div"):
        if k in d:  # "lap" only in the NPZ written since 2026-12-08
            d[k] = [np.asarray(a, dtype=float) for a in d[k]]
    return d


def uniform(z, key, xlim, ymax, h):
    """The block field painted on a uniform (x, r) image of spacing h, coarse blocks first (the finest wins)."""
    nx, ny = int(round((xlim[1] - xlim[0]) / h)), int(round(ymax / h))
    img = np.full((nx, ny), np.nan)
    order = np.argsort(-z["d"][:, 0])
    for b in order:
        (x0, y0), (dx, _), a = z["lo"][b], z["d"][b], z[key][b]
        rep = int(round(dx / h))
        i0, j0 = int(round((x0 - xlim[0]) / h)), int(round(y0 / h))
        big = np.repeat(np.repeat(a, rep, axis=0), rep, axis=1)
        i1, j1 = min(i0 + big.shape[0], nx), min(j0 + big.shape[1], ny)
        ia, ja = max(i0, 0), max(j0, 0)
        if i1 <= ia or j1 <= ja:
            continue
        img[ia:i1, ja:j1] = big[ia - i0:i1 - i0, ja - j0:j1 - j0]
    return img


def block_segments(z, xlim, ymax, mirror=False):
    segs = []
    for (x0, y0), (dx, dy), a in zip(z["lo"], z["d"], z["rho"]):
        x1, y1 = x0 + a.shape[0] * dx, y0 + a.shape[1] * dy
        if x1 < xlim[0] or x0 > xlim[1] or y0 > ymax:
            continue
        s = [(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]
        segs.append([(px, -py) for px, py in s] if mirror else s)
    return segs


def body(ax, case, color="0.12", mirror=True, z=6):
    pr = profile(case)
    ax.add_patch(Polygon(pr, closed=True, fc=color, ec=color, zorder=z))
    if mirror:
        ax.add_patch(Polygon(pr * [1, -1], closed=True, fc=color, ec=color, zorder=z))


def vandyke(case, z, out):
    """The plate: the line-of-sight shadowgraph in the photograph's window, grey film, no text (the details go to the
    companion <case>-vandyke.md)."""
    c, pl = CASES[case], PLATES[case]
    kind = pl.get("kind", "shadowgraph")
    img, ext = z[kind], z["extent"]  # [x, y] on y >= 0
    if kind == "shadowgraph":  # the Laplacian: even about the axis; dark where it is positive
        full = np.concatenate([img[:, ::-1], img], axis=1)
        v = -full / np.nanpercentile(np.abs(full), 99.3)
    else:  # schlieren, horizontal knife edge: d rho / dy is odd about the axis (the photographs' antisymmetric look)
        full = np.concatenate([-img[:, ::-1], img], axis=1)
        v = full / np.nanpercentile(np.abs(full), 99.3)
    v = gauss_blur(np.nan_to_num(v), 1.1)
    v = 0.5 + 0.5 * np.tanh(1.6 * v)  # film response
    rng = np.random.default_rng(int(case[3:]) if case != "fig260" else 261)  # fig260's plates kept the 261 grain
    v = v + gauss_blur(rng.normal(0, 0.05, v.shape), 0.7)  # grain
    x0, x1 = pl["x"][0], min(pl["x"][1], float(ext[1]))  # cut at the end of the domain
    xx = np.linspace(ext[0], ext[1], v.shape[0])[:, None]
    yy = np.linspace(-ext[3], ext[3], v.shape[1])[None, :]
    rad = np.hypot((xx - 0.5 * (x0 + x1)) / (0.6 * (x1 - x0)), (yy - 0.5 * (pl["up"] - pl["down"])) /
                   (0.6 * (pl["up"] + pl["down"])))
    v = np.clip(v * (1.0 - 0.3 * np.clip(rad - 0.4, 0, None) ** 1.5), 0, 1)  # vignette
    w = 9.0
    hgt = w * (pl["up"] + pl["down"]) / (x1 - x0)
    fig = plt.figure(figsize=(w, hgt))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(v.T, origin="lower", extent=(ext[0], ext[1], -ext[3], ext[3]), cmap="gray", vmin=0, vmax=1,
              interpolation="bilinear")
    body(ax, case, color="0.03")
    ax.set_xlim(x0, x1)
    ax.set_ylim(-pl["down"], pl["up"])
    ax.axis("off")
    p = out / f"fig-{case[3:]}-plate.png"
    fig.savefig(p, dpi=150)
    plt.close(fig)
    cut = x1 < pl["x"][1]
    num = case[3:]
    level = int(round(np.log2(0.25 / float(np.min(z["d"])))))  # every case's root spacing is 0.25
    if case in geo.CONE_STING:
        base_line = ("- **The base**: the cone's flat annular base steps down to the sting, which runs through the\n"
                     "  outflow; the flow behind the base computed with the positivity limiter (`[numerics]\n"
                     "  positivity_limiter = cell`), which keeps the expansion around the base edge admissible (#170 part 2).")
    elif BASE_RUN:
        base_line = ("- **The base**: the body ends at its flat base, the wake behind it computed with the positivity limiter\n"
                     "  (`[numerics] positivity_limiter = cell`), which keeps the expansion around the base edge admissible\n"
                     "  (#170 part 2). The wake's unsteady structures are three-dimensional: the line of sight integrates\n"
                     "  them as they are, the animation's frames (one meridian plane revolved) only approximately.")
    else:
        base_line = ("- **Not computed**: " + ("the window is cut at the end of the domain, the base plane: " if cut else "")
                     + "the base\n  " + ("and the wake behind it are" if cut else "is not modelled (the cylinder runs "
                     "through the outflow at x = 9), so the flow around and behind it is") + "\n  missing.")
    technique = "shadowgraph" if kind == "shadowgraph" else "schlieren"
    what = ("the Laplacian of the\n  density integrated along a line of sight across the axis" if kind == "shadowgraph" else
            "a horizontal knife edge: the\n  vertical component of the density gradient integrated along a line of sight "
            "across the axis (odd about\n  it, so the two halves show opposite shades)")
    (out / f"fig-{case[3:]}-plate.md").write_text(f"""# Plate: Album fig. {num}, {c['title']} at Mach {c['mach']}

![Album fig. {num}: numerical {technique}]({p.name})

- **What it is**: the numerical {technique} of FLUME's level-{level} Euler solution on a FOSSIL STL body, {what} (the quarter domain mirrored), grey film response, grain
  and vignette added; the body painted black from its meridian profile.
- **Original**: Van Dyke, *An Album of Fluid Motion* (1982), fig. {num}; photograph credit: {pl['credit']} (no
  published work cited). No part of the photograph is reproduced: only its window, measured on the llm-wiki's trace
  `{pl['photo']}`.
- **Conditions**: free stream Mach {c['mach']}, inviscid: the photograph's viscous features (the boundary layer, the
  waves its turbulence or the surface's roughness radiate) are absent.
- **State**: step {int(z['step'])}, $t$ = {float(z['time']):.2f} (code units: calibre 1, sound speed 1): the free
  stream has travelled {float(c['mach']) * float(z['time']):.1f} calibres since the impulsive start.
- **Window**: $x$ = {x0:.2f} to {x1:.2f} calibres from the tip, $r$ = -{pl['down']:.2f} to +{pl['up']:.2f} (the
  photograph's: $x$ = {pl['x'][0]:.2f} to {pl['x'][1]:.2f}, the body's base at {geo.BASE[case]:.2f}).
{base_line}
- **Made by**: `iris/scripts/album3d_extract.py` (on the checkpoint) and `album3d_render.py`.
""")
    return p


def split(case, z, out, h):
    c = CASES[case]
    mach = uniform(z, "mach", c["xlim"], c["ylim"], h)
    grad = uniform(z, "grad", c["xlim"], c["ylim"], h)
    sch = 1.0 - np.exp(-6.0 * grad / np.nanpercentile(grad, 99.7))  # bright edges on black
    plt.rcParams["font.family"] = "sans-serif"
    fig, ax = plt.subplots(figsize=(13, 5.6), facecolor="black")
    ax.set_facecolor("black")
    e_up = (c["xlim"][0], c["xlim"][1], 0, c["ylim"])
    e_dn = (c["xlim"][0], c["xlim"][1], -c["ylim"], 0)
    im = ax.imshow(mach.T, origin="lower", extent=e_up, cmap="magma", vmin=np.nanpercentile(mach, 0.5),
                   vmax=np.nanpercentile(mach, 99.8), interpolation="bilinear")
    ax.imshow(sch[:, ::-1].T, origin="lower", extent=e_dn, cmap="gray", vmin=0, vmax=1, interpolation="bilinear")
    ax.add_collection(LineCollection(block_segments(z, c["xlim"], c["ylim"]), colors="white", linewidths=0.35,
                                     alpha=0.5))
    body(ax, case, color="#9aa0a6")
    ax.axhline(0, color="#9aa0a6", lw=0.6)
    ax.set_xlim(*c["xlim"])
    ax.set_ylim(-c["ylim"], c["ylim"])
    ax.set_aspect("equal")
    ax.axis("off")
    # the Mach colour bar inside the field, top left: white over a dark translucent pill so bright regions and grid lines
    # never wash out the label or ticks
    pill = FancyBboxPatch((0.015, 0.775), 0.37, 0.20, boxstyle="round,pad=0.01,rounding_size=0.015",
                          transform=ax.transAxes, facecolor=(0.0, 0.0, 0.0, 0.66), edgecolor=(1.0, 1.0, 1.0, 0.28),
                          linewidth=0.7, zorder=8)
    ax.add_patch(pill)
    cax = ax.inset_axes([0.075, 0.865, 0.25, 0.036], zorder=10)
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    ink = "white"
    lo, hi = im.get_clim()
    cb.set_ticks([lo, hi], labels=[f"{lo:.2f}", f"{hi:.2f}"])
    cb.outline.set_edgecolor(ink)
    cb.outline.set_linewidth(0.8)
    cb.ax.tick_params(color=ink, labelcolor=ink, labelsize=18, length=5, width=1.0)
    for t in cb.ax.get_xticklabels():
        t.set_fontfamily(FONT)
    cb.ax.xaxis.set_label_position("top")
    cb.set_label("Mach number", color=ink, fontsize=20, family=FONT, labelpad=5)
    fig.subplots_adjust(0, 0, 1, 1)
    p = out / f"fig-{case[3:]}-split.png"
    fig.savefig(p, dpi=160, facecolor="black", bbox_inches="tight", pad_inches=0)
    plt.close(fig)
    return p


def panels(case, z, out, h):
    c = CASES[case]
    plt.rcParams["font.family"] = "sans-serif"
    fig, axs = plt.subplots(2, 2, figsize=(16, 7.6), constrained_layout=True)
    for ax, (key, cmap, lab) in zip(axs.flat[:3], (("rho", "viridis", "density (code units, ρ∞ = 1.4)"),
                                                   ("p", "viridis", "pressure p/p∞"),
                                                   ("mach", "magma", "Mach number"))):
        f = uniform(z, key, c["xlim"], c["ylim"], h)
        full = np.concatenate([f[:, ::-1], f], axis=1)
        lo, hi = np.nanpercentile(f, 0.3), np.nanpercentile(f, 99.7)
        im = ax.imshow(full.T, origin="lower", extent=(c["xlim"][0], c["xlim"][1], -c["ylim"], c["ylim"]),
                       cmap=cmap, vmin=lo, vmax=hi, interpolation="bilinear")
        ax.add_collection(LineCollection(block_segments(z, c["xlim"], c["ylim"], mirror=True), colors="white",
                                         linewidths=0.15, alpha=0.4))
        body(ax, case)
        ax.set_title(lab + "  (AMR blocks below the axis)")
        fig.colorbar(im, ax=ax, shrink=0.8, pad=0.01)
    ax = axs.flat[3]
    lv = np.round(np.log2(z["d"][:, 0].max() / z["d"][:, 0])).astype(int)
    cm = plt.get_cmap("viridis", lv.max() + 1)
    for (x0, y0), (dx, dy), a, lev in zip(z["lo"], z["d"], z["rho"], lv):
        for sgn in (1, -1):
            ax.add_patch(plt.Rectangle((x0, sgn * y0), a.shape[0] * dx, sgn * a.shape[1] * dy, fc=cm(lev), ec="k",
                                       lw=0.25))
    body(ax, case, color="#e8e8e8")
    for lev in range(lv.max() + 1):
        ax.plot([], [], "s", color=cm(lev), label=f"dx = {z['d'][:, 0].max() / 2**lev:.4g}")
    ax.legend(loc="upper right", fontsize=7, ncol=2, framealpha=0.85)
    ax.set_title(f"AMR blocks on the meridian plane ({len(z['lo'])}), finest dx = {z['d'][:, 0].min():.4g}")
    for a in axs.flat:
        a.set_xlim(*c["xlim"])
        a.set_ylim(-c["ylim"], c["ylim"])
        a.set_aspect("equal")
        a.set_xlabel("x / D")
    fig.suptitle(f"fig. {case[3:]} {c['title']}, M∞ = {c['mach']}, t = {float(z['time']):.2f} (step {int(z['step'])})",
                 fontsize=13)
    p = out / f"fig-{case[3:]}-panels.png"
    fig.savefig(p, dpi=130)
    plt.close(fig)
    return p


def annotated(case, z, out, h):
    """The numerical schlieren (magma) above the axis, the flow's features annotated, no title, legend or axes."""
    c = CASES[case]
    grad = uniform(z, "grad", c["xlim"], c["ylim"], h)
    div = uniform(z, "div", c["xlim"], c["ylim"], h)
    s = div / c["mach"]  # div u D / U_inf (D = 1): grid-independent away from the discontinuities
    sch = 1.0 - np.exp(-6.0 * grad / np.nanpercentile(grad, 99.7))  # bright edges on black
    fig, ax = plt.subplots(figsize=(14, 4.4), facecolor="black")
    ext = (c["xlim"][0], c["xlim"][1], 0, c["ylim"])
    ax.imshow(sch.T, origin="lower", extent=ext, cmap="magma", vmin=0, vmax=1, interpolation="bilinear")
    body(ax, case, color="#d9d4c7", mirror=False)
    xs = np.linspace(c["xlim"][0], c["xlim"][1], s.shape[0])
    ys = np.linspace(0, c["ylim"], s.shape[1])
    # the start-up front: the density-gradient peak on r = 1 behind the body's own wave system, when it is a shock
    j = int(np.argmin(np.abs(ys - 1.0)))
    k = xs > c.get("front_after", 4.5)
    row = np.nan_to_num(grad[:, j])
    i = int(np.argmax(np.where(k, row, 0.0)))
    # only while the front can still be in the domain (t M < its end): later the peak is another shock
    in_domain = float(z["time"]) * c["mach"] < c["xlim"][1]
    xf = xs[i] if in_domain and row[i] > 0.3 and s[i, j] < -0.1 else None
    ink = "#f3efe4"
    kw = dict(fontsize=13, color=ink, family=FONT, arrowprops=dict(arrowstyle="->", color=ink, lw=0.8))
    if case == "fig259":
        b = np.radians(c["tm_beta"])
        xl = np.array([0.0, 2.4])
        ax.plot(xl, xl * np.tan(b), "--", color="#7fb3e6", lw=1.1)
        ax.annotate(f"conical shock; dashed: Taylor–Maccoll $\\beta$ = {c['tm_beta']:.1f}°", xy=(1.6, 1.6 * np.tan(b)),
                    xytext=(0.1, 2.55), **kw)
        lc = 0.5 / np.tan(np.radians(12.5))
        ax.annotate("expansion fan at the cone–cylinder\nshoulder (head: the first wave)", xy=(lc + 0.15, 0.65),
                    xytext=(2.9, 1.55), **kw)
        ax.annotate("conical flow region", xy=(1.2, 0.42), xytext=(-0.5, 0.95), **kw)
        ax.annotate("fan tail: the last expansion wave\n(no compression behind it)", xy=(5.6, 2.27), xytext=(4.3, 2.62),
                    **kw)
        if BASE_RUN:  # the base flow (fig. 259 at t = 8.70: div u D/U = +2.0 at (5.0, 0.59), -6.0 at (6.4, 0.58))
            xb = geo.BASE["fig259"]
            ax.annotate("expansion at the base edge", xy=(xb + 0.25, 0.62), xytext=(2.75, 0.8), **kw)
            ax.annotate("recompression shock at the wake's neck;\nbelow it the unsteady wake", xy=(6.4, 0.62),
                        xytext=(6.95, 1.12), ha="right", **kw)
    elif case == "fig260":  # placed on step 8000 (t = 4.59): div u D/U -2.4 at the nose (2.2, 0.34), the bow wave
        # -3.6 / -4.0 / -6.2 at (3.0, 1.12) / (3.5, 1.53) / (5.0, 2.62), +7.8 at the blend (2.8, 0.50), the base edge +11.7
        # at (4.38, 0.49), the wake's neck -15.3 at (6.12, 0.45)
        ax.annotate("isentropic compression on the concave nose:\nno shock at the body", xy=(1.6, 0.27),
                    xytext=(-0.5, 1.45), **kw)
        ax.annotate("the compression waves coalesce into\nthe bow wave, away from the body", xy=(3.5, 1.53),
                    xytext=(0.4, 3.1), **kw)
        ax.annotate("expansion where the nose\nblends into the cylinder", xy=(3.85, 0.95), xytext=(5.25, 2.25), **kw)
        ax.annotate("expansion at the base edge", xy=(4.60, 0.57), xytext=(5.00, 1.18), **kw)
        ax.annotate("recompression shock\nat the wake's neck", xy=(6.65, 0.64), xytext=(8.42, 1.55), ha="right", **kw)
    elif case == "fig257":  # placed on step 7500 (t = 4.72): the shock on Taylor-Maccoll's line to r ~ 2.6, behind it
        # beyond (x +0.08 at r 3.0); div u D/U +32 at the base edge (1.26, 0.51), the recompression -11.9 / -13.0 / -11.0 at
        # (2.40, 0.32) / (3.14, 0.68) / (3.51, 0.85), leaving the sting where the flow reattaches; the same within 0.05 on
        # the last step 13141 (t = 8.16), where the wake's eddies reach r ~ 0.85 under the recompression label
        b = np.radians(c["tm_beta"])
        xl = np.array([0.0, 3.0])
        ax.plot(xl, xl * np.tan(b), "--", color="#7fb3e6", lw=1.1)
        ax.annotate(f"conical shock; dashed: Taylor–Maccoll $\\beta$ = {c['tm_beta']:.1f}°", xy=(1.9, 1.9 * np.tan(b)),
                    xytext=(-0.5, 2.9), **kw)
        ax.annotate("conical flow region", xy=(0.9, 0.55), xytext=(-0.5, 1.3), **kw)
        ax.annotate("the base expansion reaches the shock\nand bends it back", xy=(3.6, 3.0), xytext=(3.9, 2.55), **kw)
        ax.annotate("expansion at\nthe base edge", xy=(geo.BASE[case] + 0.08, 0.53), xytext=(1.75, 0.95), **kw)
        ax.annotate("recompression shock where the flow\nreattaches on the sting", xy=(3.1, 0.66), xytext=(4.4, 0.82),
                    **kw)
    elif case == "fig258":  # placed on the last step 10568 (t = 6.12): the bow wave 0.149-0.165 D ahead of the tip on the
        # axis (the gradient's threshold, the oracle's mid pressure), at x 0.54 / 1.02 / 1.58 on r 1.5 / 2.0 / 2.5; div u D/U
        # +77 at the rim (0.30, 0.50); the recompression -16.7 / -12.2 / -11.5 at (1.74, 0.32) / (2.43, 0.47) / (3.11, 1.03),
        # its clean line above the wake from (1.92, 0.55) at slope 0.47
        ax.annotate("detached bow wave,\n0.16 D ahead of the tip", xy=(-0.13, 0.35), xytext=(-0.55, 2.2), **kw)
        ax.annotate("subsonic region between the wave\nand the cone's face", xy=(0.02, 0.22), xytext=(1.1, 1.4), **kw)
        ax.annotate("expansion\naround the rim", xy=(0.33, 0.53), xytext=(1.0, 0.62), **kw)
        ax.annotate("recompression shock where the flow\nreattaches on the sting", xy=(2.9, 1.01), xytext=(3.2, 1.95), **kw)
    elif case == "fig261":
        ax.annotate("attached nose shock (curved: it weakens\nas the expansion waves reach it)", xy=(1.5, 1.57),
                    xytext=(-0.5, 2.45), **kw)
        ax.annotate("expansion along the ogive, discretised by the STL:\none wave per ring of facet edges "
                    "(sagitta 1e-3)", xy=(1.45, 0.95), xytext=(2.4, 1.75), **kw)
        ax.annotate("boat-tail expansion", xy=(6.35, 0.55), xytext=(4.9, 1.2), **kw)
        if BASE_RUN:  # the base flow (t = 8.82: div u D/U +2.9 at (7.0, 0.54), -7.9 at (8.8, 0.74); held at t = 12.94)
            ax.annotate("expansion at the base edge", xy=(geo.BASE[case] + 0.15, 0.56), xytext=(7.2, 1.62), ha="right",
                        **kw)
            ax.annotate("recompression shock at the wake's neck;\nbelow it the unsteady wake", xy=(8.85, 0.76),
                        xytext=(9.8, 2.1), ha="right", **kw)
    if xf is not None:
        near_end = xf + 3.2 > c["xlim"][1]  # the label to the left of the front near the domain's end
        ax.annotate("start-up shock front (the impulsive start,\nmoving downstream; x = %.2f)" % xf, xy=(xf, 1.0),
                    xytext=(xf - 0.6 if near_end else xf + 0.4, 2.0), ha="right" if near_end else "left", **kw)
    ax.set_xlim(*c["xlim"])
    ax.set_ylim(0, c["ylim"])
    ax.set_aspect("equal")
    ax.axis("off")
    fig.subplots_adjust(0, 0, 1, 1)
    p = out / f"fig-{case[3:]}-flow.png"
    fig.savefig(p, dpi=150, facecolor="black", bbox_inches="tight", pad_inches=0)
    plt.close(fig)
    return p


def stream(case, z, out, h):
    """The meridian plane's shadowgraph with the in-plane streamlines, in the flow figure's frame; no text."""
    c = CASES[case]
    rho = uniform(z, "rho", c["xlim"], c["ylim"], h)
    u = uniform(z, "u", c["xlim"], c["ylim"], h)
    v = uniform(z, "v", c["xlim"], c["ylim"], h)
    xs = c["xlim"][0] + (np.arange(rho.shape[0]) + 0.5) * h
    ys = (np.arange(rho.shape[1]) + 0.5) * h
    solid = ys[None, :] < geo.radius(case, BASE_RUN, xs)[:, None]
    if "lap" in z:  # per block, on its own grid (album3d_extract.py)
        lap = uniform(z, "lap", c["xlim"], c["ylim"], h)
    else:  # on the painted image: the coarse blocks' staircase shows as grid-scale noise
        q = np.nan_to_num(np.where(solid, np.nan, rho), nan=float(np.nanmean(rho)))
        q = np.concatenate([q[:, :1][:, ::-1], q, q[:, -1:]], axis=1)
        q = np.concatenate([q[:1], q, q[-1:]], axis=0)
        lap = (q[2:, 1:-1] + q[:-2, 1:-1] + q[1:-1, 2:] + q[1:-1, :-2] - 4.0 * q[1:-1, 1:-1]) / h**2
    lap = np.nan_to_num(lap)
    lap[solid] = 0.0
    scale = float(np.nanpercentile(np.abs(lap[~solid]), 99.3))
    img = 0.5 + 0.5 * np.tanh(1.6 * gauss_blur(-lap / scale, 1.0))
    fig, ax = plt.subplots(figsize=(14, 4.4))
    ext = (c["xlim"][0], c["xlim"][1], 0, c["ylim"])
    ax.imshow(img.T, origin="lower", extent=ext, cmap="gray", vmin=0, vmax=1, interpolation="bilinear")
    st = STREAM
    k = max(1, int(round(st["lattice"] / h)))  # the velocity on a coarser lattice for the streamlines
    uu, vv = np.where(solid, np.nan, u)[::k, ::k], np.where(solid, np.nan, v)[::k, ::k]
    kw = dict(color=st["color"], linewidth=st["linewidth"], arrowstyle="-", broken_streamlines=False, density=10,
              zorder=3)
    n = st["n_in"]
    y0 = ys[::k][0]  # the velocity lattice's first row: streamplot refuses seeds outside it
    r0 = y0 + (c["ylim"] - y0) * ((np.arange(n) + 0.5) / n) ** st["cluster"]  # clustered towards the axis
    ax.streamplot(xs[::k], ys[::k], uu.T, vv.T, start_points=np.column_stack([np.full(n, xs[k]), r0]),
                  integration_direction="forward", **kw)
    if BASE_RUN:  # the wake (behind the base, slow): evenly placed lines
        mach = uniform(z, "mach", c["xlim"], c["ylim"], h)[::k, ::k]
        wake = (xs[::k, None] > geo.BASE[case]) & (np.nan_to_num(mach) < st["wake_mach"])
        uw, vw = np.where(wake, uu, np.nan), np.where(wake, vv, np.nan)
        sw = st["wake_spacing"]
        dens = ((c["xlim"][1] - c["xlim"][0]) / (30 * sw), c["ylim"] / (30 * sw))  # streamplot: 30 cells per density
        ax.streamplot(xs[::k], ys[::k], uw.T, vw.T, density=dens, color=kw["color"], linewidth=kw["linewidth"],
                      arrowstyle="-", minlength=0.005, zorder=3)  # minlength: a fraction of the axes (default 0.1)
    body(ax, case, color="0.06", mirror=False)
    ax.set_xlim(*c["xlim"])
    ax.set_ylim(0, c["ylim"])
    ax.set_aspect("equal")
    ax.axis("off")
    fig.subplots_adjust(0, 0, 1, 1)
    p = out / f"fig-{case[3:]}-stream.png"
    fig.savefig(p, dpi=150, bbox_inches="tight", pad_inches=0)
    plt.close(fig)
    return p


def main() -> int:
    global BASE_RUN, FONT
    BASE_RUN = "--base" in sys.argv[3:]
    FONT = iris_font()
    plt.rcParams["mathtext.fontset"] = "stix"  # Baskerville F has no Greek: the symbols in STIX, a Baskerville-like serif
    if BASE_RUN:
        for case, xlim in XLIM_BASE.items():
            CASES[case]["xlim"] = xlim
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    for case in CASES:
        f = src / f"{case}.npz"
        if not f.exists():
            continue
        z = load(f)
        h = float(z["d"][:, 0].min())
        for fn in (vandyke, split, annotated, stream) + ((panels,) if "--panels" in sys.argv[3:] else ()):
            print(fn(case, z, out) if fn is vandyke else fn(case, z, out, h), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
