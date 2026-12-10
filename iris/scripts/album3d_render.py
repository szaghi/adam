#!/usr/bin/env python3
"""Figures of the 3-D Album runs (issue #170, 5.3/5.4) from album3d_extract.py's .npz (one checkpoint per case).

Per case:
  fig-NNN-plate.png     the line-of-sight shadowgraph in the photograph's window, grey film, grain, vignette, the
                        body's silhouette, no text; its details in fig-NNN-plate.md;
  fig-NNN-split.png     the hero image: Mach number (magma) above the axis, numerical schlieren below, AMR block
                        outlines on the Mach half;
  fig-NNN-panels.png    density (viridis), pressure (viridis), Mach (magma) and the AMR levels, each mirrored;
  fig-NNN-flow.png      schlieren with the compressions (div u < 0) in red and the expansions in blue, the
                        discontinuities labelled; for fig. 259 the Taylor-Maccoll shock line of the cone, dashed.

Usage: album3d_render.py DATA_DIR OUT_DIR   (needs matplotlib)
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.patches import Polygon  # noqa: E402

CASES = {
    "fig259": dict(title="cone–cylinder", mach=1.84, cone=12.5, tm_beta=35.082, xlim=(-0.6, 9.0), ylim=3.0),
    "fig261": dict(title="ogive–cylinder", mach=1.7, xlim=(-0.6, 6.85), ylim=3.0),
}


def profile(case):
    """The body's meridian profile (x, r), closed along the axis."""
    if case == "fig259":
        lc = 0.5 / np.tan(np.radians(12.5))
        x, r = [0.0, lc, 10.3, 10.3], [0.0, 0.5, 0.5, 0.0]
    else:
        rr, ln = 0.5, 2.05
        rho = (rr**2 + ln**2) / (2 * rr)
        xs = np.linspace(0, ln, 80)
        x = list(xs) + [ln + 4.2, ln + 4.8, ln + 4.8]
        r = list(np.sqrt(rho**2 - (ln - xs) ** 2) - (rho - rr)) + [0.5, 0.5 - 0.6 * np.tan(np.radians(2)), 0.0]
    return np.column_stack([x, r])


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
    for k in ("rho", "p", "mach", "grad", "u", "v", "div"):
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


# The photographs' frames, in calibres from the tip (x along the axis, r up / down from it), measured on the llm-wiki's
# traces (fluid-motion-album, figures/fig-25{9,61}-p16{0,1}-a.svg): the plate shows the same window, cut at the end of
# the computed domain when the photograph extends past it.
PLATES = {
    "fig259": dict(x=(-0.10, 5.65), down=1.43, up=2.12, base=4.6, photo="fig-259-p160-a.svg",
                   credit="A. C. Charters"),
    "fig261": dict(x=(-0.10, 9.00), down=4.54, up=4.38, base=6.85, photo="fig-261-p161-a.svg",
                   credit="Aerodynamics Range Facility, U.S. Army Ballistic Research Laboratory"),
}


def vandyke(case, z, out):
    """The plate: the line-of-sight shadowgraph in the photograph's window, grey film, no text (the details go to the
    companion <case>-vandyke.md)."""
    c, pl = CASES[case], PLATES[case]
    img, ext = z["shadowgraph"], z["extent"]  # [x, y] on y >= 0
    full = np.concatenate([img[:, ::-1], img], axis=1)
    v = -full / np.nanpercentile(np.abs(full), 99.3)
    v = gauss_blur(np.nan_to_num(v), 1.1)
    v = 0.5 + 0.5 * np.tanh(1.6 * v)  # film response
    rng = np.random.default_rng(259 if case == "fig259" else 261)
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
    (out / f"fig-{case[3:]}-plate.md").write_text(f"""# Plate: Album fig. {num}, {c['title']} at Mach {c['mach']}

![Album fig. {num}: numerical shadowgraph]({p.name})

- **What it is**: the numerical shadowgraph of FLUME's level-5 Euler solution on a FOSSIL STL body, the Laplacian of the
  density integrated along a line of sight across the axis (the quarter domain mirrored), grey film response, grain
  and vignette added; the body painted black from its meridian profile.
- **Original**: Van Dyke, *An Album of Fluid Motion* (1982), fig. {num}; photograph credit: {pl['credit']} (no
  published work cited). No part of the photograph is reproduced: only its window, measured on the llm-wiki's trace
  `{pl['photo']}`.
- **Conditions**: free stream Mach {c['mach']}, inviscid: the photograph's viscous features (the boundary layer, the
  waves its turbulence or the surface's roughness radiate) are absent.
- **State**: step {int(z['step'])}, $t$ = {float(z['time']):.2f} (code units: calibre 1, sound speed 1), the end of two
  flow-throughs.
- **Window**: $x$ = {x0:.2f} to {x1:.2f} calibres from the tip, $r$ = -{pl['down']:.2f} to +{pl['up']:.2f} (the
  photograph's: $x$ = {pl['x'][0]:.2f} to {pl['x'][1]:.2f}, the body's base at {pl['base']:.2f}).
- **Not computed**: {"the window is cut at the end of the domain, the base plane: " if cut else ""}the base
  {"and the wake behind it are" if cut else "is not modelled (the cylinder runs through the outflow at x = 9), so the flow around and behind it is"}
  missing. A flat base's convex 90 degree corner breaks the immersed boundary on fine grids (#170, open defect).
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
    ax.add_collection(LineCollection(block_segments(z, c["xlim"], c["ylim"]), colors="white", linewidths=0.25,
                                     alpha=0.45))
    body(ax, case, color="#9aa0a6")
    ax.axhline(0, color="#9aa0a6", lw=0.6)
    ax.set_xlim(*c["xlim"])
    ax.set_ylim(-c["ylim"], c["ylim"])
    ax.set_aspect("equal")
    ax.axis("off")
    cb = fig.colorbar(im, ax=ax, shrink=0.45, pad=0.01, anchor=(0, 0.95))
    cb.set_label("Mach number", color="white")
    cb.ax.yaxis.set_tick_params(color="white", labelcolor="white")
    ax.text(c["xlim"][0] + 0.1, c["ylim"] - 0.25, "Mach number + AMR blocks", color="white", fontsize=10)
    ax.text(c["xlim"][0] + 0.1, -c["ylim"] + 0.12, "numerical schlieren", color="white", fontsize=10)
    ax.set_title(f"fig. {case[3:]} {c['title']}, M∞ = {c['mach']}, t = {float(z['time']):.2f}  "
                 f"(FLUME + FOSSIL, {len(z['lo'])} blocks on the meridian plane)", color="white", fontsize=11)
    fig.tight_layout()
    p = out / f"fig-{case[3:]}-split.png"
    fig.savefig(p, dpi=160, facecolor="black", bbox_inches="tight", pad_inches=0.15)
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
    c = CASES[case]
    grad = uniform(z, "grad", c["xlim"], c["ylim"], h)
    div = uniform(z, "div", c["xlim"], c["ylim"], h)
    s = div / c["mach"]  # div u D / U_inf (D = 1): grid-independent away from the discontinuities
    sch = np.exp(-10.0 * grad / np.nanpercentile(grad, 99.7))
    plt.rcParams["font.family"] = "sans-serif"
    fig, ax = plt.subplots(figsize=(14, 4.4))
    ext = (c["xlim"][0], c["xlim"][1], 0, c["ylim"])
    ax.imshow(sch.T, origin="lower", extent=ext, cmap="gray", vmin=-0.4, vmax=1.1, interpolation="bilinear")
    with np.errstate(invalid="ignore", divide="ignore"):
        a_c = np.clip(np.log10(np.maximum(-s, 1e-9) / 0.15) / np.log10(20.0), 0, 1)  # -0.15 .. -3
        a_e = np.clip(np.log10(np.maximum(s, 1e-9) / 0.08) / np.log10(8.0), 0, 1)  # 0.08 .. 0.64
    rgba = np.zeros(s.shape[::-1] + (4,))
    rgba[..., :3] = np.where((a_c >= a_e).T[..., None], [0.78, 0.13, 0.11], [0.12, 0.42, 0.78])
    rgba[..., 3] = np.nan_to_num(np.maximum(0.9 * a_c, 0.65 * a_e)).T
    ax.imshow(rgba, origin="lower", extent=ext, interpolation="bilinear")
    body(ax, case, mirror=False)
    xs = np.linspace(c["xlim"][0], c["xlim"][1], s.shape[0])
    ys = np.linspace(0, c["ylim"], s.shape[1])
    # the start-up front: the density-gradient peak on r = 1 behind the body's own wave system, when it is a shock
    j = int(np.argmin(np.abs(ys - 1.0)))
    k = xs > c.get("front_after", 4.5)
    row = np.nan_to_num(grad[:, j])
    i = int(np.argmax(np.where(k, row, 0.0)))
    xf = xs[i] if row[i] > 0.3 and s[i, j] < -0.1 else None
    kw = dict(fontsize=9, color="black", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.5", alpha=0.9),
              arrowprops=dict(arrowstyle="->", color="0.15", lw=0.9))
    if case == "fig259":
        b = np.radians(c["tm_beta"])
        xl = np.array([0.0, 2.4])
        ax.plot(xl, xl * np.tan(b), "--", color="#1f77b4", lw=1.1)
        ax.annotate(f"conical shock; dashed: Taylor–Maccoll β = {c['tm_beta']:.1f}°", xy=(1.6, 1.6 * np.tan(b)),
                    xytext=(0.1, 2.55), **kw)
        lc = 0.5 / np.tan(np.radians(12.5))
        ax.annotate("expansion fan at the cone–cylinder\nshoulder (head: the first wave)", xy=(lc + 0.15, 0.65),
                    xytext=(2.9, 1.55),
                    **kw)
        ax.annotate("conical flow region", xy=(1.2, 0.42), xytext=(0.6, 1.05), **kw)
        ax.annotate("fan tail: the last expansion wave\n(no compression behind it)", xy=(4.6, 1.75), xytext=(5.2, 2.55),
                    **kw)
    else:
        ax.annotate("attached nose shock (curved: it weakens\nas the expansion waves reach it)", xy=(1.5, 1.57),
                    xytext=(-0.5, 2.45), **kw)
        ax.annotate("expansion along the ogive, discretised by the STL:\none wave per ring of facet edges "
                    "(sagitta 1e-3)", xy=(1.45, 0.95), xytext=(2.4, 1.75), **kw)
        ax.annotate("boat-tail expansion", xy=(6.35, 0.55), xytext=(4.9, 1.2), **kw)
        ax.text(3.4, 0.15 + c["ylim"] - 0.5, "the start-up front has left the domain (t M∞ > 6.85)", fontsize=8,
                color="0.25", style="italic")
    if xf is not None:
        ax.annotate("start-up shock front (the impulsive start,\nmoving downstream; x = %.2f)" % xf, xy=(xf, 1.0),
                    xytext=(xf + 0.4, 1.9), **kw)
    ax.plot([], [], "s", color="#c72220", label="compression, div u D/U∞ < -0.15 (log)")
    ax.plot([], [], "s", color="#1f6bc7", label="expansion, div u D/U∞ > 0.08 (log)")
    ax.legend(loc="lower right", fontsize=8, framealpha=0.9)
    ax.set_xlim(*c["xlim"])
    ax.set_ylim(0, c["ylim"])
    ax.set_aspect("equal")
    ax.set_xlabel("x / D")
    ax.set_ylabel("r / D")
    ax.set_title(f"fig. {case[3:]} {c['title']}, M∞ = {c['mach']}, t = {float(z['time']):.2f}: "
                 "schlieren with the flow's discontinuities", fontsize=11)
    fig.tight_layout()
    p = out / f"fig-{case[3:]}-flow.png"
    fig.savefig(p, dpi=150, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)
    return p


def main() -> int:
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    for case in CASES:
        f = src / f"{case}.npz"
        if not f.exists():
            continue
        z = load(f)
        h = float(z["d"][:, 0].min())
        for fn in (vandyke, split, panels, annotated):
            print(fn(case, z, out) if fn is vandyke else fn(case, z, out, h), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
