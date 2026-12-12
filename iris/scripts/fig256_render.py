#!/usr/bin/env python3
"""Figures of Album fig. 256, the wedge-plate at Mach 1.32 (issue #174, 2.2), from a run's checkpoints.

  fig-256-plate.png   the infinite-fringe interferogram (shadowgraph.py's fringes: dark on the half-integer levels of
                      (rho - rho_inf) / --fringe) in the trace's window (x -9.0 .. 18.3 h, y -17.0 .. 16.5 h from the
                      apex), the body's silhouette, no text;
  fig-256-flow.png    the numerical schlieren (magma, |grad rho|) above the axis with the sonic line (dashed) and the
                      flow's features annotated in Baskerville F (album3d_render.iris_font), an inset on the apex
                      showing the standoff; no title, legend or axes;
  FRAMES/frame-NNNN.png and FRAMES/frames.txt (with --frames DIR): the plate's look and window at every checkpoint,
                      for the animation (ffmpeg, the companion's recipe);
  DUMP/step-NNNNNNNNN.npz (with --dump DIR, numpy and h5py only, no figure): the density in the plate's window at every
                      checkpoint, for --frames where the checkpoints are not (RUN is then the dump directory).

Usage: fig256_render.py RUN OUT_DIR --fringe DRHO [--step N] [--frames DIR]   (needs matplotlib)
       fig256_render.py RUN --dump DIR                                          (numpy and h5py only)
       fig256_render.py DUMP --frames DIR --fringe DRHO --body LOOP              (frames from a dump)
"""

from __future__ import annotations

import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import shadowgraph as sg  # noqa: E402

GAMMA = 1.4
RHO_INF = 1.4
WINDOW = (-9.0, 18.3, -17.0, 16.5)  # the trace's frame, in h from the apex (iris/figures/fig-256/fig-256.md)
HALF_ANGLE = 10.0


def fields(run: Path, step: int):
    """Density, pressure and Mach number images of a checkpoint on the finest spacing, and the extent."""
    ini = sg.read_ini(run)
    ngc = int(ini["grid"]["ngc"])
    null = [ini["grid"].get(f"null_{a}", ".false.").strip().lower() in (".true.", "true", "t") for a in sg.AXES]
    q = {}
    for v in ("r", "ru", "rv", "rE"):
        q[v], ext, axes = sg.make_image(sg.read_blocks(run, step, ngc, v), ngc, null, "density", 2)
    r = q["r"]
    p = (GAMMA - 1.0) * (q["rE"] - 0.5 * (q["ru"] ** 2 + q["rv"] ** 2) / r)
    mach = np.hypot(q["ru"], q["rv"]) / r / np.sqrt(GAMMA * np.abs(p) / r)
    return r, p, mach, tuple(float(e) for e in ext), axes


def crop(img, ext, win):
    """The part of an image [x, y] inside a window, and its extent."""
    nx, ny = img.shape
    dx, dy = (ext[1] - ext[0]) / nx, (ext[3] - ext[2]) / ny
    i0, i1 = int(round((win[0] - ext[0]) / dx)), int(round((win[1] - ext[0]) / dx))
    j0, j1 = int(round((win[2] - ext[2]) / dy)), int(round((win[3] - ext[2]) / dy))
    i0, j0, i1, j1 = max(i0, 0), max(j0, 0), min(i1, nx), min(j1, ny)
    return img[i0:i1, j0:j1], (ext[0] + i0 * dx, ext[0] + i1 * dx, ext[2] + j0 * dy, ext[2] + j1 * dy)


def time_of(run: Path, step: int) -> float:
    """A checkpoint's time from its XDMF."""
    xd = next(run.glob(f"*-{step:09d}.xdmf"))
    return float(re.search(r'<Time Value="([^"]+)"', xd.read_text()).group(1))


def plate(run, step, fringe, body, out, width_px=900):
    """The interferogram in the trace's window, the body's silhouette, no text."""
    r, _, _, ext, axes = fields(run, step)
    img, e = crop(r, ext, WINDOW)
    plate_image(img, e, fringe, sg.body_polygons(body, axes, []), out, width_px)


def plate_image(img, e, fringe, polys, out, width_px=900):
    """The interferogram of a density image [x, y] of extent e, the body's polygons on it."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    w, h = e[1] - e[0], e[3] - e[2]
    fig = plt.figure(figsize=(width_px / 150.0, width_px / 150.0 * h / w), dpi=150)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(sg.fringes(img, fringe, RHO_INF).T, origin="lower", extent=e, cmap="gray", vmin=0.0, vmax=1.0,
              interpolation="bilinear")
    ax.add_collection(PolyCollection(polys, facecolors="0.15", edgecolors="0.15"))
    ax.set_xlim(e[0], e[1])
    ax.set_ylim(e[2], e[3])
    ax.set_axis_off()
    fig.savefig(out)
    plt.close(fig)


def wave_x(p, ext, y, rise=1.02):
    """The bow wave's x on the line y: the first crossing of the pressure `rise` from the inflow (interpolated)."""
    nx, ny = p.shape
    j = int((y - ext[2]) / (ext[3] - ext[2]) * ny)
    k = np.nonzero(p[:, j] > rise)[0]
    if not k.size:
        return math.nan
    dx = (ext[1] - ext[0]) / nx
    i = k[0]
    frac = (rise - p[i - 1, j]) / (p[i, j] - p[i - 1, j]) if i > 0 else 0.5
    return ext[0] + (i - 0.5 + frac) * dx  # between the pixel centres, as the oracle's standoff


def near_body(polys, xs, ys, r):
    """Pixels [x, y] inside a body or within r of it (its stair-stepped cells light up in |grad rho|)."""
    from matplotlib.path import Path as MPath

    pts = np.column_stack([np.repeat(xs, ys.size), np.tile(ys, xs.size)])
    m = np.zeros(pts.shape[0], bool)
    for poly in polys:
        path = MPath(poly)
        m |= path.contains_points(pts, radius=r) | path.contains_points(pts, radius=-r)
    return m.reshape(xs.size, ys.size)


def schlieren(rr, d, mask):
    """Bright edges on black from |grad rho|, the masked pixels dark."""
    g = np.hypot(*np.gradient(rr, d))
    g[mask] = 0.0
    return 1.0 - np.exp(-6.0 * g / np.nanpercentile(g, 99.7))


def flow(run, step, body, out):
    """The numerical schlieren (magma) above the axis, the sonic line, the features annotated, an apex inset."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    import album3d_render as a3

    font = a3.iris_font()
    r, p, mach, ext, axes = fields(run, step)
    win = (-3.0, 18.0, 0.0, 12.0)
    rr, e = crop(r, ext, win)
    mm, _ = crop(mach, ext, win)
    pp, _ = crop(p, ext, win)
    d = (e[1] - e[0]) / rr.shape[0]
    polys = sg.body_polygons(body, axes, [])
    xs = e[0] + (np.arange(rr.shape[0]) + 0.5) * d
    ys = e[2] + (np.arange(rr.shape[1]) + 0.5) * d
    sch = schlieren(rr, d, near_body(polys, xs, ys, 2.0 * d))
    fig, ax = plt.subplots(figsize=(14, 14 * (e[3] - e[2]) / (e[1] - e[0])), facecolor="black")
    fig.subplots_adjust(0, 0, 1, 1)
    ax.imshow(sch.T, origin="lower", extent=e, cmap="magma", vmin=0, vmax=1, interpolation="bilinear")
    ax.contour(xs, ys, mm.T, levels=[1.0], colors="#7fb3e6", linestyles="--", linewidths=1.0)
    ax.add_collection(PolyCollection(polys, facecolors="#d9d4c7", edgecolors="#d9d4c7"))
    ax.set_xlim(e[0], e[1])
    ax.set_ylim(e[2], e[3])
    ax.set_axis_off()
    ink = "#f3efe4"
    kw = dict(fontsize=13, color=ink, family=font, arrowprops=dict(arrowstyle="->", color=ink, lw=0.8))
    lw = 1.0 / math.tan(math.radians(HALF_ANGLE))
    m_inf = float(np.nanmedian(mm[:, -1][xs < -2.0])) if np.any(xs < -2.0) else 1.32
    mu = math.degrees(math.asin(1.0 / m_inf))
    x3, x9 = wave_x(pp, e, 3.0), wave_x(pp, e, 9.0)
    ax.annotate("detached bow wave", xy=(x3, 3.0), xytext=(x3 - 2.6, 4.6), **kw)
    ax.annotate(f"far out it weakens and bends\ntowards the Mach angle, μ = {mu:.1f}°", xy=(x9, 9.0),
                xytext=(x9 + 2.2, 10.9), **kw)
    ax.annotate("subsonic region behind the wave\n(dashed: the sonic line)", xy=(2.5, 1.0), xytext=(0.9, 2.7), **kw)
    ax.annotate("expansion fan at the shoulder:\nthe flow turns sonic at the corner", xy=(lw + 0.6, 1.6),
                xytext=(lw + 1.8, 3.4), **kw)
    ax.annotate("the plate", xy=(12.0, 1.0), xytext=(12.6, 2.3), **kw)
    ins = ax.inset_axes([0.66, 0.50, 0.32, 0.36])
    zi = (-0.6, 1.2, 0.0, 0.9)
    zr, ze = crop(r, ext, zi)
    zm, _ = crop(mach, ext, zi)
    zd = (ze[1] - ze[0]) / zr.shape[0]
    zx = ze[0] + (np.arange(zr.shape[0]) + 0.5) * zd
    zy = ze[2] + (np.arange(zr.shape[1]) + 0.5) * zd
    ins.imshow(schlieren(zr, zd, near_body(polys, zx, zy, 3.0 * zd)).T, origin="lower", extent=ze, cmap="magma",
               vmin=0, vmax=1, interpolation="nearest")
    ins.contour(zx, zy, zm.T, levels=[1.0], colors="#7fb3e6", linestyles="--", linewidths=1.0)
    ins.add_collection(PolyCollection(polys, facecolors="#d9d4c7", edgecolors="#d9d4c7", linewidths=2.5))
    ins.set_xlim(ze[0], ze[1])
    ins.set_ylim(ze[2], ze[3])
    ins.set_xticks([])
    ins.set_yticks([])
    for s in ins.spines.values():
        s.set_color(ink)
    p2n = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (m_inf**2 - 1.0)  # the normal shock's pressure ratio at the run's Mach
    xw = wave_x(p, ext, 0.5 * d, rise=1.0 + 0.5 * (p2n - 1.0))
    ins.annotate("", xy=(xw, 0.04), xytext=(0.0, 0.04), arrowprops=dict(arrowstyle="<->", color=ink, lw=0.9))
    ins.text(0.45, 0.55, f"the apex: standoff {-xw:.2f} h,\nthe sonic line dashed", color=ink, family=font,
             fontsize=12, ha="left")
    ax.indicate_inset_zoom(ins, edgecolor=ink)
    fig.savefig(out, facecolor="black")
    plt.close(fig)


def dump(run, out_dir: Path):
    """The density in the plate's window at every checkpoint (numpy and h5py only), for frames made elsewhere."""
    out_dir.mkdir(parents=True, exist_ok=True)
    ini = sg.read_ini(run)
    ngc = int(ini["grid"]["ngc"])
    null = [ini["grid"].get(f"null_{a}", ".false.").strip().lower() in (".true.", "true", "t") for a in sg.AXES]
    for s in sg.steps(run):
        if (out_dir / f"step-{s:09d}.npz").is_file():  # a dump resumed
            continue
        r, ext, axes = sg.make_image(sg.read_blocks(run, s, ngc, "r"), ngc, null, "density", 2)
        img, e = crop(r, tuple(float(x) for x in ext), WINDOW)
        np.savez_compressed(out_dir / f"step-{s:09d}.npz", rho=img.astype(np.float32), ext=np.array(e),
                            axes=np.array(axes), t=time_of(run, s))
    return len(sg.steps(run))


def frames(run, fringe, body, out_dir: Path, width_px=900):
    """The plate's look at every checkpoint (of a run, or of its --dump), and the frame -> step, time map."""
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    dumped = sorted(run.glob("step-*.npz"))
    if dumped:
        for n, f in enumerate(dumped):
            d = np.load(f)
            e = tuple(float(x) for x in d["ext"])
            polys = sg.body_polygons(body, tuple(int(a) for a in d["axes"]), [])
            plate_image(d["rho"].astype(np.float64), e, fringe, polys, out_dir / f"frame-{n:04d}.png", width_px)
            rows.append(f"{n:4d} {int(f.stem.split('-')[1]):9d} {float(d['t']):.6f}")
    else:
        for n, s in enumerate(sg.steps(run)):
            plate(run, s, fringe, body, out_dir / f"frame-{n:04d}.png", width_px)
            rows.append(f"{n:4d} {s:9d} {time_of(run, s):.6f}")
    (out_dir / "frames.txt").write_text("# frame step time\n" + "\n".join(rows) + "\n")


def main() -> int:
    """Write the figures."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run", type=Path, help="the run (or, with --frames alone, its --dump directory)")
    ap.add_argument("out", type=Path, nargs="?", default=None, help="where the plate and the flow figure go")
    ap.add_argument("--fringe", type=float, default=None, help="the density step of one fringe (the oracle's)")
    ap.add_argument("--step", type=int, default=None, help="checkpoint (default the last)")
    ap.add_argument("--body", type=Path, default=None, help="the body's loop (default RUN/wedge-plate.loop)")
    ap.add_argument("--frames", type=Path, default=None, help="also write the animation's frames there")
    ap.add_argument("--dump", type=Path, default=None, help="only dump the window's density of every checkpoint")
    a = ap.parse_args()
    if a.dump:
        print(f"fig256_render: {dump(a.run, a.dump)} checkpoints -> {a.dump}")
        return 0
    if a.fringe is None:
        ap.error("--fringe is required (the oracle's density step)")
    body = a.body or a.run / "wedge-plate.loop"
    if a.out:
        step = a.step if a.step is not None else sg.steps(a.run)[-1]
        a.out.mkdir(parents=True, exist_ok=True)
        plate(a.run, step, a.fringe, body, a.out / "fig-256-plate.png")
        flow(a.run, step, body, a.out / "fig-256-flow.png")
        print(f"fig256_render: step {step} (t {time_of(a.run, step):.3f}) -> {a.out}")
    if a.frames:
        frames(a.run, a.fringe, body, a.frames)
        print(f"fig256_render: {len(list(a.frames.glob('frame-*.png')))} frames -> {a.frames}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
