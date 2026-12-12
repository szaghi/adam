#!/usr/bin/env python3
"""Measure the ogive-cylinder of Album fig. 261 on the llm-wiki's trace of the photograph (issue #170, decision D7).

The fluid-motion-album bundle of the llm-wiki holds a vector trace of each photograph (`wiki/figures/fig-261-p161-a.svg`,
a potrace of the scan). Rasterised (e.g. `inkscape fig-261-p161-a.svg --export-type=png --export-width=1980`), the
body is the black silhouette. Along each pixel column the silhouette's run through the body axis gives the radius; the
diameter D is the median run over the cylinder (3 to 5.5 calibres from the tip). Reported:
* the axis tilt in the frame (a line fitted to the run centres over the cylinder);
* the tangent-ogive length that fits the measured radius best over 0.1 to 3 calibres (least squares in r/R, the ogive
  r(x) = sqrt(rho^2 - (L - x)^2) - (rho - R), rho = (R^2 + L^2) / (2R), radius R = D/2);
* the body length in calibres and the radius over the last calibre (the boattail's drop).

Measured (2026-12-06, the 1980-pixel raster): D = 214 px, axis tilt 0.64 deg, ogive 2.05 calibres (rms 0.05 R),
length 6.79 calibres from the first column where the axis row is black (6.85 from the visible tip), the radius
falling about 5 % over the last 0.6 calibre: the inputs of make_album3d.py fig261.

With --wedge-plate (Album fig. 256, issue #174 1.1) the trace is a fringe interferogram: the body has the grey of the
dark fringes, so it is taken from its runs through the axis row where they are bounded by lighter pixels. Reported:
* the plate's thickness 2h and the axis row (the median run over --plate-cols), the thickness's interquartile range;
* the lower flank: a line fitted to the run's lower edge over --flank-cols (outliers above 3 px dropped twice, where a
  dark fringe touches the body), its angle and the shoulder (the line on the plate's lower edge); the fringes merge with
  the upper flank, which is not measured;
* the apex: the shoulder minus h / tan(--angle) (the printed angle), and the lower flank's line on the axis row; near
  the tip the body's grey merges with the bow wave's dark band and the stagnation rings, so the trace bounds it only to
  a range;
* the bow wave's vertex: the first dark run on the axis row scanning from --left towards the body (its front and
  centre);
* the dark bands crossed on two vertical segments read on zooms of the trace (--path-a, --path-b: a column and its two
  rows): A through the tip, from the body up to the bow wave (the stagnation rings), B in the shoulder's fan, from the
  plate up to the window's top (the wave leaves the window before that column); each counted on the column and 7 px to
  each side, since the trace's posterisation merges half-tones (a scan down from the top for the wave mistook the free
  stream's dark blotches for it). Both sit where the fringes converge (the tip; the shoulder, the sonic corner where
  every density contour of the subsonic region ends), and there the posterisation merges them: they undercount;
* the fringes behind the bow wave on rows through the fan, far from both convergence points (--rows, up to column
  --row-end): the wave's band is the first dark band from --row-wave-from on, the count is of the bands after it; these
  calibrate the interferogram's density step (fig256_oracle.py).
--json writes them, --overlay draws the fits on the raster.

Usage: measure_trace.py RASTER.png [--axis-row 936]
       measure_trace.py RASTER.png --wedge-plate [--axis-row 1095] [--json M.json] [--overlay O.png]
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import json

import matplotlib.image as mpimg
import numpy as np


def ogive(x, lc):
    """r/R of a tangent ogive of lc calibres (radius 0.5 calibre) at x calibres from the tip."""
    rc = 0.5
    rho = (rc**2 + lc**2) / (2.0 * rc)
    xx = np.minimum(x, lc)
    return (np.sqrt(np.maximum(rho**2 - (lc - xx) ** 2, 0.0)) - (rho - rc)) / rc


def dark_run(dark, x, row):
    """The dark run through (row, x): its top and bottom rows, or None."""
    col = dark[:, x]
    if not col[row]:
        return None
    t, b = row, row
    while t > 0 and col[t - 1]:
        t -= 1
    while b < len(col) - 1 and col[b + 1]:
        b += 1
    return t, b


def robust_line(x, y, tol=3.0):
    """A line fitted to (x, y), the points farther than tol dropped twice: slope, intercept, points kept."""
    keep = np.ones(len(x), bool)
    for _ in range(3):
        k, c = np.polyfit(x[keep], y[keep], 1)
        keep = np.abs(y - (k * x + c)) <= tol
    k, c = np.polyfit(x[keep], y[keep], 1)
    return float(k), float(c), int(keep.sum())


def bands(line):
    """The dark bands (runs of at least two dark pixels) along a 1-D boolean line."""
    n, run = 0, 0
    for v in line:
        run = run + 1 if v else 0
        if run == 2:
            n += 1
    return n


def wedge_plate(img, a) -> int:
    """Album fig. 256: the wedge-plate, the bow wave's vertex and two fringe counts on the interferogram's trace."""
    grey = (img[..., :3].mean(axis=2) if img.ndim == 3 else img) * 255.0
    dark = grey <= 70.0
    plate = [dark_run(dark, x, a.axis_row) for x in range(a.plate_cols[0], a.plate_cols[1] + 1)]
    plate = np.array([r for r in plate if r is not None], float)
    top, bot = float(np.median(plate[:, 0])), float(np.median(plate[:, 1]))
    thick, axis = bot - top + 1.0, 0.5 * (top + bot)
    q1, q3 = np.percentile(plate[:, 1] - plate[:, 0] + 1.0, [25, 75])
    spread = float(q3 - q1)  # the thickness's interquartile range: a dark fringe touching an edge widens a few runs
    xs, bs = [], []
    for x in range(a.flank_cols[0], a.flank_cols[1] + 1):
        r = dark_run(dark, x, int(round(axis)))
        if r is not None:
            xs.append(x)
            bs.append(r[1])
    xs, bs = np.array(xs, float), np.array(bs, float)
    kl, cl, nl = robust_line(xs, bs)
    ang_l = math.degrees(math.atan(kl))
    h = 0.5 * thick
    apex_l = (axis - cl) / kl
    shoulder = (bot - cl) / kl
    apex_angle = shoulder - h / math.tan(math.radians(a.angle))
    apex_lo, apex_hi = min(apex_l, apex_angle), max(apex_l, apex_angle)
    row = dark[int(round(axis)), :]
    x = a.left
    while x < len(row) and not row[x]:
        x += 1
    vtx0 = x
    while x < len(row) and row[x]:
        x += 1
    vertex = 0.5 * (vtx0 + x - 1)

    def path(xc, r0, r1):
        # the dark bands on the column segment rows r0..r1, counted from the body upwards
        return [bands(dark[r0:r1 + 1, x][::-1]) for x in (xc - 7, xc, xc + 7)]

    count_a = path(*a.path_a)
    count_b = path(*a.path_b)
    rows = []
    for row in a.rows:
        c0 = a.row_wave_from
        while dark[row, c0]:  # a dark run already under way at the start (the free stream's blotches) is skipped
            c0 += 1
        starts, run = [], 0
        for c in range(c0, a.row_end + 1):
            run = run + 1 if dark[row, c] else 0
            if run == 2:
                starts.append(c - 1)
        rows.append(dict(row=row, y_h=None, wave_col=starts[0] if starts else None, fringes=len(starts) - 1,
                         fringe_cols=starts[1:]))
    apex = 0.5 * (apex_lo + apex_hi)
    m = dict(axis_row=axis, plate_top=top, plate_bottom=bot, thickness_px=thick, h_px=h, edges_spread_px=spread,
             flank_lower_deg=ang_l, flank_points=nl, shoulder_px=shoulder,
             apex_px_range=[apex_lo, apex_hi], apex_px=apex, bow_vertex_front_px=vtx0, bow_vertex_px=vertex,
             standoff_h=(apex - vertex) / h, standoff_h_range=[(apex_lo - vertex) / h, (apex_hi - vtx0) / h],
             image_px=[int(dark.shape[1]), int(dark.shape[0])], path_a=a.path_a, path_b=a.path_b,
             fringes_a=count_a, fringes_b=count_b, row_end_col=a.row_end, rows=rows)
    for r in rows:
        r["y_h"] = (axis - r["row"]) / h
        r["wave_x_h"] = None if r["wave_col"] is None else (r["wave_col"] - apex) / h
    m["row_end_x_h"] = (a.row_end - apex) / h
    print(f"plate: thickness 2h {thick:.1f} px (interquartile range {spread:.1f} px), axis row {axis:.1f}")
    print(f"lower flank {ang_l:.2f} deg ({nl} of {len(xs)} columns), shoulder x {shoulder:.1f} px; apex x {apex_lo:.1f} .."
          f" {apex_hi:.1f} px (the flank's line, the shoulder minus h / tan {a.angle:g})")
    print(f"bow wave on the axis: front {vtx0} px, centre {vertex:.1f} px; standoff {(apex - vertex) / h:.3f} h"
          f" ({m['standoff_h_range'][0]:.3f} .. {m['standoff_h_range'][1]:.3f})")
    print(f"dark bands: path A (column {a.path_a[0]} +- 7, rows {a.path_a[1]}-{a.path_a[2]}, the tip to the wave) {count_a};"
          f" path B (column {a.path_b[0]} +- 7, rows {a.path_b[1]}-{a.path_b[2]}, the fan) {count_b}")
    for r in rows:
        print(f"row {r['row']} (y {r['y_h']:.2f} h): the wave at column {r['wave_col']} (x {r['wave_x_h']:.2f} h), "
              f"{r['fringes']} fringes behind it up to column {a.row_end} (x {m['row_end_x_h']:.2f} h)")
    if a.json:
        a.json.write_text(json.dumps(m, indent=1) + "\n")
    if a.overlay:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig = plt.figure(figsize=(dark.shape[1] / 200, dark.shape[0] / 200), dpi=200)
        ax = fig.add_axes([0, 0, 1, 1])
        ax.imshow(grey, cmap="gray", vmin=0, vmax=255)
        xx = np.array([apex_lo - 20, shoulder + 20])
        ax.plot(xx, kl * xx + cl, "r-", lw=1)
        ax.plot(xx, 2.0 * axis - (kl * xx + cl), "r--", lw=0.8)
        ax.axhline(top, color="c", lw=0.8)
        ax.axhline(bot, color="c", lw=0.8)
        ax.axhline(axis, color="y", lw=0.6, ls="--")
        ax.plot([vertex], [axis], "mo", ms=4)
        ax.plot([apex_lo, apex_hi], [axis, axis], "r+", ms=10)
        ax.plot([a.path_a[0]] * 2, a.path_a[1:], "g-", lw=0.8)
        ax.plot([a.path_b[0]] * 2, a.path_b[1:], "g-", lw=0.8)
        for r in rows:
            ax.plot([r["wave_col"], a.row_end], [r["row"]] * 2, "c-", lw=0.8)
        ax.axis("off")
        fig.savefig(a.overlay, dpi=200)
        plt.close(fig)
    return 0


def main() -> int:
    """Measure and report."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("raster", type=Path)
    ap.add_argument("--axis-row", type=int, default=936, help="a pixel row inside the body near its axis")
    ap.add_argument("--wedge-plate", action="store_true", help="Album fig. 256: the wedge-plate on an interferogram")
    ap.add_argument("--plate-cols", type=int, nargs=2, default=[1150, 1550], help="wedge-plate: columns on the plate")
    ap.add_argument("--flank-cols", type=int, nargs=2, default=[700, 960], help="wedge-plate: columns on the flanks")
    ap.add_argument("--left", type=int, default=450, help="wedge-plate: a free-stream column left of the bow wave")
    ap.add_argument("--path-a", type=int, nargs=3, default=[613, 880, 1080], metavar=("COL", "ROW0", "ROW1"),
                    help="wedge-plate: path A's column and rows (the tip to the bow wave)")
    ap.add_argument("--path-b", type=int, nargs=3, default=[1082, 0, 1025], metavar=("COL", "ROW0", "ROW1"),
                    help="wedge-plate: path B's column and rows (the fan, the plate to the window's top)")
    ap.add_argument("--rows", type=int, nargs="+", default=[350, 400, 450],
                    help="wedge-plate: rows through the fan for the fringes behind the wave")
    ap.add_argument("--row-wave-from", type=int, default=760, help="wedge-plate: the rows' scan start, before the wave")
    ap.add_argument("--row-end", type=int, default=1450, help="wedge-plate: the rows' last column")
    ap.add_argument("--angle", type=float, default=10.0, help="wedge-plate: the printed semi-vertex angle, degrees")
    ap.add_argument("--json", type=Path, default=None, help="wedge-plate: write the measurements")
    ap.add_argument("--overlay", type=Path, default=None, help="wedge-plate: draw the fits on the raster")
    a = ap.parse_args()
    img = mpimg.imread(a.raster)
    if a.wedge_plate:
        return wedge_plate(img, a)
    grey = img[..., :3].mean(axis=2) if img.ndim == 3 else img
    black = grey < 0.15
    h = black.shape[0]
    xs, rs, cs = [], [], []
    for x in range(black.shape[1]):
        if not black[a.axis_row, x]:
            continue
        t = a.axis_row
        while t > 0 and black[t - 1, x]:
            t -= 1
        b = a.axis_row
        while b < h - 1 and black[b + 1, x]:
            b += 1
        xs.append(x)
        rs.append(0.5 * (b - t))
        cs.append(0.5 * (t + b))
    if not xs:
        sys.exit("measure_trace: no black run on the axis row")
    xs, rs, cs = np.array(xs, float), np.array(rs), np.array(cs)
    x0 = xs[0]
    d_guess = 2.0 * np.median(rs)
    mid = (xs > x0 + 3.0 * d_guess) & (xs < x0 + 5.5 * d_guess)
    d = 2.0 * float(np.median(rs[mid]))
    tilt = math.degrees(math.atan(np.polyfit(xs[mid], cs[mid], 1)[0]))
    xc, rr = (xs - x0) / d, rs / (0.5 * d)
    m = (xc > 0.1) & (xc < 3.0)
    fits = [(float(np.sqrt(np.mean((ogive(xc[m], lc) - rr[m]) ** 2))), lc) for lc in np.arange(1.5, 4.0001, 0.05)]
    rms, best = min(fits)
    print(f"diameter {d:.1f} px, axis tilt {tilt:.2f} deg")
    print(f"tangent ogive: best length {best:.2f} calibres (rms {rms:.3f} R)")
    print(f"body length {(xs[-1] - x0) / d:.2f} calibres from the first axis-row column")
    for xx in (5.5, 6.0, 6.3, 6.5, 6.7):
        k = np.argmin(np.abs(xc - xx))
        print(f"  x/D {xx}: r/R {float(np.median(rr[max(0, k - 3):k + 4])):.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
