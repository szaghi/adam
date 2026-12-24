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

With --sphere (Album fig. 266, szaghi/IRIS-src#1 step 1.1) the body is a sphere behind a detached bow wave. The trace is
posterised: the free stream has grey 0.75, a shadow's fringe 0.5, a shadow 0.25, the silhouette and the bow wave's core 0.
Every threshold lies between two of these levels. Reported, in diameters from the sphere's centre (x downstream, r away
from the axis):
* the sphere: a circle fitted to the ends of the silhouette's runs (grey below 0.12), points off the circle dropped;
* the photograph's window;
* the bow wave: on each pixel row the shadow (grey below 0.38) nearest upstream of the wave already followed, from the
  axis row outwards on each side; its outer edge, centre and inner edge. The centre is the wave, half the shadow's
  width along x its reading error; sampled every --step diameters;
* the stand-off from the fitted circle's nose to the shadow's three stations;
* the asymmetry: the branches' difference in x at equal r, raw and after the rotation about the sphere's centre that
  makes them agree best (the flow's inclination in the frame);
* the separation shock: a line fitted to the shadow leaving the sphere's shoulder, above over x 0.45 to 0.85 (it is
  clear of the wake there), below over x 0.05 to 0.22 (the only part the trace keeps).

Usage: measure_trace.py RASTER.png [--axis-row 936]
       measure_trace.py RASTER.png --wedge-plate [--axis-row 1095] [--json M.json] [--overlay O.png]
       measure_trace.py RASTER.png --sphere [--step 0.2] [--json M.json] [--overlay O.png] [--against M2.json]
--against is the check of two rasters: at least 20 common points a side within 0.01 D, and the two branches within 0.03 D
of each other once the tilt is removed (the raw difference is printed beside it).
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


def fit_circle(grey: np.ndarray) -> tuple[float, float, float, float]:
    """Return the centre (column, row), the radius and the rms misfit of the silhouette's circle, in pixels."""
    runs = []
    for y in range(grey.shape[0]):
        e = np.diff(np.concatenate([[0], (grey[y] < 0.12).astype(int), [0]]))
        s, t = np.where(e == 1)[0], np.where(e == -1)[0]
        if len(s):
            k = int(np.argmax(t - s))
            runs.append((t[k] - s[k], y, s[k], t[k]))
    widest, yw = max(runs)[:2]
    keep = [q for q in runs if q[0] > 0.5 * widest and abs(q[1] - yw) < 0.6 * widest]
    # a run [s, t) covers the abscissae s - 1/2 .. t - 1/2 of pixel centres at the integers
    p = np.array([(q[2] - 0.5, q[1]) for q in keep] + [(q[3] - 0.5, q[1]) for q in keep], float)
    for _ in range(5):
        c = np.linalg.lstsq(np.c_[2 * p, np.ones(len(p))], (p**2).sum(axis=1), rcond=None)[0]
        rad = math.sqrt(c[2] + c[0] ** 2 + c[1] ** 2)
        miss = np.hypot(p[:, 0] - c[0], p[:, 1] - c[1]) - rad
        rms = float(miss.std())
        p = p[np.abs(miss) < 2.5 * rms + 0.5]
    return float(c[0]), float(c[1]), rad, rms


def follow_wave(grey: np.ndarray, cx: float, cy: float, rad: float, side: int) -> np.ndarray:
    """Return the bow wave's (row, outer, inner) columns on every row of one side (side -1 up, +1 down)."""
    out: list[tuple[int, float, float]] = []
    last = cx - 1.5 * rad
    y = int(round(cy))
    while 0 <= y < grey.shape[0]:
        lo, hi = max(0, int(last - 0.35 * rad)), min(grey.shape[1], int(last + 0.35 * rad))
        e = np.diff(np.concatenate([[0], (grey[y, lo:hi] < 0.38).astype(int), [0]]))
        s, t = np.where(e == 1)[0] + lo - 0.5, np.where(e == -1)[0] + lo - 0.5
        good = (t - s) >= 0.015 * rad
        if good.any():
            k = int(np.argmin(np.where(good, np.abs(0.5 * (s + t) - last), np.inf)))
            if t[k] >= grey.shape[1] - 1.5:
                break
            out.append((y, float(s[k]), float(t[k])))
            last = 0.5 * (s[k] + t[k])
        y += side
    return np.array(out)


def sample_wave(wave: np.ndarray, cx: float, cy: float, d: float, side: int, radii: np.ndarray) -> np.ndarray:
    """Return (r, outer x, centre x, inner x) in diameters at the radii the branch reaches."""
    rr = side * (wave[:, 0] - cy) / d
    pts = []
    for r0 in radii:
        m = np.abs(rr - r0) < 0.02
        if m.sum() >= 3 and rr[m].min() <= r0 <= rr[m].max():
            a, b = (wave[m, k] - cx for k in (1, 2))
            # a line over the narrow window, read at r0: robust to the trace's ragged edges, no bias from the slope
            xo, xi = (float(np.polyval(np.polyfit(rr[m] - r0, q / d, 1), 0.0)) for q in (a, b))
            pts.append((float(r0), xo, 0.5 * (xo + xi), xi))
    return np.array(pts)


def branch_gap(up: np.ndarray, dn: np.ndarray, turn: float) -> np.ndarray:
    """Return x_up - x_down at equal r (diameters) after turning the pattern by `turn` (radians) about the centre."""
    c, s = math.cos(turn), math.sin(turn)
    xu, ru = c * up[:, 2] - s * up[:, 0], s * up[:, 2] + c * up[:, 0]
    xd, rd = c * dn[:, 2] + s * dn[:, 0], -s * dn[:, 2] + c * dn[:, 0]
    r = np.linspace(max(ru.min(), rd.min()), min(ru.max(), rd.max()), 60)
    return np.interp(r, ru, xu) - np.interp(r, rd, xd)


def separation_shock(grey: np.ndarray, cx: float, cy: float, d: float, side: int) -> dict[str, float]:
    """Return the line fitted to the shadow of the separation shock on one side."""
    x0, x1, r0, slope, tol = (0.45, 0.85, 0.77, 0.6, 0.06) if side < 0 else (0.05, 0.22, 0.53, 0.65, 0.035)
    rows, cols = np.nonzero(grey < 0.62)
    x, r = (cols - cx) / d, side * (rows - cy) / d
    m = (x > x0) & (x < x1) & (np.abs(r - r0 - slope * (x - x0)) < tol)
    x, r = x[m], r[m]
    if len(x) < 20:
        sys.exit("measure_trace: the separation shock is not on the raster")
    for _ in range(3):
        c = np.polyfit(x, r, 1)
        miss = r - np.polyval(c, x)
        k = np.abs(miss) < 2.5 * miss.std() + 1e-9
        x, r = x[k], r[k]
    err = math.degrees(math.atan(miss.std() * math.sqrt(12.0) / (x1 - x0)))
    # where the line extended upstream meets the sphere: the angle from the front stagnation point
    th = np.radians(np.linspace(60.0, 130.0, 1401))
    gap = 0.5 * np.sin(th) - np.polyval(c, -0.5 * np.cos(th))
    hit = np.where(gap[:-1] * gap[1:] <= 0)[0]
    foot = float(np.degrees(th[hit[0]])) if len(hit) else float("nan")
    return {"angle": math.degrees(math.atan(c[0])), "angle_err": err, "slope": float(c[0]), "r_at_0": float(c[1]),
            "foot_angle": foot, "x0": x0, "x1": x1, "pixels": len(x)}


def sphere(img: np.ndarray, a: argparse.Namespace) -> int:
    """Album fig. 266: the sphere, the window, the bow wave and the separation shock."""
    grey = img[..., :3].mean(axis=2) if img.ndim == 3 else img
    cx, cy, rad, rms = fit_circle(grey)
    d = 2.0 * rad
    h, w = grey.shape
    win = {"x0": -(cx + 0.5) / d, "x1": (w - 0.5 - cx) / d, "up": (cy + 0.5) / d, "down": (h - 0.5 - cy) / d}
    radii = np.arange(0.0, 5.3, a.step)
    side = {}
    for name, sg in (("up", -1), ("down", 1)):
        side[name] = sample_wave(follow_wave(grey, cx, cy, rad, sg), cx, cy, d, sg, radii[1:])
    # the vertex: a parabola x = x_v + c r^2 (and a tilt term) through the rows within 0.25 D of the axis
    near = np.vstack([follow_wave(grey, cx, cy, rad, sg) for sg in (-1, 1)])
    rn = (near[:, 0] - cy) / d
    m = np.abs(rn) < 0.25
    vert = [float(np.polyfit(rn[m], (q[m] - cx) / d, 2)[2]) for q in
            (near[:, 1], 0.5 * (near[:, 1] + near[:, 2]), near[:, 2])]
    stand = [-0.5 - v for v in vert]
    turns = np.radians(np.arange(-3.0, 3.0001, 0.01))
    rmsg = [float(np.sqrt(np.mean(branch_gap(side["up"], side["down"], t) ** 2))) for t in turns]
    turn = float(turns[int(np.argmin(rmsg))])
    raw, fixed = (np.abs(branch_gap(side["up"], side["down"], t)) for t in (0.0, turn))
    sep = {name: separation_shock(grey, cx, cy, d, sg) for name, sg in (("up", -1), ("down", 1))}
    print(f"sphere: centre ({cx:.1f}, {cy:.1f}) px, diameter {d:.1f} px, rms {rms:.2f} px ({rms / d:.4f} D)")
    print(f"window: x {win['x0']:.3f} .. {win['x1']:.3f} D, r {win['up']:.3f} up, {win['down']:.3f} down")
    print(f"stand-off: outer edge {stand[0]:.3f}, centre {stand[1]:.3f}, inner edge {stand[2]:.3f} D")
    for name, q in side.items():
        print(f"bow wave {name}: {len(q)} points, r {q[0, 0]:.1f} .. {q[-1, 0]:.1f} D, half width along x "
              f"{np.median(0.5 * (q[:, 3] - q[:, 1])):.3f} D (median)")
        print("  " + " ".join(f"({p[2]:.3f}, {p[0]:.1f})" for p in q))
    print(f"asymmetry |x_up - x_down|: raw max {raw.max():.3f}, mean {raw.mean():.3f} D; after a turn of "
          f"{math.degrees(turn):.2f} deg max {fixed.max():.3f}, mean {fixed.mean():.3f} D")
    for name, s in sep.items():
        print(f"separation shock {name}: {s['angle']:.1f} +- {s['angle_err']:.1f} deg to the axis over x {s['x0']} .. "
              f"{s['x1']} D ({s['pixels']} px); extended, it meets the sphere at {s['foot_angle']:.0f} deg")
    res = {"diameter_px": d, "circle_rms": rms / d, "window": win, "standoff": stand, "turn_deg": math.degrees(turn),
           "asymmetry_raw": float(raw.max()), "asymmetry_turned": float(fixed.max()),
           "wave": {n: q.tolist() for n, q in side.items()}, "separation": sep}
    if a.json:
        a.json.write_text(json.dumps(res, indent=1) + "\n")
    if a.overlay:
        draw_sphere(grey, cx, cy, d, side, sep, a.overlay)
    return compare_sphere(res, json.loads(a.against.read_text())) if a.against else 0


def compare_sphere(res: dict, ref: dict) -> int:
    """Check two rasters' measurements against each other (the gate of step 1.1); return the exit status."""
    ok = True
    for name in ("up", "down"):
        p, q = np.array(res["wave"][name]), np.array(ref["wave"][name])
        n = min(len(p), len(q))
        same = n >= 20 and bool(np.allclose(p[:n, 0], q[:n, 0]))
        gap = float(np.abs(p[:n, 2] - q[:n, 2]).max()) if same else float("inf")
        good = same and gap <= 0.01
        ok &= good
        print(f"{'PASS' if good else 'FAIL'} {name}: {n} common points (>= 20), largest difference {gap:.4f} D (<= 0.01)")
    raw, v = (max(res[k], ref[k]) for k in ("asymmetry_raw", "asymmetry_turned"))
    ok &= v <= 0.03
    print(f"{'PASS' if v <= 0.03 else 'FAIL'} branches, the frame's tilt of {res['turn_deg']:.2f} deg removed: largest "
          f"difference {v:.4f} D (<= 0.03)")
    print(f"NOTE branches as they lie in the frame: {raw:.4f} D ({'within' if raw <= 0.03 else 'NOT within'} 0.03)")
    return 0 if ok else 1


def draw_sphere(grey: np.ndarray, cx: float, cy: float, d: float, side: dict, sep: dict, path: Path) -> None:
    """Draw the measured points alone, no pixel of the photograph's trace: the book's image is not reproduced."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5.2, 9.2))
    t = np.linspace(0.0, 2.0 * np.pi, 361)
    ax.fill(0.5 * np.cos(t), 0.5 * np.sin(t), color="0.25", lw=0)
    for name, sg, col in (("up", 1.0, "#0072b2"), ("down", -1.0, "#d55e00")):
        q = side[name]
        ax.errorbar(q[:, 2], sg * q[:, 0], xerr=0.5 * (q[:, 3] - q[:, 1]), fmt="o", ms=3.2, lw=1.0, color=col,
                    label=f"bow wave, {'upper' if sg > 0 else 'lower'} branch")
        s = sep[name]
        x = np.array([s["x0"], s["x1"]])
        ax.plot(x, sg * (s["slope"] * x + s["r_at_0"]), color=col, lw=2.0,
                label=f"separation shock, {s['angle']:.0f}\u00b0 to the axis")
    h, w = grey.shape
    ax.set_xlim(-cx / d, (w - cx) / d)
    ax.set_ylim(-(h - cy) / d, cy / d)
    ax.set_aspect("equal")
    ax.set_xlabel("x / D from the sphere's centre")
    ax.set_ylabel("r / D")
    ax.legend(loc="center right", fontsize=8, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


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
    ap.add_argument("--sphere", action="store_true", help="Album fig. 266: the sphere and its detached bow wave")
    ap.add_argument("--step", type=float, default=0.2, help="sphere: the bow wave's sampling in r, diameters")
    ap.add_argument("--against", type=Path, default=None, help="sphere: check against another raster's --json")
    ap.add_argument("--json", type=Path, default=None, help="wedge-plate, sphere: write the measurements")
    ap.add_argument("--overlay", type=Path, default=None,
                    help="wedge-plate: draw the fits on the raster; sphere: draw the measured points")
    a = ap.parse_args()
    img = mpimg.imread(a.raster)
    if a.sphere:
        return sphere(img, a)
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
