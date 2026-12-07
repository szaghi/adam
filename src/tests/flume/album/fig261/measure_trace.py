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

Usage: measure_trace.py RASTER.png [--axis-row 936]
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import matplotlib.image as mpimg
import numpy as np


def ogive(x, lc):
    """r/R of a tangent ogive of lc calibres (radius 0.5 calibre) at x calibres from the tip."""
    rc = 0.5
    rho = (rc**2 + lc**2) / (2.0 * rc)
    xx = np.minimum(x, lc)
    return (np.sqrt(np.maximum(rho**2 - (lc - xx) ** 2, 0.0)) - (rho - rc)) / rc


def main() -> int:
    """Measure and report."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("raster", type=Path)
    ap.add_argument("--axis-row", type=int, default=936, help="a pixel row inside the body near its axis")
    a = ap.parse_args()
    img = mpimg.imread(a.raster)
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
