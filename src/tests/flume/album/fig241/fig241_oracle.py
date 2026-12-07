#!/usr/bin/env python3
"""Oracle of Album fig. 241, the diffraction of a plane shock by a finite FOSSIL wedge (issue #170, step 5.2).

The run (make_fig241.py: wedge of half-angle 27.2 deg, apex at the origin, chord 1, base at x = 1; plane shock at Ms
from x = -0.3; shock tube y in [-1.5, 1.5]) is checked on its checkpoints:

* mirror symmetry about y = 0 at every checkpoint: every block equals its mirror block (y -> -y, v -> -v) within
  --mirror-tol relative to each variable's largest magnitude (1e-10; the wedge, the grid and the markers are symmetric;
  0 on a build without FMA contractions, --mirror-tol 0);
* positivity and finiteness of density and pressure in the fluid at every checkpoint;
* the reflection on the face, at the last checkpoint whose incident shock (measured far from the wedge, at y = 1.2) lies
  between the middle of the face and the base (the stem grows with the distance run along the face): the detachment criterion (two-shock theory in the frame of the reflection point: a
  regular reflection needs the flow behind the incident shock to be turned back by theta_w by a reflected shock; above
  the maximum deflection it cannot) predicts a Mach reflection for every Ms of D6 on a 27.2 deg face; it is detected
  in the face frame (s along the face from the apex, n along its normal): the front s_f(n) at each distance n from the
  face, against the incident shock's wall point x_s / cos(theta_w) of a regular reflection: a Mach stem stands ahead of
  it (lead >= 3 finest cells) over a height >= 3 finest cells;
* the base vortex pair at the last checkpoint: the vorticity behind the base (1 < x < 1.8, 0.1 < y < 1, 0.05 away from
  the corner, where the shear layer starts) has its extreme
  of negative sign in the upper half (the flow turning down around the upper base corner), |omega| c / u_2 >= --omega-min
  (20), and its mirror in the lower half (positive).

Usage: fig241_oracle.py RUN --mach MS [--mirror-tol 1e-10] [--omega-min 20]
"""

from __future__ import annotations

import argparse
import configparser
import math
import re
import sys
from pathlib import Path

import h5py
import numpy as np

GAMMA = 1.4
HALF_ANGLE = 27.2
VARIABLES = ("r", "ru", "rv", "rw", "rE")


def read_ini(run: Path) -> configparser.ConfigParser:
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(sorted(run.glob("*.ini"))[0])
    return ini


def checkpoints(run: Path) -> list[int]:
    pat = re.compile(r"-(\d{9})-proc\d+\.h5$")
    return sorted({int(m.group(1)) for p in run.glob("*-proc*.h5") if "restart" not in p.name
                   for m in [pat.search(p.name)] if m})


def blocks_at(run: Path, step: int, ngc: int):
    """{interior origin (x, y): (spacing, q[v, x, y] interior, time)}."""
    out = {}
    t = None
    for path in sorted(run.glob(f"*-{step:09d}-proc*.h5")):
        with h5py.File(path, "r") as h5:
            for blk in {k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}:
                d = h5[f"{blk}-dxdydz"][()][::-1]
                lo = h5[f"{blk}-origin"][()][::-1] + ngc * d
                q = np.stack([h5[f"{blk}-{v}"][()].transpose(2, 1, 0) for v in VARIABLES])
                nz = q.shape[3] // 2  # null z: the middle layer
                out[(round(float(lo[0]), 12), round(float(lo[1]), 12))] = (d[:2].copy(), q[:, ngc:-ngc, ngc:-ngc, nz])
    xdmf = next(run.glob(f"*-{step:09d}.xdmf"), None)
    if xdmf is not None:
        m = re.search(r'<Time Value="([^"]+)"', xdmf.read_text())
        t = float(m.group(1)) if m else None
    return out, t


def pressure(q):
    return (GAMMA - 1.0) * (q[4] - 0.5 * (q[1] ** 2 + q[2] ** 2) / q[0])


def in_wedge(x, y):
    """Points inside the wedge (apex at the origin, half-angle 27.2 deg, base at x = 1)."""
    return (x >= 0.0) & (x <= 1.0) & (np.abs(y) <= x * math.tan(math.radians(HALF_ANGLE)))


def sampler(blocks):
    """A function giving the pressure at points (x, y) from the leaf cell holding each (piecewise constant)."""
    def f(px, py):
        out = np.full(px.shape, np.nan)
        for (x0, y0), (d, q) in blocks.items():
            nx, ny = q.shape[1], q.shape[2]
            m = (px >= x0) & (px < x0 + nx * d[0]) & (py >= y0) & (py < y0 + ny * d[1])
            if not np.any(m):
                continue
            i = np.minimum(((px[m] - x0) / d[0]).astype(int), nx - 1)
            j = np.minimum(((py[m] - y0) / d[1]).astype(int), ny - 1)
            out[m] = pressure(q)[i, j]
        return out
    return f


def asymmetry(blocks) -> float:
    """Largest relative mirror difference about y = 0."""
    scale = np.max([np.max(np.abs(q), axis=(1, 2)) for _, q in blocks.values()], axis=0)
    scale[1:4] = np.max(scale[1:4])  # the momentum components share one scale (rv is round-off before the wedge)
    scale = np.where(scale > 0.0, scale, 1.0)
    worst = 0.0
    for (x0, y0), (d, q) in blocks.items():
        key = (x0, round(-y0 - q.shape[2] * d[1], 12))
        if key not in blocks:
            return math.inf
        m = np.flip(blocks[key][1], axis=2).copy()
        m[2] = -m[2]
        worst = max(worst, float(np.max(np.max(np.abs(q - m), axis=(1, 2)) / scale)))
    return worst


def detachment_angle(ms: float) -> float:
    """Wedge angle (deg) of the detachment criterion: above it a regular reflection is possible, below it a Mach
    reflection forms. In the frame of the reflection point the flow ahead of the incident shock has Mach M1 =
    Ms / sin(beta1), beta1 = 90 - theta_w; the incident shock turns it by delta1; a regular reflection needs a reflected
    shock that turns it back by delta1 from the post-incident Mach M2: possible while delta1 <= delta_max(M2)."""
    def oblique(m, beta):
        mn = m * math.sin(beta)
        delta = math.atan(2.0 / math.tan(beta) * (mn**2 - 1.0) / (m**2 * (GAMMA + math.cos(2.0 * beta)) + 2.0))
        mn2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * mn**2) / (GAMMA * mn**2 - 0.5 * (GAMMA - 1.0)))
        return delta, mn2 / math.sin(beta - delta)

    def max_deflection(m):
        lo = math.asin(1.0 / m)
        return max(oblique(m, lo + (math.pi / 2 - lo) * k / 4000.0)[0] for k in range(1, 4000))

    def regular_possible(theta_w):
        beta1 = math.pi / 2 - theta_w
        m1 = ms / math.sin(beta1)
        d1, m2 = oblique(m1, beta1)
        return m2 > 1.0 and d1 <= max_deflection(m2)

    lo, hi = math.radians(1.0), math.radians(89.0)  # Mach reflection at small wedge angles, regular at large ones
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if regular_possible(mid):
            hi = mid
        else:
            lo = mid
    return math.degrees(0.5 * (lo + hi))


def reflection(blocks, h: float) -> dict:
    """The front along the upper face, in the face frame, against the regular-reflection point."""
    th = math.radians(HALF_ANGLE)
    p = sampler(blocks)
    # incident shock far from the wedge: the rightmost pressure jump on y = 1.2
    xs = np.arange(-1.0, 3.0, 0.5 * h)
    row = p(xs, np.full(xs.shape, 1.2))
    p1 = np.nanmin(row)
    p2 = np.nanmax(row[xs < 0.0]) if np.any(xs < 0.0) else np.nanmax(row)
    above = np.nonzero(row > 0.5 * (p1 + p2))[0]
    x_s = float(xs[above[-1]])
    s_rr = x_s / math.cos(th)  # the incident shock's wall point
    face_len = 1.0 / math.cos(th)
    t = np.array([math.cos(th), math.sin(th)])
    nrm = np.array([-math.sin(th), math.cos(th)])
    s = np.arange(0.0, face_len, 0.25 * h)
    fronts = []
    for k in range(int(0.4 / h)):
        n = (k + 0.5) * h
        px, py = s * t[0] + n * nrm[0], s * t[1] + n * nrm[1]
        v = p(px, py)
        hit = np.nonzero(v > 0.5 * (p1 + p2))[0]
        fronts.append((n, float(s[hit[-1]]) if hit.size else math.nan))
    lead = fronts[0][1] - s_rr
    # the stem: the rows whose front stands ahead of the incident shock line s_i(n) = (x_s + n sin th) / cos th
    stem = 0.0
    for n, sf in fronts:
        if not math.isfinite(sf) or sf - (x_s + n * math.sin(th)) / math.cos(th) < 1.5 * h:
            break
        stem = n
    return dict(x_s=x_s, lead=lead, stem=stem)


def vortex(blocks, u2: float) -> dict:
    """Vorticity extremes behind the base, upper and lower halves."""
    best = {1: (0.0, None), -1: (0.0, None)}
    for (x0, y0), (d, q) in blocks.items():
        u, v = q[1] / q[0], q[2] / q[0]
        nx, ny = u.shape
        if nx < 3 or ny < 3:
            continue
        w = np.zeros_like(u)
        w[1:-1, 1:-1] = (v[2:, 1:-1] - v[:-2, 1:-1]) / (2 * d[0]) - (u[1:-1, 2:] - u[1:-1, :-2]) / (2 * d[1])
        x = x0 + (np.arange(nx) + 0.5) * d[0]
        y = y0 + (np.arange(ny) + 0.5) * d[1]
        xx, yy = np.meshgrid(x, y, indexing="ij")
        for side in (1, -1):
            corner = np.hypot(xx - 1.0, yy - side * math.tan(math.radians(HALF_ANGLE))) < 0.05  # the shear layer's root
            m = (xx > 1.0) & (xx < 1.8) & (side * yy > 0.1) & (side * yy < 1.0) & ~corner
            m[0, :] = m[-1, :] = False
            m[:, 0] = m[:, -1] = False
            if not np.any(m):
                continue
            k = np.argmax(np.abs(w[m]))
            if abs(w[m][k]) > abs(best[side][0]):
                best[side] = (float(w[m][k]), (float(xx[m][k]), float(yy[m][k])))
    return dict(upper=best[1], lower=best[-1], scale=1.0 / u2)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run", type=Path)
    ap.add_argument("--mach", type=float, required=True)
    ap.add_argument("--mirror-tol", type=float, default=1.0e-10)
    ap.add_argument("--omega-min", type=float, default=20.0)
    a = ap.parse_args()
    ini = read_ini(a.run)
    ngc = int(ini["grid"]["ngc"])
    u2 = float(ini["bc_x_min"]["u"])
    status = 0
    th_d = detachment_angle(a.mach)
    mr = HALF_ANGLE < th_d
    print(f"Ms {a.mach}: detachment wedge angle {th_d:.2f} deg; face 27.2 deg -> "
          f"{'Mach' if mr else 'regular'} reflection predicted")
    first = None
    blocks = None
    for st in checkpoints(a.run):
        blocks, t = blocks_at(a.run, st, ngc)
        asym = asymmetry(blocks)
        bad, pmin, rmin = 0, math.inf, math.inf
        for (x0, y0), (d, q) in blocks.items():
            x = x0 + (np.arange(q.shape[1]) + 0.5) * d[0]
            y = y0 + (np.arange(q.shape[2]) + 0.5) * d[1]
            xx, yy = np.meshgrid(x, y, indexing="ij")
            fl = ~in_wedge(xx, yy)
            pp, rr = pressure(q)[fl], q[0][fl]
            bad += int(np.sum(~np.isfinite(pp)) + np.sum(~np.isfinite(rr)))
            if pp.size:
                pmin, rmin = min(pmin, float(pp.min())), min(rmin, float(rr.min()))
        ok = asym <= a.mirror_tol and bad == 0 and pmin > 0.0 and rmin > 0.0
        status |= 0 if ok else 1
        print(f"step {st} t {t if t is not None else math.nan:.4f}: blocks {len(blocks)}, asymmetry {asym:.3e}, min rho {rmin:.4f}, min p {pmin:.4f}, "
              f"non-finite {bad}  {'PASS' if ok else 'FAIL'}")
        h = min(d[0] for d, _ in blocks.values())
        if st > 0:
            r = reflection(blocks, h)
            if 0.5 < r["x_s"] < 0.95:  # past the middle of the face, not yet at the base: the tallest stem on it
                first = (st, r, h)
    if first is None:
        print("no checkpoint with the incident shock past the middle of the face  FAIL")
        status = 1
    else:
        st, r, h = first
        found = r["lead"] >= 3.0 * h and r["stem"] >= 3.0 * h
        ok = found == mr
        status |= 0 if ok else 1
        print(f"reflection at step {st}: incident shock x {r['x_s']:.4f}, front lead on the face {r['lead'] / h:.1f} cells, "
              f"stem height {r['stem'] / h:.1f} cells -> {'Mach' if found else 'regular'} reflection  "
              f"{'PASS' if ok else 'FAIL'}")
    v = vortex(blocks, u2)
    (wu, pu), (wl, pl) = v["upper"], v["lower"]
    ok = (pu is not None and pl is not None and wu < 0.0 < wl and abs(wu) * v["scale"] >= a.omega_min
          and abs(wl) * v["scale"] >= a.omega_min)
    status |= 0 if ok else 1
    print(f"base vortices (last step): upper omega c/u2 {wu * v['scale']:.1f} at {pu}, lower {wl * v['scale']:.1f} at "
          f"{pl}  {'PASS' if ok else 'FAIL'} (opposite signs, |omega| c/u2 >= {a.omega_min})")
    return status


if __name__ == "__main__":
    sys.exit(main())
