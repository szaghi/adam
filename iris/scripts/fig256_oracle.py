#!/usr/bin/env python3
"""Oracle of Album fig. 256, the detached bow wave on a 10 deg wedge-plate at Mach 1.32 (issue #174, step 1.5).

The run (make_fig256.py: the plate's half-thickness h = 1, the apex at the origin, the shoulder at L = h / tan 10 deg,
the full plane) is checked on its checkpoints; every check can fail:

* positivity and finiteness of density and pressure on every leaf;
* mirror symmetry about y = 0 (D1 A): the density image against its own reflection, within --mirror-tol relative to its
  largest value (1e-5: the wedge-plate, the grid and the markers are symmetric; the CPU smoke runs held 8e-7 and 1e-8
  after ~3000 steps, the shock capturing at the sharp apex growing the round-off; fig. 241's 1e-10 was over a few hundred
  steps);
* detached: on the first cell row above the axis, the bow wave's crossing of the normal shock's mid pressure
  (p_inf + p_2,n) / 2 lies upstream of the apex by at least three finest cells; the standoff, in h, against the trace's
  range (0.0-0.45 h, iris/figures/fig-256/fig-256.md: the trace bounds it, D3's 15 % is not reachable on it);
* the compression behind the wave: on that row, three finest cells behind the crossing, the pressure lies between the
  normal shock's p2 (1.8661 p_inf at Mach 1.32) and the stagnation value p0' (2.7784 p_inf: the normal shock then an
  isentropic compression), and the row's maximum up to the apex never exceeds p0' by more than --stag-tol (2 %); the
  maximum is reported against p0' (the stagnation point sits on the sharp tip, a singular point the cells approach only
  there: at level 6 the row's maximum is ~26 % below p0');
* the sonic shoulder: the Mach number two finest cells off the upper flank, along its normal, below 1 over 10..90 % of
  the flank; above 1 two cells above the plate, 2..6 cells past the shoulder;
* steadiness: the standoff at the last checkpoint against the checkpoint at 90 % of the run's time, within one finest
  cell;
* the fringes (D2 A, on rows: measure_trace.py --wedge-plate): the density step drho is the middle of the steps for
  which the computed interferogram crosses the trace's 8 dark fringes on the row y = 10.45 h, from just behind the bow
  wave to x = 12.80 h; the rows y = 11.20 h and 9.70 h (8 on the trace each) check it within --fringe-tol (1). The
  trace's counts on the vertical paths A (the tip) and B (the fan, near the shoulder) undercount (the posterisation
  merges the fringes where they converge): reported, not checked;
* reported: the bow wave's local angle far out (the first 2 % pressure rise on lines y = 4 .. 14), bending towards the
  Mach angle; and the wave against two trace landmarks: its height on path A's column (the trace's 3.2 h) and its x
  where it leaves the trace's window, y = 16.47 h (the trace's 5.4-5.8 h).

--history prints the standoff (the detachment check's measure) at every checkpoint against time, and stops.

Usage: fig256_oracle.py RUN [--mirror-tol 1e-5] [--stag-tol 0.02] [--fringe-tol 1] [--history]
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

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import shadowgraph as sg  # noqa: E402

GAMMA = 1.4
RHO_INF, P_INF = 1.4, 1.0
HALF_ANGLE = 10.0
VARIABLES = ("r", "ru", "rv", "rw", "rE")  # FLUME's conservative variables in the checkpoints
TRACE_STANDOFF = (0.0, 0.45)
TRACE_A, TRACE_B = 3, 5  # undercounts (measure_trace.py): reported only
TRACE_ROWS = ((10.45, 3.07, 8), (11.20, 3.40, 8), (9.70, 2.77, 8))  # y, the wave's x (h), fringes behind it to ROW_END
ROW_END = 12.80
TRACE_WAVE_A, TRACE_WAVE_TOP = 3.2, (5.4, 5.8)  # the wave on path A's column; its x on the window's top, y 16.47 h
PATH_A_X, PATH_B = 0.21, (7.26, 0.99, 16.47)


def read_ini(run: Path) -> configparser.ConfigParser:
    """The run's input."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",))
    ini.read(next(run.glob("*.ini")))
    return ini


def steps(run: Path) -> list[int]:
    """The checkpoints' steps."""
    pat = re.compile(r"-(\d{9})-proc\d+\.h5$")
    return sorted({int(m.group(1)) for p in run.glob("*-proc*.h5") if "restart" not in p.name
                   for m in [pat.search(p.name)] if m})


def leaves(run: Path, step: int, ngc: int):
    """[(lo, d, rho, p, mach)] of a checkpoint's blocks, interior cells, 2-D arrays [i, j]."""
    out = []
    for path in sorted(run.glob(f"*-{step:09d}-proc*.h5")):
        with h5py.File(path, "r") as h5:
            for blk in {k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}:
                d = h5[f"{blk}-dxdydz"][()][::-1]
                lo = h5[f"{blk}-origin"][()][::-1] + ngc * d
                q = {v: h5[f"{blk}-{v}"][()].transpose(2, 1, 0) for v in VARIABLES}
                kz = q["r"].shape[2] // 2
                r, ru, rv, re_ = (q[k][ngc:-ngc, ngc:-ngc, kz] for k in ("r", "ru", "rv", "rE"))
                p = (GAMMA - 1.0) * (re_ - 0.5 * (ru**2 + rv**2) / r)
                mach = np.hypot(ru, rv) / r / np.sqrt(GAMMA * np.abs(p) / np.abs(r))
                out.append((lo[:2], d[:2], r, p, mach))
    return out


def sample(lv, pts, k):
    """Density (k = 2), pressure (3) or Mach (4) at points [n, 2] from the leaf cells holding them (nan outside)."""
    out = np.full(len(pts), np.nan)
    for leaf in lv:
        lo, d, f = leaf[0], leaf[1], leaf[k]
        n = np.array(f.shape)
        m = np.all((pts >= lo) & (pts < lo + n * d), axis=1)
        if np.any(m):
            idx = np.minimum(((pts[m] - lo) / d).astype(int), n - 1)
            out[m] = f[idx[:, 0], idx[:, 1]]
    return out


def standoff(lv, h, mach):
    """The bow wave's crossing of the normal shock's mid pressure on the first cell row above the axis (x < 0)."""
    p2n = P_INF * (1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (mach**2 - 1.0))
    xs = np.arange(-9.5, -0.5 * h, 0.25 * h)
    v = sample(lv, np.column_stack([xs, np.full(xs.shape, 0.5 * h)]), 3)
    hit = np.nonzero(v > 0.5 * (P_INF + p2n))[0]
    if hit.size == 0 or hit[0] == 0:
        return math.nan, xs, v
    i = hit[0]
    x_s = xs[i - 1] + (0.5 * (P_INF + p2n) - v[i - 1]) / (v[i] - v[i - 1]) * (xs[i] - xs[i - 1])
    return -x_s, xs, v


def main() -> int:
    """Run the checks."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run", type=Path)
    ap.add_argument("--mirror-tol", type=float, default=1.0e-5)
    ap.add_argument("--stag-tol", type=float, default=0.02)
    ap.add_argument("--fringe-tol", type=float, default=1.0)
    ap.add_argument("--history", action="store_true", help="the standoff at every checkpoint, then stop")
    a = ap.parse_args()
    ini = read_ini(a.run)
    ngc = int(ini["grid"]["ngc"])
    mach = float(ini["bc_x_min"]["u"]) / math.sqrt(GAMMA * float(ini["bc_x_min"]["p"]) / float(ini["bc_x_min"]["r"]))
    st = steps(a.run)
    if a.history:
        print(f"{a.run.name}, Mach {mach:.3f}: step, time, standoff (h)")
        for s in st:
            lv = leaves(a.run, s, ngc)
            xd = next(a.run.glob(f"*-{s:09d}.xdmf"), None)
            t = float(re.search(r'<Time Value="([^"]+)"', xd.read_text()).group(1)) if xd else math.nan
            print(f"{s:8d} {t:9.3f} {standoff(lv, min(float(leaf[1][0]) for leaf in lv), mach)[0]:8.4f}", flush=True)
        return 0
    last = st[-1]
    lv = leaves(a.run, last, ngc)
    h = min(float(leaf[1][0]) for leaf in lv)
    status = 0

    def report(ok, text):
        nonlocal status
        status |= 0 if ok else 1
        print(f"{text}  {'PASS' if ok else 'FAIL'}")

    bad = sum(int(np.sum(~np.isfinite(r)) + np.sum(~np.isfinite(p))) for _, _, r, p, _ in lv)
    rmin = min(float(np.nanmin(r)) for _, _, r, _, _ in lv)
    pmin = min(float(np.nanmin(p)) for _, _, _, p, _ in lv)
    report(bad == 0 and rmin > 0.0 and pmin > 0.0,
           f"{a.run.name} step {last}, Mach {mach:.3f}: {len(lv)} leaves, finest h {h:.5f}, min rho {rmin:.4f}, "
           f"min p {pmin:.4f}, non-finite {bad}")
    img, ext, _ = sg.image_of_run(a.run, last, "density", "z", [])
    mir = float(np.max(np.abs(img - img[:, ::-1])) / np.max(np.abs(img)))
    report(mir <= a.mirror_tol, f"mirror symmetry about y = 0: max relative difference {mir:.3e} (<= {a.mirror_tol:g})")
    delta, xs, pv = standoff(lv, h, mach)
    ok = math.isfinite(delta) and delta >= 3.0 * h
    report(ok, f"detached: the normal shock's mid pressure crossed {delta:.4f} h ahead of the apex ({delta / h:.1f} "
               f"finest cells; >= 3)")
    inside = TRACE_STANDOFF[0] <= delta <= TRACE_STANDOFF[1]
    report(inside, f"standoff {delta:.4f} h against the trace's range {TRACE_STANDOFF[0]}-{TRACE_STANDOFF[1]} h")
    g1 = (GAMMA - 1.0) / 2.0
    p2n = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (mach**2 - 1.0)
    m2 = math.sqrt((1.0 + g1 * mach**2) / (GAMMA * mach**2 - g1))
    p0 = p2n * (1.0 + g1 * m2**2) ** (GAMMA / (GAMMA - 1.0))
    seg = xs > -delta if math.isfinite(delta) else np.zeros(xs.shape, bool)
    if seg.any():
        p3 = float(sample(lv, np.array([[-delta + 3.0 * h, 0.5 * h]]), 3)[0]) / P_INF
        pst = float(np.nanmax(pv[seg])) / P_INF
        report(p2n <= p3 <= p0 and pst <= p0 * (1.0 + a.stag_tol),
               f"behind the wave: p {p3:.4f} p_inf three cells behind it (between the normal shock's {p2n:.4f} and "
               f"p0' {p0:.4f}); the row's maximum {pst:.4f} ({100 * (pst / p0 - 1):+.2f} % of p0'; <= +{100 * a.stag_tol:g} %)")
    else:
        report(False, f"behind the wave: no detached wave ahead of the apex (p2 {p2n:.4f}, p0' {p0:.4f} not checked)")
    tn = math.tan(math.radians(HALF_ANGLE))
    lw = 1.0 / tn
    sn, cs = math.sin(math.radians(HALF_ANGLE)), math.cos(math.radians(HALF_ANGLE))
    xf = np.arange(0.1 * lw, 0.9 * lw, h)
    mf = sample(lv, np.column_stack([xf - 2.0 * h * sn, xf * tn + 2.0 * h * cs]), 4)
    xp = lw + np.arange(2.0, 6.01, 1.0) * h
    mp = sample(lv, np.column_stack([xp, np.full(xp.shape, 1.0 + 2.0 * h)]), 4)
    report(float(np.nanmax(mf)) < 1.0 and float(np.nanmin(mp)) > 1.0,
           f"sonic shoulder: Mach on the flank <= {float(np.nanmax(mf)):.3f} (< 1), past the shoulder >= "
           f"{float(np.nanmin(mp)):.3f} (> 1)")
    t_last = float(re.search(r"time_max\s*=\s*(\S+)", (a.run / "fig256.ini").read_text()).group(1))
    times = {}
    for s in st:
        xd = next(a.run.glob(f"*-{s:09d}.xdmf"), None)
        if xd is not None:
            m = re.search(r'<Time Value="([^"]+)"', xd.read_text())
            if m:
                times[s] = float(m.group(1))
    early = [s for s in st if s in times and times[s] <= 0.9 * times.get(last, t_last)]
    if early:
        d90, _, _ = standoff(leaves(a.run, early[-1], ngc), h, mach)
        report(math.isfinite(delta) and abs(delta - d90) <= h, f"steady: the standoff {delta:.4f} h now, {d90:.4f} h at step {early[-1]} "
                                      f"(t {times[early[-1]]:.3f}; <= one finest cell apart)")
    else:
        report(False, "steady: no checkpoint at 90 % of the run's time")
    ya = np.arange(PATH_A_X * math.tan(math.radians(HALF_ANGLE)) + 2.0 * h, 6.0, 0.25 * h)  # from the flank up
    pa = sample(lv, np.column_stack([np.full(ya.shape, PATH_A_X), ya]), 3)
    above = np.nonzero(pa < 0.5 * (P_INF + 1.0 + 0.02))[0]
    ya_end = ya[above[0]] if above.size else ya[-1]
    xl = np.arange(-9.5, 19.5, 0.5 * h)

    def wave_on(y):
        pl = sample(lv, np.column_stack([xl, np.full(xl.shape, y)]), 3)
        k = np.nonzero(pl > 1.02 * P_INF)[0]
        return float(xl[k[0]]) + 4.0 * h if k.size else math.nan  # just behind the wave's band

    def count(y, drho):
        return sg.fringe_count(img, ext, [(wave_on(y), y), (ROW_END, y)], drho, RHO_INF)

    y0, _, n0 = TRACE_ROWS[0]
    steps_ok = [d for d in np.geomspace(0.01, 0.5, 600) if count(y0, d) == n0]
    drho = float(np.median(steps_ok)) if steps_ok else math.nan
    if not steps_ok:
        report(False, f"fringes: no density step gives the trace's {n0} fringes on the row y = {y0} h")
    else:
        checks = [(y, xt, n, count(y, drho), wave_on(y) - 4.0 * h) for y, xt, n in TRACE_ROWS]
        ok = all(abs(c - n) <= a.fringe_tol for _, _, n, c, _ in checks[1:])
        report(ok, f"fringes: drho {drho:.4f} ({drho / RHO_INF:.4f} rho_inf; {min(steps_ok):.4f}-{max(steps_ok):.4f} give "
                   f"{n0} on the row y = {y0} h); the rows " + ", ".join(f"y {y}: {c} (the trace's {n})"
                                                                for y, _, n, c, _ in checks[1:])
               + f" (<= {a.fringe_tol:g})")
        na = sg.fringe_count(img, ext, [(PATH_A_X, ya[0]), (PATH_A_X, ya_end - h)], drho, RHO_INF)
        nb = sg.fringe_count(img, ext, [(PATH_B[0], PATH_B[1]), (PATH_B[0], PATH_B[2])], drho, RHO_INF)
        print(f"fringes on the vertical paths with that step: A {na} (the trace's {TRACE_A}), B {nb} (the trace's "
              f"{TRACE_B}): the trace's merge where the fringes converge  REPORT")
        print("bow wave on the rows against the trace: " + ", ".join(f"y {y}: x {xw:.2f} h (the trace's {xt})"
                                                                     for y, xt, _, _, xw in checks) + "  REPORT")
    angles = []
    for yl in np.arange(4.0, 14.01, 2.0):
        pl = sample(lv, np.column_stack([xl, np.full(xl.shape, yl)]), 3)
        k = np.nonzero(pl > 1.02 * P_INF)[0]
        if k.size:
            angles.append((float(xl[k[0]]), float(yl)))
    loc = [math.degrees(math.atan2(angles[i + 1][1] - angles[i][1], angles[i + 1][0] - angles[i][0]))
           for i in range(len(angles) - 1)]
    pt = sample(lv, np.column_stack([xl, np.full(xl.shape, PATH_B[2])]), 3)
    kt = np.nonzero(pt > 1.02 * P_INF)[0]
    x_top = float(xl[kt[0]]) if kt.size else math.nan
    print(f"bow wave against the trace: on path A's column at y {ya_end:.2f} h (the trace's {TRACE_WAVE_A}); leaves "
          f"y {PATH_B[2]} h at x {x_top:.2f} h (the trace's {TRACE_WAVE_TOP[0]}-{TRACE_WAVE_TOP[1]})  REPORT")
    print("bow wave far out (the first 2 % rise), local angle on y 4 .. 14: " + ", ".join(f"{q:.1f}" for q in loc)
          + f" deg (the Mach angle {math.degrees(math.asin(1.0 / mach)):.2f})  REPORT")
    return status


if __name__ == "__main__":
    sys.exit(main())
