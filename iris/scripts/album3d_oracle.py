#!/usr/bin/env python3
"""Oracle of the 3-D Album cases on FOSSIL STL bodies (issue #170, steps 5.3 and 5.4): figs. 257 to 261.

The runs (make_album3d.py: a body of revolution along +x from the origin, calibre 1, quarter domain y, z >= 0, free
stream rho 1.4, p 1 at Mach M) are read on their last checkpoint (the AMR leaves; a point's value is that of the leaf
cell holding it) and checked against the inviscid features the photographs show:

fig259 (cone-cylinder, 12.5 deg, Mach 1.84):
  * the conical shock: its crossings of the mid pressure (p_inf + p_2,TM) / 2 along lines parallel to the axis in the
    meridian plane at 45 deg (y = z), at distances 0.3 to 2.0 from the tip (before the shoulder's expansion reaches it,
    at about 3), fitted by a line: its angle within --beta-tol (0.5 deg) of Taylor-Maccoll's 35.08 deg;
  * the surface pressure on the cone: the cells 0.5 to 1.5 finest cells off the cone over the middle 60 % of its
    generator: mean Cp within --cp-tol (2 %) of Taylor-Maccoll's 0.1568;
  * the shoulder expansion: the surface pressure 0.3 calibre past the shoulder below 0.9 times the cone's;
  * with --base (make_album3d.py --base: the cylinder of 2.44 calibres ends at the flat base, x = 4.695): the
    expansion at the base edge and the wake's recompression, as fig. 261's below.
fig261 (tangent ogive-cylinder, 2 deg boattail, Mach 1.7):
  * the bow wave attached at the tip: the crossings at distances 0.05 to 0.25 from the tip, fitted by a line. The
    ogive turns away from the flow along the window, so the attached shock weakens and bends there: its angle lies
    between Taylor-Maccoll's for the tip half-angle (the limit at the tip) and Taylor-Maccoll's for the surface angle
    at the axial station of the window's far end (the tangent cone there); checked against that band widened by
    --beta-tol (reported with the tip resolution in cells);
  * the expansions at the boattail's start and at the base edge: the surface pressure past each corner (0.15 calibre)
    below that before it;
  * the wake's recompression shocks: on the axis-parallel line r = 0.3 behind the base, a pressure rise of at least
    10 % of p_inf within 0.2 calibre, between 0.5 and 3 calibres behind the base.
  The base-edge and wake checks are reported as SKIP when the domain ends at or before the base ([grid] emax_x): the
  setup that leaves the base out (the flat base's convex corner, #170 5.4) has no point to check there.
  The base edge: the surface pressure 0.1 to 0.25 calibre before the base above the mean on r = R + h/2 from 0.05 to 0.2
  calibre behind it; the wake: on the axis-parallel line r = 0.3, 0.5 to 3 calibres behind the base, a pressure rise
  of at least 10 % of p_inf within 0.2 calibre.
fig260 (concave power-law nose, cylinder and flat base, Mach 2.1; always with its base):
  * the shock-free forebody: the concave nose compresses the stream isentropically and the bow wave forms away from
    the body, where the compression waves coalesce. On axis-parallel lines near the nose (plane y = z, r = 0.10,
    0.15 ... 0.30, from x = -0.5 to the line's pressure maximum) the jump fraction, the largest pressure rise over three
    local cells over the line's whole rise, stays below --jump-max (0.3): no shock carries 30 % of the compression.
    Measured on the attached tip shocks (the counter-examples, level 5): fig. 261 0.75-0.86, fig. 259's weak conical
    shock (normal Mach ~1.06, the Taylor-Maccoll compression after it) 0.34-0.51; fig. 260 at t ~ 2.9: 0.08-0.23. At
    level 3 the line at r = 0.10 is 3 cells off the body (the check is for level 5). The entropy is no test here: a
    shock this weak (normal Mach ~1.14 at the nose's steepest 16 deg) raises it by ~0.15 %. Reported with it: the
    10-90 % width of each line's compression in local cells; and, not checked, the smallest radius (r = 0.3 ... 4.0,
    lines over the whole domain) at which the jump fraction reaches 1/2: where the bow wave has formed;
  * the expansion at the base edge and the wake's recompression, as fig. 261's.
fig257 (22.5 deg cone on a sting, Mach 1.96, wind tunnel; always with its base): the conical shock on lines at 0.2 to 1.0
  from the tip (the base expansion's first wave reaches the shock near r = 1.4) against Taylor-Maccoll's 40.66 deg
  (--beta-tol), the cone's surface Cp over the middle 60 % of its generator against Taylor-Maccoll's 0.4000 (--cp-tol),
  the expansion at the base edge and the recompression on the sting (r = 0.3, the sting's radius 0.23).
fig258 (60 deg cone on a sting, Mach 1.96; beyond the attachment limit, 40.10 deg): no exact solution; the checks are
  * detached: on the line r = 3 h/2 next to the axis, the bow wave's crossing of the normal shock's mid pressure
    (p_inf + p_2,normal) / 2 lies upstream of the tip by at least two finest cells (the standoff reported; the trace
    gives 0.12-0.14 D from its visible apex);
  * the stagnation pressure on the axis, the largest pressure between the shock and the tip: Rayleigh's pitot value
    5.438 p_inf (the normal shock then isentropic compression) within --stag-tol (3 %);
  * the subsonic zone reaches the cone's face: the Mach number 1.5 and 2.5 finest cells off the face (along its normal)
    below 1 over 10..90 % of the face;
  * reported: the bow wave's angle far out (the first 2 % pressure rise on lines r = 1.0 .. 2.4), which bends towards the
    Mach angle 30.68 deg;
  * the base edge and the sting's recompression as fig. 257's.
All: positivity and finiteness of every fluid cell. --compare RUN2 reports the shock angle of a second run (the other
backend) and checks the difference against --backend-tol (0.1 deg).

Usage: album3d_oracle.py RUN CASE [--base] [--compare RUN2] [--beta-tol 0.5] [--cp-tol 0.02] [--jump-max 0.3] [--stag-tol 0.03]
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
sys.path.insert(0, str(HERE.parents[1] / "src" / "tests" / "flume" / "verification" / "cone-tm"))
from taylor_maccoll import solve  # noqa: E402

import album3d_geometry as geo  # noqa: E402

GAMMA = 1.4
JUMP_MAX = 0.3  # fig260: the largest share of the nose compression one shock may carry (see the docstring)
VARIABLES = ("r", "ru", "rv", "rw", "rE")


def read_ini(run: Path) -> configparser.ConfigParser:
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(sorted(run.glob("*.ini"))[0])
    return ini


def last_leaves(run: Path, ngc: int):
    """[(lo, d, p, rho, mach)] of the last checkpoint: interior lower corner, spacing, pressure, density and Mach number
    [x, y, z]."""
    pat = re.compile(r"-(\d{9})-proc\d+\.h5$")
    steps = sorted({int(m.group(1)) for p in run.glob("*-proc*.h5") if "restart" not in p.name
                    for m in [pat.search(p.name)] if m})
    out = []
    for path in sorted(run.glob(f"*-{steps[-1]:09d}-proc*.h5")):
        with h5py.File(path, "r") as h5:
            for blk in {k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}:
                d = h5[f"{blk}-dxdydz"][()][::-1]
                lo = h5[f"{blk}-origin"][()][::-1] + ngc * d
                q = np.stack([h5[f"{blk}-{v}"][()].transpose(2, 1, 0) for v in VARIABLES])[:, ngc:-ngc, ngc:-ngc,
                                                                                            ngc:-ngc]
                p = (GAMMA - 1.0) * (q[4] - 0.5 * (q[1] ** 2 + q[2] ** 2 + q[3] ** 2) / q[0])
                mach = np.sqrt((q[1] ** 2 + q[2] ** 2 + q[3] ** 2) / q[0] ** 2 / (GAMMA * np.abs(p) / q[0]))
                out.append((lo, d, p, q[0], mach))
    return out, steps[-1]


def sample(leaves, pts, k=2):
    """Pressure (k = 2), density (k = 3) or Mach number (k = 4) at points [n, 3] from the leaf cells holding them (nan
    outside)."""
    out = np.full(len(pts), np.nan)
    for leaf in leaves:
        lo, d, f = leaf[0], leaf[1], leaf[k]
        n = np.array(f.shape)
        m = np.all((pts >= lo) & (pts < lo + n * d), axis=1)
        if not np.any(m):
            continue
        idx = np.minimum(((pts[m] - lo) / d).astype(int), n - 1)
        out[m] = f[idx[:, 0], idx[:, 1], idx[:, 2]]
    return out


def shock_angle(leaves, h, p_mid, r0, r1):
    """The angle of the leading shock from the tip (origin): crossings of p_mid along axis-parallel lines at radii r
    in the plane y = z, from upstream; fitted r = (x - a) tan(beta)."""
    xs = np.arange(-0.9, 9.0, 0.5 * h)
    rows = []
    for r in np.arange(r0, r1, 2.0 * h):
        c = r / math.sqrt(2.0)
        pts = np.column_stack([xs, np.full(xs.shape, c), np.full(xs.shape, c)])
        v = sample(leaves, pts)
        hit = np.nonzero(v > p_mid)[0]
        if hit.size and hit[0] > 0 and math.isfinite(v[hit[0] - 1]):
            i = hit[0]
            x = xs[i - 1] + (p_mid - v[i - 1]) / (v[i] - v[i - 1]) * (xs[i] - xs[i - 1])
            if math.hypot(x, r) >= r0:
                rows.append((x, r))
    if len(rows) < 4:
        return math.nan, len(rows)
    a = np.array(rows)
    slope = np.polyfit(a[:, 1], a[:, 0], 1)[0]  # dx / dr
    return math.degrees(math.atan2(1.0, slope)), len(rows)


def surface_p(leaves, h, radius_of, x0, x1):
    """Mean pressure of the near-wall cells (0.5 to 1.5 finest cells off the analytic surface r(x)) with x0 < x < x1,
    on the meridian at 45 deg."""
    xs = np.arange(x0, x1, 0.5 * h)
    vals = []
    for off in (0.75 * h, 1.25 * h):
        rr = np.array([radius_of(x) for x in xs]) + off
        pts = np.column_stack([xs, rr / math.sqrt(2.0), rr / math.sqrt(2.0)])
        vals.append(sample(leaves, pts))
    v = np.concatenate(vals)
    return float(np.nanmean(v))


def cell_size(leaves, pts):
    """The size of the leaf cell holding each point [n, 3] (nan outside)."""
    out = np.full(len(pts), np.nan)
    for lo, d, p, *_ in leaves:
        n = np.array(p.shape)
        m = np.all((pts >= lo) & (pts < lo + n * d), axis=1)
        out[m] = float(d[0])
    return out


def rise_width(leaves, h, radius_of, r, x0, x1):
    """The leading compression on the axis-parallel line at radius r (plane y = z), x0 <= x <= x1 and outside the
    body, up to the line's pressure maximum: the distance over which the pressure goes from 10 % to 90 % of its rise
    (the maximum less the lowest value before it), in the local cells there; and the jump fraction: the largest rise
    over three local cells over the whole rise. A captured shock puts its jump within about three cells: its fraction
    is its share of the compression (near 1 for a shock that carries it all, about 1/3 for fig. 259's weak conical
    shock, which the isentropic conical compression follows); a compression without a shock spreads over the turning's
    length (a small fraction, a wide rise). Returns (width in local cells, its x, the rise, the jump fraction)."""
    xs = np.arange(x0, x1, 0.25 * h)
    xs = xs[np.array([radius_of(x) for x in xs]) < r - 2.0 * h]  # the line's fluid part
    if xs.size < 8:
        return math.nan, math.nan, math.nan, math.nan
    c = r / math.sqrt(2.0)
    pts = np.column_stack([xs, np.full(xs.shape, c), np.full(xs.shape, c)])
    v = sample(leaves, pts)
    im = int(np.nanargmax(v))
    i0 = int(np.nanargmin(v[: im + 1]))
    rise = float(v[im] - v[i0])
    if im - i0 < 2 or rise <= 1e-6:
        return math.nan, math.nan, rise, math.nan
    seg = v[i0 : im + 1]
    a = i0 + int(np.argmax(seg >= v[i0] + 0.1 * rise))
    b = i0 + int(np.argmax(seg >= v[i0] + 0.9 * rise))
    xm = 0.5 * (xs[a] + xs[b])
    dl = float(cell_size(leaves, np.array([[xm, c, c]]))[0])
    xw, vw = xs[i0 : im + 1], v[i0 : im + 1]
    dls = cell_size(leaves, pts[i0 : im + 1])
    jump = np.interp(xw + 1.5 * dls, xw, vw) - np.interp(xw - 1.5 * dls, xw, vw)
    return float(xs[b] - xs[a]) / dl, float(xm), rise, float(np.nanmax(jump)) / rise


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run", type=Path)
    ap.add_argument("case", choices=["fig257", "fig258", "fig259", "fig260", "fig261"])
    ap.add_argument("--base", action="store_true", help="fig259: the body with its flat base (make_album3d.py --base)")
    ap.add_argument("--compare", type=Path, default=None)
    ap.add_argument("--beta-tol", type=float, default=0.5)
    ap.add_argument("--cp-tol", type=float, default=0.02)
    ap.add_argument("--backend-tol", type=float, default=0.1)
    ap.add_argument("--jump-max", type=float, default=JUMP_MAX)
    ap.add_argument("--stag-tol", type=float, default=0.03, help="fig258: the stagnation pressure's relative tolerance")
    a = ap.parse_args()
    ini = read_ini(a.run)
    ngc = int(ini["grid"]["ngc"])
    mach = float(ini["bc_x_min"]["u"]) / math.sqrt(GAMMA * float(ini["bc_x_min"]["p"]) / float(ini["bc_x_min"]["r"]))
    q_inf = 0.5 * GAMMA * mach**2
    status = 0

    def leaves_of(run):
        lv, st = last_leaves(run, ngc)
        return lv, st, min(float(leaf[1][0]) for leaf in lv)

    leaves, step, h = leaves_of(a.run)
    bad, pmin, rmin = 0, math.inf, math.inf
    for _, _, p, r, _ in leaves:
        bad += int(np.sum(~np.isfinite(p)) + np.sum(~np.isfinite(r)))
        pmin, rmin = min(pmin, float(np.nanmin(p))), min(rmin, float(np.nanmin(r)))
    # solid cells hold the extension: positive too, so the whole field is checked
    ok = bad == 0 and pmin > 0.0 and rmin > 0.0
    status |= 0 if ok else 1
    print(f"{a.run.name} step {step}: {len(leaves)} leaves, finest h {h:.5f}, min rho {rmin:.4f}, min p {pmin:.4f}, "
          f"non-finite {bad}  {'PASS' if ok else 'FAIL'}")
    if a.case == "fig259":
        cone = 12.5
        tm = solve(mach, cone, GAMMA)
        r0, r1 = 0.3, 2.0
        lc = 0.5 / math.tan(math.radians(cone))
        lb1 = lc + 2.44 if a.base else None  # the flat base (make_album3d.py --base)
        radius_of = lambda x: min(0.5, x * math.tan(math.radians(cone)))  # noqa: E731
    elif a.case in ("fig257", "fig258", "fig260"):
        lb1 = geo.BASE[a.case]  # always with its base
        if a.case == "fig257":
            cone = geo.CONE_STING["fig257"]["angle"]
            tm = solve(mach, cone, GAMMA)
            r0, r1, lc = 0.2, 1.0, lb1

        def radius_of(x):
            return float(geo.radius(a.case, True, np.array([x]))[0])
    else:
        rr, ln = 0.5, 2.05
        rho_o = (rr**2 + ln**2) / (2.0 * rr)
        cone = math.degrees(math.atan2(ln, rho_o - rr))  # tangent ogive: the tip half-angle
        tm = solve(mach, cone, GAMMA)
        r0, r1 = 0.05, 0.25
        lb0, lb1 = ln + 4.2, ln + 4.2 + 0.6

        def radius_of(x):
            if x < ln:
                return math.sqrt(rho_o**2 - (ln - x) ** 2) - (rho_o - rr)
            if x < lb0:
                return rr
            return rr - (x - lb0) * math.tan(math.radians(2.0))
    if a.case == "fig260":
        near = [(r, *rise_width(leaves, h, radius_of, r, -0.5, lb1)) for r in np.arange(0.10, 0.301, 0.05)]
        worst = max(near, key=lambda q: q[4])
        ok = all(q[4] < a.jump_max for q in near)
        status |= 0 if ok else 1
        print(f"shock-free forebody: jump fraction on r = 0.10..0.30 ({len(near)} lines): "
              + ", ".join(f"{q[4]:.3f}" for q in near) + " (10-90 % widths " + ", ".join(f"{q[1]:.0f}" for q in near)
              + f" local cells); largest {worst[4]:.3f} at r {worst[0]:.2f}, x {worst[2]:.2f}  "
              f"{'PASS' if ok else 'FAIL'} (< {a.jump_max})")
        far = [(r, *rise_width(leaves, h, radius_of, r, -0.5, float(ini["grid"]["emax_x"]) - h))
               for r in np.arange(0.3, 4.001, 0.1)]
        formed = next((q for q in far if q[4] >= 0.5), None)
        print("bow wave formed (jump fraction >= 1/2) from r = "
              + (f"{formed[0]:.1f} (x {formed[2]:.2f}, width {formed[1]:.0f} local cells)" if formed
                 else "- (not within r <= 4)") + "  REPORT")
    elif a.case == "fig258":
        lc = lb1
        p2n = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (mach**2 - 1.0)  # the normal shock
        m2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * mach**2) / (GAMMA * mach**2 - 0.5 * (GAMMA - 1.0)))
        p0n = p2n * (1.0 + 0.5 * (GAMMA - 1.0) * m2**2) ** (GAMMA / (GAMMA - 1.0))  # Rayleigh's pitot
        xs = np.arange(-0.95, 0.0, 0.25 * h)
        c = 1.5 * h / math.sqrt(2.0)
        v = sample(leaves, np.column_stack([xs, np.full(xs.shape, c), np.full(xs.shape, c)]))
        hit = np.nonzero(v > 0.5 * (1.0 + p2n))[0]
        if hit.size and hit[0] > 0:
            i = hit[0]
            x_s = xs[i - 1] + (0.5 * (1.0 + p2n) - v[i - 1]) / (v[i] - v[i - 1]) * (xs[i] - xs[i - 1])
        else:
            x_s = math.nan
        ok = math.isfinite(x_s) and -x_s >= 2.0 * h
        status |= 0 if ok else 1
        print(f"detached bow wave: crossing of the normal shock's mid pressure on r = {1.5 * h:.4f} at x = {x_s:.4f}: "
              f"standoff {-x_s:.4f} D ({-x_s / h:.1f} finest cells; the trace 0.12-0.14 D)  {'PASS' if ok else 'FAIL'} "
              f"(>= 2 cells)")
        pst = float(np.nanmax(v[xs > x_s])) if math.isfinite(x_s) else math.nan
        ok = abs(pst / p0n - 1.0) <= a.stag_tol
        status |= 0 if ok else 1
        print(f"stagnation pressure on the axis: {pst:.4f} vs Rayleigh's pitot {p0n:.4f} ({100 * (pst / p0n - 1):+.2f} %)"
              f"  {'PASS' if ok else 'FAIL'} (<= {100 * a.stag_tol:.0f} %)")
        xf = np.arange(0.1 * lc, 0.9 * lc, 0.5 * h)
        ms = []
        th = math.radians(geo.CONE_STING["fig258"]["angle"])
        sn, cs = math.sin(th), math.cos(th)
        for off in (1.5 * h, 2.5 * h):  # along the face's normal: a radial offset off a 60 deg face is half as far
            # from it, and the cell holding the point can be a solid one (its stored state the free stream's)
            xx = xf - off * sn
            rr = np.array([radius_of(x) for x in xf]) + off * cs
            ms.append(sample(leaves, np.column_stack([xx, rr / math.sqrt(2.0), rr / math.sqrt(2.0)]), 4))
        mmax = float(np.nanmax(np.concatenate(ms)))
        ok = mmax < 1.0
        status |= 0 if ok else 1
        print(f"subsonic zone on the cone's face (10..90 %): largest near-wall Mach {mmax:.3f}  {'PASS' if ok else 'FAIL'} "
              f"(< 1)")
        rows = []
        xl = np.arange(-0.95, float(ini["grid"]["emax_x"]) - h, 0.5 * h)
        for rl in np.arange(1.0, 2.41, 0.1):
            cl = rl / math.sqrt(2.0)
            vl = sample(leaves, np.column_stack([xl, np.full(xl.shape, cl), np.full(xl.shape, cl)]))
            k = np.nonzero(vl > 1.02)[0]
            if k.size:
                rows.append((xl[k[0]], rl))
        if len(rows) >= 4:
            arr = np.array(rows)
            ang = [math.degrees(math.atan2(arr[i + 3, 1] - arr[i, 1], arr[i + 3, 0] - arr[i, 0]))
                   for i in range(0, len(arr) - 3, 3)]
            print("bow wave far out (first 2 % rise), local angle over r 1.0..2.4: "
                  + ", ".join(f"{q:.1f}" for q in ang) + f" deg (the Mach angle {math.degrees(math.asin(1 / mach)):.2f})"
                  "  REPORT")
        else:
            print(f"bow wave far out: a 2 % rise on {len(rows)} of the lines r 1.0..2.4 (4 needed): not formed there  REPORT")
    else:
        p_mid = 0.5 * (1.0 + tm.p[0])
        beta, n = shock_angle(leaves, h, p_mid, r0, r1)
    if a.case in ("fig257", "fig259"):
        ok = abs(beta - tm.beta) <= a.beta_tol
        status |= 0 if ok else 1
        print(f"conical shock: {beta:.3f} deg ({n} lines, r {r0}..{r1}, {r0 / h:.0f}..{r1 / h:.0f} cells) vs "
              f"Taylor-Maccoll {tm.beta:.3f} deg (cone {cone:.2f} deg)  {'PASS' if ok else 'FAIL'} (<= {a.beta_tol} deg)")
    elif a.case == "fig261":
        x_far = r1 * math.cos(math.radians(tm.beta))  # the axial station of the window's far end on the shock
        th_far = math.degrees(math.atan((ln - x_far) / math.sqrt(rho_o**2 - (ln - x_far) ** 2)))
        lo = solve(mach, th_far, GAMMA).beta
        ok = lo - a.beta_tol <= beta <= tm.beta + a.beta_tol
        status |= 0 if ok else 1
        print(f"tip bow wave: {beta:.3f} deg ({n} lines, r {r0}..{r1}, {r0 / h:.0f}..{r1 / h:.0f} cells) in "
              f"[Taylor-Maccoll at the surface angle {th_far:.2f} deg of x = {x_far:.3f}: {lo:.3f}, at the tip "
              f"{cone:.2f} deg: {tm.beta:.3f}] +- {a.beta_tol} deg  {'PASS' if ok else 'FAIL'}")
    if a.case in ("fig257", "fig259"):
        pc = surface_p(leaves, h, radius_of, 0.2 * lc, 0.8 * lc)
        cp = (pc - 1.0) / q_inf
        ok = abs(cp / tm.cp_surface - 1.0) <= a.cp_tol
        status |= 0 if ok else 1
        print(f"cone surface: Cp {cp:.5f} vs Taylor-Maccoll {tm.cp_surface:.5f} ({100 * abs(cp / tm.cp_surface - 1):.2f} %)"
              f"  {'PASS' if ok else 'FAIL'} (<= {100 * a.cp_tol:.0f} %)")
    if a.case == "fig259":
        ps = surface_p(leaves, h, radius_of, lc + 0.25, lc + 0.35)
        ok = ps < 0.9 * pc
        status |= 0 if ok else 1
        print(f"shoulder expansion: p 0.3 calibre past the shoulder {ps:.4f} vs cone {pc:.4f}  {'PASS' if ok else 'FAIL'}")
    x_end = float(ini["grid"]["emax_x"])
    corners = [("boattail start", lb0), ("base edge", lb1)] if a.case == "fig261" else []
    if a.case in ("fig257", "fig258", "fig259", "fig260") and lb1 is not None:
        corners = [("base edge", lb1)]
    for name, xc in corners:
        if name == "base edge" and xc + 0.05 >= x_end:
            print(f"expansion at the base edge: not in the domain (it ends at x = {x_end}, the base at {xc:.2f})  SKIP")
            continue
        before = surface_p(leaves, h, radius_of, xc - 0.25, xc - 0.1)
        if name == "base edge":  # past the base edge: the corner's turning, on r = R_base just behind the base
            xs = np.arange(xc + 0.05, xc + 0.2, 0.5 * h)
            rb = radius_of(xc - 1e-9) + 0.5 * h
            after = float(np.nanmean(sample(leaves, np.column_stack([xs, np.full(xs.shape, rb / math.sqrt(2)),
                                                                       np.full(xs.shape, rb / math.sqrt(2))]))))
        else:
            after = surface_p(leaves, h, radius_of, xc + 0.1, xc + 0.25)
        ok = after < before
        status |= 0 if ok else 1
        print(f"expansion at the {name}: p before {before:.4f}, after {after:.4f}  {'PASS' if ok else 'FAIL'}")
    if lb1 is not None:
        if lb1 + 0.5 >= x_end:
            print(f"wake recompression: not in the domain (it ends at x = {x_end}, the base at {lb1:.2f})  SKIP")
        else:
            xs = np.arange(lb1 + 0.5, min(lb1 + 3.0, x_end - h), 0.5 * h)
            c = 0.3 / math.sqrt(2.0)
            v = sample(leaves, np.column_stack([xs, np.full(xs.shape, c), np.full(xs.shape, c)]))
            k = max(1, int(round(0.2 / (0.5 * h))))
            rise = float(np.nanmax(v[k:] - v[:-k])) if v.size > k else math.nan
            ok = rise >= 0.1
            status |= 0 if ok else 1
            print(f"wake recompression: largest rise over 0.2 calibre on r = 0.3, 0.5..{min(3.0, x_end - h - lb1):.1f} "
                  f"calibres behind the base: {rise:.4f} p_inf  {'PASS' if ok else 'FAIL'} (>= 0.1)")
    if a.compare is not None and a.case in ("fig257", "fig259", "fig261"):
        lv2, st2, h2 = leaves_of(a.compare)
        beta2, _ = shock_angle(lv2, h2, p_mid, r0, r1)
        ok = abs(beta2 - beta) <= a.backend_tol
        status |= 0 if ok else 1
        print(f"backends: {a.compare.name} {beta2:.3f} deg vs {beta:.3f} deg  {'PASS' if ok else 'FAIL'} "
              f"(<= {a.backend_tol} deg)")
    return status


if __name__ == "__main__":
    sys.exit(main())
