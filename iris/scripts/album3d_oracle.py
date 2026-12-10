#!/usr/bin/env python3
"""Oracle of the 3-D Album cases on FOSSIL STL bodies (issue #170, steps 5.3 and 5.4): figs. 259 and 261.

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
Both: positivity and finiteness of every fluid cell. --compare RUN2 reports the shock angle of a second run (the other
backend) and checks the difference against --backend-tol (0.1 deg).

Usage: album3d_oracle.py RUN CASE [--base] [--compare RUN2] [--beta-tol 0.5] [--cp-tol 0.02]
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

GAMMA = 1.4
VARIABLES = ("r", "ru", "rv", "rw", "rE")


def read_ini(run: Path) -> configparser.ConfigParser:
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(sorted(run.glob("*.ini"))[0])
    return ini


def last_leaves(run: Path, ngc: int):
    """[(lo, d, p, rho)] of the last checkpoint: interior lower corner, spacing, pressure and density [x, y, z]."""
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
                out.append((lo, d, p, q[0]))
    return out, steps[-1]


def sample(leaves, pts):
    """Pressure at points [n, 3] from the leaf cells holding them (nan outside)."""
    out = np.full(len(pts), np.nan)
    for lo, d, p, _ in leaves:
        n = np.array(p.shape)
        m = np.all((pts >= lo) & (pts < lo + n * d), axis=1)
        if not np.any(m):
            continue
        idx = np.minimum(((pts[m] - lo) / d).astype(int), n - 1)
        out[m] = p[idx[:, 0], idx[:, 1], idx[:, 2]]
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


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run", type=Path)
    ap.add_argument("case", choices=["fig259", "fig261"])
    ap.add_argument("--base", action="store_true", help="fig259: the body with its flat base (make_album3d.py --base)")
    ap.add_argument("--compare", type=Path, default=None)
    ap.add_argument("--beta-tol", type=float, default=0.5)
    ap.add_argument("--cp-tol", type=float, default=0.02)
    ap.add_argument("--backend-tol", type=float, default=0.1)
    a = ap.parse_args()
    ini = read_ini(a.run)
    ngc = int(ini["grid"]["ngc"])
    mach = float(ini["bc_x_min"]["u"]) / math.sqrt(GAMMA * float(ini["bc_x_min"]["p"]) / float(ini["bc_x_min"]["r"]))
    q_inf = 0.5 * GAMMA * mach**2
    status = 0

    def leaves_of(run):
        lv, st = last_leaves(run, ngc)
        return lv, st, min(float(d[0]) for _, d, _, _ in lv)

    leaves, step, h = leaves_of(a.run)
    bad, pmin, rmin = 0, math.inf, math.inf
    for lo, d, p, r in leaves:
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
    p_mid = 0.5 * (1.0 + tm.p[0])
    beta, n = shock_angle(leaves, h, p_mid, r0, r1)
    if a.case == "fig259":
        ok = abs(beta - tm.beta) <= a.beta_tol
        status |= 0 if ok else 1
        print(f"conical shock: {beta:.3f} deg ({n} lines, r {r0}..{r1}, {r0 / h:.0f}..{r1 / h:.0f} cells) vs "
              f"Taylor-Maccoll {tm.beta:.3f} deg (cone {cone:.2f} deg)  {'PASS' if ok else 'FAIL'} (<= {a.beta_tol} deg)")
    else:
        x_far = r1 * math.cos(math.radians(tm.beta))  # the axial station of the window's far end on the shock
        th_far = math.degrees(math.atan((ln - x_far) / math.sqrt(rho_o**2 - (ln - x_far) ** 2)))
        lo = solve(mach, th_far, GAMMA).beta
        ok = lo - a.beta_tol <= beta <= tm.beta + a.beta_tol
        status |= 0 if ok else 1
        print(f"tip bow wave: {beta:.3f} deg ({n} lines, r {r0}..{r1}, {r0 / h:.0f}..{r1 / h:.0f} cells) in "
              f"[Taylor-Maccoll at the surface angle {th_far:.2f} deg of x = {x_far:.3f}: {lo:.3f}, at the tip "
              f"{cone:.2f} deg: {tm.beta:.3f}] +- {a.beta_tol} deg  {'PASS' if ok else 'FAIL'}")
    if a.case == "fig259":
        pc = surface_p(leaves, h, radius_of, 0.2 * lc, 0.8 * lc)
        cp = (pc - 1.0) / q_inf
        ok = abs(cp / tm.cp_surface - 1.0) <= a.cp_tol
        status |= 0 if ok else 1
        print(f"cone surface: Cp {cp:.5f} vs Taylor-Maccoll {tm.cp_surface:.5f} ({100 * abs(cp / tm.cp_surface - 1):.2f} %)"
              f"  {'PASS' if ok else 'FAIL'} (<= {100 * a.cp_tol:.0f} %)")
        ps = surface_p(leaves, h, radius_of, lc + 0.25, lc + 0.35)
        ok = ps < 0.9 * pc
        status |= 0 if ok else 1
        print(f"shoulder expansion: p 0.3 calibre past the shoulder {ps:.4f} vs cone {pc:.4f}  {'PASS' if ok else 'FAIL'}")
    x_end = float(ini["grid"]["emax_x"])
    corners = [("boattail start", lb0), ("base edge", lb1)] if a.case == "fig261" else []
    if a.case == "fig259" and lb1 is not None:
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
    if a.compare is not None:
        lv2, st2, h2 = leaves_of(a.compare)
        beta2, _ = shock_angle(lv2, h2, p_mid, r0, r1)
        ok = abs(beta2 - beta) <= a.backend_tol
        status |= 0 if ok else 1
        print(f"backends: {a.compare.name} {beta2:.3f} deg vs {beta:.3f} deg  {'PASS' if ok else 'FAIL'} "
              f"(<= {a.backend_tol} deg)")
    return status


if __name__ == "__main__":
    sys.exit(main())
