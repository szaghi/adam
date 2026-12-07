#!/usr/bin/env python3
"""FLUME verification oracle: the oblique shock on a FOSSIL wedge against the exact relations (issue #170, step 4.1).

The runs (wedge-oblique.ini at several uniform levels) hold a steady attached shock from the apex (x_a, 0) of a wedge
of half-angle theta in a free stream at Mach M. Exact (weak) solution: the theta-beta-M relation

    tan(theta) = 2 cot(beta) (M^2 sin^2(beta) - 1) / (M^2 (gamma + cos(2 beta)) + 2)

solved for the weak beta by bisection between the Mach angle and the angle of maximum deflection, and
p2/p1 = 1 + 2 gamma / (gamma + 1) (M^2 sin^2(beta) - 1).

Measured on the last checkpoint of each run, in the window of radii [r0, r1] from the apex:
* the shock angle: on each cell row y_j whose shock crossing x_s lies in the window, x_s is where the pressure crosses
  (p1 + p2_exact) / 2, linearly interpolated between the two cells that bracket it (scanning from the inflow); beta is
  the angle of the least-squares line x_s(y) (atan(1 / slope));
* p2/p1: the mean pressure (over p1 = the inflow pressure) of the fluid cells of the window whose polar angle from the
  apex lies in [theta + margin, beta_exact - margin] (margin in degrees, default 5): the uniform state between the
  face and the shock, away from both.

Checked at the finest level: |beta - beta_exact| <= --beta-tol (deg) and |p2/p1 - exact| / exact <= --p-tol, plus
positivity and finiteness of every fluid cell. Both errors are reported per level with the observed order between
successive levels (reported, not checked: the plan asks that they decrease, and that is checked when --decrease).

Usage: wedge_oblique_oracle.py RUN [RUN ...] (coarsest first) [--mach M] [--theta DEG] [--apex X Y] [--window R0 R1]
"""

from __future__ import annotations

import argparse
import configparser
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shock-cylinder"))
from shock_cylinder_oracle import last_blocks  # noqa: E402


def exact(mach: float, theta_deg: float, gamma: float) -> tuple[float, float]:
    """Weak oblique-shock angle (degrees) and pressure ratio."""
    th = math.radians(theta_deg)

    def f(b: float) -> float:
        return math.tan(th) - 2.0 / math.tan(b) * (mach**2 * math.sin(b) ** 2 - 1.0) / (
            mach**2 * (gamma + math.cos(2.0 * b)) + 2.0)

    lo = math.asin(1.0 / mach) + 1.0e-12
    # the deflection is largest at the root of d(theta)/d(beta); scan for the first sign change of f from the Mach angle
    grid = np.linspace(lo, math.pi / 2.0 - 1.0e-9, 20001)
    vals = np.array([f(b) for b in grid])
    idx = np.nonzero(np.sign(vals[1:]) != np.sign(vals[:-1]))[0]
    if idx.size == 0:
        sys.exit("wedge_oblique_oracle: detached shock (theta above the maximum deflection)")
    lo, hi = grid[idx[0]], grid[idx[0] + 1]
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0.0:
            hi = mid
        else:
            lo = mid
    beta = 0.5 * (lo + hi)
    mn2 = (mach * math.sin(beta)) ** 2
    return math.degrees(beta), 1.0 + 2.0 * gamma / (gamma + 1.0) * (mn2 - 1.0)


def read_ini(work: Path) -> configparser.ConfigParser:
    """The run's input."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(next(work.glob("*.ini")))
    return ini


def pressure_rows(blocks, gamma):
    """Assemble the uniform 2-D pressure image (x, y) of a single-level run: (x centres, y centres, p, valid)."""
    dxs = {tuple(np.round(dx[:2], 14)) for dx, _ in blocks.values()}
    if len(dxs) != 1:
        sys.exit("wedge_oblique_oracle: the run is not on one uniform level")
    dx, dy = next(iter(dxs))
    los = np.array([k[:2] for k in blocks])
    x0, y0 = los.min(axis=0)
    nx = int(round((max(k[0] + q.shape[1] * d[0] for k, (d, q) in blocks.items()) - x0) / dx))
    ny = int(round((max(k[1] + q.shape[2] * d[1] for k, (d, q) in blocks.items()) - y0) / dy))
    p = np.full((nx, ny), np.nan)
    rho = np.full((nx, ny), np.nan)
    for lo, (_, q) in blocks.items():
        i0, j0 = int(round((lo[0] - x0) / dx)), int(round((lo[1] - y0) / dy))
        r = q[0, :, :, 0]
        e = q[4, :, :, 0]
        ke = 0.5 * (q[1, :, :, 0] ** 2 + q[2, :, :, 0] ** 2 + q[3, :, :, 0] ** 2) / r
        p[i0:i0 + r.shape[0], j0:j0 + r.shape[1]] = (gamma - 1.0) * (e - ke)
        rho[i0:i0 + r.shape[0], j0:j0 + r.shape[1]] = r
    xs = x0 + (np.arange(nx) + 0.5) * dx
    ys = y0 + (np.arange(ny) + 0.5) * dy
    return xs, ys, p, rho, dx


def measure(work: Path, a: argparse.Namespace, beta_ex: float, p2_ex: float, p1: float, gamma: float) -> dict:
    """Shock angle, plateau pressure ratio and sanity of one run."""
    xs, ys, p, rho, dx = pressure_rows(last_blocks(work), gamma)
    xa, ya = a.apex
    th = math.radians(a.theta)
    xx, yy = np.meshgrid(xs, ys, indexing="ij")
    rr = np.hypot(xx - xa, yy - ya)
    ang = np.degrees(np.arctan2(yy - ya, xx - xa))
    fluid = (yy - ya) > np.tan(th) * (xx - xa) + 0.5 * dx  # above the face (and every x < x_a)
    fluid |= xx < xa
    bad = int(np.sum(~np.isfinite(p[fluid])) + np.sum(~np.isfinite(rho[fluid])))
    pmin, rmin = float(np.nanmin(p[fluid])), float(np.nanmin(rho[fluid]))
    # shock crossings, row by row, scanning from the inflow to the first crossing of the mid pressure
    pmid = 0.5 * (p1 + p2_ex * p1)
    xsh, ysh = [], []
    for j, y in enumerate(ys):
        row = p[:, j]
        above = np.nonzero(row > pmid)[0]
        if above.size == 0 or above[0] == 0:
            continue
        i = above[0]
        x_s = xs[i - 1] + (pmid - row[i - 1]) / (row[i] - row[i - 1]) * dx
        r_s = math.hypot(x_s - xa, y - ya)
        if a.window[0] <= r_s <= a.window[1]:
            xsh.append(x_s)
            ysh.append(y)
    if len(xsh) < 4:
        sys.exit(f"wedge_oblique_oracle: {work.name}: only {len(xsh)} shock crossings in the window")
    slope = np.polyfit(np.array(ysh) - ya, np.array(xsh) - xa, 1)[0]  # dx/dy of the shock line
    beta = math.degrees(math.atan2(1.0, slope))
    plateau = (rr >= a.window[0]) & (rr <= a.window[1]) & (ang >= a.theta + a.margin) & (ang <= beta_ex - a.margin)
    plateau &= fluid
    p2 = float(np.mean(p[plateau])) / p1
    return dict(dx=dx, beta=beta, p2=p2, n_shock=len(xsh), n_plateau=int(np.sum(plateau)), bad=bad, pmin=pmin,
                rmin=rmin)


def main() -> int:
    """Run the checks, print the report, return the exit status."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("runs", type=Path, nargs="+", help="work directories, coarsest first")
    ap.add_argument("--mach", type=float, default=1.96)
    ap.add_argument("--theta", type=float, default=10.0, help="wedge half-angle (deflection), degrees")
    ap.add_argument("--apex", type=float, nargs=2, default=[0.1, 0.0])
    ap.add_argument("--window", type=float, nargs=2, default=[0.15, 0.45], help="radii from the apex")
    ap.add_argument("--margin", type=float, default=5.0, help="angular margin of the plateau, degrees")
    ap.add_argument("--beta-tol", type=float, default=0.3, help="shock angle tolerance at the finest level, degrees")
    ap.add_argument("--p-tol", type=float, default=0.01, help="relative p2/p1 tolerance at the finest level")
    ap.add_argument("--decrease", action="store_true", help="also require both errors to fall level by level")
    a = ap.parse_args()

    ini = read_ini(a.runs[0])
    gamma = float(ini["physics"]["cp"]) / float(ini["physics"]["cv"])
    p1 = float(ini["bc_x_min"]["p"])
    mach = float(ini["bc_x_min"]["u"]) / math.sqrt(gamma * p1 / float(ini["bc_x_min"]["r"]))
    if abs(mach - a.mach) > 1.0e-9:
        sys.exit(f"wedge_oblique_oracle: the inflow Mach number is {mach}, not {a.mach}")
    beta_ex, p2_ex = exact(a.mach, a.theta, gamma)
    print(f"exact: M {a.mach}, theta {a.theta} deg, gamma {gamma:.4f}: beta {beta_ex:.4f} deg, p2/p1 {p2_ex:.5f}")
    status = 0
    res = []
    for run in a.runs:
        m = measure(run, a, beta_ex, p2_ex, p1, gamma)
        m["eb"] = abs(m["beta"] - beta_ex)
        m["ep"] = abs(m["p2"] - p2_ex) / p2_ex
        res.append(m)
        ok = m["bad"] == 0 and m["pmin"] > 0.0 and m["rmin"] > 0.0
        status |= 0 if ok else 1
        print(f"{run.name}: dx {m['dx']:.3e}, beta {m['beta']:.4f} deg (err {m['eb']:.4f}, {m['n_shock']} rows), "
              f"p2/p1 {m['p2']:.5f} (err {100 * m['ep']:.3f} %, {m['n_plateau']} cells), min rho {m['rmin']:.4f}, "
              f"min p {m['pmin']:.4f}, non-finite {m['bad']}  {'PASS' if ok else 'FAIL'}")
    for i in range(1, len(res)):
        r = math.log(res[i - 1]["dx"] / res[i]["dx"])
        ob = math.log(res[i - 1]["eb"] / res[i]["eb"]) / r if res[i]["eb"] > 0 and res[i - 1]["eb"] > 0 else math.nan
        op = math.log(res[i - 1]["ep"] / res[i]["ep"]) / r if res[i]["ep"] > 0 and res[i - 1]["ep"] > 0 else math.nan
        line = f"order {a.runs[i - 1].name} -> {a.runs[i].name}: beta {ob:.2f}, p2/p1 {op:.2f}"
        if a.decrease:
            ok = res[i]["eb"] < res[i - 1]["eb"] and res[i]["ep"] < res[i - 1]["ep"]
            status |= 0 if ok else 1
            line += f"  {'PASS' if ok else 'FAIL'} (both errors fall)"
        print(line)
    f = res[-1]
    ok = f["eb"] <= a.beta_tol and f["ep"] <= a.p_tol
    status |= 0 if ok else 1
    print(f"finest {a.runs[-1].name}: |beta - exact| {f['eb']:.4f} <= {a.beta_tol} deg, |p2/p1 - exact| "
          f"{100 * f['ep']:.3f} % <= {100 * a.p_tol:.1f} %  {'PASS' if ok else 'FAIL'}")
    return status


if __name__ == "__main__":
    sys.exit(main())
