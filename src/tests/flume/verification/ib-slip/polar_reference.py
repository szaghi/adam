#!/usr/bin/env python3
"""A body-fitted inviscid reference for the IV-7a bow-shock stand-off (issue #178 3.3).

The Mach 3 cylinder of IV-7a (unit radius, rho 1.4, p 1, u 3, gamma 1.4) solved without an immersed boundary: finite
volumes on a polar grid fitted to the body, upstream half (theta in [pi/2, 3 pi/2], x <= 0), r in [1, R_OUT].
Cartesian conservative variables, exact cell areas and face lengths, an approximate Riemann solver in each face's
normal frame (HLL by default; HLLC carbuncles on the grid-aligned stagnation line, its stand-off oscillates by 1 %),
MUSCL with minmod on the primitive variables, SSP-RK2 at CFL 0.4. The wall r = 1 is a slip wall by reflection; the
free stream enters at r = R_OUT; the line x = 0 (theta = pi/2, 3 pi/2) is a zero-gradient outflow, supersonic beyond
the sonic points. The stand-off is measured as `slip_cases.standoff` does: where the density on the stagnation line,
from the free stream inwards, first exceeds the mean of the free-stream and the normal-shock densities.

Billig's correlation (0.6485 at Mach 3) is a fit to experiments; this reference is the inviscid Euler solution the
closure discretizes, so it separates the gap between the two from the error of the immersed boundary. Measured
(2026-12-16, HLL, t 30, steady to four digits from t 20): 0.7019 at dr 0.05 and 0.7001 at dr 0.025, +8.0 % of Billig.

A fine grid starts from a coarser solution (`--save` it, then `--init` it: piecewise constant, an integer ratio in
each direction) and only has to settle: from a cold start the dr 0.0125 grid needs ~12 h of Python to reach t 30.

Usage:
    polar_reference.py --nr 200 --nth 216 [--tmax 30] [--r-out 6] [--solver hll|hllc] [--save F.npy] [--init F.npy]
"""

from __future__ import annotations

import argparse

import numpy as np

GAMMA = 1.4
RHO, U, P = 1.4, 3.0, 1.0
CFL = 0.4
BILLIG = 0.386 * np.exp(4.67 / 9.0)  # Delta / R at Mach 3 (Billig 1967)


class Grid:
    """The polar grid: faces, centres, areas, face lengths and normals."""

    def __init__(self, nr: int, nth: int, r_out: float) -> None:
        self.nr, self.nth = nr, nth
        self.rf = np.linspace(1.0, r_out, nr + 1)
        tf = np.linspace(0.5 * np.pi, 1.5 * np.pi, nth + 1)
        self.rc = 0.5 * (self.rf[1:] + self.rf[:-1])
        tc = 0.5 * (tf[1:] + tf[:-1])
        self.dth = tf[1] - tf[0]
        self.area = 0.5 * (self.rf[1:] ** 2 - self.rf[:-1] ** 2)[:, None] * self.dth * np.ones((1, nth))
        self.len_r = self.rf[:, None] * self.dth * np.ones((1, nth))  # faces r = const
        self.len_t = (self.rf[1:] - self.rf[:-1])[:, None] * np.ones((1, nth + 1))  # faces theta = const
        self.er = (np.cos(tc)[None, :], np.sin(tc)[None, :])  # e_r of each column
        self.et = (-np.sin(tf)[None, :], np.cos(tf)[None, :])  # e_theta of each theta face


def primitive(q: np.ndarray) -> np.ndarray:
    """Return (rho, u, v, p) of the conservative q."""
    r = q[0]
    u, v = q[1] / r, q[2] / r
    return np.array([r, u, v, (GAMMA - 1) * (q[3] - 0.5 * r * (u * u + v * v))])


def riemann(wl: np.ndarray, wr: np.ndarray, nx: np.ndarray, ny: np.ndarray, solver: str) -> np.ndarray:
    """Return the HLL or HLLC flux of the primitive states wl, wr across the unit normal (nx, ny)."""
    rl, ul, vl, pl = wl
    rr, ur, vr, pr = wr
    unl, unr = ul * nx + vl * ny, ur * nx + vr * ny
    cl, cr = np.sqrt(GAMMA * pl / rl), np.sqrt(GAMMA * pr / rr)
    sl, sr = np.minimum(unl - cl, unr - cr), np.maximum(unl + cl, unr + cr)
    el = pl / (GAMMA - 1) + 0.5 * rl * (ul * ul + vl * vl)
    er = pr / (GAMMA - 1) + 0.5 * rr * (ur * ur + vr * vr)
    fl = np.array([rl * unl, rl * ul * unl + pl * nx, rl * vl * unl + pl * ny, (el + pl) * unl])
    fr = np.array([rr * unr, rr * ur * unr + pr * nx, rr * vr * unr + pr * ny, (er + pr) * unr])
    ql, qr = np.array([rl, rl * ul, rl * vl, el]), np.array([rr, rr * ur, rr * vr, er])
    if solver == "hll":
        a, b = np.minimum(sl, 0.0), np.maximum(sr, 0.0)
        return (b * fl - a * fr + a * b * (qr - ql)) / (b - a)
    sm = (pr - pl + rl * unl * (sl - unl) - rr * unr * (sr - unr)) / (rl * (sl - unl) - rr * (sr - unr))

    def star(r: np.ndarray, un: np.ndarray, s: np.ndarray, p: np.ndarray, u: np.ndarray, v: np.ndarray,
             e: np.ndarray) -> np.ndarray:
        k = r * (s - un) / (s - sm)
        return k * np.array([np.ones_like(r), u + (sm - un) * nx, v + (sm - un) * ny,
                             e / r + (sm - un) * (sm + p / (r * (s - un)))])

    qsl, qsr = star(rl, unl, sl, pl, ul, vl, el), star(rr, unr, sr, pr, ur, vr, er)
    return np.where(sl >= 0, fl, np.where(sm >= 0, fl + sl * (qsl - ql), np.where(sr > 0, fr + sr * (qsr - qr), fr)))


def minmod(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Return the minmod of the two slopes."""
    return np.where(a * b > 0, np.sign(a) * np.minimum(np.abs(a), np.abs(b)), 0.0)


def padded(g: Grid, w: np.ndarray) -> np.ndarray:
    """Return the primitive w with two ghost layers on every side: wall, free stream, zero gradient."""
    out = np.zeros((4, g.nr + 4, g.nth + 4))
    out[:, 2:-2, 2:-2] = w
    ex, ey = g.er[0][0], g.er[1][0]
    for k in (0, 1):  # the wall: row 1 mirrors cell 0, row 0 mirrors cell 1
        src = w[:, k, :]
        un = src[1] * ex + src[2] * ey
        out[:, 1 - k, 2:-2] = [src[0], src[1] - 2 * un * ex, src[2] - 2 * un * ey, src[3]]
    inflow = (U * ex) < 0
    for k in (0, 1):
        out[:, g.nr + 2 + k, 2:-2] = np.where(inflow[None, :], np.array([RHO, U, 0.0, P])[:, None], w[:, -1, :])
    for k in (0, 1):
        out[:, :, 1 - k] = out[:, :, 2]
        out[:, :, g.nth + 2 + k] = out[:, :, g.nth + 1]
    return out


def residual(g: Grid, q: np.ndarray, solver: str) -> np.ndarray:
    """Return dq/dt of the finite-volume scheme."""
    w = padded(g, primitive(q))
    s = np.zeros((4, g.nr + 4, g.nth))
    s[:, 1:-1] = minmod(w[:, 1:-1, 2:-2] - w[:, :-2, 2:-2], w[:, 2:, 2:-2] - w[:, 1:-1, 2:-2])
    wl = w[:, 1 : g.nr + 2, 2:-2] + 0.5 * s[:, 1 : g.nr + 2]
    wr = w[:, 2 : g.nr + 3, 2:-2] - 0.5 * s[:, 2 : g.nr + 3]
    fr = riemann(wl, wr, *g.er, solver) * g.len_r[None]
    s = np.zeros((4, g.nr, g.nth + 4))
    s[:, :, 1:-1] = minmod(w[:, 2:-2, 1:-1] - w[:, 2:-2, :-2], w[:, 2:-2, 2:] - w[:, 2:-2, 1:-1])
    wl = w[:, 2:-2, 1 : g.nth + 2] + 0.5 * s[:, :, 1 : g.nth + 2]
    wr = w[:, 2:-2, 2 : g.nth + 3] - 0.5 * s[:, :, 2 : g.nth + 3]
    ft = riemann(wl, wr, *g.et, solver) * g.len_t[None]
    return -((fr[:, 1:] - fr[:, :-1]) + (ft[:, :, 1:] - ft[:, :, :-1])) / g.area[None]


def time_step(g: Grid, q: np.ndarray) -> float:
    """Return the CFL time step."""
    r, u, v, p = primitive(q)
    h = np.minimum((g.rf[1:] - g.rf[:-1])[:, None], g.rc[:, None] * g.dth)
    return float(CFL * np.min(h / (np.abs(u) + np.abs(v) + np.sqrt(GAMMA * p / r))))


def standoff(g: Grid, q: np.ndarray) -> float:
    """Return the stand-off on the stagnation line (the mean of the two central columns)."""
    rho = primitive(q)[0]
    j = g.nth // 2
    line = 0.5 * (rho[:, j - 1] + rho[:, j]) if g.nth % 2 == 0 else rho[:, j]
    m2 = U * U * RHO / (GAMMA * P)
    level = 0.5 * (RHO + RHO * (GAMMA + 1) * m2 / ((GAMMA - 1) * m2 + 2))
    i = g.nr - 1 - int(np.where(line[::-1] > level)[0][0])
    x1, x2, y1, y2 = g.rc[i + 1], g.rc[i], line[i + 1], line[i]
    return float(x1 + (level - y1) * (x2 - x1) / (y2 - y1) - 1.0)


def main() -> int:
    """Run to --tmax, print the stand-off every time unit; return the exit status."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--nr", type=int, required=True, help="radial cells")
    ap.add_argument("--nth", type=int, required=True, help="angular cells over the upstream half")
    ap.add_argument("--tmax", type=float, default=30.0, help="final time (default 30)")
    ap.add_argument("--r-out", type=float, default=6.0, help="outer radius (default 6)")
    ap.add_argument("--solver", choices=("hll", "hllc"), default="hll", help="Riemann solver (default hll)")
    ap.add_argument("--save", help="write the final conservative state to this .npy")
    ap.add_argument("--init", help="start from this .npy (a coarser grid of the same r_out, integer ratios)")
    a = ap.parse_args()
    g = Grid(a.nr, a.nth, a.r_out)
    if a.init:
        c = np.load(a.init)
        kr, kt = a.nr // c.shape[1], a.nth // c.shape[2]
        if kr * c.shape[1] != a.nr or kt * c.shape[2] != a.nth:
            ap.error(f"--init {c.shape[1:]} does not divide ({a.nr}, {a.nth})")
        q = np.repeat(np.repeat(c, kr, axis=1), kt, axis=2)
    else:
        q0 = np.array([RHO, RHO * U, 0.0, P / (GAMMA - 1) + 0.5 * RHO * U * U])
        q = np.broadcast_to(q0[:, None, None], (4, a.nr, a.nth)).copy()
    t, n, nxt = 0.0, 0, 1.0
    while t < a.tmax - 1e-12:
        dt = min(time_step(g, q), a.tmax - t)
        q1 = q + dt * residual(g, q, a.solver)
        q = 0.5 * (q + q1 + dt * residual(g, q1, a.solver))
        t, n = t + dt, n + 1
        if t >= nxt - 1e-12:
            d = standoff(g, q)
            print(f"t {t:6.2f} step {n:6d} stand-off {d:.4f} ({100 * (d / BILLIG - 1):+.2f} % of Billig)", flush=True)
            nxt += 1.0
    if a.save:
        np.save(a.save, q)
    d = standoff(g, q)
    print(f"final: {a.solver} nr {a.nr} nth {a.nth} r_out {a.r_out} dr {g.rf[1] - g.rf[0]:.4f} t {t:.2f}: "
          f"stand-off {d:.4f} ({100 * (d / BILLIG - 1):+.2f} % of Billig {BILLIG:.4f})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
