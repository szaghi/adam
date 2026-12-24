#!/usr/bin/env python3
"""A body-fitted inviscid reference for Album fig. 266, a sphere at Mach 1.53 (szaghi/IRIS-src#1, step 1.2).

The steady Euler flow past a sphere (or, with --planar, a circular cylinder) solved without an immersed boundary: the
stand-off, the bow wave's shape, the wall pressure and the sonic point FLUME's immersed boundary is measured against.
It is the axisymmetric relative of src/tests/flume/verification/ib-slip/polar_reference.py (#178 3.3), whose Mach 3
cylinder it must return first.

Geometry: unit radius, the centre at the origin, the stream along +x, r the distance from the axis; the angle theta runs
from the front stagnation point (0) to --theta-max along the body. The grid is made of straight-edged quadrilaterals:
the rays theta = const, each cut uniformly between the body and an outer curve. The outer curve is a hyperbola around the
expected bow wave (Billig's form, its asymptote 2 deg steeper than the Mach angle's), so the cells follow the shock and
most of them lie in the shock layer; with --r-out it is a circle, the grid of polar_reference.py.

Scheme: finite volumes on the conservative variables (rho, rho u, rho v, E), gamma 1.4; van Albada's smooth limited
slopes of the primitive variables along the grid lines (van Leer's and minmod's switch at the captured shock for ever: the
waves this sends to the wall moved the sonic angle by 0.04 deg and kept the residual from falling); HLL (default) or HLLC fluxes in each face's normal frame; two-stage SSP
Runge-Kutta with a local time step (only the steady state is meant). Axisymmetric: each face's flux is weighted by the
face's mean r, the volume is the exact integral of r over the cell, and the pressure source of the r-momentum is p times
the cell's plane area, so a uniform stream is preserved to round-off (checked at the start of every run). Boundaries: a
slip wall (the pressure flux alone, extrapolated to the face), mirror states at the axis, the free stream outside,
zero gradient at theta-max, where the flow leaves supersonic (checked: the least outflow Mach number is reported).

Measured, in radii:
* the stand-off: on the axis (the first cells' ray values extrapolated to theta = 0 as even functions), where the density
  first exceeds the mean of the free-stream and normal-shock densities, as polar_reference.py does;
* the bow wave: on each ray, from outside, where the density crosses the mean of the free stream's and the first maximum's;
* the stagnation pressure: the wall pressure extrapolated to theta = 0, against Rayleigh's pitot formula;
* the sonic angle, twice: where the wall Mach number (from the wall-extrapolated state) crosses 1, and where the wall
  pressure crosses the critical fraction 0.5283 of the exact stagnation pressure. The body streamline is isentropic behind
  the normal shock, so they agree in the exact solution, and their difference measures the numerical wall entropy.

A run starts from the free stream, or from --init (another grid's --save, interpolated in the grid's own coordinates),
and stops when over the last --window iterations the stand-off moves less than --tol radii and the sonic angle less than
0.02 deg, or after --max-iter (reported as NOT converged, exit status 1).

Usage:
    sphere_reference.py run --mach 1.53 --nr 48 --nth 80 --save G1.npz [--init G0.npz] [--solver hll|hllc]
    sphere_reference.py run --planar --mach 3 --nr 100 --nth 54 --r-out 6 --theta-max 90 --save C1.npz
    sphere_reference.py check G1.npz G2.npz G3.npz [--trace TRACE.json] [--json REF.json] [--plot FIG]
    (grids from coarse to fine; --json writes the finest one's results, in diameters, for the oracle)
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

GAMMA = 1.4
RHO, P = 1.4, 1.0  # the free stream's sound speed is 1, its speed the Mach number
CFL = 0.6
SMOOTH = 1.0e-5  # van Albada's bias: differences below ~0.003 are taken as smooth
CRITICAL = (2.0 / (GAMMA + 1.0)) ** (GAMMA / (GAMMA - 1.0))  # p*/p0


def normal_shock(mach: float) -> tuple[float, float, float]:
    """Return p2/p1, rho2/rho1 and Rayleigh's pitot ratio p02/p1."""
    m2 = mach * mach
    p21 = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (m2 - 1.0)
    r21 = (GAMMA + 1.0) * m2 / ((GAMMA - 1.0) * m2 + 2.0)
    pitot = (0.5 * (GAMMA + 1.0) * m2) ** (GAMMA / (GAMMA - 1.0)) / p21 ** (1.0 / (GAMMA - 1.0))
    return p21, r21, pitot


def outer_radius(theta: np.ndarray, mach: float) -> np.ndarray:
    """Return the outer curve's distance from the centre: a hyperbola upstream of the expected bow wave."""
    beta = math.asin(1.0 / mach) + math.radians(2.0)
    apex = 1.0 + 1.6 * 0.143 * math.exp(3.24 / mach**2)  # Billig's sphere stand-off, widened
    rc = 1.15 * 1.143 * math.exp(0.54 / (mach - 1.0) ** 1.2)

    def gap(s: np.ndarray) -> np.ndarray:
        x, y = -s * np.cos(theta), s * np.sin(theta)
        return x + apex - rc / math.tan(beta) ** 2 * (np.sqrt(1.0 + (y * math.tan(beta) / rc) ** 2) - 1.0)

    lo, hi = np.ones_like(theta), np.full_like(theta, 1.0)
    while np.any(gap(hi) > 0):  # inside the hyperbola the gap is positive
        hi = np.where(gap(hi) > 0, 1.3 * hi, hi)
        if hi.max() > 1e3:
            sys.exit("sphere_reference: --theta-max is beyond the outer curve")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = np.where(gap(mid) > 0, mid, lo), np.where(gap(mid) > 0, hi, mid)
    return 0.5 * (lo + hi)


class Grid:
    """The body-fitted grid: nodes, centres, face normals (times length and weight), volumes."""

    def __init__(self, a: argparse.Namespace) -> None:
        self.nr, self.nth, self.planar, self.mach = a.nr, a.nth, a.planar, a.mach
        self.th = np.linspace(0.0, math.radians(a.theta_max), a.nth + 1)
        ro = np.full_like(self.th, a.r_out) if a.r_out else outer_radius(self.th, a.mach)
        s = 1.0 + np.linspace(0.0, 1.0, a.nr + 1)[:, None] * (ro - 1.0)[None, :]
        x, y = -s * np.cos(self.th), s * np.sin(self.th)
        y[:, 0] = 0.0
        self.x, self.y = x, y
        self.thc = 0.5 * (self.th[1:] + self.th[:-1])
        self.xc = 0.25 * (x[1:, 1:] + x[1:, :-1] + x[:-1, 1:] + x[:-1, :-1])
        self.yc = 0.25 * (y[1:, 1:] + y[1:, :-1] + y[:-1, 1:] + y[:-1, :-1])
        self.sc = np.hypot(self.xc, self.yc)
        # faces i = const (along theta), normal outwards from the body; faces j = const, normal towards larger theta
        dx, dy = x[:, 1:] - x[:, :-1], y[:, 1:] - y[:, :-1]
        self.lr = np.hypot(dx, dy)
        self.nrx, self.nry = -dy / self.lr, dx / self.lr
        wr = 0.5 * (y[:, 1:] + y[:, :-1])
        ex, ey = x[1:] - x[:-1], y[1:] - y[:-1]
        self.lt = np.hypot(ex, ey)
        self.ntx, self.nty = ey / self.lt, -ex / self.lt
        wt = 0.5 * (y[1:] + y[:-1])
        d1x, d1y, d2x, d2y = x[1:, 1:] - x[:-1, :-1], y[1:, 1:] - y[:-1, :-1], x[:-1, 1:] - x[1:, :-1], y[:-1, 1:] - y[1:, :-1]
        self.area = 0.5 * np.abs(d1x * d2y - d1y * d2x)
        if self.planar:
            self.ar, self.at, self.vol = self.lr, self.lt, self.area
        else:
            self.ar, self.at = self.lr * wr, self.lt * wt
            # the integral of r over the cell, by Gauss: the sum of n_r (y1^2 + y1 y2 + y2^2) / 6 over the edges
            q = (y[:, 1:] ** 2 + y[:, 1:] * y[:, :-1] + y[:, :-1] ** 2) / 6.0 * self.nry * self.lr
            r = (y[1:] ** 2 + y[1:] * y[:-1] + y[:-1] ** 2) / 6.0 * self.nty * self.lt
            self.vol = q[1:] - q[:-1] + r[:, 1:] - r[:, :-1]


def primitive(q: np.ndarray) -> np.ndarray:
    """Return (rho, u, v, p) of the conservative q."""
    r = q[0]
    u, v = q[1] / r, q[2] / r
    return np.stack([r, u, v, (GAMMA - 1.0) * (q[3] - 0.5 * r * (u * u + v * v))])


def conservative(w: np.ndarray) -> np.ndarray:
    """Return the conservative variables of the primitive w."""
    r, u, v, p = w
    return np.stack([r, r * u, r * v, p / (GAMMA - 1.0) + 0.5 * r * (u * u + v * v)])


def riemann(wl: np.ndarray, wr: np.ndarray, nx: np.ndarray, ny: np.ndarray, solver: str) -> np.ndarray:
    """Return the HLL or HLLC flux of the primitive states wl, wr across the unit normal (nx, ny)."""
    rl, ul, vl, pl = wl
    rr, ur, vr, pr = wr
    unl, unr = ul * nx + vl * ny, ur * nx + vr * ny
    cl, cr = np.sqrt(GAMMA * pl / rl), np.sqrt(GAMMA * pr / rr)
    sl, sr = np.minimum(unl - cl, unr - cr), np.maximum(unl + cl, unr + cr)
    ql, qr = conservative(wl), conservative(wr)
    fl = np.stack([rl * unl, ql[1] * unl + pl * nx, ql[2] * unl + pl * ny, (ql[3] + pl) * unl])
    fr = np.stack([rr * unr, qr[1] * unr + pr * nx, qr[2] * unr + pr * ny, (qr[3] + pr) * unr])
    if solver == "hll":
        a, b = np.minimum(sl, 0.0), np.maximum(sr, 0.0)
        return (b * fl - a * fr + a * b * (qr - ql)) / (b - a)
    sm = (pr - pl + rl * unl * (sl - unl) - rr * unr * (sr - unr)) / (rl * (sl - unl) - rr * (sr - unr))
    out = []
    for r, un, s, p, u, v, q in ((rl, unl, sl, pl, ul, vl, ql), (rr, unr, sr, pr, ur, vr, qr)):
        k = r * (s - un) / (s - sm)
        star = k * np.stack([np.ones_like(r), u + (sm - un) * nx, v + (sm - un) * ny,
                             q[3] / r + (sm - un) * (sm + p / (r * (s - un)))])
        out.append(s * (star - q))
    return np.where(sl >= 0, fl, np.where(sm >= 0, fl + out[0], np.where(sr > 0, fr + out[1], fr)))


def slope(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Return van Albada's limited slope of the differences a, b (the free stream's scales are 1)."""
    return np.where(a * b > 0, (a * (b * b + SMOOTH) + b * (a * a + SMOOTH)) / (a * a + b * b + 2.0 * SMOOTH), 0.0)


def wall_state(w: np.ndarray) -> np.ndarray:
    """Return the primitive state extrapolated to the wall: the first cell less half its limited slope."""
    s = slope(w[:, 1] - w[:, 0], w[:, 2] - w[:, 1])
    return w[:, 0] - 0.5 * s


def residual(g: Grid, q: np.ndarray, solver: str) -> np.ndarray:
    """Return dq/dt of the finite-volume scheme."""
    w = primitive(q)
    free = np.array([RHO, g.mach, 0.0, P])[:, None, None]
    # along the rays: no ghost at the wall (its flux is the pressure), the free stream outside
    e = np.concatenate([w, np.broadcast_to(free, (4, 2, g.nth))], axis=1)
    d = e[:, 1:] - e[:, :-1]
    s = np.concatenate([slope(d[:, :1], d[:, 1:2]), slope(d[:, :-1], d[:, 1:])], axis=1)
    s[:, 0] = slope(d[:, 0], d[:, 1])
    fr = np.empty((4, g.nr + 1, g.nth))
    fr[:, 1:] = riemann(e[:, : g.nr] + 0.5 * s[:, : g.nr], e[:, 1 : g.nr + 1] - 0.5 * s[:, 1 : g.nr + 1],
                        g.nrx[1:], g.nry[1:], solver)
    pw = np.maximum(wall_state(w)[3], 1e-6)
    fr[:, 0] = np.stack([0.0 * pw, pw * g.nrx[0], pw * g.nry[0], 0.0 * pw])
    # along theta: mirrored states at the axis, zero gradient at theta-max
    m = w[:, :, 1::-1] * np.array([1.0, 1.0, -1.0, 1.0])[:, None, None]
    e = np.concatenate([m, w, w[:, :, -1:], w[:, :, -1:]], axis=2)
    d = e[:, :, 1:] - e[:, :, :-1]
    s = slope(d[:, :, :-1], d[:, :, 1:])  # of the cells 1 .. nth + 2 of e
    c = e[:, :, 1:-1]
    ft = riemann(c[:, :, :-1] + 0.5 * s[:, :, :-1], c[:, :, 1:] - 0.5 * s[:, :, 1:], g.ntx, g.nty, solver)
    fr, ft = fr * g.ar, ft * g.at
    out = -(fr[:, 1:] - fr[:, :-1] + ft[:, :, 1:] - ft[:, :, :-1])
    if not g.planar:
        out[2] += w[3] * g.area
    return out / g.vol


def local_step(g: Grid, q: np.ndarray) -> np.ndarray:
    """Return each cell's time step."""
    _, u, v, p = primitive(q)
    c = np.sqrt(GAMMA * p / q[0])
    lr, lt = 0.5 * (g.lr[1:] + g.lr[:-1]), 0.5 * (g.lt[:, 1:] + g.lt[:, :-1])
    ur = np.abs(u * g.nrx[1:] + v * g.nry[1:]) + c
    ut = np.abs(u * g.ntx[:, 1:] + v * g.nty[:, 1:]) + c
    return CFL * g.area / (ur * lr + ut * lt)


def even_axis(f: np.ndarray) -> np.ndarray:
    """Return the value at theta = 0 of a field even in theta from its first two columns (theta_c and 3 theta_c)."""
    return (9.0 * f[..., 0] - f[..., 1]) / 8.0


def crossing(x: np.ndarray, f: np.ndarray, level: float) -> float:
    """Return where f first exceeds level, linearly."""
    k = np.where(f > level)[0]
    if not len(k) or k[0] == 0:
        return float("nan")
    i = int(k[0])
    return float(x[i - 1] + (level - f[i - 1]) * (x[i] - x[i - 1]) / (f[i] - f[i - 1]))


def bow_wave(g: Grid, rho: np.ndarray) -> np.ndarray:
    """Return the wave's (x, r) on each ray."""
    pts = []
    for j in range(g.nth):
        f, s = rho[::-1, j], g.sc[::-1, j]
        k = int(np.argmax(f > 1.03 * RHO))
        while k + 1 < len(f) and f[k + 1] > f[k]:
            k += 1
        d = crossing(s, f, 0.5 * (RHO + f[k]))
        c, sn = g.xc[-1, j] / g.sc[-1, j], g.yc[-1, j] / g.sc[-1, j]
        pts.append((d * c, d * sn))
    return np.array(pts)


def measure(g: Grid, q: np.ndarray) -> dict:
    """Return the stand-off, the stagnation pressure ratio, the sonic angles and the wall's distributions."""
    w = primitive(q)
    _, r21, pitot = normal_shock(g.mach)
    stand = crossing(even_axis(g.sc[:, :2])[::-1], even_axis(w[0, :, :2])[::-1], 0.5 * RHO * (1.0 + r21)) - 1.0
    ws = wall_state(w)
    mach = np.sqrt((ws[1] ** 2 + ws[2] ** 2) * ws[0] / (GAMMA * ws[3]))
    deg = np.degrees(g.thc)
    return {"standoff": stand, "pitot": float(even_axis(ws[3])) / (pitot * P), "sonic_mach": crossing(deg, mach, 1.0),
            "sonic_p": crossing(deg, -ws[3], -CRITICAL * pitot * P), "theta": deg, "wall_mach": mach, "wall_p": ws[3],
            "wave": bow_wave(g, w[0])}


def interpolate(old: np.ndarray, nr: int, nth: int) -> np.ndarray:
    """Return the state on nr x nth cells, bilinear in the grid's own coordinates (the same outer curve)."""
    def axis(n: int, m: int) -> tuple[np.ndarray, np.ndarray]:
        z = np.clip((np.arange(n) + 0.5) * m / n - 0.5, 0.0, m - 1.0)
        i = np.minimum(z.astype(int), m - 2)
        return i, z - i

    w = primitive(old)
    i, a = axis(nr, w.shape[1])
    w = w[:, i] * (1 - a)[None, :, None] + w[:, i + 1] * a[None, :, None]
    j, b = axis(nth, w.shape[2])
    return conservative(w[:, :, j] * (1 - b) + w[:, :, j + 1] * b)


def run(a: argparse.Namespace) -> int:
    """March one grid to its steady state."""
    g = Grid(a)
    free = np.broadcast_to(conservative(np.array([RHO, a.mach, 0.0, P]))[:, None, None], (4, g.nr, g.nth)).copy()
    inner = residual(g, free, a.solver)[:, 1:-1, 1:-1]  # away from the wall, which the free stream does not satisfy
    print(f"grid {g.nr} x {g.nth}, {'planar' if g.planar else 'axisymmetric'}, Mach {a.mach}, {a.solver}: free-stream "
          f"residual {np.abs(inner).max():.1e}", flush=True)
    if np.abs(inner).max() > 1e-8:
        sys.exit("sphere_reference: the metrics do not preserve a uniform stream")
    q = free
    if a.init:
        with np.load(a.init) as z:
            q = interpolate(z["q"], g.nr, g.nth)
    hist: list[tuple[int, float, float]] = []
    done = False
    n = 0
    while n < a.max_iter and not done:
        dt = local_step(g, q)
        q1 = q + dt * residual(g, q, a.solver)
        qn = 0.5 * (q + q1 + dt * residual(g, q1, a.solver))
        n += 1
        if n % 100 == 0:
            m = measure(g, qn)
            if not np.isfinite(qn).all():
                sys.exit(f"sphere_reference: not finite at iteration {n}")
            hist.append((n, m["standoff"], m["sonic_mach"]))
            old = [h for h in hist if h[0] >= n - a.window]
            if n > a.window and len(old) > 1:
                done = np.ptp([h[1] for h in old]) < a.tol and np.ptp([h[2] for h in old]) < 0.02
            if n % 1000 == 0 or done:
                print(f"it {n:6d} stand-off {m['standoff']:.5f} sonic {m['sonic_mach']:.2f} / {m['sonic_p']:.2f} deg "
                      f"p0 {m['pitot']:.5f} max|drho/dt| {np.abs((qn - q)[0] / dt).max():.1e}", flush=True)
        q = qn
    m = measure(g, q)
    w = primitive(q)
    out = (w[1, :, -1] * g.ntx[:, -1] + w[2, :, -1] * g.nty[:, -1]) / np.sqrt(GAMMA * w[3, :, -1] / w[0, :, -1])
    edge = float(np.abs(w[0, -3:] / RHO - 1.0).max())
    print(f"{'converged' if done else 'NOT converged'} at {n}: stand-off {m['standoff']:.5f} R, sonic angle "
          f"{m['sonic_mach']:.2f} deg (Mach), {m['sonic_p']:.2f} deg (pressure), p0/pitot {m['pitot']:.5f}; least outflow "
          f"Mach {out.min():.2f}; density disturbance in the outermost cells {edge:.1e}")
    np.savez_compressed(a.save, q=q, x=g.x, y=g.y, mach=a.mach, planar=a.planar, solver=a.solver, converged=done,
                        outflow=out.min(), edge=edge, r_out=a.r_out or 0.0, theta_max=a.theta_max, hist=np.array(hist),
                        **m)
    return 0 if done else 1


def check(a: argparse.Namespace) -> int:
    """The gate of step 1.2 on runs given from coarse to fine."""
    runs = [np.load(f) for f in a.runs]
    ok = True

    def line(good: bool, text: str) -> None:
        nonlocal ok
        ok &= bool(good)
        print(f"{'PASS' if good else 'FAIL'} {text}")

    for f, z in zip(a.runs, runs, strict=True):
        nr, nth = z["q"].shape[1:]
        print(f"{f.name}: {nr} x {nth}, {z['solver']}, stand-off {float(z['standoff']):.5f} R = "
              f"{0.5 * float(z['standoff']):.5f} D, sonic {float(z['sonic_mach']):.2f} / {float(z['sonic_p']):.2f} deg, "
              f"p0/pitot {float(z['pitot']):.5f}")
        line(z["converged"], "converged")
        line(z["outflow"] > 1.0 and z["edge"] < 1e-3, f"supersonic outflow (Mach >= {float(z['outflow']):.2f}), "
             f"undisturbed outer boundary ({float(z['edge']):.1e})")
    fine = runs[-1]
    if bool(fine["planar"]):
        d = float(fine["standoff"]) / 0.6993 - 1.0
        line(abs(d) <= 0.005, f"Mach 3 cylinder: stand-off {100 * d:+.2f} % of polar_reference.py's 0.6993 (<= 0.5 %)")
        return 0 if ok else 1
    prev = runs[-2]
    d = float(fine["standoff"]) / float(prev["standoff"]) - 1.0
    line(abs(d) <= 0.005, f"stand-off of the two finest grids: {100 * d:+.2f} % (<= 0.5 %)")
    d = float(fine["sonic_mach"]) - float(prev["sonic_mach"])
    line(abs(d) <= 0.5, f"sonic angle of the two finest grids: {d:+.2f} deg (<= 0.5)")
    line(abs(float(fine["pitot"]) - 1.0) <= 0.005, f"stagnation pressure {float(fine['pitot']):.5f} of Rayleigh's (<= 0.5 %)")
    if len(runs) > 2:
        for key, unit in (("standoff", "R"), ("sonic_mach", "deg"), ("sonic_p", "deg")):
            f1, f2, f3 = (float(z[key]) for z in runs[-3:])
            if (f1 - f2) * (f2 - f3) > 0 and abs(f1 - f2) > abs(f2 - f3):
                p = math.log2((f1 - f2) / (f2 - f3))
                print(f"{key}: observed order {p:.2f}, extrapolated {f3 + (f3 - f2) / (2**p - 1):.4f} {unit}")
            else:
                print(f"{key}: no monotone convergence, {f1:.4f} {f2:.4f} {f3:.4f} {unit}")
    trace = json.loads(a.trace.read_text()) if a.trace else None
    if trace:
        compare_trace(fine, trace)
    if a.json:
        keep = {"mach": float(fine["mach"]), "cells": list(fine["q"].shape[1:]), "standoff": 0.5 * float(fine["standoff"]),
                "pitot_ratio": float(fine["pitot"]), "sonic_deg": float(fine["sonic_mach"]),
                "sonic_deg_pressure": float(fine["sonic_p"]), "wave_x_r": np.round(0.5 * fine["wave"], 5).tolist(),
                "theta_deg": np.round(fine["theta"], 4).tolist(), "wall_mach": np.round(fine["wall_mach"], 5).tolist(),
                "wall_p": np.round(fine["wall_p"], 5).tolist()}
        a.json.write_text(json.dumps(keep) + "\n")
    if a.plot:
        draw(a.runs, runs, trace, a.plot)
    return 0 if ok else 1


def trace_wave(trace: dict, name: str) -> np.ndarray:
    """Return one branch's (r, outer x, centre x, inner x) in the flow's axes: the frame's tilt (turn_deg) removed."""
    q, a = np.array(trace["wave"][name]), math.radians(trace["turn_deg"]) * (1.0 if name == "up" else -1.0)
    x = q[:, 1:]
    return np.column_stack([math.sin(a) * q[:, 2] + math.cos(a) * q[:, 0], math.cos(a) * x - math.sin(a) * q[:, :1]])


def compare_trace(fine: np.lib.npyio.NpzFile, trace: dict) -> None:
    """Report (no gate) the reference's bow wave against the trace's points, in diameters."""
    wx, wr = 0.5 * fine["wave"][:, 0], 0.5 * fine["wave"][:, 1]
    st = trace["standoff"]
    print(f"trace: stand-off {st[1]:.3f} D (shadow {st[2]:.3f} .. {st[0]:.3f}), reference {0.5 * float(fine['standoff']):.3f}")
    for name in ("up", "down"):
        q = trace_wave(trace, name)
        q = q[q[:, 0] <= wr.max()]
        x = np.interp(q[:, 0], wr, wx)
        # the distance normal to the reference wave: that along x times the sine of the wave's local angle
        sine = np.sin(np.arctan2(1.0, np.interp(q[:, 0], wr, np.gradient(wx, wr))))
        for k, part in ((1, "outer edge"), (2, "centre"), (3, "inner edge")):
            d = (q[:, k] - x) * sine
            print(f"trace {name}, shadow's {part}: normal distance downstream of the reference mean {d.mean():+.3f}, "
                  f"extremes {d.min():+.3f} {d.max():+.3f} D ({len(q)} points)")


def draw(names: list[Path], runs: list, trace: dict | None, path: Path) -> None:
    """Draw the wall Mach number, the convergence and, with the trace, the bow wave."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cols = ["#9ecae1", "#4292c6", "#08306b"][-len(runs):]
    fig, ax = plt.subplots(1, 3 if trace else 2, figsize=(13.0 if trace else 9.0, 4.4))
    for z, c in zip(runs, cols, strict=True):
        ax[0].plot(z["theta"], z["wall_mach"], color=c, label=f"{z['q'].shape[1]} x {z['q'].shape[2]} cells")
    ax[0].axhline(1.0, color="0.6", lw=0.8)
    ax[0].axvline(45.0, color="#d55e00", lw=1.0, ls="--", label="printed sonic point, 45\u00b0")
    ax[0].set(xlabel="angle from the front stagnation point (deg)", ylabel="Mach number on the sphere", ylim=(0, None))
    ax[0].legend(fontsize=8, frameon=False)
    h = [1.0 / z["q"].shape[1] for z in runs]
    ax[1].plot(h, [0.5 * float(z["standoff"]) for z in runs], "o-", color=cols[-1])
    last = 0.5 * float(runs[-1]["standoff"])
    ax[1].axhspan(0.995 * last, 1.005 * last, color="0.92", lw=0, label="\u00b10.5 % of the finest")
    ax[1].set(xlabel="1 / radial cells", ylabel="stand-off / D", xlim=(0, None), ylim=(0.98 * last, 1.02 * last))
    ax[1].legend(fontsize=8, frameon=False)
    if trace:
        t = np.linspace(0, 2 * np.pi, 181)
        ax[2].fill(0.5 * np.cos(t), 0.5 * np.sin(t), color="0.25", lw=0)
        ax[2].plot(0.5 * runs[-1]["wave"][:, 0], 0.5 * runs[-1]["wave"][:, 1], color=cols[-1], label="reference")
        for name, c in (("up", "#0072b2"), ("down", "#d55e00")):
            q = trace_wave(trace, name)
            ax[2].errorbar(q[:, 2], q[:, 0], xerr=0.5 * (q[:, 3] - q[:, 1]), fmt="o", ms=2.6, lw=0.8, color=c,
                           label=f"trace, {'upper' if name == 'up' else 'lower'} branch")
        ax[2].set(xlabel="x / D", ylabel="r / D", xlim=(-1.0, 3.7), ylim=(0, 5.3))
        ax[2].set_aspect("equal")
        ax[2].legend(fontsize=8, frameon=False, loc="lower right")
    for q in ax:
        q.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main() -> int:
    """Parse the command line and run."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="march one grid to its steady state")
    r.add_argument("--mach", type=float, default=1.53)
    r.add_argument("--planar", action="store_true", help="a circular cylinder instead of a sphere")
    r.add_argument("--nr", type=int, required=True, help="cells from the body to the outer curve")
    r.add_argument("--nth", type=int, required=True, help="cells along the body")
    r.add_argument("--theta-max", type=float, default=125.0, help="the last ray, degrees (default 125)")
    r.add_argument("--r-out", type=float, default=None, help="a circular outer boundary of this radius")
    r.add_argument("--solver", choices=("hll", "hllc"), default="hll")
    r.add_argument("--init", type=Path, default=None, help="start from another grid's --save")
    r.add_argument("--save", type=Path, required=True)
    r.add_argument("--max-iter", type=int, default=60000)
    r.add_argument("--window", type=int, default=2000, help="iterations over which the steady state is judged")
    r.add_argument("--tol", type=float, default=1e-4, help="the stand-off's change over the window, radii")
    c = sub.add_parser("check", help="the gate on runs given from coarse to fine")
    c.add_argument("runs", type=Path, nargs="+")
    c.add_argument("--trace", type=Path, default=None, help="measure_trace.py --sphere --json: compare the bow wave")
    c.add_argument("--json", type=Path, default=None, help="write the finest grid's results")
    c.add_argument("--plot", type=Path, default=None)
    a = ap.parse_args()
    return run(a) if a.cmd == "run" else check(a)


if __name__ == "__main__":
    sys.exit(main())
