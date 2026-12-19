#!/usr/bin/env python3
"""FLUME verification of the sharp slip wall (issue #178 3.3): case setups and oracles.

IV-5, a uniform flow in a channel rotated with respect to the grid. Two parallel immersed walls, each the edge of a
FOSSIL polygon (a `curve` solid) that extends beyond the box, enclose a channel of half-width `W` through the box
centre at the angle `THETA = atan(1/2)` to the x axis; the flow is uniform along the channel (rho 1, c 1, Mach 2). Every
step of the sharp closure is exact on it (the cloud fits reproduce a constant, the wall state from the outgoing
characteristics and m.n = 0 is the free stream, the ILW normal derivative vanishes), so the flow must stay uniform to
round-off: free-stream preservation on walls cut at every fraction, with no alignment to the grid (#64's IV-5; its
error does not converge, it stays at round-off at every resolution). The legacy closure preserves it too, exactly: the
reflection of a flow parallel to the wall is the identity, and a uniform flux has no difference.

IV-7a, the Mach 3 flow past a cylinder of unit radius (the set-up of Lu, Shu, Tan, Zhang 2021, Example 3.11: the box
(-3, 9) x (-6, 6), a uniform start), to a steady bow shock: the run must end with no non-finite value and positive
density and pressure in the fluid, and the shock stand-off on the stagnation line must lie within 1 % of the
inviscid solution of the same flow on a body-fitted grid, STANDOFF_REF = 0.6993 (polar_reference.py, HLL, dr 0.0125,
0.1 % from dr 0.025; issue #178 D12, step 3.7). The ILW papers report contour plots only, and Billig's correlation,
Delta / R = 0.386 exp(4.67 / M^2) = 0.6485, under-predicts the measured stand-off at M 2.7-4 (Akbarzadeh & Borazjani
2025): it is printed for context, never a gate. The shock is where the density on the stagnation line first exceeds
the mean of the free-stream and the post-shock (normal-shock) densities.

Usage:
    slip_cases.py channel-setup <dir> --n N [--closure C]   the input, the two polygons
    slip_cases.py channel-check <work-dir> [...] [--tol T]  the largest relative deviation over the fluid cells
    slip_cases.py cylinder-setup <dir> --h-inv K [--closure C] [--tmax T]   the IV-7a input, h = 1 / K
    slip_cases.py cylinder-check <work-dir> [...] [--tol T]  stand-off against the body-fitted reference, positivity
    slip_cases.py dmr-setup <dir> --h-inv K --kind aligned|wedge|ramp   the IV-7b inputs
    slip_cases.py dmr-check --wedge <dirs> --ramp <dirs> [--aligned <dirs>]   the wedge runs against the reference
"""

from __future__ import annotations

import argparse
import configparser
import itertools
import math
import sys
from pathlib import Path

import h5py
import numpy as np

THETA = math.atan2(1.0, 2.0)  # channel angle to the x axis
W = 0.25  # half-width of the channel
CENTRE = (0.5, 0.5)  # a point of the channel axis
MACH = 2.0  # along the channel; rho 1, p 1/gamma: c 1
GAMMA = 1040.004 / 742.86  # cp / cv of the input

CHANNEL_INI = """; FLUME verification IV-5 (issue #178 3.3): a uniform flow in a channel rotated with respect to the grid, written by
; slip_cases.py. Walls: the edges of two FOSSIL polygons (slab-upper.loop, slab-lower.loop) at +-{w} from the axis through
; ({cx}, {cy}) at atan(1/2) to x; flow along the channel at Mach {mach}. The flow must stay uniform to round-off.
[IO]
output_basename        = channel-n{n:03d}
it_save                = 100000
restart                = .false.
restart_basename       = channel-n{n:03d}-restart
restart_save           = 0
residuals_save         = 1
save_residual_fields   = .false.
save_auxiliary_fields  = .false.

[grid]
ni     = {ni}
nj     = {ni}
nk     = 1
ngc    = 3
emin_x = 0.0
emin_y = 0.0
emin_z = -0.5
emax_x = 1.0
emax_y = 1.0
emax_z = 0.5
null_x = .false.
null_y = .false.
null_z = .true.

[amr]
max_level      = 3
ratio          = 4
iu_ref_levels  = 3
l_prune        = -1
frequency      = 0
iters          = 1
markers_number = 0

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme = weno-u-5

[solids]
number = 2
{closure}
[solid_1]
name       = upper
wall       = slip
definition = curve
file       = slab-upper.loop

[solid_2]
name       = lower
wall       = slip
definition = curve
file       = slab-lower.loop

[slices]
slices_number = 0

[physics]
physical_model = euler
cp             = 1040.004
cv             = 742.86

[numerics]
scheme_space             = weno
reconstruction_variables = characteristic
reflux                   = .true.

[bc_x_min]
type = extrapolation
[bc_x_max]
type = extrapolation
[bc_y_min]
type = extrapolation
[bc_y_max]
type = extrapolation
[bc_z_min]
type = extrapolation
[bc_z_max]
type = extrapolation

[initial_conditions]
type           = uniform
amr_iterations = 0
s              = 0.0

[initial_conditions_region_1]
r = 1.0
u = {u!r}
v = {v!r}
w = 0.0
p = {p!r}

[time]
it_max   = -1
time_max = 0.5
CFL      = 0.5

[diagnostics]
conservation_history_save = 1
"""


CYLINDER_INI = """; FLUME verification IV-7a (issue #178 3.3): Mach 3 flow past the unit cylinder (Lu, Shu, Tan, Zhang 2021, Example
; 3.11), written by slip_cases.py: the box (-3, 9) x (-6, 6), h = 1/{hinv}, a uniform start, t = {tmax}.
[IO]
output_basename        = cylinder-h{hinv:03d}
it_save                = {it_save}
restart                = .false.
restart_basename       = cylinder-h{hinv:03d}-restart
restart_save           = 0
residuals_save         = 10
save_residual_fields   = .false.
save_auxiliary_fields  = .false.

[grid]
ni     = {ni}
nj     = {ni}
nk     = 1
ngc    = 3
emin_x = -3.0
emin_y = -6.0
emin_z = -0.5
emax_x = 9.0
emax_y = 6.0
emax_z = 0.5
null_x = .false.
null_y = .false.
null_z = .true.

[amr]
max_level      = 3
ratio          = 4
iu_ref_levels  = 3
l_prune        = -1
frequency      = 0
iters          = 1
markers_number = 0

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme = weno-u-5

[solids]
number = 1
{closure}
[solid_1]
name            = cylinder
wall            = slip
definition      = analytical_circle
circle_center_x = 0.0
circle_center_y = 0.0
circle_center_z = 0.0
circle_radius   = 1.0
circle_axis     = z

[slices]
slices_number = 0

[physics]
physical_model = euler
cp             = 1040.004
cv             = 742.86

[numerics]
scheme_space             = weno
reconstruction_variables = characteristic
reflux                   = .true.
positivity_limiter       = cell

[bc_x_min]
type = inflow
r    = 1.4
u    = 3.0
v    = 0.0
w    = 0.0
p    = 1.0
[bc_x_max]
type = extrapolation
[bc_y_min]
type = extrapolation
[bc_y_max]
type = extrapolation
[bc_z_min]
type = extrapolation
[bc_z_max]
type = extrapolation

[initial_conditions]
type           = uniform
amr_iterations = 0
s              = 0.0

[initial_conditions_region_1]
r = 1.4
u = 3.0
v = 0.0
w = 0.0
p = 1.0

[time]
it_max   = -1
time_max = {tmax}
CFL      = {cfl}

[diagnostics]
conservation_history_save = 10
"""

BILLIG = (0.386, 4.67)  # cylinder: Delta / R = a exp(b / M^2); context only (low at M 2.7-4), never a gate
STANDOFF_REF = 0.6993  # Delta / R at Mach 3, the body-fitted inviscid reference (polar_reference.py, HLL, dr 0.0125)
# the Mach 3 stream (rho 1.4, p 1, u 3, c 1): its steady-expansion limit sqrt(u^2 + 2 c^2 / (gamma - 1)) = 3.74 bounds
# steady flow only; the impulsive start is unsteady, with near vacuum behind the cylinder, where the 1-D unsteady escape
# speed u + 2 c / (gamma - 1) = 8 bounds an expansion of the stream (#178 3.5, option (a) of the owner: every closure
# exceeds 3.74 in the start, mr-weno 4.02, the legacy 4.07; the `linear` closure reached 8.3 and blew up)
STEADY_EXPANSION_SPEED = math.sqrt(3.0**2 + 2.0 * 1.0 / (GAMMA - 1.0))
UNSTEADY_ESCAPE_SPEED = 3.0 + 2.0 * 1.0 / (GAMMA - 1.0)


def frame() -> tuple[np.ndarray, np.ndarray]:
    """Return the channel's unit tangent and unit normal."""
    t = np.array([math.cos(THETA), math.sin(THETA)])
    return t, np.array([-t[1], t[0]])


def channel_setup(out: Path, n: int, closure: str) -> None:
    """Write the IV-5 input for `n` cells per side and the two polygons into `out`."""
    if n % 8:
        sys.exit("slip_cases: --n must be a multiple of 8 (8 x 8 blocks)")
    out.mkdir(parents=True, exist_ok=True)
    t, nn = frame()
    c = np.array(CENTRE)
    for name, side in (("upper", 1.0), ("lower", -1.0)):
        # a slab from the wall to 2 beyond it, 3 along the channel each way: its corners are outside the box
        corners = [c + side * W * nn - 3 * t, c + side * W * nn + 3 * t, c + side * 2 * nn + 3 * t, c + side * 2 * nn - 3 * t]
        if side < 0:
            corners = corners[::-1]  # counter-clockwise either way
        lines = [f"# slab-{name}: the channel wall is its first edge"]
        lines += [f"{p[0]:.17e} {p[1]:.17e}" for p in corners]
        (out / f"slab-{name}.loop").write_text("\n".join(lines) + "\n")
    p = 1.0 / GAMMA
    text = CHANNEL_INI.format(
        w=W, cx=CENTRE[0], cy=CENTRE[1], mach=MACH, n=n, ni=n // 8,
        closure=f"closure = {closure}\n",
        u=float(MACH * t[0]), v=float(MACH * t[1]), p=p,
    )
    (out / f"channel-n{n:03d}.ini").write_text(text)


def read_ini(path: Path) -> configparser.ConfigParser:
    """Read a FLUME INI file (`;` comments, no interpolation)."""
    ini = configparser.ConfigParser(inline_comment_prefixes=(";",), interpolation=None)
    ini.read(path)
    return ini


def channel_deviation(work: Path) -> tuple[int, float, int]:
    """Return the cells per side, the largest relative deviation from the free stream over the fluid cells (density,
    velocity components, pressure; velocity relative to the speed) and the fluid cells counted."""
    ini = read_ini(next(work.glob("channel-*.ini")))
    ngc = int(ini["grid"]["ngc"])
    region = ini["initial_conditions_region_1"]
    r0, u0, v0, p0 = (float(region[k]) for k in ("r", "u", "v", "p"))
    s0 = math.hypot(u0, v0)
    basename = ini["IO"]["output_basename"]
    files = sorted(work.glob(f"{basename}-*-proc*.h5"))
    if not files:
        sys.exit(f"slip_cases: no {basename}-*-proc*.h5 in {work}")
    last = max(int(f.name.split("-")[-2]) for f in files)
    if last == 0:
        sys.exit(f"slip_cases: only the initial checkpoint in {work}")
    t, nn = frame()
    dev, count, dxyz = 0.0, 0, None
    for path in (f for f in files if int(f.name.split("-")[-2]) == last):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]

                def field(name: str, blk: str = blk, h5: h5py.File = h5) -> np.ndarray:
                    return h5[f"{blk}-{name}"][()].transpose(2, 1, 0)[ngc:-ngc, ngc:-ngc, ngc:-ngc][:, :, 0]

                rho = field("r")
                xc = origin[0] + (np.arange(rho.shape[0]) + ngc + 0.5) * dxyz[0]
                yc = origin[1] + (np.arange(rho.shape[1]) + ngc + 0.5) * dxyz[1]
                xx, yy = np.meshgrid(xc, yc, indexing="ij")
                fluid = np.abs((xx - CENTRE[0]) * nn[0] + (yy - CENTRE[1]) * nn[1]) < W
                if not fluid.any():
                    continue
                u, v = field("ru") / rho, field("rv") / rho
                p = (GAMMA - 1.0) * (field("rE") - 0.5 * rho * (u * u + v * v))
                d = np.maximum.reduce([np.abs(rho / r0 - 1.0), np.abs(u - u0) / s0, np.abs(v - v0) / s0, np.abs(p / p0 - 1.0)])
                dev = max(dev, float(d[fluid].max()))
                count += int(fluid.sum())
    if count == 0 or dxyz is None:
        sys.exit(f"slip_cases: no fluid cell found in {work}")
    return round(1.0 / dxyz[0]), dev, count


def cylinder_setup(out: Path, hinv: int, closure: str, tmax: float, extrapolation: str, cfl: float) -> None:
    """Write the IV-7a input for h = 1 / hinv into `out`."""
    if (12 * hinv) % 8:
        sys.exit("slip_cases: 12 * --h-inv must be a multiple of 8 (8 x 8 blocks)")
    out.mkdir(parents=True, exist_ok=True)
    steps = int(tmax / (cfl / hinv / 4.0))  # about the steps of the run (|u| + c <= 4)
    text = CYLINDER_INI.format(
        hinv=hinv, ni=12 * hinv // 8, tmax=tmax, it_save=max(steps // 4, 1), cfl=cfl,
        closure=f"closure = {closure}\n" if closure == "legacy" else f"closure = {closure}\nsilw_extrapolation = {extrapolation}\n",
    )
    (out / f"cylinder-h{hinv:03d}.ini").write_text(text)


def cylinder_line(work: Path, step: int | None = None) -> tuple[float, int, np.ndarray, np.ndarray, dict[str, float]]:
    """Return the spacing, the step, x and the density along y = 0 upstream of the cylinder (x < -1), and the fluid's
    extrema (min rho, min p, non-finite count) of checkpoint `step` (default the last)."""
    ini = read_ini(next(work.glob("cylinder-*.ini")))
    ngc = int(ini["grid"]["ngc"])
    basename = ini["IO"]["output_basename"]
    files = sorted(work.glob(f"{basename}-*-proc*.h5"))
    if not files:
        sys.exit(f"slip_cases: no {basename}-*-proc*.h5 in {work}")
    steps = sorted({int(f.name.split("-")[-2]) for f in files})
    it = steps[-1] if step is None else step
    xs, rs = [], []
    ext = {"min_rho": math.inf, "min_p": math.inf, "nonfinite": 0}
    h = math.nan
    for path in (f for f in files if int(f.name.split("-")[-2]) == it):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                h = float(dxyz[0])

                def field(name: str, blk: str = blk, h5: h5py.File = h5) -> np.ndarray:
                    return h5[f"{blk}-{name}"][()].transpose(2, 1, 0)[ngc:-ngc, ngc:-ngc, ngc:-ngc][:, :, 0]

                rho = field("r")
                xc = origin[0] + (np.arange(rho.shape[0]) + ngc + 0.5) * dxyz[0]
                yc = origin[1] + (np.arange(rho.shape[1]) + ngc + 0.5) * dxyz[1]
                xx, yy = np.meshgrid(xc, yc, indexing="ij")
                fluid = np.hypot(xx, yy) > 1.0
                mx, my = field("ru"), field("rv")
                p = (GAMMA - 1.0) * (field("rE") - 0.5 * (mx * mx + my * my) / rho)
                ext["nonfinite"] += int((~np.isfinite(rho[fluid])).sum() + (~np.isfinite(p[fluid])).sum())
                ext["min_rho"] = min(ext["min_rho"], float(np.nanmin(rho[fluid])))
                ext["min_p"] = min(ext["min_p"], float(np.nanmin(p[fluid])))
                speed = np.hypot(mx, my) / rho
                ext["max_speed"] = max(ext.get("max_speed", 0.0), float(np.nanmax(np.where(fluid, speed, 0.0))))
                # the stagnation line: the first row of cells above y = 0 (a face of the grid; the flow is symmetric)
                jj = np.where(np.abs(yc - 0.5 * dxyz[1]) < 1e-9)[0]
                if jj.size == 0:
                    continue
                line = rho[:, jj[0]]
                sel = xc < -1.0
                xs.extend(xc[sel].tolist())
                rs.extend(line[sel].tolist())
    order = np.argsort(xs)
    return h, it, np.array(xs)[order], np.array(rs)[order], ext


def standoff(x: np.ndarray, rho: np.ndarray, mach: float = 3.0, rho_inf: float = 1.4) -> float:
    """Return the stand-off distance: from the stagnation point (x = -1) to where the density along the line first
    exceeds the mean of the free-stream and normal-shock densities (linear interpolation between the cells)."""
    rho2 = rho_inf * (GAMMA + 1.0) * mach**2 / ((GAMMA - 1.0) * mach**2 + 2.0)
    level = 0.5 * (rho_inf + rho2)
    above = np.where(rho > level)[0]
    if above.size == 0 or above[0] == 0:
        return math.nan
    k = above[0]
    xs = x[k - 1] + (level - rho[k - 1]) * (x[k] - x[k - 1]) / (rho[k] - rho[k - 1])
    return -1.0 - xs

DMR_MACH, DMR_ANGLE, DMR_X0 = 10.0, 60.0, 1.0 / 6.0  # Woodward & Colella (1984): the shock, its angle, its foot
DMR_TMAX = 0.2
DMR_LAB = (3.2, 2.4, 0.6)  # the lab-frame box (x, y extents) and the wedge corner x_c on its floor
DMR_RAMP_X = -0.2  # the left side of the `ramp` runs' box, the aligned box extended upstream
DMR_CUT = 0.37  # `rampimm`: the immersed floor cuts its cells at this fraction of a cell (#178 3.8)
DMR_FRONT = (3.1, 0.85)  # the extent (x, y maxima) over which the shock front is traced in the wedge frame

DMR_INI = """; FLUME verification IV-7b (issue #178 3.7): the double Mach reflection of a Mach 10 shock on a
; 30-degree wedge, written by slip_cases.py: {what}, h = 1/{hinv}, t = {tmax}.
[IO]
output_basename        = dmr-{kind}-h{hinv:03d}
it_save                = {it_save}
restart                = .false.
restart_basename       = dmr-{kind}-h{hinv:03d}-restart
restart_save           = 0
residuals_save         = 10
save_residual_fields   = .false.
save_auxiliary_fields  = .false.

[grid]
ni     = {ni}
nj     = {nj}
nk     = 1
ngc    = 3
emin_x = {ex0!r}
emin_y = {ey0!r}
emin_z = -0.5
emax_x = {lx!r}
emax_y = {ly!r}
emax_z = 0.5
null_x = .false.
null_y = .false.
null_z = .true.

[amr]
max_level      = 3
ratio          = 4
iu_ref_levels  = 3
l_prune        = -1
frequency      = 0
iters          = 1
markers_number = 0

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme = weno-u-5

[solids]
number = {nsolids}
{solids}
[slices]
slices_number = 0

[physics]
physical_model = euler
cp             = 1040.004
cv             = 742.86

[numerics]
scheme_space             = weno
reconstruction_variables = characteristic
reflux                   = .true.
positivity_limiter       = cell

[bc_x_min]
type = inflow
r    = {r2!r}
u    = {u2!r}
v    = {v2!r}
w    = 0.0
p    = {p2!r}
[bc_x_max]
type = extrapolation
{bc_y}
[bc_z_min]
type = extrapolation
[bc_z_max]
type = extrapolation

{ic}
[time]
it_max   = -1
time_max = {tmax}
CFL      = {cfl}

[diagnostics]
conservation_history_save = 10
"""


def dmr_states() -> tuple[tuple[float, float, float], tuple[float, float]]:
    """Return the post-shock (rho, normal velocity, p) and the pre-shock (rho, p) of the Mach 10 shock into rho 1.4,
    p 1 at rest (rho 8, 8.25, 116.5 for gamma 1.4)."""
    r1, p1, m = 1.4, 1.0, DMR_MACH
    ratio = (GAMMA + 1.0) * m * m / ((GAMMA - 1.0) * m * m + 2.0)
    un = m * math.sqrt(GAMMA * p1 / r1) * (1.0 - 1.0 / ratio)
    return (r1 * ratio, un, p1 * (1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (m * m - 1.0))), (r1, p1)


def dmr_setup(out: Path, hinv: int, kind: str, closure: str, extrapolation: str, cfl: float) -> None:
    """Write the IV-7b input of `kind` for h = 1 / hinv into `out`: `aligned`, the problem of Woodward & Colella in the
    frame of the wedge, (0, 4) x (0, 1), its wall the floor beyond x = 1/6 (the double-mach faces); `wedge`, the same
    flow in the laboratory frame, a vertical Mach 10 shock in a tube of DMR_LAB meeting a 30-degree ramp (a FOSSIL
    polygon, the sharp closure) at its corner at t = 0; `ramp`, the wedge in the frame of the wedge: the aligned problem
    in a box extended upstream to x = DMR_RAMP_X, its ramp the floor (exact), and the wall upstream of the corner, which
    rises at 30 degrees to the left of it, the edge of a FOSSIL polygon (the sharp closure) covering the floor there;
    `rampimm`, the `ramp` problem with its ramp immersed too but grid-aligned: the box extended below the floor by
    (8 - DMR_CUT) h and above by DMR_CUT h, so the wall cuts its cells at DMR_CUT of a cell, the floor face inside the
    solid (#178 3.8: an immersed wall that is not inclined)."""
    (r2, un, p2), (r1, p1) = dmr_states()
    out.mkdir(parents=True, exist_ok=True)
    ex0, ey0 = 0.0, 0.0
    if kind in ("aligned", "ramp", "rampimm"):
        lx, ly = 4.0, 1.0
        beta = math.radians(DMR_ANGLE)
        u2, v2 = un * math.sin(beta), -un * math.cos(beta)
        face = (f"r    = {r1!r}\np    = {p1!r}\nshock_mach  = {DMR_MACH!r}\nshock_angle = {DMR_ANGLE!r}\n"
                f"shock_x     = {DMR_X0!r}")
        if kind in ("ramp", "rampimm"):
            ex0 = DMR_RAMP_X
            lx = 4.0 - ex0
        bc_y = f"[bc_y_min]\ntype = double-mach\n{face}\n[bc_y_max]\ntype = double-mach\n{face}"
        if kind == "rampimm":
            ey0, ly = -(8.0 - DMR_CUT) / hinv, 1.0 + 8.0 / hinv
            bc_y = f"[bc_y_min]\ntype = extrapolation\n[bc_y_max]\ntype = double-mach\n{face}"
        s0 = DMR_X0 * math.sin(beta)  # the shock line, normal (sin beta, -cos beta), through (1/6, 0)
        ic = ("[initial_conditions]\ntype = rotated-riemann\namr_iterations = 0\n"
              f"normal_x = {math.sin(beta)!r}\nnormal_y = {-math.cos(beta)!r}\ninterface_1 = {s0 - 500.0!r}\n"
              f"interface_2 = {s0!r}\ninterface_2_width = 0.0\nperiod = 1000.0\n\n"
              f"[initial_conditions_region_1]\nr = {r1!r}\nu = 0.0\nv = 0.0\nw = 0.0\np = {p1!r}\n\n"
              f"[initial_conditions_region_2]\nr = {r2!r}\nu = {un!r}\nv = 0.0\nw = 0.0\np = {p2!r}\n")
        solids, nsolids, what = "", 0, "the grid-aligned problem (wedge frame)"
        if kind in ("ramp", "rampimm"):
            x_far = DMR_RAMP_X - 1.0
            corners = [(x_far, -1.0), (DMR_X0, -1.0), (DMR_X0, 0.0),
                       (x_far, (DMR_X0 - x_far) * math.tan(math.radians(30.0)))]
            if kind == "rampimm":  # the floor right of the corner immersed too
                corners[1:2] = [(ex0 + lx + 1.0, -1.0), (ex0 + lx + 1.0, 0.0)]
            lines = ["# the 30-degree wedge in its own frame: the upstream wall, rising to the left of the corner (1/6, 0)"]
            lines += [f"{x:.17e} {y:.17e}" for x, y in corners]
            (out / "ramp.loop").write_text("\n".join(lines) + "\n")
            solids = (f"closure = {closure}\n" if closure == "legacy" else f"closure = {closure}\nsilw_extrapolation = {extrapolation}\n") + \
                "\n[solid_1]\nname       = wedge\nwall       = slip\ndefinition = curve\nfile       = ramp.loop\n"
            nsolids, what = 1, f"the 30-degree wedge in its own frame, the upstream wall immersed ({closure})"
            if kind == "rampimm":
                what = f"the 30-degree wedge in its own frame, both walls immersed, the ramp grid-aligned ({closure})"
    else:
        lx, ly, xc = DMR_LAB
        u2, v2 = un, 0.0
        bc_y = "[bc_y_min]\ntype = wall-inviscid\n[bc_y_max]\ntype = wall-inviscid"
        x_far = lx + 1.0
        corners = [(xc, -1.0), (x_far, -1.0), (x_far, (x_far - xc) * math.tan(math.radians(30.0))), (xc, 0.0)]
        lines = ["# the 30-degree wedge: its ramp from the corner (x_c, 0) is the edge from the third to the fourth"]
        lines += [f"{x:.17e} {y:.17e}" for x, y in corners]
        (out / "wedge.loop").write_text("\n".join(lines) + "\n")
        solids = (f"closure = {closure}\n" if closure == "legacy" else f"closure = {closure}\nsilw_extrapolation = {extrapolation}\n") + \
            "\n[solid_1]\nname       = wedge\nwall       = slip\ndefinition = curve\nfile       = wedge.loop\n"
        nsolids, what = 1, f"the 30-degree wedge in the laboratory frame ({closure})"
        ic = ("[initial_conditions]\ntype = riemann-problem\namr_iterations = 0\nregions_number = 2\n\n"
              f"[initial_conditions_region_1]\nemin_x = -1.0\nemax_x = {xc!r}\nemin_y = -1.0\nemax_y = {ly + 1.0!r}\n"
              f"emin_z = -1.0\nemax_z = 1.0\nr = {r2!r}\nu = {un!r}\nv = 0.0\nw = 0.0\np = {p2!r}\n\n"
              f"[initial_conditions_region_2]\nemin_x = {xc!r}\nemax_x = {lx + 1.0!r}\nemin_y = -1.0\n"
              f"emax_y = {ly + 1.0!r}\nemin_z = -1.0\nemax_z = 1.0\nr = {r1!r}\nu = 0.0\nv = 0.0\nw = 0.0\n"
              f"p = {p1!r}\n")
    ni, nj = round(lx * hinv), round(ly * hinv)
    if ni % 8 or nj % 8:
        sys.exit(f"slip_cases: {kind}: {ni} x {nj} cells is not divisible into 8 x 8 blocks (choose --h-inv)")
    text = DMR_INI.format(what=what, kind=kind, hinv=hinv, tmax=DMR_TMAX, it_save=10**6, ni=ni // 8, nj=nj // 8,
                          ex0=ex0, ey0=ey0, lx=ex0 + lx, ly=ey0 + ly, nsolids=nsolids, solids=solids, r2=r2, u2=u2, v2=v2, p2=p2, bc_y=bc_y, ic=ic,
                          cfl=cfl)
    (out / f"dmr-{kind}-h{hinv:03d}.ini").write_text(text)


def dmr_solid(kind: str, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Return where the cell centres (x, y) of an IV-7b run of `kind` lie in the wedge."""
    tan30 = math.tan(math.radians(30.0))
    if kind == "wedge":
        return (x > DMR_LAB[2]) & (y < (x - DMR_LAB[2]) * tan30)
    if kind in ("ramp", "rampimm"):
        upstream = (x < DMR_X0) & (y < (DMR_X0 - x) * tan30)
        return upstream | ((x >= DMR_X0) & (y < 0.0)) if kind == "rampimm" else upstream
    return np.zeros(x.shape, bool)


def dmr_field(work: Path, step: int | None = None
              ) -> tuple[float, list[tuple[np.ndarray, np.ndarray, float, np.ndarray]], dict[str, float]]:
    """Return the spacing, the blocks (x centres, y centres, spacing, density) of the checkpoint `step` of an IV-7b run
    (default its last), and the fluid's extrema (min rho, min p, non-finite count; the wedge's solid cells left out)."""
    ini = read_ini(next(work.glob("dmr-*.ini")))
    ngc = int(ini["grid"]["ngc"])
    basename = ini["IO"]["output_basename"]
    files = sorted(work.glob(f"{basename}-*-proc*.h5"))
    if not files:
        sys.exit(f"slip_cases: no {basename}-*-proc*.h5 in {work}")
    last = max(int(f.name.split("-")[-2]) for f in files) if step is None else step
    kind = basename.split("-")[1]
    blocks, ext, h = [], {"min_rho": math.inf, "min_p": math.inf, "nonfinite": 0}, math.nan
    for path in (f for f in files if int(f.name.split("-")[-2]) == last):
        with h5py.File(path, "r") as h5:
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5 if k.endswith("-origin")}):
                origin, dxyz = h5[f"{blk}-origin"][()][::-1], h5[f"{blk}-dxdydz"][()][::-1]
                h = float(dxyz[0])

                def field(name: str, blk: str = blk, h5: h5py.File = h5) -> np.ndarray:
                    return h5[f"{blk}-{name}"][()].transpose(2, 1, 0)[ngc:-ngc, ngc:-ngc, ngc:-ngc][:, :, 0]

                rho = field("r")
                xc_ = origin[0] + (np.arange(rho.shape[0]) + ngc + 0.5) * dxyz[0]
                yc_ = origin[1] + (np.arange(rho.shape[1]) + ngc + 0.5) * dxyz[1]
                xx, yy = np.meshgrid(xc_, yc_, indexing="ij")
                fluid = ~dmr_solid(kind, xx, yy)
                mx, my = field("ru"), field("rv")
                p = (GAMMA - 1.0) * (field("rE") - 0.5 * (mx * mx + my * my) / rho)
                blocks.append((xc_, yc_, h, np.where(fluid, rho, np.nan)))  # solid cells hold ghost values: out
                if not fluid.any():  # a block inside the wedge
                    continue
                ext["nonfinite"] += int((~np.isfinite(rho[fluid])).sum() + (~np.isfinite(p[fluid])).sum())
                ext["min_rho"] = min(ext["min_rho"], float(np.nanmin(rho[fluid])))
                ext["min_p"] = min(ext["min_p"], float(np.nanmin(p[fluid])))
    return h, blocks, ext


def dmr_sample(blocks: list[tuple[np.ndarray, np.ndarray, float, np.ndarray]], x: np.ndarray,
               y: np.ndarray) -> np.ndarray:
    """Return the density at the points (x, y), bilinear between the cell centres of the block holding each point (the
    nearest cell where a point lies within half a cell of a block's edge), the weights renormalised over the fluid
    cells (a solid cell's density is NaN)."""
    out = np.full(x.shape, np.nan)
    for xc_, yc_, h, rho in blocks:
        x0, x1 = xc_[0] - 0.5 * h, xc_[-1] + 0.5 * h
        y0, y1 = yc_[0] - 0.5 * h, yc_[-1] + 0.5 * h
        inside = (x >= x0) & (x < x1) & (y >= y0) & (y < y1)
        if not inside.any():
            continue
        fx = np.clip((x[inside] - xc_[0]) / h, 0.0, len(xc_) - 1.000001)
        fy = np.clip((y[inside] - yc_[0]) / h, 0.0, len(yc_) - 1.000001)
        i, j = np.floor(fx).astype(int), np.floor(fy).astype(int)
        s, r = fx - i, fy - j
        i1, j1 = np.minimum(i + 1, len(xc_) - 1), np.minimum(j + 1, len(yc_) - 1)
        num, den = np.zeros(i.shape), np.zeros(i.shape)
        for wgt, val in (((1 - s) * (1 - r), rho[i, j]), (s * (1 - r), rho[i1, j]), ((1 - s) * r, rho[i, j1]),
                         (s * r, rho[i1, j1])):
            ok = np.isfinite(val)
            num += np.where(ok, wgt * np.nan_to_num(val), 0.0)
            den += np.where(ok, wgt, 0.0)
        out[inside] = np.where(den > 1e-12, num / np.maximum(den, 1e-300), np.nan)
    return out


def dmr_window(blocks: list, kind: str, h: float, xmax: float = 2.75, ymax: float = 0.9) -> np.ndarray:
    """Return the density of an IV-7b run (`dmr_field`'s blocks; the wedge run rotated into the frame of the wedge) at
    the points (1/6 + (i + 1/2) h, (j + 1/2) h) up to xmax, ymax, NaN in the solid: a common grid in the frame of the
    wedge, on which runs of different spacings or kinds are compared (dmr_compare's window by default)."""
    x, y = np.meshgrid(np.arange(DMR_X0 + 0.5 * h, xmax, h), np.arange(0.5 * h, ymax, h), indexing="ij")
    if kind != "wedge":
        return dmr_sample(blocks, x, y)
    xi = x - DMR_X0
    c, s = math.cos(math.radians(30.0)), math.sin(math.radians(30.0))
    return dmr_sample(blocks, DMR_LAB[2] + xi * c - y * s, xi * s + y * c)


def dmr_front(blocks: list, kind: str, h: float) -> dict[str, float | np.ndarray]:
    """Trace the shock front of an IV-7b run in the frame of the wedge: in each row (j + 1/2) h of the grid of
    `dmr_window` up to DMR_FRONT, the rightmost crossing of the mean of the pre- and post-shock densities, linear between
    the points. Return the rows' y and front x, the Mach stem's foot (the front on the wall row) and the triple point's
    height: where the front, coming up the Mach stem, first lies within 2 h of the exact incident shock (the smeared
    incident shock sits about h ahead of it; the same definition at the same h for every run compared)."""
    (r2, _, _), (r1, _) = dmr_states()
    level = 0.5 * (r1 + r2)
    rho = dmr_window(blocks, kind, h, *DMR_FRONT)
    x = np.arange(DMR_X0 + 0.5 * h, DMR_FRONT[0], h)
    y = np.arange(0.5 * h, DMR_FRONT[1], h)
    front = np.full(y.shape, np.nan)
    for j in range(y.size):
        above = np.where(rho[:, j] > level)[0]
        if above.size and above[-1] + 1 < x.size and np.isfinite(rho[above[-1] + 1, j]):
            i = above[-1]
            front[j] = x[i] + (rho[i, j] - level) / (rho[i, j] - rho[i + 1, j]) * h
    beta = math.radians(DMR_ANGLE)
    lag = (front - (DMR_X0 + y / math.tan(beta) + DMR_MACH * DMR_TMAX / math.sin(beta))) / h  # c = 1 ahead of it
    cross = np.where((lag[:-1] > 2.0) & (lag[1:] <= 2.0))[0]
    triple = math.nan
    if cross.size:
        j = cross[0]
        triple = float(y[j] + (lag[j] - 2.0) / (lag[j] - lag[j + 1]) * h)
    return {"y": y, "front": front, "foot": float(front[0]), "triple": triple}


def dmr_compare(ref: Path, run: Path) -> dict[str, float | dict]:
    """Compare an IV-7b run with a reference run of another kind at the same h, in the frame of the wedge: the relative
    L1 difference of the density over dmr_window's window, the Mach stem's foot and the triple point's height of each,
    the mean distance of their Mach stems (rows y <= 0.3), and the run's fluid extrema."""
    h, rb, _ = dmr_field(ref)
    hr, wb, ext = dmr_field(run)
    if abs(h - hr) > 1e-12:
        sys.exit(f"slip_cases: the two runs have different spacings ({h}, {hr})")
    kr, kw = dmr_kind(ref), dmr_kind(run)
    fr, fw = dmr_front(rb, kr, h), dmr_front(wb, kw, h)
    stem = fr["y"] <= 0.3
    return {"h": h, "l1": relative_l1(dmr_window(wb, kw, h), dmr_window(rb, kr, h)), "ref": fr, "run": fw,
            "stem": float(np.nanmean(np.abs(fw["front"][stem] - fr["front"][stem]))), "ext": ext}


def dmr_kind(work: Path) -> str:
    """Return the kind of an IV-7b run directory (aligned, wedge or ramp) from its input's name."""
    return next(work.glob("dmr-*.ini")).name.split("-")[1]


def dmr_self(coarse: Path, fine: Path) -> float:
    """Return a run's change from h to h/2: the relative L1 difference of the density of two runs of one kind, both
    sampled on the finer run's window grid."""
    hf, fb, _ = dmr_field(fine)
    _, cb, _ = dmr_field(coarse)
    k = dmr_kind(fine)
    return relative_l1(dmr_window(cb, k, hf), dmr_window(fb, k, hf))


def relative_l1(a: np.ndarray, b: np.ndarray) -> float:
    """Return sum |a - b| / sum |b| over the points where both are finite."""
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.abs(a[ok] - b[ok]).sum() / np.abs(b[ok]).sum())


def dmr_check(wedge: list[Path], ramp: list[Path], aligned: list[Path], reference: str, feet: float,
              triple: float) -> int:
    """IV-7b: gate the wedge runs (coarse to fine) against the reference runs at the same h (#178 3.8, the owner's
    option A, 2026-12-18): positivity; the Mach stem foot's lag behind the reference, as a length, shrinking from each h
    to h/2; the wedge's own change from h to h/2 decreasing. The foot and the triple point in cells against the 2-cell
    target (`feet`, `triple`) are printed as context: the immersed inclined wall holds the foot back (risk R-5, open),
    and at h = 1/160 the time step alone moves the foot by 0.7 cells, so one run cannot decide a 2-cell bound. Every
    other pair of kinds and the L1 differences are printed as context. Return the exit status."""
    runs = {"wedge": wedge, "ramp": ramp, "aligned": aligned}
    refs = runs[reference]
    if len(refs) != len(wedge) or any(len(v) not in (0, len(wedge)) for v in runs.values()):
        sys.exit(f"slip_cases: dmr-check needs as many --{reference} (and other kinds) as --wedge directories")
    status = 0
    lags = []
    for n, we in enumerate(wedge):
        c = dmr_compare(refs[n], we)
        h, ext, fr, fw = c["h"], c["ext"], c["ref"], c["run"]
        pos = ext["nonfinite"] == 0 and ext["min_rho"] > 0.0 and ext["min_p"] > 0.0
        lag = fw["foot"] - fr["foot"]
        lags.append(abs(lag))
        d_foot, d_triple = lag / h, (fw["triple"] - fr["triple"]) / h
        print(f"h 1/{round(1 / h)}: wedge against {reference}: Mach stem foot {fw['foot']:.4f} vs {fr['foot']:.4f}, lag "
              f"{lag:+.4f} ({d_foot:+.2f} cells, R-5 target {feet:g} [context]); triple point height "
              f"{fw['triple']:.4f} vs {fr['triple']:.4f}, {d_triple:+.2f} cells (target {triple:g} [context]); "
              f"min rho {ext['min_rho']:.4f}, min p {ext['min_p']:.4f}, non-finite {ext['nonfinite']}: "
              f"{'PASS' if pos else 'FAIL'}")
        status |= 0 if pos else 1
        for k1, k2 in (("aligned", "wedge"), ("aligned", "ramp"), ("ramp", "wedge")):
            if runs[k1] and runs[k2]:
                o = dmr_compare(runs[k1][n], runs[k2][n])
                print(f"    [context] {k2} against {k1}: relative L1(rho) {o['l1']:.4e}; foot "
                      f"{(o['run']['foot'] - o['ref']['foot']) / h:+.2f} cells, triple point "
                      f"{(o['run']['triple'] - o['ref']['triple']) / h:+.2f} cells, Mach stem mean distance "
                      f"{o['stem'] / h:.2f} cells")
    if len(lags) > 1:
        ok = all(b < a for a, b in itertools.pairwise(lags))
        print("wedge: the foot's lag behind the reference, as a length, " + ", ".join(f"{v:.4f}" for v in lags)
              + f" (shrinking with h): {'PASS' if ok else 'FAIL'}")
        status |= 0 if ok else 1
    for kind, dirs in runs.items():
        changes = [dmr_self(c, f) for c, f in itertools.pairwise(dirs)]
        if not changes:
            continue
        ok = all(b < a for a, b in itertools.pairwise(changes))
        text = ", ".join(f"{v:.4e}" for v in changes)
        gate = f": {'PASS' if ok else 'FAIL'}" if kind == "wedge" and len(changes) > 1 else " [context]"
        print(f"{kind}: change from h to h/2 (relative L1(rho)) {text}{gate}")
        if kind == "wedge" and len(changes) > 1:
            status |= 0 if ok else 1
    return status


def main() -> int:
    """Dispatch the subcommand; return the exit status."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("channel-setup", help="write the IV-5 input and polygons")
    s.add_argument("out", type=Path)
    s.add_argument("--n", type=int, required=True, help="cells per side (a multiple of 8)")
    s.add_argument("--closure", default="silw", help="legacy or silw (default)")
    cy = sub.add_parser("cylinder-setup", help="write the IV-7a input")
    cy.add_argument("out", type=Path)
    cy.add_argument("--h-inv", type=int, required=True, help="cells per unit length")
    cy.add_argument("--closure", default="silw", help="legacy or silw (default)")
    cy.add_argument("--tmax", type=float, default=20.0, help="final time (default 20)")
    cy.add_argument("--extrapolation", default="hybrid",
                    help="silw_extrapolation (default hybrid: linear blows up at the bow shock, #178 3.5)")
    cy.add_argument("--cfl", type=float, default=0.3,
                    help="CFL number (default 0.3: at 0.5 the sharp closure goes non-finite in the impulsive start)")
    cs = sub.add_parser("cylinder-speed", help="IV-7a: the largest speed in the fluid at every checkpoint")
    cs.add_argument("work", type=Path)
    cs.add_argument("--max", type=float, default=UNSTEADY_ESCAPE_SPEED,
                    help="bound (default: the unsteady escape speed of the Mach 3 stream, u + 2c/(gamma - 1) = 8)")
    cc = sub.add_parser("cylinder-check", help="IV-7a: positivity and the stand-off against the body-fitted reference")
    cc.add_argument("work", type=Path, nargs="+")
    cc.add_argument("--tol", type=float, default=0.01, help="relative stand-off tolerance (default 0.01)")
    ds = sub.add_parser("dmr-setup", help="write an IV-7b input (aligned: Woodward-Colella; wedge: the IB wedge)")
    ds.add_argument("out", type=Path)
    ds.add_argument("--h-inv", type=int, required=True, help="1 / h (multiple of 8 for the aligned box, of 10 too)")
    ds.add_argument("--kind", choices=("aligned", "wedge", "ramp", "rampimm"), required=True)
    ds.add_argument("--closure", default="silw", help="the wedge's closure (default silw)")
    ds.add_argument("--extrapolation", default="hybrid", help="silw_extrapolation of the immersed walls (default hybrid)")
    ds.add_argument("--cfl", type=float, default=0.3, help="CFL number of both runs (default 0.3)")
    dc = sub.add_parser("dmr-check", help="IV-7b: the wedge runs against a reference run at the same h")
    dc.add_argument("--wedge", type=Path, nargs="+", required=True, help="wedge work directories, coarse to fine")
    dc.add_argument("--ramp", type=Path, nargs="*", default=[], help="ramp work directories, same order")
    dc.add_argument("--aligned", type=Path, nargs="*", default=[], help="aligned work directories, same order")
    dc.add_argument("--reference", choices=("ramp", "aligned"), default="ramp", help="the gate's reference (ramp)")
    dc.add_argument("--feet", type=float, default=2.0, help="the R-5 target of the foot, cells (context; default 2)")
    dc.add_argument("--triple", type=float, default=2.0, help="the triple point's target, cells (context; default 2)")
    c = sub.add_parser("channel-check", help="free-stream preservation of IV-5 runs")
    c.add_argument("work", type=Path, nargs="+")
    c.add_argument("--tol", type=float, default=1e-10, help="largest relative deviation allowed (default 1e-10)")
    c.add_argument("--expect-fail", action="store_true", help="pass when every run deviates by more than --tol")
    a = parser.parse_args()
    if a.cmd == "channel-setup":
        channel_setup(a.out, a.n, a.closure)
        return 0
    if a.cmd == "cylinder-setup":
        cylinder_setup(a.out, a.h_inv, a.closure, a.tmax, a.extrapolation, a.cfl)
        return 0
    if a.cmd == "dmr-setup":
        dmr_setup(a.out, a.h_inv, a.kind, a.closure, a.extrapolation, a.cfl)
        return 0
    if a.cmd == "dmr-check":
        return dmr_check(a.wedge, a.ramp, a.aligned, a.reference, a.feet, a.triple)
    if a.cmd == "cylinder-speed":
        ini = read_ini(next(a.work.glob("cylinder-*.ini")))
        files = sorted(a.work.glob(f"{ini['IO']['output_basename']}-*-proc*.h5"))
        steps = sorted({int(f.name.split("-")[-2]) for f in files})
        worst = 0.0
        for it in steps:
            ext = cylinder_line(a.work, it)[4]
            worst = max(worst, ext["max_speed"])
            print(f"step {it}: largest speed in the fluid {ext['max_speed']:.4f}, min rho {ext['min_rho']:.4f}, "
                  f"min p {ext['min_p']:.4f}, non-finite {ext['nonfinite']}")
        ok = worst <= a.max
        print(f"largest speed over the checkpoints {worst:.4f} (bound {a.max:.4f}): {'PASS' if ok else 'FAIL'} "
              f"[steady-expansion limit {STEADY_EXPANSION_SPEED:.4f}, context]")
        return 0 if ok else 1
    if a.cmd == "cylinder-check":
        billig = BILLIG[0] * math.exp(BILLIG[1] / 9.0)
        status = 0
        for w in a.work:
            h, it, x, rho, ext = cylinder_line(w)
            d = standoff(x, rho)
            # steadiness: the previous checkpoint's stand-off
            ini = read_ini(next(w.glob("cylinder-*.ini")))
            files = sorted(w.glob(f"{ini['IO']['output_basename']}-*-proc*.h5"))
            steps = sorted({int(f.name.split("-")[-2]) for f in files})
            d_prev = standoff(*cylinder_line(w, steps[-2])[2:4]) if len(steps) > 1 else math.nan
            pos = ext["nonfinite"] == 0 and ext["min_rho"] > 0.0 and ext["min_p"] > 0.0
            ok_d = abs(d / STANDOFF_REF - 1.0) <= a.tol
            print(f"h 1/{round(1 / h)}: step {it}: stand-off {d:.4f} (previous checkpoint {d_prev:.4f}), body-fitted "
                  f"reference {STANDOFF_REF:.4f}, relative {d / STANDOFF_REF - 1.0:+.3%} (tol {a.tol:.0%}): "
                  f"{'PASS' if ok_d else 'FAIL'} [Billig {billig:.4f}, {d / billig - 1.0:+.1%}, context]; min rho "
                  f"{ext['min_rho']:.4f}, min p {ext['min_p']:.4f}, non-finite {ext['nonfinite']}: "
                  f"{'PASS' if pos else 'FAIL'}")
            status |= 0 if (ok_d and pos) else 1
        return status
    status = 0
    for n, dev, count in sorted(channel_deviation(w) for w in a.work):
        ok = (dev > a.tol) if a.expect_fail else (dev <= a.tol)
        rel = ">" if a.expect_fail else "<="
        print(f"N {n:4d}: fluid cells {count:7d}  largest relative deviation {dev:.3e} {rel} {a.tol:.1e}: {'PASS' if ok else 'FAIL'}")
        status |= 0 if ok else 1
    return status


if __name__ == "__main__":
    sys.exit(main())
