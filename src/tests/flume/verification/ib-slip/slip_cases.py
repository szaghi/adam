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
density and pressure in the fluid, and the shock stand-off on the stagnation line is measured against Billig's
correlation for cylinders, Delta / R = 0.386 exp(4.67 / M^2) (Billig 1967, J. Spacecraft Rockets 4: general knowledge,
no source in the project's wiki; the ILW papers report contour plots only). The shock is where the density on the
stagnation line first exceeds the mean of the free-stream and the post-shock (normal-shock) densities.

Usage:
    slip_cases.py channel-setup <dir> --n N [--closure C]   the input, the two polygons
    slip_cases.py channel-check <work-dir> [...] [--tol T]  the largest relative deviation over the fluid cells
    slip_cases.py cylinder-setup <dir> --h-inv K [--closure C] [--tmax T]   the IV-7a input, h = 1 / K
    slip_cases.py cylinder-check <work-dir> [...] [--tol T]  stand-off against Billig, positivity
"""

from __future__ import annotations

import argparse
import configparser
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
bc_type    = 2
definition = curve
file       = slab-upper.loop

[solid_2]
name       = lower
bc_type    = 2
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
bc_type         = 2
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

BILLIG = (0.386, 4.67)  # cylinder: Delta / R = a exp(b / M^2)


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
        closure="" if closure == "legacy" else f"closure = {closure}\n",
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
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5}):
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
        closure="" if closure == "legacy" else f"closure = {closure}\nsilw_extrapolation = {extrapolation}\n",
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
            for blk in sorted({k.rsplit("-", 1)[0] for k in h5}):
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
    cy.add_argument("--extrapolation", default="mr-weno",
                    help="silw_extrapolation, mr-weno (default: linear goes non-finite in the impulsive start at h = 1/40)")
    cy.add_argument("--cfl", type=float, default=0.3,
                    help="CFL number (default 0.3: at 0.5 the sharp closure goes non-finite in the impulsive start)")
    cc = sub.add_parser("cylinder-check", help="IV-7a: positivity and the stand-off against Billig")
    cc.add_argument("work", type=Path, nargs="+")
    cc.add_argument("--tol", type=float, default=0.05, help="relative stand-off tolerance (default 0.05)")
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
            ok_d = abs(d / billig - 1.0) <= a.tol
            print(f"h 1/{round(1 / h)}: step {it}: stand-off {d:.4f} (previous checkpoint {d_prev:.4f}), Billig {billig:.4f}, "
                  f"relative {d / billig - 1.0:+.3%} (tol {a.tol:.0%}): {'PASS' if ok_d else 'FAIL'}; min rho {ext['min_rho']:.4f}, "
                  f"min p {ext['min_p']:.4f}, non-finite {ext['nonfinite']}: {'PASS' if pos else 'FAIL'}")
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
