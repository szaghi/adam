#!/usr/bin/env python3
"""Inputs of Album fig. 256, the detached bow wave on a 10 deg wedge-plate at Mach 1.32 (issue #174).

The body (Van Dyke 1982, fig. 256; the fluid-motion-album bundle of the llm-wiki, grade A): a wedge-plate of 10 deg
semi-vertex angle (printed) in a supersonic tunnel at Mach 1.32 (printed); a FOSSIL curve written by
src/tests/flume/geometry/make_bodies.py wedge-plate, the plate's half-thickness h = 1 (the length unit), the apex at the
origin, the axis y = 0 on block faces, the plate closed beyond the outflow (decision D5 A). Euler has no length scale,
so the flow depends on the shape only (the legend's "wedge length" is no gap).

The full plane (D1 A: the mirror symmetry is a check): x in [-10, 20], y in [-18, 18] over the photograph's window
(x -9.0 .. +18.3 h, y +16.5 / -17.0 h, measured on the trace: iris/figures/fig-256/fig-256.md). The free stream rho 1.4,
p 1 (sound speed 1), u = --mach: supersonic inflow at x = -10, extrapolation on the other faces; an impulsive start
from the free stream. One root block of 20 x 24 cells (dx 1.5), iu_ref_levels 2, runtime regrids every 5 steps up to
--level (dx = 1.5 / 2^level) on a Loehner density marker and the FOSSIL marker (its wall band and its apex and shoulder
corners); reflux on; n_eikonal 4; the positivity limiter (the shoulders expand the subsonic stream to supersonic).
Runs to --tmax (default four flow-throughs of the domain, 4 x 30 / M: at two the level-6 standoff still grew by a
finest cell over the last 10 %), --frames checkpoints evenly spaced in steps (an estimate from the finest spacing and
u + c).

--xmax and --half-height move the outflow and side faces (a domain-size test; the root cells stay square, so the
same finest spacing needs one level more when the root doubles).

Usage: make_fig256.py OUTDIR [--mach 1.32] [--level 7] [--frames 240] [--tmax T] [--cfl 0.5] [--xmax X]
                      [--half-height Y]
       (writes OUTDIR/fig256.ini and OUTDIR/wedge-plate.loop)
"""

from __future__ import annotations

import argparse
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BODIES = HERE.parents[1] / "src" / "tests" / "flume" / "geometry" / "make_bodies.py"
RHO, P = 1.4, 1.0
HALF_ANGLE = 10.0
XMIN, XMAX, YMAX = -10.0, 20.0, 18.0
PLATE_END = 25.0

INI = """; FLUME, Album fig. 256 (issue #174): a 10 deg wedge-plate at Mach {mach}, the detached bow wave (written by
; iris/scripts/make_fig256.py; see its docstring for the setup).
[IO]
output_basename        = fig256
it_save                = {it_save}
restart                = .false.
restart_basename       = fig256-restart
restart_save           = {it_save}
residuals_save         = 10
save_residual_fields   = .false.
save_auxiliary_fields  = .false.

[grid]
ni     = 20
nj     = 24
nk     = 1
ngc    = 3
emin_x = {xmin}
emin_y = {ymin}
emin_z = 0.0
emax_x = {xmax}
emax_y = {ymax}
emax_z = 1.0
null_x = .false.
null_y = .false.
null_z = .true.

[amr]
max_level           = {level}
ratio               = 4
iu_ref_levels       = 2
frequency           = 5
regrid_prolongation = conservative
iters               = 2
markers_number      = 2

[amr_marker_1]
mode         = 4             ; Loehner estimator on the density
delta_type   = max
delta_fine   = 0.0
delta_coarse = 0.0
field        = 1
var          = 1
refine_tol   = 0.2
derefine_tol = 0.05
floor        = 0.0
buffer       = 2

[amr_marker_2]
mode          = 1            ; geometric: the FOSSIL wedge-plate (issue #170, 2.4)
geo_type      = fossil
solid         = 1
band          = {band}       ; blocks within two finest cells of the wall
feature_band  = {fband}      ; and within eight of the apex and the shoulders
feature_angle = 30.0
delta_type    = max
delta_fine    = {dmin}
delta_coarse  = {dcoarse}        ; the level-2 spacing away from the body

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme              = weno-u-5

[solids]
number    = 1
closure   = legacy           ; the closure of the published figures (the default is silw since #178 3.4)
n_eikonal = 4                ; the extension covers the WENO-5 stencil in the solid (#170 4.1)

[solid_1]
name       = wedge-plate
bc_type    = 2               ; Euler wall
definition = curve
file       = wedge-plate.loop

[slices]
slices_number = 0

[physics]
physical_model = euler
cp             = 1040.004
cv             = 742.86

[numerics]
scheme_space             = weno
positivity_limiter       = cell
reconstruction_variables = characteristic
reflux                   = .true.

[bc_x_min]
type = inflow
r    = {rho}
u    = {u!r}
v    = 0.0
w    = 0.0
p    = {p}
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
amr_iterations = {level}
s              = 0.0

[initial_conditions_region_1]
r = {rho}
u = {u!r}
v = 0.0
w = 0.0
p = {p}

[time]
it_max   = -1
time_max = {tmax!r}
CFL      = {cfl}

[diagnostics]
conservation_history_save = 0
"""


def main() -> int:
    """Write the input and the body."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--mach", type=float, default=1.32, help="free-stream Mach number (D3's bracket: 1.30, 1.34)")
    ap.add_argument("--level", type=int, default=7, help="finest level (dx = dx0 / 2^level, dx0 = 1.5 by default)")
    ap.add_argument("--xmax", type=float, default=XMAX, help="outflow face (a domain test: 50 with --half-height 36)")
    ap.add_argument("--half-height", type=float, default=YMAX, help="the side faces at +-this (square root cells: "
                    "(xmax + 10) / 20 = 2 half-height / 24)")
    ap.add_argument("--frames", type=int, default=240, help="checkpoints, evenly spaced in steps")
    ap.add_argument("--tmax", type=float, default=None, help="end time (default four flow-throughs, 120 / M)")
    ap.add_argument("--cfl", type=float, default=0.5)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    u = a.mach * math.sqrt(1.4 * P / RHO)
    tmax = a.tmax if a.tmax is not None else 4.0 * (XMAX - XMIN) / u  # fixed by the photograph's domain  # two did not steady the standoff (#174 G1)
    dx0 = (a.xmax - XMIN) / 20.0
    if abs(dx0 - 2.0 * a.half_height / 24.0) > 1e-12:
        ap.error(f"the root cells must be square: (xmax + 10) / 20 = {dx0:g}, 2 half-height / 24 = "
                 f"{2.0 * a.half_height / 24.0:g}")
    dmin = dx0 / 2**a.level
    steps = tmax / (a.cfl * dmin / (u + 1.0))
    it_save = max(1, int(steps / a.frames))
    (a.out / "fig256.ini").write_text(INI.format(mach=a.mach, it_save=it_save, level=a.level, band=2.0 * dmin,
                                                 fband=8.0 * dmin, dmin=dmin, rho=RHO, p=P, u=u, xmin=XMIN, xmax=a.xmax, dcoarse=dx0 / 4.0,
                                                 ymin=-a.half_height, ymax=a.half_height, tmax=tmax, cfl=a.cfl))
    subprocess.run([sys.executable, str(BODIES), "wedge-plate", "--half-angle", str(HALF_ANGLE), "--thickness", "2.0",
                    "--plate-end", str(max(PLATE_END, a.xmax + 5.0)), "--out", str(a.out / "wedge-plate.loop")], check=True,
                   capture_output=True)
    print(f"fig256: Mach {a.mach}, level {a.level} (dx_min {dmin:.5f} = h / {1.0 / dmin:.1f}), t_max {tmax:.4f}, "
          f"~{steps:.0f} steps, it_save {it_save}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
