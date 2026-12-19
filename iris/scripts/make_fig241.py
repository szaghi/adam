#!/usr/bin/env python3
"""Inputs of Album fig. 241, the diffraction of a plane shock by a finite wedge (issue #170, step 5.2).

The wedge (Van Dyke 1982, fig. 241; the fluid-motion-album bundle of the llm-wiki, grade C): isosceles, total angle
54.4 deg measured on the photograph (27.4 / 26.9 deg, taken symmetric: half-angle 27.2 deg), apex towards the shock, flat
base; a FOSSIL curve written by src/tests/flume/geometry/make_bodies.py, chord c = 1 (the length unit), apex at the
origin, the axis y = 0 on block faces. The shock Mach number is missing from the legend: decision D6 runs a sweep
Ms = 1.3, 1.5, 2.0 in air (gamma 1.4), each inside the Mach-reflection regime of the 27.2 deg face (fig241_oracle.py
checks the detachment criterion and the reflection).

Shock tube x in [-1, 3], y in [-1.5, 1.5] (inviscid walls at y = +-1.5, 1.5 c from the axis): quiet gas rho 1.4, p 1
(sound speed 1) ahead of a plane shock at x = -0.3 moving towards +x at Ms; the post-shock state (Rankine-Hugoniot)
behind it and at the inflow x = -1; extrapolation at x = 3. Quadtree of 16 x 12-cell blocks (dx = 0.25 at level 0),
`iu_ref_levels = 2`, runtime regrids every 5 steps up to `--level` (dx = 0.25 / 2^level) on a Loehner density marker and
the FOSSIL marker of the wedge (its wall band and its three corners); reflux on. Runs to the time the shock reaches
x = 2.4 (the base vortices formed behind the base x = 1), `--frames` outputs evenly spaced in steps (an estimate from
the finest spacing and the post-shock speeds).

Usage: make_fig241.py OUTDIR --mach MS [--level 6] [--frames 8] [--cfl 0.5]   (writes OUTDIR/fig241.ini, wedge.loop)
"""

from __future__ import annotations

import argparse
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BODIES = HERE.parents[1] / "src" / "tests" / "flume" / "geometry" / "make_bodies.py"
GAMMA = 1.4
RHO1, P1 = 1.4, 1.0
HALF_ANGLE = 27.2
X_SHOCK0, X_END = -0.3, 2.4


def post_shock(ms: float) -> tuple[float, float, float]:
    """Density, velocity and pressure behind a shock moving at Ms into the gas at rest (rho 1.4, p 1, c 1)."""
    c1 = math.sqrt(GAMMA * P1 / RHO1)
    r2 = RHO1 * (GAMMA + 1.0) * ms**2 / ((GAMMA - 1.0) * ms**2 + 2.0)
    p2 = P1 * (1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (ms**2 - 1.0))
    u2 = ms * c1 * (1.0 - RHO1 / r2)
    return r2, u2, p2


INI = """; FLUME, Album fig. 241 (issue #170, step 5.2): a plane shock at Ms = {ms} diffracted by a finite FOSSIL wedge of
; total angle 54.4 deg (written by iris/scripts/make_fig241.py; see its docstring for the setup).
[IO]
output_basename        = fig241
it_save                = {it_save}
restart                = .false.
restart_basename       = fig241-restart
restart_save           = 0
residuals_save         = 10
save_residual_fields   = .false.
save_auxiliary_fields  = .false.

[grid]
ni     = 16
nj     = 12
nk     = 1
ngc    = 3
emin_x = -1.0
emin_y = -1.5
emin_z = 0.0
emax_x = 3.0
emax_y = 1.5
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
mode          = 1            ; geometric: the FOSSIL wedge (issue #170, 2.4)
geo_type      = fossil
solid         = 1
band          = {band}       ; blocks within two finest cells of the wall
feature_band  = {fband}      ; and within eight of the apex and the base corners
feature_angle = 30.0
delta_type    = max
delta_fine    = {dmin}
delta_coarse  = 0.0625       ; the level-2 spacing away from the wedge

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme              = weno-u-5

[solids]
number    = 1
closure   = legacy           ; the closure of the published figures (the default is silw since #178 3.4)
n_eikonal = 4                ; the extension covers the WENO-5 stencil in the solid (#170 4.1)

[solid_1]
name       = wedge
bc_type    = 2               ; Euler wall
definition = curve
file       = wedge.loop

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
type = inflow
r    = {r2!r}
u    = {u2!r}
v    = 0.0
w    = 0.0
p    = {p2!r}
[bc_x_max]
type = extrapolation
[bc_y_min]
type = wall-inviscid
[bc_y_max]
type = wall-inviscid
[bc_z_min]
type = extrapolation
[bc_z_max]
type = extrapolation

[initial_conditions]
type           = riemann-problem
regions_number = 2
amr_iterations = {level}

[initial_conditions_region_1]
r      = {r2!r}
u      = {u2!r}
v      = 0.0
w      = 0.0
p      = {p2!r}
emin_x = -1.0
emin_y = -1.5
emin_z = 0.0
emax_x = {xs0}
emax_y = 1.5
emax_z = 1.0

[initial_conditions_region_2]
r      = {r1}
u      = 0.0
v      = 0.0
w      = 0.0
p      = {p1}
emin_x = {xs0}
emin_y = -1.5
emin_z = 0.0
emax_x = 3.0
emax_y = 1.5
emax_z = 1.0

[time]
it_max   = -1
time_max = {tmax!r}
CFL      = {cfl}

[diagnostics]
conservation_history_save = 0
"""


def main() -> int:
    """Write the input and the wedge."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--mach", type=float, required=True, help="incident shock Mach number")
    ap.add_argument("--level", type=int, default=6, help="finest level (dx = 0.25 / 2^level)")
    ap.add_argument("--frames", type=int, default=8)
    ap.add_argument("--cfl", type=float, default=0.5)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    r2, u2, p2 = post_shock(a.mach)
    c2 = math.sqrt(GAMMA * p2 / r2)
    tmax = (X_END - X_SHOCK0) / a.mach
    dmin = 0.25 / 2**a.level
    steps = tmax / (a.cfl * dmin / (u2 + c2))
    it_save = max(1, int(steps / a.frames))
    (a.out / "fig241.ini").write_text(INI.format(ms=a.mach, it_save=it_save, level=a.level, band=2.0 * dmin,
                                                 fband=8.0 * dmin, dmin=dmin, r2=r2, u2=u2, p2=p2, r1=RHO1, p1=P1,
                                                 xs0=X_SHOCK0, tmax=tmax, cfl=a.cfl))
    subprocess.run([sys.executable, str(BODIES), "wedge", "--x0", "0.0", "--y0", "0.0", "--half-angle", str(HALF_ANGLE),
                    "--chord", "1.0", "--out", str(a.out / "wedge.loop")], check=True, capture_output=True)
    print(f"Ms {a.mach}: post-shock rho {r2:.6f}, u {u2:.6f}, p {p2:.6f}; t_max {tmax:.5f}, dx_min {dmin:.6f}, "
          f"~{steps:.0f} steps, it_save {it_save}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
