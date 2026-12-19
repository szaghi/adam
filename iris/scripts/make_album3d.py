#!/usr/bin/env python3
"""Inputs of the 3-D Album cases on FOSSIL STL bodies (issue #170, steps 5.3 and 5.4).

Two bodies of revolution in supersonic free flight at zero incidence, quarter domain (decision D5: the inviscid walls
y = 0 and z = 0 are the symmetry planes through the axis, the x axis), the calibre D = 1 the length unit, the tip at the
origin:

  fig259  Van Dyke (1982) fig. 259: cone-cylinder, semi-vertex angle 12.5 deg (printed), Mach 1.84 (printed); the
          photograph shows the body to its flat base (a cylinder of about 3 calibres on the wiki's trace), but the
          features the legend lists are on the forebody and the cylinder. A flat base's 90 deg corner gave NaN behind it
          at step 178 of the level-5 run (medooza job 1371854), so the cylinder (8 calibres) runs through the outflow.
  fig261  fig. 261: tangent ogive-cylinder at Mach 1.7 (printed) with a 2 deg conical boattail (printed); the ogive and
          the incidence are missing from the legend: measured on the llm-wiki's trace of the photograph (decision D7,
          iris/figures/fig-261/fig-261.md): a tangent ogive of 2.05 calibres (least-squares fit of the silhouette, rms 0.05 R), an
          overall length of 6.85 calibres, the boattail over the last 0.6 calibre, zero incidence (the axis tilt in the
          frame, 0.64 deg, is within the photograph's alignment). n_eikonal 2 (the library default): with 4 the flat
          base's 90 deg corner gives NaN behind it at t ~ 0.6 at levels 3 and 5 (CFL 0.3 too; medooza 1371855,
          1371863); with 2 it runs at level 3 but NaNs there at level 5 too (t ~ 0.71, job 1371869): the convex 90 deg
          corner of a flat base breaks the immersed boundary on fine grids (open, #170). So the domain ends at the base
          plane (x in [-1.15, 6.85], 32 x 20 x 20 root cells): the forebody, the ogive's bow wave and the boattail
          expansion are in it, the base-edge expansion and the wake are not.
  fig260  fig. 260: a body of revolution with a concave nose at Mach 2.1 (printed), the shock-free forebody; the contour
          is missing from the legend and measured on the llm-wiki's trace (iris/figures/fig-260/fig-260.md): a power-law
          nose r = R (x / 2.81)^1.585 to x = 2.1 (the inflection), a cubic Hermite blend into the cylinder at x = 2.87,
          the flat base at 4.36 calibres (make_bodies.py power-cylinder); the photograph's window x -0.09..7.28, r +4.50
          / -4.22. Always with its base (--base implied: the domain [-1, 8.5] covers the window and 2.9 calibres of
          wake); the bent tip of the photographed round (the weak tip shock) is not modelled.
  fig257  fig. 257: a cone of 22.5 deg semi-vertex angle at Mach 1.96 (both printed) in a wind tunnel: the attached
          conical wave (Taylor-Maccoll: 40.66 deg) runs straight to the expansion at the base. The model is a cone on a
          sting (make_bodies.py cone-sting): the base diameter D = 1, the cone 1.207 long, the annular base stepping
          down to a sting of radius 0.23 (measured on the trace, album3d_geometry.py) through the outflow. Domain
          [-1, 7] x [0, 5]^2 over the window (x -0.13..5.86, r +3.09 / -3.30); always with its base.
  fig258  fig. 258: a cone of 60 deg at Mach 1.96 (printed): beyond the attachment limit (40.10 deg, Taylor-Maccoll),
          so the bow wave stands detached with a subsonic zone reaching the cone's face. The same model shape: the cone
          0.289 long, a sting of radius 0.20 (measured). Domain [-1, 5] x [0, 5]^2 over the window (x -0.45..4.22,
          r +2.54 / -2.34); always with its base. Levels 3 and 4 die in the impulsive start (the step after 8, the
          step after 5: inadmissible first-order updates behind the base, next to the cone's 30 deg rim, where the solid
          is thinner than the WENO stencil and the ghost layers; neither a smaller CFL, 0.3 or 0.2, nor a wider FOSSIL
          band helps: medooza 1372569-1372572); level 5 runs the start-up clean (1372582: 400 steps, t 0.23, no
          limiter action; the base's near-vacuum bottoms at p 0.028).

The bodies are written by src/tests/flume/geometry/make_bodies.py (binary STL, sagitta --sagitta). Free stream rho 1.4,
p 1 (sound speed 1), u = Mach: supersonic inflow at x = -1, extrapolation at x = 9, y = 5, z = 5. One root block of
40 x 20 x 20 cells on [-1, 9] x [0, 5] x [0, 5] (dx 0.25), iu_ref_levels 1, runtime regrids every 10 steps up to --level
(dx = 0.25 / 2^level) on a Loehner density marker and the FOSSIL marker (the wall band, the base edge); reflux on;
n_eikonal 4 (#170 4.1). Impulsive start from the free stream; runs to --tmax (default two flow-throughs of the domain),
--frames outputs.

Usage: make_album3d.py OUTDIR CASE [--level 5] [--sagitta 1e-3] [--tmax T] [--frames 6 | --it-save N] [--loads]
                       [--fossil-device]   (the GPU runs of 5.3/5.4: --it-save 500 --fossil-device)
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BODIES = HERE.parents[1] / "src" / "tests" / "flume" / "geometry" / "make_bodies.py"
CASES = {
    "fig259": dict(mach=1.84, body=["cone-cylinder", "--semi-angle", "12.5", "--radius", "0.5", "--cylinder", "8.0"]),
    "fig261": dict(mach=1.7, body=["ogive-cylinder", "--radius", "0.5", "--nose", "2.05", "--cylinder", "4.2",
                                   "--boattail", "0.6", "--boattail-angle", "2.0"], n_eikonal=2,
                   grid=dict(emin_x=-1.15, emax_x=6.85, ni=32)),
    "fig260": dict(mach=2.1, body=["power-cylinder", "--radius", "0.5", "--power-length", "2.81", "--power-exponent",
                                   "1.585", "--blend-start", "2.1", "--blend-end", "2.87", "--cylinder", "1.49"],
                   base_only=True),
    "fig257": dict(mach=1.96, body=["cone-sting", "--semi-angle", "22.5", "--radius", "0.5", "--sting-radius", "0.23",
                                    "--sting", "6.393"], base_only=True),
    "fig258": dict(mach=1.96, body=["cone-sting", "--semi-angle", "60.0", "--radius", "0.5", "--sting-radius", "0.20",
                                    "--sting", "5.311"], base_only=True),
}
# --base: the bodies with their flat bases, the domains past them to cover the photographs' windows (measured on the
# llm-wiki's traces: fig. 259 x -0.05..5.69, its base at 4.69 calibres = the cone 2.255 + a cylinder of 2.44; fig. 261
# x -0.1..9.0, its base at 6.85) plus an outflow margin
BASE = {
    "fig259": dict(body={"--cylinder": "2.44"}, grid=dict(emin_x=-1.0, emax_x=7.0, ni=32)),
    "fig261": dict(body={}, grid=dict(emin_x=-1.15, emax_x=9.85, ni=44)),
    "fig260": dict(body={}, grid=dict(emin_x=-1.0, emax_x=8.5, ni=38)),
    "fig257": dict(body={}, grid=dict(emin_x=-1.0, emax_x=7.0, ni=32)),
    "fig258": dict(body={}, grid=dict(emin_x=-1.0, emax_x=5.0, ni=24)),
}

INI = """; FLUME, Album {case} on a FOSSIL STL at Mach {mach} (issue #170): written by iris/scripts/make_album3d.py,
; see its docstring for the setup.
[IO]
output_basename        = {case}
it_save                = {it_save}
restart                = .false.
restart_basename       = {case}-restart
restart_save           = {it_save}
residuals_save         = 10
save_residual_fields   = .false.
save_auxiliary_fields  = .false.

[grid]
ni     = {ni}
nj     = 20
nk     = 20
ngc    = 3
emin_x = {emin_x}
emin_y = 0.0
emin_z = 0.0
emax_x = {emax_x}
emax_y = 5.0
emax_z = 5.0
null_x = .false.
null_y = .false.
null_z = .false.

[amr]
max_level           = {level}
ratio               = 8
iu_ref_levels       = 1
frequency           = 10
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
mode          = 1            ; geometric: the FOSSIL body (issue #170, 2.4)
geo_type      = fossil
solid         = 1
band          = {band}
feature_band  = {fband}
feature_angle = 30.0
delta_type    = max
delta_fine    = {dmin}
delta_coarse  = 0.125

[runge_kutta]
scheme = runge-kutta-ssp-33

[weno]
scheme              = weno-u-5

[solids]
number    = 1
closure   = legacy           ; the closure of the published figures (the default is silw since #178 3.4)
{fdev}n_eikonal = {neik}                ; 4 covers the WENO-5 stencil in the solid (#170 4.1); see --n-eikonal

[solid_1]
name       = body
bc_type    = 2               ; Euler wall
definition = stl
file       = body.stl
{loads}
[slices]
{slices}
[physics]
physical_model = euler
cp             = 1040.004
cv             = 742.86

[numerics]
scheme_space             = weno
{limiter}reconstruction_variables = characteristic
reflux                   = .true.

[bc_x_min]
type = inflow
r    = 1.4
u    = {mach}
v    = 0.0
w    = 0.0
p    = 1.0
[bc_x_max]
type = extrapolation
[bc_y_min]
type = wall-inviscid
[bc_y_max]
type = extrapolation
[bc_z_min]
type = wall-inviscid
[bc_z_max]
type = extrapolation

[initial_conditions]
type           = uniform
amr_iterations = {level}
s              = 0.0

[initial_conditions_region_1]
r = 1.4
u = {mach}
v = 0.0
w = 0.0
p = 1.0

[time]
it_max   = {it_max}
time_max = {tmax!r}
CFL      = {cfl}

[diagnostics]
conservation_history_save = 0
"""


def main() -> int:
    """Write the input and the body."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("case", choices=sorted(CASES))
    ap.add_argument("--level", type=int, default=5)
    ap.add_argument("--sagitta", type=float, default=1.0e-3)
    ap.add_argument("--tmax", type=float, default=None, help="default: two flow-throughs of the domain")
    ap.add_argument("--it-max", type=int, default=-1, help="a step limit (timing runs)")
    ap.add_argument("--frames", type=int, default=6)
    ap.add_argument("--cfl", type=float, default=0.5)
    ap.add_argument("--loads", action="store_true", help="the wall loads (#170 4.3) at every output")
    ap.add_argument("--it-save", type=int, default=None, help="output cadence in steps (default: from --frames)")
    ap.add_argument("--slices", type=int, default=0,
                    help="meridian slices (z = dz/2, the finest spacing) for an N-frame animation: about 1.1 N are written "
                         "(the step estimate is low by ~10 %%); the renderer picks the N nearest to equal times")
    ap.add_argument("--limiter", action="store_true",
                    help="[numerics] positivity_limiter = cell (a flat base's corner needs it, #170 part 2)")
    ap.add_argument("--base", action="store_true",
                    help="the body with its flat base, the domain past it over the photograph's window (#170 part 2)")
    ap.add_argument("--fossil-device", action="store_true",
                    help="[solids] fossil_device: compute_phi's distance queries on the GPU (#170 3.2)")
    ap.add_argument("--n-eikonal", type=int, default=None,
                    help="extension sweeps (default 4; fig261 2: with 4 its flat base's 90 deg corner gives NaN)")
    a = ap.parse_args()
    c = CASES[a.case]
    a.base = a.base or c.get("base_only", False)
    neik = a.n_eikonal if a.n_eikonal is not None else c.get("n_eikonal", 4)
    grid = c.get("grid", dict(emin_x=-1.0, emax_x=9.0, ni=40))
    body = list(c["body"])
    if a.base:
        grid = BASE[a.case]["grid"]
        for key, val in BASE[a.case]["body"].items():
            body[body.index(key) + 1] = val
    a.out.mkdir(parents=True, exist_ok=True)
    span = (grid["emax_x"] - grid["emin_x"]) if a.base else 10.0  # the runs without base used 20 / Mach
    tmax = a.tmax if a.tmax is not None else 2.0 * span / c["mach"]  # two flow-throughs
    dmin = 0.25 / 2**a.level
    steps = tmax / (a.cfl * dmin / (c["mach"] + 3.0))  # the 3-D CFL sums (|u| + c) / dx over the three axes
    it_save = a.it_save if a.it_save is not None else max(1, int(steps / a.frames))
    if a.slices > 0:
        n_save = max(1, int(steps / a.slices))
        slices = (f"slices_number = 1\n\n[slice_1]\nitype  = trilinear\nn_save = {n_save}\n"
                  f"ni     = {round((grid['emax_x'] - grid['emin_x']) / dmin)}\nnj     = {round(5.0 / dmin)}\nnk     = 1\n"
                  f"emin_x = {grid['emin_x']}\nemax_x = {grid['emax_x']}\nemin_y = 0.0\nemax_y = 5.0\n"
                  f"emin_z = 0.0\nemax_z = {dmin}\n")
    else:
        slices = "slices_number = 0\n"
    fdev = "fossil_device = .true.   ; compute_phi's distance queries on the device (#170 3.2)\n" if a.fossil_device else ""
    loads = "loads       = .true.\nloads_p_ref = 1.0\n" if a.loads else ""
    (a.out / f"{a.case}.ini").write_text(INI.format(case=a.case, mach=c["mach"], it_save=it_save, level=a.level,
                                                    band=2.0 * dmin, fband=8.0 * dmin, dmin=dmin, loads=loads,
                                                    it_max=a.it_max, tmax=tmax, cfl=a.cfl, neik=neik, fdev=fdev, slices=slices,
                                                    limiter="positivity_limiter       = cell\n" if a.limiter else "",
                                                    **grid))
    subprocess.run([sys.executable, str(BODIES), *body, "--x0", "0.0", "--y0", "0.0", "--z0", "0.0", "--sagitta",
                    str(a.sagitta), "--binary", "--out", str(a.out / "body.stl")], check=True, capture_output=True)
    print(f"{a.case}: Mach {c['mach']}, level {a.level} (dx_min {dmin:.5f}), t_max {tmax:.4f}, ~{steps:.0f} steps, "
          f"it_save {it_save}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
