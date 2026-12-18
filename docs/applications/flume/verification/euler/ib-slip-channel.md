# Sharp slip walls in a rotated channel: free-stream preservation

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| IV-5 | Euler | [#178](https://github.com/szaghi/adam/issues/178) 3.3 | P | CPU | yes | — |

## Case and scope

A uniform flow at Mach 2 runs along a channel inclined at $\arctan(1/2)$ to the grid, between two parallel immersed
walls. Each wall is an edge of a FOSSIL polygon (a `curve` solid) that extends beyond the box, so the walls cut the
cells at every fraction. The walls use the sharp closure (`[solids] closure = silw`,
[numerics](../../numerics#sharp-closure-solids-closure-silw)).

Every step of the closure is exact on a uniform flow parallel to the wall:
- the cloud fits reproduce a constant;
- the wall state built from the outgoing characteristics and $m\cdot n = 0$ is the free stream;
- the normal derivative of the inverse Lax–Wendroff procedure vanishes.

The flow must therefore stay uniform to round-off. A failure points at the machinery: the point sets, the clouds, the
gather across ranks, the rotation into the wall frame. The legacy closure preserves a parallel flow too, so the case
does not tell the closures apart.

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Equations | compressible Euler, ideal gas, $\gamma = 1.4$ | [models](../../models#compressible-euler) |
| Space | WENO5 (`weno-u-5`) flux splitting on characteristic variables | `compute_residuals_weno`, [`adam_flume_cpu_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/cpu/adam_flume_cpu_object.F90) |
| Time | SSP Runge–Kutta, 3 stages (`runge-kutta-ssp-33`) | SELAH |
| Immersed boundary | two FOSSIL polygons, Euler walls (`bc_type = 2`), `closure = silw` with its defaults (`silw_extrapolation = hybrid`, `silw_conservative = .false.`) | [numerics](../../numerics#sharp-closure-solids-closure-silw) |

## Initial and boundary conditions

| Item | Value |
|---|---|
| Domain | $(0, 1)^2$, $N$ = 64 and 128 cells per side, 8 × 8 blocks |
| Channel | axis through (0.5, 0.5) at $\arctan(1/2)$ to $x$, half-width 0.25 |
| Flow | uniform, Mach 2 along the channel axis, everywhere at $t = 0$ |
| Box faces | extrapolation |
| Run | 300 steps |

## Input files

`src/tests/flume/verification/ib-slip/slip_cases.py channel-setup <dir> --n N` writes the input and the two polygons
(`slab-upper.loop`, `slab-lower.loop`); `ib-slip/check.sh --legs iv5` runs both levels and the oracle
(`slip_cases.py channel-check`).

## Results

![Free-stream preservation in the rotated channel](/flume/ib-slip-channel.png)

*Left: the largest relative deviation from the stream per fluid cell at $N$ = 128 after 300 steps (density, velocity
relative to the speed, pressure; log scale). Right: the largest deviation over the fluid at $N$ = 64 and 128, against
the gate.*

| N | Fluid cells | Largest relative deviation | Bound | |
|---|---|---|---|---|
| 64 | 2296 | $7.1\cdot10^{-14}$ | $10^{-10}$ | pass |
| 128 | 9184 | $2.1\cdot10^{-13}$ | $10^{-10}$ | pass |

*Measured: CPU, medooza, 16 ranks, the night-2026-12-17 tree (develop 91d84126 with the switch report), job 1374173.*

## Findings

- The deviation is round-off, growing with the number of cells as accumulated round-off does.
- The two walls run into the box faces, so their staircases are open. The conservative wall fluxes
  (`silw_conservative`) skip such solids, and report it: correcting an open staircase would break this preservation
  ([numerics](../../numerics#sharp-closure-solids-closure-silw)).

## Reproduce

```bash
src/tests/flume/verification/ib-slip/check.sh --legs iv5 --np 16 --keep
python src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --only ib-slip-channel --theme both
```
