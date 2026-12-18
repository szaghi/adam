# Sharp slip wall: the supersonic vortex on a 3-D octree

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| IV-8 | Euler | [#178](https://github.com/szaghi/adam/issues/178) 3.3 | P | CPU | yes | — |

## Case and scope

The [supersonic vortex](./annulus-vortex) (IV-0) on a 3-D grid. The flow does not depend on $z$, but the grid is an
octree with cubic cells, so every ghost point, cloud and gather of the sharp closure (`[solids] closure = silw`,
[numerics](../../numerics#sharp-closure-solids-closure-silw)) is 3-D. The $L_1$ order of the density on the finest pair
must be at least 3, and the errors should match the 2-D annulus's at the same $N$.

## Models and numerics

As the [supersonic vortex](./annulus-vortex#models-and-numerics), with the sharp closure's defaults
(`silw_extrapolation = hybrid`, `silw_conservative = .false.`).

## Initial and boundary conditions

| Item | Value |
|---|---|
| Domain | $(-1.5, 1.5)^2$ in $x$, $y$, as IV-0; 24 cubic cells along $z$ (3 per block, the depth $72/N$), extrapolation at the $z$ faces |
| N | 64, 128, 256 cells per side |
| Flow | the exact supersonic vortex, everywhere at $t = 0$ |
| Walls | the cylinders $r = 1$ and $r = 1.384$, analytical, Euler walls |
| Run | as IV-0 |

## Input files

`src/tests/flume/verification/ib-slip/check.sh --legs iv8` writes the inputs from the annulus's
(`ib-annulus/`), runs the three levels and the oracle (`ib-annulus/annulus_oracle.py`).

## Results

![The supersonic vortex on the 3-D octree](/flume/ib-slip-octree.png)

*The $L_1$ error of the density over the fluid cells against the cells per side, on the 2-D grid (IV-0) and on the 3-D
octree (IV-8).*

| N | Fluid cells | $L_1(\rho)$ | $L_\infty(\rho)$ | $L_1$ order ($L_\infty$) | 2-D annulus, $L_1(\rho)$ | Bound | |
|---|---|---|---|---|---|---|---|
| 64 | 31104 | $1.97\cdot10^{-3}$ | $2.24\cdot10^{-2}$ | | $2.79\cdot10^{-3}$ | | |
| 128 | 125760 | $2.32\cdot10^{-5}$ | $1.88\cdot10^{-4}$ | 6.41 (6.90) | $2.60\cdot10^{-5}$ | | |
| 256 | 502848 | $9.45\cdot10^{-7}$ | $1.29\cdot10^{-5}$ | 4.62 (3.86) | $9.78\cdot10^{-7}$ | $\ge 3$ (finest pair) | pass |

*Measured: CPU, medooza, 32 ranks, the night-2026-12-17 tree (develop 91d84126 with the switch report), the sharp
closure's defaults, job 1374174; the 2-D annulus: job 1374173. The fluid cells count the 24 layers along $z$.*

## Findings

- **The 3-D machinery adds no error.** The octree's errors are the 2-D annulus's within 3 to 30 % at every $N$, and its
  finest-pair order, 4.62, is the annulus's (4.73 at that pair). The ghost points, clouds and gathers of the closure
  behave the same with a third axis.
- **Isotropic refinement.** The closure's spacings, $h$ (the largest cell spacing: the samples and the clouds) and
  $\delta$ (the cell diagonal: the auxiliary points), shrink only when every axis is refined. A first IV-8 kept 24
  cells of a fixed depth along $z$ while $x$ and $y$ were refined: the error stopped converging at $3\cdot10^{-4}$.
  FLUME's AMR refines isotropically, so the cells keep their aspect ratio; a grid refined along some axes only is
  outside the closure's convergence.

## Reproduce

```bash
src/tests/flume/verification/ib-slip/check.sh --legs iv8 --np 32 --keep   # --iv8-levels "64 128 256"
python src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --runs <runs> --only ib-slip-octree --theme both
```
