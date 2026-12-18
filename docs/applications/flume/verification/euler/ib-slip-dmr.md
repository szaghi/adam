# Sharp slip wall: the double Mach reflection on an immersed wedge

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| IV-7b | Euler | [#178](https://github.com/szaghi/adam/issues/178) 3.7 (open: 3.8, R-5) | P | CPU | yes | — |

## Case and scope

A Mach 10 shock in still gas ($\rho$ 1.4, $p$ 1) meets a 30° wedge at $t = 0$, and the reflection runs to $t = 0.2$.
The wedge is an immersed inclined wall: the sharp closure (`[solids] closure = silw`,
[numerics](../../numerics#sharp-closure-solids-closure-silw)) with its defaults must place the Mach stem, the triple
point and the reflected shock where an exact wall does. Three runs at the same spacing h:

- **The immersed wedge (the run under test):** a FOSSIL polygon in the laboratory frame, a $3.2\times2.4$ tube, the
  corner at $x = 0.6$ on its floor.
- **The reference:** the wedge in its own frame, $(-0.2, 4)\times(0, 1)$. The ramp is the floor of the box (an exact
  slip wall beyond $x = 1/6$); the wall upstream of the corner, which rises at 30° to the left of it, is an immersed edge.
  The top follows the exact incident shock (the
  [`double-mach` faces](../../boundary-conditions#double-mach-the-faces-of-the-double-mach-reflection)).
- **The grid-aligned problem** of Woodward and Colella (1984), $(0, 4)\times(0, 1)$, the same faces, for context: ahead
  of the corner it imposes the post-shock state on the floor, where the real wedge has a wall (finding below).

The runs are compared in the frame of the wedge (the laboratory run rotated), with bilinear weights over fluid cells
only. The shock front is traced in each row of the window $1/6 \le x \le 3.1$, $y \le 0.85$, where the density crosses
the mean of the pre- and post-shock densities. Four checks of the immersed wedge against the reference at each h:

- the foot of the Mach stem (the front on the wall row) within 2 cells;
- the triple point's height (where the front, coming up the Mach stem, first lies within 2 h of the exact incident
  shock) within 2 cells;
- the wedge run's own change from h to h/2 (the relative $L_1$ difference of the density on the finer grid) decreasing;
- no non-finite value, and positive density and pressure in the fluid.

No paper reports a quantitative reference for this case (the llm-wiki's *double Mach reflection* page prints no
triple-point positions). The reference solves the real wedge with an exact ramp; its only immersed wall carries the
uniform post-shock stream along itself, and only the reflected shock's foot meets it (#178 D12).

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Equations | compressible Euler, ideal gas, $\gamma = 1.4$ | [models](../../models#compressible-euler) |
| Space | WENO5 (`weno-u-5`) flux splitting on characteristic variables | `compute_residuals_weno`, [`adam_flume_cpu_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/cpu/adam_flume_cpu_object.F90) |
| Time | SSP Runge–Kutta, 3 stages (`runge-kutta-ssp-33`), CFL 0.3 | SELAH |
| Limiter | cell positivity limiter | [numerics](../../numerics) |
| Immersed boundary | FOSSIL polygons, Euler walls (`bc_type = 2`), `closure = silw` with its defaults (`silw_extrapolation = hybrid`, `silw_conservative = .false.`) | [numerics](../../numerics#sharp-closure-solids-closure-silw) |

## Initial and boundary conditions

| Item | Immersed wedge | Reference | Grid-aligned |
|---|---|---|---|
| Domain | $(0, 3.2)\times(0, 2.4)$ | $(-0.2, 4)\times(0, 1)$ | $(0, 4)\times(0, 1)$ |
| Wall | the 30° wedge, an immersed polygon, corner at $(0.6, 0)$ | the floor (exact) beyond the corner $(1/6, 0)$; the upstream wall an immersed polygon | the floor beyond $x = 1/6$ |
| Shock at $t = 0$ | normal to the tube, at the corner | at 60° to the floor, through the corner | the same |
| $x$ faces | post-shock inflow; extrapolation | the same | the same |
| $y$ faces | inviscid walls | `double-mach` | `double-mach` |
| h | 1/80, 1/160, 1/320 | the same | the same |
| Run | to $t = 0.2$, CFL 0.3 | | |

## Input files

`src/tests/flume/verification/ib-slip/slip_cases.py dmr-setup <dir> --h-inv K --kind wedge|ramp|aligned` writes the inputs
and the polygons; `ib-slip/check.sh --legs iv7b` runs the three kinds at each level and the oracle
(`slip_cases.py dmr-check`).

## Results

![The double Mach reflection on the immersed wedge](/flume/ib-slip-dmr.png)

*At h = 1/320, $t = 0.2$, in the frame of the wedge. Top: the reference (white: the solid); middle: the immersed wedge
minus the reference; bottom: the grid-aligned problem minus the reference. Right: the relative $L_1(\rho)$ differences
against the reference, and each run's change from h to h/2.*

| Check | Bound | h = 1/80 | h = 1/160 | h = 1/320 | |
|---|---|---|---|---|---|
| Mach stem foot: immersed wedge against the reference | 2 cells | 2.7543 against 2.7821: −2.22 cells | 2.7617 against 2.7802: −2.95 | 2.7730 against 2.7885: −4.94 | **fail** |
| Triple point height: the same | 2 cells | 0.3848 against 0.4120: −2.17 cells | 0.4161 against 0.4265: −1.66 | 0.4351 against 0.4416: −2.11 | **fail** (1/80, 1/320) |
| The immersed wedge's change from h to h/2 | decreasing | | $1.05\cdot10^{-2}$ | $6.90\cdot10^{-3}$ | pass |
| Immersed wedge: non-finite values; min $\rho$, $p$ in the fluid | none; > 0 | none; 1.384, 0.993 | none; 1.367, 1.000 | none; 1.341, 1.000 | pass |
| Context: relative $L_1(\rho)$, immersed wedge against the reference | | $1.89\cdot10^{-2}$ | $6.46\cdot10^{-3}$ | $4.52\cdot10^{-3}$ | |
| Context: the reference against the grid-aligned problem: $L_1(\rho)$; foot; triple point | | $1.09\cdot10^{-2}$; +0.42; +0.58 cells | $1.86\cdot10^{-3}$; −0.01; 0.00 cells | $2.54\cdot10^{-3}$; +0.27; +0.52 cells | |
| Context: change from h to h/2, the reference; the grid-aligned problem | | | $1.46\cdot10^{-2}$; $8.30\cdot10^{-3}$ | $5.30\cdot10^{-3}$; $4.71\cdot10^{-3}$ | |

*Measured: CPU, medooza, 32 ranks, the sharp closure's defaults (develop c42b620f, the 3.6 tree), CFL 0.3, job 1374160.
The changes from h to h/2 are sampled on the finer run's grid.*

## Findings

- **The immersed ramp holds the Mach stem back (risk R-5, step 3.8 of
  [#178](https://github.com/szaghi/adam/issues/178)).** Against the reference, whose ramp is exact, the foot of the
  immersed wedge's Mach stem lags by 0.028, 0.018 and 0.016 at h = 1/80, 1/160 and 1/320. The lag shrinks with h, but
  more slowly than first order, so in cells it grows: 2.2, 3.0, 4.9. Up the stem it shrinks, and the triple point's
  height differs by 1.7 to 2.2 cells at every h, so the triple point converges with h. The grid-aligned problem, whose
  ramp is exact too, has the reference's foot within 0.42 cells, so the lag belongs to the immersed inclined wall. The
  immersed wedge also converges more slowly than the reference (its change from h to h/2 falls by 1.5, the reference's
  by 2.8), mostly in the wall jet, the Mach stems and the roll-up of the slip line.
- **Woodward and Colella's set-up is not the wedge problem at the reflected shock.** Rotated into the frame of the
  wedge, the wall upstream of the corner rises at 30° to the left of it, parallel to the post-shock stream; the classic
  set-up replaces it by post-shock data on the floor for $x < 1/6$, inside the real wedge. The post-shock stream
  (Mach 1.83) cannot turn through 30° behind an attached shock, so on the real wedge the reflected shock runs up the
  upstream wall; the classic floor holds it at the corner. Where the density first exceeds 11 at h = 1/320, the
  reflected shock is at $x$ = 0.2105 (reference), 0.2088 (immersed wedge), 0.2217 (grid-aligned) at $y$ = 0.1; 0.3397,
  0.3383, 0.3495 at 0.2; 0.5090, 0.5079, 0.5170 at 0.3; 0.7585, 0.7585, 0.7654 at 0.4. The two runs of the real wedge
  agree within 0.002; the classic set-up lies 0.007 to 0.011 downstream. Elsewhere the grid-aligned problem is the
  reference's ($L_1(\rho)$ difference $2.5\cdot10^{-3}$ at h = 1/320, the Mach stem's foot within 0.3 cells), so it
  remains a fair reference for the Mach stem, not for the reflected shock.

## Reproduce

```bash
src/tests/flume/verification/ib-slip/check.sh --legs iv7b --np 32 --keep   # --dmr-levels "80 160 320"
python src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --runs <runs> --only ib-slip-dmr --theme both
```
