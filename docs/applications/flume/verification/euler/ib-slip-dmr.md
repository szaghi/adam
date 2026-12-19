# Sharp slip wall: the double Mach reflection on an immersed wedge

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| IV-7b | Euler | [#178](https://github.com/szaghi/adam/issues/178) 3.7, 3.8 (R-5 open) | P | CPU | yes | — |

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
the mean of the pre- and post-shock densities. The checks of the immersed wedge against the reference (#178 3.8, the
owner's option A, 2026-12-18):

- no non-finite value, and positive density and pressure in the fluid, at each h;
- the foot of the Mach stem (the front on the wall row) lags the reference's by less, as a length, at each finer h;
- the wedge run's own change from h to h/2 (the relative $L_1$ difference of the density on the finer grid) decreasing.

The foot and the triple point's height (where the front, coming up the Mach stem, first lies within 2 h of the exact
incident shock) are printed against a 2-cell target as context. The plan gated on that target until the investigation
of [the Mach stem's foot](#the-mach-stem-s-foot-r-5) showed it out of reach of the closure's parameters and, at
h = 1/160, out of reach of a single run (the time step alone moves the foot by 0.7 cells): the lag is a documented
limitation of the sharp closure at inclined walls carrying a wall jet (risk R-5, open).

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

`src/tests/flume/verification/ib-slip/slip_cases.py dmr-setup <dir> --h-inv K --kind wedge|ramp|aligned|rampimm` writes the inputs
and the polygons; `ib-slip/check.sh --legs iv7b` runs the three kinds at each level and the oracle
(`slip_cases.py dmr-check`).

## Results

![The double Mach reflection on the immersed wedge](/flume/ib-slip-dmr.png)

*At h = 1/320, $t = 0.2$, in the frame of the wedge. Top: the reference (white: the solid); middle: the immersed wedge
minus the reference; bottom: the grid-aligned problem minus the reference. Right: the relative $L_1(\rho)$ differences
against the reference, and each run's change from h to h/2.*

| Check | Bound | h = 1/80 | h = 1/160 | h = 1/320 | |
|---|---|---|---|---|---|
| Mach stem foot: the immersed wedge's lag behind the reference, as a length | shrinking with h | 0.0278 (2.7543 against 2.7821: −2.22 cells) | 0.0185 (−2.95 cells) | 0.0155 (−4.94 cells) | pass (cells: R-5, context) |
| Context: triple point height, the same | 2 cells (target) | 0.3848 against 0.4120: −2.17 cells | 0.4161 against 0.4265: −1.66 | 0.4351 against 0.4416: −2.11 | |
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
  by 2.8), mostly in the wall jet, the Mach stems and the roll-up of the slip line. What causes it is still open: see
  [the Mach stem's foot](#the-mach-stem-s-foot-r-5) below.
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

## The Mach stem's foot (R-5)

![The Mach stem's front and foot against the reference](/flume/ib-slip-dmr-stem.png)

*Left: the front of the immersed wedge's Mach stem minus the reference's, against the height above the wall, at
$t = 0.2$ (the grid-aligned problem and the ramp immersed but grid-aligned for comparison). Right: the foot's lag against
time at h = 1/160, a checkpoint every 100 steps; squares: the same run at CFL 0.28, 0.29 and 0.31, each against the
reference at its own CFL number.*

The lag is largest at the wall and decays with height over about 0.1 to 0.2, a physical length, not a number of cells:
the extent of the jet that runs along the wall behind the stem. It grows steadily with time, from 0.4 cells at
$t$ = 0.016 to 2.8 at 0.19 (h = 1/160): the foot runs 0.65 % slower along the immersed ramp (12.99 against 13.07), it
is not a delay from the start at the corner.

At h = 1/160 the foot is sensitive to any perturbation: the time step alone (CFL 0.28 to 0.31) moves it by 0.7 cells,
while the reference and the immersed wedge at h = 1/80 do not move (0.00 and 0.05 cells). Every variant below lies in a
band of about 2 cells around the lag of the defaults, so none is a fix:

| Variant (h = 1/160) | Foot, cells | Triple point, cells | |
|---|---|---|---|
| defaults (CFL 0.3); CFL 0.28, 0.29, 0.31 | −2.95; −2.23, −2.80, −2.31 | −1.66; −1.27, −1.72, −1.40 | the measurement's spread |
| `silw_extrapolation = mr-weno` | −3.22 | −1.83 | |
| `silw_extrapolation = linear` | — | — | non-finite at $t$ = 0.158 |
| `positivity_limiter = none` | −2.95 | −1.66 | bitwise the defaults: the limiter never acts here |
| the ghost speed bound off; the steep test off; both | −2.22; −2.67; −2.80 | −1.45; −1.48; −1.55 | |
| `silw_alpha` = 0.95, 2.5, 4.5 (1.25) | −2.97, −1.87, −2.25 | −1.72, −1.38, −1.76 | |
| cloud radius 6, 7, 8 h (5 h) | −1.22, −1.48, −3.17 | −1.15, −1.38, −1.64 | at h = 1/80: −2.28, −2.38, −2.39 (defaults −2.22) |
| cloud fit of degree 3 (4) | −1.04 | −0.72 | pressure undershoot 8 % |
| the wedge mirrored about the floor (a closed body), E1 off; E1 on | −2.30 (h = 1/80: −2.27); — | −1.38; — | E1 empties the pre-shock gas: not applicable here |
| **the ramp immersed but grid-aligned** (cut at 0.37 of a cell) | **+1.52** | **+0.28** | at h = 1/80: −0.56, −0.53 |

What the experiments rule out:

- the positivity limiter, the ghost speed bound of R-4, the steep test and the fallbacks (none on the ramp: the switch
  report over the run shows the nonlinear weights only within 0.05 of the foot, and a handful of ghost points just ahead
  of it blended towards the wall state);
- the nonlinear weights (taking them everywhere makes the lag larger) and the linear ones (unstable);
- the wall's mass defect: the wall is a sink of 0.10 % of the inflow (the fluid mass against the exact supersonic
  inflow of the laboratory frame), but the grid-aligned immersed ramp sinks as much (the faces' mass outflow, averaged
  over 30 reports along the wall) and has no lag; E1 cannot test it (the wedge is cut by the box; mirrored into a closed
  body, E1 destroys the pre-shock state where the incident shock meets the wedge, as at the cylinder's start);
- the cloud fit smearing the stem along the wall: the clouds of the grid-aligned immersed ramp straddle the stem the
  same way.

What remains is what only the inclined wall has: on the grid-aligned ramp the stencils along the jet never read a ghost
point (only the wall-normal ones do); on the 30° ramp both directions read ghost values, up to three cells deep. That
candidate is not isolated. The published runs of the double Mach reflection on the real wedge with this closure (Lu et
al. 2021, Ding, Shu & Zhang 2020) and with cut cells (Berger & Giuliani 2021) compare pictures, not the Mach stem's foot
(llm-wiki: high-order-capturing-schemes, double-mach-reflection, inverse-lax-wendroff).

*Measured: CPU, medooza, develop 9ea715a4 (the variants: builds with one constant changed), jobs 1374262, 1374267,
1374268, 1374276, 1374283, 1374284, 1374294, 1374313, 1374318 (night 2026-12-18).*

## Reproduce

```bash
src/tests/flume/verification/ib-slip/check.sh --legs iv7b --np 32 --keep   # --dmr-levels "80 160 320"
# the stem panel: the `rampimm` kind (the ramp immersed, grid-aligned), the h = 1/160 pair with it_save = 100
# (ib-slip-iv7b-{wedge,ramp}-h160-dense) and at CFL 0.28, 0.29, 0.31 (-h160-cflNNN, --cfl of dmr-setup)
python src/tests/flume/verification/ib-slip/slip_cases.py dmr-setup <dir> --h-inv 160 --kind rampimm
python src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --runs <runs> --only ib-slip-dmr ib-slip-dmr-stem --theme both
```
