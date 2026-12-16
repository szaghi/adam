# The sharp slip wall: channel, cylinder, 3-D

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| IV-5, IV-7a, IV-8 | Euler | [#178](https://github.com/szaghi/adam/issues/178) 3.3 | P | CPU | yes | — |

## Case and scope

Three checks of the sharp immersed-boundary closure (`[solids] closure = silw`, the new simplified inverse
Lax–Wendroff wall of [numerics](../../numerics#sharp-closure-solids-closure-silw)) beside the
[supersonic vortex](./annulus-vortex), which measures its order in 2-D:

- **IV-5, free-stream preservation.** A uniform flow at Mach 2 along a channel at $\arctan(1/2)$ to the grid, between
  two parallel walls, each the edge of a FOSSIL polygon (a `curve` solid) that extends beyond the box: the walls cut the
  cells at every fraction. Every step of the closure is exact on a uniform flow (the cloud fits reproduce a constant,
  the wall state from the outgoing characteristics and $m\cdot n = 0$ is the free stream, the ILW normal derivative
  vanishes), so the flow must stay uniform to round-off. The legacy closure preserves it too, exactly (the reflection of
  a flow parallel to the wall is the identity): the case guards the machinery, it does not tell the closures apart.
- **IV-7a, the Mach 3 cylinder.** The set-up of Lu, Shu, Tan, Zhang (2021, Example 3.11): the unit cylinder in the box
  $(-3, 9)\times(-6, 6)$, a uniform Mach 3 start ($\rho$ 1.4, $p$ 1, $u$ 3), $t = 20$, the positivity limiter on. The
  run must end with no non-finite value and positive density and pressure in the fluid. The papers that use the case
  for inverse Lax–Wendroff walls show contour plots only (the llm-wiki's *supersonic cylinder* benchmark page: no
  stand-off distance is reported), so the bow shock is measured against Billig's correlation for cylinders,
  $\Delta/R = 0.386\,e^{4.67/M^2}$ = 0.6485 at Mach 3 (Billig 1967; general knowledge, not in the project's sources),
  within 5 %: the shock is where the density on the stagnation line first exceeds the mean of the free-stream and the
  normal-shock densities.
- **IV-8, the wall order in 3-D.** The supersonic vortex on a 3-D grid: an octree, 24 cubic cells along $z$, $N$ = 64,
  128, 256 cells per side; the flow does not depend on $z$, but every ghost point, cloud and gather is 3-D. The $L_1$
  order of the density on the finest pair must be at least 3.

## Results

![The sharp slip wall](/flume/ib-slip-walls.png)

*Left: the Mach 3 cylinder's pressure, h = 1/80, at the last checkpoint before the run went non-finite ($t \approx$
6.25). Middle: the density on the stagnation line at h = 1/40 and 1/80 at the same time, against Billig's stand-off.
Right: the supersonic vortex with the sharp closure on the 2-D grid (IV-0) and on the 3-D octree (IV-8).*

| Case | Check | Bound | Measured | |
|---|---|---|---|---|
| IV-5, N = 64 | largest relative deviation from the free stream | $10^{-10}$ | $7.1\cdot10^{-14}$ | pass |
| IV-5, N = 128 | the same | $10^{-10}$ | $2.1\cdot10^{-13}$ | pass |
| IV-8 | $L_1(\rho)$ at N = 64, 128, 256 | | $1.97\cdot10^{-3}$, $2.32\cdot10^{-5}$, $9.45\cdot10^{-7}$ | |
| IV-8 | $L_1$ order, finest pair ($L_\infty$) | $\ge 3$ | 4.62 (3.86) | pass |
| IV-7a, h = 1/40 | run to $t = 20$ without a non-finite value | | non-finite at $t$ = 14.99 (step 12698) | **fail** |
| IV-7a, h = 1/80 | the same | | non-finite at $t$ = 7.12 (step 12543) | **fail** |
| IV-7a, h = 1/40, `linear` | the same | | non-finite at $t$ = 0.07 (step 72), front shoulder | **fail** |
| IV-7a, $t \approx$ 6.25 | stand-off against Billig (0.6485) | 5 % | 0.6677 (+3.0 %) at h = 1/40, 0.6647 (+2.5 %) at h = 1/80 | |

*Measured: the night-2026-12-15 tree, CPU, medooza gnode21, 32 ranks (jobs 1373805, 1373845). IV-8's errors match the
2-D annulus's ($2.60\cdot10^{-5}$, $9.78\cdot10^{-7}$ at N = 128, 256). The IV-7a runs at CFL 0.3 with
`silw_extrapolation = mr-weno`; every non-finite value starts in a fluid cell next to the cylinder's rear wall (the
`mr-weno` runs) after the limiter found inadmissible backbones. At h = 1/40 the stand-off grows after $t \approx$ 6
(0.690 at $t \approx$ 9.4, 0.696 at 12.5): the flow is not steady when the run fails.*

## Findings

- **Positivity at the rear wall (risk R-4 of [#178](https://github.com/szaghi/adam/issues/178), open).** At CFL 0.5 the
  Mach 3 start drives the cylinder's rear wall towards vacuum and the run goes non-finite: at $t$ = 0.46 with
  `silw_extrapolation = linear`, at $t$ = 0.71 with `mr-weno` ($h$ = 1/40), the first non-finite cell a fluid cell at
  the rear wall, after inadmissible backbones of the limiter. The legacy closure survives the same start with a
  rear-wake pressure ten times higher (its first-order wall is more dissipative). At CFL 0.3 the sharp closure passes
  the start but fails later in the unsteady wake (the table). `linear` fails on the front shoulder as the bow shock
  forms: at shocks the closure needs the MR-WENO weights (decision D1 of #178, open).
- **Isotropic refinement.** The closure's spacings, $h$ (the largest cell spacing: the samples and the clouds) and
  $\delta$ (the cell diagonal: the auxiliary points), shrink only when every axis is refined. A first IV-8 kept 24
  cells of a fixed depth along $z$ while $x$ and $y$ were refined: the error stopped converging at $3\cdot10^{-4}$.
  FLUME's AMR refines isotropically, so the cells keep their aspect ratio; a grid refined along some axes only is
  outside the closure's convergence.

## Reproduce

```bash
src/tests/flume/verification/ib-slip/check.sh --legs iv5 --np 16
src/tests/flume/verification/ib-slip/check.sh --legs iv8 --np 32
src/tests/flume/verification/ib-slip/check.sh --legs iv7a --h-inv 40 --np 32   # --cfl 0.3, --extrapolation mr-weno
python src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --only ib-slip-walls --theme both
```
