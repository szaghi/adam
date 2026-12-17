# The sharp slip wall: channel, cylinder, 3-D

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| IV-5, IV-7a, IV-7b, IV-8 | Euler | [#178](https://github.com/szaghi/adam/issues/178) 3.3, 3.5, 3.7 | P | CPU | yes | — |

## Case and scope

Four checks of the sharp immersed-boundary closure (`[solids] closure = silw`, the new simplified inverse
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
  for inverse Lax–Wendroff walls show contour plots only, and no converged published stand-off exists (the llm-wiki's
  *supersonic cylinder* benchmark: Sinclair & Cui 2017 give a fitted closure, 0.734 at Mach 3). The bow shock is
  measured against the inviscid solution of the same flow on a body-fitted grid, $\Delta/R$ = 0.6993
  (`ib-slip/polar_reference.py`, converged to 0.1 %), within 1 % (#178 D12). The shock is where the density on the
  stagnation line first exceeds the mean of the free-stream and the normal-shock densities. Billig's correlation
  (0.6485) is printed for context: it under-predicts the measured stand-off at $M$ = 2.7 to 4 (finding below).
  The sharp closure runs with its default extrapolation, `silw_extrapolation = hybrid` (#178 3.5). The impulsive start
  is checked on its own, at CFL 0.5 and h = 1/40 to $t = 2$ (`slip_cases.py cylinder-speed`): no non-finite value, and
  the largest speed in the fluid at most the unsteady escape speed of the stream, $u + 2c/(\gamma - 1)$ = 8 (finding
  below).
- **IV-7b, the double Mach reflection on a 30° wedge.** A Mach 10 shock in still gas ($\rho$ 1.4, $p$ 1) meets a
  30° ramp at $t = 0$, and the reflection runs to $t = 0.2$. Three runs at the same spacing h:
  - the wedge as an immersed FOSSIL polygon in the laboratory frame: a $3.2\times2.4$ tube, the corner at
    $x = 0.6$ on its floor, the sharp closure (the run under test);
  - the reference: the wedge in its own frame, $(-0.2, 4)\times(0, 1)$, the ramp the floor of the box (an exact slip
    wall beyond $x = 1/6$) and the wall upstream of the corner, which rises at 30° to the left of it, an immersed edge;
    the top follows the exact incident shock (the
    [`double-mach` faces](../../boundary-conditions#double-mach-the-faces-of-the-double-mach-reflection));
  - the grid-aligned problem of Woodward and Colella (1984), $(0, 4)\times(0, 1)$, the same faces, as context: ahead of
    the corner it imposes the post-shock state on the floor, where the real wedge has a wall (finding below).

  The runs are compared in the frame of the wedge (the laboratory run rotated), with bilinear weights over fluid cells
  only. The shock front is traced in each row of the window $1/6 \le x \le 3.1$, $y \le 0.85$ where the density crosses
  the mean of the pre- and post-shock densities. Four checks against the reference at each h:
  - the foot of the Mach stem (the front on the wall row) must agree within 2 cells;
  - the triple point's height (where the front, coming up the Mach stem, first lies within 2 h of the exact incident
    shock) must agree within 2 cells;
  - the wedge run's own change from h to h/2 (the relative $L_1$ difference of the density on the finer grid) must
    decrease;
  - the wedge run must end with no non-finite value and positive density and pressure.

  No paper reports a quantitative reference for this case (the llm-wiki's *double Mach reflection* page: no triple-point
  positions are printed). The reference solves the real wedge with an exact ramp; its only immersed wall carries the
  uniform post-shock stream along itself, and only the reflected shock's foot meets it. It agrees with the grid-aligned
  problem where the corner does not matter (the Mach stem, within 0.07 cells) and with the immersed wedge where it
  does (the reflected shock, within 0.002) (#178 D12).
- **IV-8, the wall order in 3-D.** The supersonic vortex on a 3-D grid: an octree, 24 cubic cells along $z$, $N$ = 64,
  128, 256 cells per side; the flow does not depend on $z$, but every ghost point, cloud and gather is 3-D. The $L_1$
  order of the density on the finest pair must be at least 3.

## Results

![The sharp slip wall](/flume/ib-slip-walls.png)

*Left: the Mach 3 cylinder's pressure, h = 1/80, at $t = 20$. Middle: the density on the stagnation line at h = 1/40
and 1/80 (and the legacy closure's at h = 1/40) at $t = 20$; Billig's stand-off marked for context. Right: the supersonic vortex
with the sharp closure on the 2-D grid (IV-0) and on the 3-D octree (IV-8).*

| Case | Check | Bound | Measured | |
|---|---|---|---|---|
| IV-5, N = 64 | largest relative deviation from the free stream | $10^{-10}$ | $7.1\cdot10^{-14}$ | pass |
| IV-5, N = 128 | the same | $10^{-10}$ | $2.1\cdot10^{-13}$ | pass |
| IV-8 | $L_1(\rho)$ at N = 64, 128, 256 | | $1.97\cdot10^{-3}$, $2.32\cdot10^{-5}$, $9.45\cdot10^{-7}$ | |
| IV-8 | $L_1$ order, finest pair ($L_\infty$) | $\ge 3$ | 4.62 (3.86) | pass |
| IV-7a, h = 1/40, `hybrid` | run to $t = 20$ without a non-finite value; min $\rho$, $p$ in the fluid | | none; 0.037, 0.011 | pass |
| IV-7a, h = 1/80, `hybrid` | the same | | none; 0.033, 0.014 | pass |
| IV-7a, $t = 20$, `hybrid` | stand-off against the body-fitted inviscid solution (0.6993) | 1 % | 0.7045 (+0.74 %) at h = 1/40, 0.6998 (+0.08 %) at h = 1/80 | pass |
| IV-7a, start, `hybrid` | CFL 0.5, h = 1/40, to $t = 2$: non-finite values; the largest speed in the fluid | none; 8 | none; 5.59 (at $t \approx$ 0.5), 4.40 at $t = 2$ | pass |
| IV-7a, start, `mr-weno` | the same | none; 8 | none; 4.02, 3.66 at $t = 2$ | pass |
| IV-7a, h = 1/40, 1/80, `mr-weno` | run to $t = 20$; min $\rho$, $p$ in the fluid | | none; 0.063, 0.022; 0.040, 0.011 | pass |
| IV-7a, $t = 20$, `mr-weno` | stand-off against 0.6993 | 1 % | 0.6982 (−0.15 %) at h = 1/40, 0.7013 (+0.29 %) at h = 1/80 | pass |
| IV-7a, h = 1/40, `linear` | the start and the run to $t = 20$ | | no non-finite value, but blows up: $u$ = 8.3 at $t$ = 0.6 (CFL 0.5), stopped at $t$ = 2.8 (CFL 0.3) | **fail** |
| IV-7a, legacy, h = 1/40 | the same | 1 % | 0.7152 (+2.3 %) | fail |
| IV-7a, context | Billig's correlation (0.6485) | none | +7.7 %, +8.1 % (sharp), +10.3 % (legacy) | |

*Measured: CPU, medooza, 32 ranks; IV-5 and IV-8 the night-2026-12-15 tree (jobs 1373805, 1373845); IV-7a with
`mr-weno` the night-2026-12-16 tree with the ghost wave-speed bound (jobs 1373914, 1373930), with `hybrid` the
night-2026-12-17 tree (jobs 1374090, 1374091; the start on WSL and medooza alike, the same numbers). IV-8's errors match
the 2-D annulus's ($2.60\cdot10^{-5}$, $9.78\cdot10^{-7}$ at N = 128, 256). The IV-7a runs at CFL 0.3: `mr-weno` 25
limiter reports over the h = 1/80 run, 4 over the h = 1/40 one; `hybrid` 206 and 16, with 838961 and 413829 fallbacks
(`mr-weno`: 102407 at h = 1/40), the nonlinear weights in 27974611 and 5719083 fills. The figure's cylinder is the
`mr-weno` run. The stand-off
rises slowly with both closures and settles by $t \approx 15$: 0.668, 0.690, 0.696, 0.698, 0.698 (sharp, h = 1/40)
and 0.680, 0.704, 0.712, 0.714, 0.715 (legacy) at the checkpoints of steps 5332, 7998, 10664, 13330 and the last
($t \approx$ 6.3 to 20).*

![The double Mach reflection on the immersed wedge](/flume/ib-slip-dmr.png)

*IV-7b at h = 1/320, $t = 0.2$, in the frame of the wedge. Top: the reference (the wedge in its own frame, white: the
solid); middle: the immersed wedge of the laboratory frame minus the reference (the Mach stem and the triple point lag);
bottom: the grid-aligned problem minus the reference (only the reflected shock differs). Right: the relative
$L_1(\rho)$ differences against the reference at the same h, and each run's change from h to h/2.*

| Case | Check | Bound | Measured (h = 1/80, 1/160, 1/320) | |
|---|---|---|---|---|
| IV-7b | the Mach stem's foot, wedge against the reference | 2 cells | 2.7528, 2.7600, 2.7675 against 2.7777, 2.7802, 2.7877: −2.00, −3.22, −6.48 cells | **fail** |
| IV-7b | the triple point's height, wedge against the reference | 2 cells | 0.3808, 0.4150, 0.4342 against 0.4061, 0.4265, 0.4402: −2.03, −1.83, −1.91 cells | **fail** (1/80) |
| IV-7b | the wedge run's change from h to h/2 | decreasing | $9.50\cdot10^{-3}$, $6.34\cdot10^{-3}$ | pass |
| IV-7b | the wedge run: non-finite values; min $\rho$, $p$ in the fluid | none; > 0 | none; 1.3906, 0.9984; 1.3762, 0.9874; 1.3952, 0.9990 | pass |
| IV-7b, context | relative $L_1(\rho)$, wedge against the reference | | $1.17\cdot10^{-2}$, $6.70\cdot10^{-3}$, $5.09\cdot10^{-3}$ | |
| IV-7b, `hybrid` | the Mach stem's foot, wedge against the reference (both `hybrid`) | 2 cells | −1.94, −2.24, −4.52 cells (0.024, 0.014, 0.014) | **fail** |
| IV-7b, `hybrid` | the triple point's height | 2 cells | −1.79, −1.13, −2.01 cells | **fail** (1/320) |
| IV-7b, `hybrid` | the wedge's change from h to h/2; positivity | decreasing; > 0 | $1.06\cdot10^{-2}$, $6.00\cdot10^{-3}$; min $\rho$ 1.37 | pass |
| IV-7b, `hybrid`, context | the reference against the grid-aligned problem: foot; triple point | | +0.24, +0.04, +0.14 cells; +0.36, +0.07, +0.40 cells | |
| IV-7b, context | grid-aligned against the reference: $L_1(\rho)$; foot; triple point | | $1.33\cdot10^{-3}$, $1.81\cdot10^{-3}$, $2.04\cdot10^{-3}$; +0.07, −0.01, +0.02 cells; +0.11, 0.00, +0.06 cells | |
| IV-7b, context | change from h to h/2: reference; grid-aligned | | $8.02\cdot10^{-3}$, $4.99\cdot10^{-3}$; $8.30\cdot10^{-3}$, $4.71\cdot10^{-3}$ | |

*Measured: CPU, medooza, the night-2026-12-16 executable; CFL 0.3, SSP-33, WENO-U5, the positivity limiter,
`silw_extrapolation = mr-weno` (the `hybrid` rows: the night-2026-12-17 tree, job 1374091, 32 ranks; the figure is the
`mr-weno` set). Immersed wedge and grid-aligned runs: 32 ranks (job 1374033; wedge 1516, 3184, 6599
steps, aligned 1332, 2721, 5578); reference: 16 ranks (jobs 1374078, 1374079; 41, 128, 968 s, no fallback of the
sharp closure). The changes from h to h/2 are sampled on the finer run's grid.*

## Findings

- **Positivity at the rear wall (risk R-4 of [#178](https://github.com/szaghi/adam/issues/178)), closed by a bound on
  the ghosts' wave speed.** Without it the runs went non-finite at a fluid cell beside the rear wall: at h = 1/40,
  $t$ = 14.99 (CFL 0.3), 0.71 (CFL 0.5); at h = 1/80, $t$ = 7.12. The positivity limiter's backbone of such a cell is
  the Lax–Friedrichs update with its ghost neighbour, admissible only if $\Delta t \sum_d (a_L + a_R)/(2\Delta x_d)
  \le 1$; a print at the first inadmissible backbone found, in all three failures, a ghost of almost no density at a
  finite pressure ($\rho$ = 2·10⁻⁶ to 2·10⁻⁵, $|u| + c$ = 74 to 95 beside a flow of 2 to 6) and that sum at 1.5 to
  3. The convex blend of the ghost value bounded density and pressure from below but not the wave speed, and the time
  step counts the fluid cells only. The ghost's $|u| + c$ is now at most twice the largest of its cloud
  ([numerics](../../numerics#sharp-closure-solids-closure-silw)): no inadmissible backbone over the h = 1/40 and 1/80
  runs to $t = 20$, also at CFL 0.5 through the start ($h$ = 1/40, $t$ = 2). On smooth flow the bound never acts (the
  supersonic vortex is unchanged to the last digit).
- **`linear` is not stable at the bow shock; `hybrid` is.** With the bound the `linear` runs no longer go non-finite,
  but they blow up: the flow beside the wall reaches $u$ = 8.3 by $t$ = 0.6 at CFL 0.5, and the CFL 0.3 run was stopped
  at $t$ = 2.8. The impulsive start itself is fast. Behind the cylinder the flow nearly empties ($\rho$ down to 0.001)
  and expands around the shoulders, so every closure exceeds the steady-expansion limit $\sqrt{u^2 + 2c^2/(\gamma - 1)}$
  = 3.74 of the Mach 3 stream: `mr-weno` peaks at 4.02, the legacy closure reaches 4.07 by $t = 0.6$. That limit holds
  for steady flow only. An unsteady expansion of the stream is bounded by its escape speed $u + 2c/(\gamma - 1)$ = 8
  (the 1-D Riemann invariant), which `linear` exceeds. `hybrid` takes the MR-WENO weights where the TENO indicator
  flags the samples (the bow shock) and the linear ones elsewhere. It stays finite and bounded: it peaks at 5.59 at
  $t \approx 0.5$, 20 to 45° behind the shoulder at the wall, and settles to 4.40 by $t = 2$. There the steep but smooth
  near-vacuum expansion is not flagged, so it is extrapolated with the linear weights and runs faster than with
  `mr-weno`. The stand-off converges onto the reference, +0.74 % at h = 1/40 and +0.08 % at h = 1/80, while the
  supersonic vortex keeps its fifth order (no switch, [numerics](../../numerics#sharp-closure-solids-closure-silw)).
- **The conservative wall fluxes (E1, opt-in) do not help IV-7a.** With `silw_conservative = .true.` (#178 3.6) the
  stand-off at h = 1/40 is 0.7094 (+1.45 %, outside the 1 % tolerance) and still moving at $t = 20$. Without E1 it is
  0.7045 (+0.74 %), settled. The checkpoint budget's wall source turns from −0.16 % into +0.51 % of the stream through
  2R: the positivity limiter's faces at the rear leak again, and the body-wide spread carries the rear's defect to the
  front ([numerics](../../numerics#sharp-closure-solids-closure-silw)). On the closed annulus, where nothing is
  limited, E1 keeps the mass and energy to $4\cdot10^{-16}$ (medooza job 1374125).
- **The stand-off: Billig against the inviscid solution.** Both closures settle above Billig's correlation (+7.6 % at
  h = 1/40, +8.1 % at h = 1/80 with the sharp closure, +10.3 % with the legacy one), but Billig fits experiments, and the
  closure discretizes the Euler equations. A body-fitted solution of the same flow, with no immersed boundary
  (`ib-slip/polar_reference.py`: finite volumes on a polar grid around the cylinder, HLL, MUSCL), settles at 0.7019
  (dr = 0.05), 0.7001 (dr = 0.025) and 0.6993 (dr = 0.0125, started from the dr = 0.025 solution), 7.8 to 8.2 % above Billig; moving its outer boundary from
  r = 6 to 9 leaves it unchanged (0.7000 at $t$ = 20 with both), doubling its angular cells by 0.0002 (0.6999). The sharp closure at h = 1/40 (0.6982) is within
  0.3 % of that reference at the same spacing; the legacy closure (0.7153) is 2.2 % beyond it. So the gap to Billig is
  the inviscid solution's, not the immersed boundary's. The reference's HLLC run carbuncles on the grid-aligned
  stagnation line (its stand-off oscillates between 0.704 and 0.710), which is why it uses HLL. Chaudhuri, Hadjadj and
  Chinnayya (2011, Table 3) found the same offset with a ghost-point immersed boundary at Mach 3.5: $\Delta/D$ = 0.30,
  +6.2 % above Billig. Akbarzadeh and Borazjani (2025, §3.3.2) found it at Mach 3 itself, $x_b/D \approx$ 0.35
  ($\Delta/R$ = 0.70, our value) with an inviscid slip wall and with a viscous wall-modelled LES alike, against Billig's
  0.324, and note that the formula under-predicts the measured stand-off from $M$ = 2.7 to 4. So the gap is not
  viscous against inviscid either: Billig's fit is low at this Mach number.
- **What was ruled out** (h = 1/40, to $t$ = 40, checkpoints every 400 steps, `ib-slip/cylinder_budget.py`). The stand-off
  rises after the start and settles by $t \approx 17$ (0.6982, then within ±0.0004 to $t$ = 40; legacy 0.7153); the
  y extent does not move it (0.6980 in $(-12, 12)$). In front of the body, which sets the stand-off, the total enthalpy
  stays within 0.1 % of the free stream's along the wall and in the shock layer, and the stagnation-point entropy within
  0.5 % of the normal-shock value, for both closures. The walls are not conservative: the global mass budget gives a
  sink of 1.4 % (sharp) and a source of 1.1 % (legacy) of the stream through $2R$, at the shoulders and the rear where
  the total-enthalpy errors are (up to 20 % in single wall cells at the rear); a sink would draw the shock in, not
  push it out.
- **IV-7b: the immersed ramp holds the Mach stem back.** Against the reference, whose ramp is exact, the foot of the
  immersed wedge's Mach stem lags by 0.025, 0.020, 0.020 at h = 1/80, 1/160, 1/320: a fixed distance, 6.5 cells at the
  finest h, so not a discretization error that refinement removes. Up the stem the lag shrinks (3.0 cells on average
  over $y \le 0.3$ at h = 1/320) and the triple point's height differs by 1.9 cells at every h, so the triple point
  converges with h. The grid-aligned problem, whose ramp is exact too, has the reference's foot to 0.07 cells, so the
  lag belongs to the immersed inclined wall. It is not its mass defect: against the exact inflow through the tube's
  left face, the immersed wedge loses 0.26, 0.125, 0.058 % of the inflowing mass at h = 1/80, 1/160, 1/320 (first
  order, a vanishing sink). The wedge run also converges more slowly than the reference (change from h to h/2 falling
  by 1.5 against 1.6, and 1.8 for the grid-aligned run), mostly in the wall jet, the Mach stems and the roll-up of the
  slip line. With `hybrid` (#178 3.5) the lag is 0.024, 0.014, 0.014: a third smaller, still fixed. Open in
  [#178](https://github.com/szaghi/adam/issues/178) (step 3.8, risk R-5).
- **IV-7b: Woodward and Colella's set-up is not the wedge problem at the reflected shock.** Rotated into the frame of
  the wedge, the floor upstream of the corner rises at 30° to the left of it, parallel to the post-shock stream; the
  classic set-up replaces it by post-shock data on the floor for $x < 1/6$, inside the real wedge. The post-shock stream
  (Mach 1.83) cannot turn through 30° behind an attached shock, so on the real wedge the reflected shock runs up the
  upstream wall, 0.035 from the corner at $t = 0.2$ in both the reference and the immersed wedge; the classic floor holds
  it at the corner. Where the density crosses 11 at h = 1/320, the reflected shock is at $x$ = 0.2088 (reference),
  0.2069 (immersed wedge), 0.2199 (grid-aligned) at $y$ = 0.1; 0.3371, 0.3363, 0.3467 at 0.2; 0.5114, 0.5120, 0.5195 at
  0.3; 0.7531, 0.7543, 0.7600 at 0.4. The two runs of the real wedge agree within 0.002; the classic set-up lies
  0.006 to 0.013 downstream (0.005 to 0.009 against the reference at h = 1/160). Elsewhere the grid-aligned problem is the reference's
  ($L_1(\rho)$ difference $2\cdot10^{-3}$, the Mach stem within 0.07 cells), so it remains a fair reference for the
  Mach stem, not for the reflected shock.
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
src/tests/flume/verification/ib-slip/check.sh --legs iv7b --np 32 --keep   # --dmr-levels "80 160 320"
python src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --only ib-slip-walls ib-slip-dmr --theme both
# the stand-off investigation: a run's checkpoints (it_save 400 in its input) and the body-fitted reference
python src/tests/flume/verification/ib-slip/cylinder_budget.py <work-dir of the iv7a leg>
python src/tests/flume/verification/ib-slip/polar_reference.py --nr 200 --nth 216 --tmax 30 --save q200.npy
python src/tests/flume/verification/ib-slip/polar_reference.py --nr 400 --nth 432 --tmax 8 --init q200.npy
```
