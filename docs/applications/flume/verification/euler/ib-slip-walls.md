# The sharp slip wall: channel, cylinder, 3-D

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| IV-5, IV-7a, IV-7b, IV-8 | Euler | [#178](https://github.com/szaghi/adam/issues/178) 3.3, 3.7 | P | CPU | yes | — |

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
- **IV-7b, the double Mach reflection on a 30° wedge.** A Mach 10 shock in still gas ($\rho$ 1.4, $p$ 1) meets a
  30° ramp at $t = 0$, and the reflection runs to $t = 0.2$. Two runs at the same spacing h:
  - the wedge as an immersed FOSSIL polygon in the laboratory frame: a $3.2\times2.4$ tube, the corner at
    $x = 0.6$ on its floor, the sharp closure;
  - the grid-aligned problem of Woodward and Colella (1984) in the frame of the wedge, $(0, 4)\times(0, 1)$, whose
    floor is a slip wall beyond $x = 1/6$ and whose top follows the exact incident shock (the
    [`double-mach` faces](../../boundary-conditions#double-mach-the-faces-of-the-double-mach-reflection)).

  The wedge run is rotated into the wedge frame and sampled at the aligned run's cell centres over $1/6 \le x \le 2.75$,
  $y \le 0.9$, with bilinear weights over fluid cells only. Three checks:
  - the relative $L_1$ difference of the density must decrease from h = 1/80 to 1/160 to 1/320;
  - the foot of the Mach stem on the wall must agree within 2 cells;
  - the wedge run must end with no non-finite value and positive density and pressure.

  No paper reports a quantitative reference for this case (the llm-wiki's *double Mach reflection* page: no triple-point
  positions are printed). The aligned run is the same scheme with an exact ramp, but it is not quite the same problem:
  ahead of the corner it imposes the post-shock state on the floor instead of the wall upstream of the wedge, which
  holds the reflected shock's foot at the corner (finding below). Each run's own change from h to h/2 on a common grid
  shows how far each is from its converged solution (#178 D12).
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
| IV-7a, h = 1/40 | run to $t = 20$ without a non-finite value; min $\rho$, $p$ in the fluid | | none; 0.063, 0.022 | pass |
| IV-7a, h = 1/80 | the same | | none; 0.040, 0.011 | pass |
| IV-7a, h = 1/40, `linear` | the same | | no non-finite value, but blows up: $u$ = 8.3 at $t$ = 0.6 (CFL 0.5), stopped at $t$ = 2.8 (CFL 0.3) | **fail** |
| IV-7a, $t = 20$ | stand-off against the body-fitted inviscid solution (0.6993) | 1 % | 0.6982 (−0.15 %) at h = 1/40, 0.7013 (+0.29 %) at h = 1/80 | pass |
| IV-7a, legacy, h = 1/40 | the same | 1 % | 0.7152 (+2.3 %) | fail |
| IV-7a, context | Billig's correlation (0.6485) | none | +7.7 %, +8.1 % (sharp), +10.3 % (legacy) | |

*Measured: CPU, medooza, 32 ranks; IV-5 and IV-8 the night-2026-12-15 tree (jobs 1373805, 1373845), IV-7a the
night-2026-12-16 tree with the ghost wave-speed bound (jobs 1373914, 1373930). IV-8's errors match the 2-D annulus's
($2.60\cdot10^{-5}$, $9.78\cdot10^{-7}$ at N = 128, 256). The IV-7a runs at CFL 0.3 with
`silw_extrapolation = mr-weno` (25 limiter reports over the h = 1/80 run, 4 over the h = 1/40 one). The stand-off
rises slowly with both closures and settles by $t \approx 15$: 0.668, 0.690, 0.696, 0.698, 0.698 (sharp, h = 1/40)
and 0.680, 0.704, 0.712, 0.714, 0.715 (legacy) at the checkpoints of steps 5332, 7998, 10664, 13330 and the last
($t \approx$ 6.3 to 20).*

![The double Mach reflection on the immersed wedge](/flume/ib-slip-dmr.png)

*IV-7b at h = 1/320, $t = 0.2$, in the frame of the wedge. Top: the grid-aligned problem; middle: the immersed wedge,
rotated (white: the solid); bottom: their difference. Right: the relative $L_1(\rho)$ difference of the two runs at the
same h, and each run's change from h to h/2 sampled at the finer spacing.*

| Case | Check | Bound | Measured | |
|---|---|---|---|---|
| IV-7b | relative $L_1(\rho)$, wedge against aligned, h = 1/80, 1/160, 1/320 | decreasing | $1.10\cdot10^{-2}$, $7.79\cdot10^{-3}$, $6.47\cdot10^{-3}$ (ratios 1.42, 1.20) | pass |
| IV-7b | the Mach stem's foot on the wall, wedge against aligned | 2 cells | 2.7437, 2.7469, 2.7484 in both: 0 cells | pass |
| IV-7b | the wedge run: non-finite values; min $\rho$, $p$ in the fluid | none; > 0 | none; 1.3906, 0.9984 (1/80), 1.3762, 0.9874 (1/160), 1.3952, 0.9990 (1/320) | pass |
| IV-7b | each run's change from h to h/2 (1/80 to 1/160, 1/160 to 1/320), aligned | | $8.3\cdot10^{-3}$, $4.1\cdot10^{-3}$ | |
| IV-7b | the same, wedge | | $9.5\cdot10^{-3}$, $6.3\cdot10^{-3}$ | |

*Measured: CPU, medooza, 32 ranks, the night-2026-12-16 tree (job 1374033); CFL 0.3, SSP-33, WENO-U5, the positivity
limiter, `silw_extrapolation = mr-weno`; aligned 1332, 2721, 5578 steps, wedge 1516, 3184, 6599. The changes from h to
h/2 are sampled on the h = 1/160 cell centres of the window.*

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
- **`linear` is not stable at the bow shock.** With the bound the `linear` runs no longer go non-finite, but they blow
  up: the flow beside the wall reaches $u$ = 8.3 by $t$ = 0.6, above the steady-expansion limit
  $\sqrt{u^2 + 2c^2/(\gamma - 1)}$ = 3.74 of the Mach 3 stream: the wall injects energy, and a bound relative to the
  cloud lets it compound. At shocks the closure needs the MR-WENO weights (decision D1 of #178).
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
- **IV-7b: the classic set-up is not the wedge problem at the reflected shock.** The two runs agree on the incident
  shock (no trace of it in the difference) and on the Mach stem's foot at every h, but the reflected shock of the wedge
  run lies upstream of the aligned one's (where the density crosses 11, h = 1/320): by 0.0130 at $y$ = 0.1, 0.0104 at
  0.2, 0.0075 at 0.3, 0.0057 at 0.4. Up to $y$ = 0.3 each run's own position moves by at most $5\cdot10^{-4}$ from
  h = 1/160 to 1/320, and the offset by at most $3\cdot10^{-4}$: both runs are converged there, and the problems
  differ. On the floor of the laboratory frame, the
  reflected shock of the wedge run has crossed the corner and runs upstream along the wall ahead of the wedge: 0.035
  ahead of the corner at $t = 0.2$ (0.041, 0.039, 0.035 at h = 1/80, 1/160, 1/320). The post-shock stream (Mach 1.83)
  cannot turn through 30° behind an attached shock, so the reflected shock stands ahead of the corner. Woodward and
  Colella's set-up imposes the post-shock state on the floor for $x < 1/6$, which holds the foot at $x = 1/6$. So the
  wedge-against-aligned difference settles towards a floor set by the reference, not by the immersed wall; the gate's
  checks hold, but the classic set-up is not a converged reference for the reflected shock (left to the owner in
  [#178](https://github.com/szaghi/adam/issues/178)).
- **IV-7b: the immersed ramp converges more slowly than the exact one.** From h = 1/160 to 1/320 the aligned run
  changes by half as much as from 1/80 to 1/160 (ratio 2.0), the wedge run by two thirds (ratio 1.5). The excess lies
  in the wall jet, the Mach stems and the roll-up of the slip line, $x \ge 2$: changes of $1.0\cdot10^{-2}$ (aligned)
  against $1.7\cdot10^{-2}$ (wedge) there, from h = 1/160 to 1/320.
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
