# Sharp slip wall: the Mach 3 cylinder

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| IV-7a | Euler | [#178](https://github.com/szaghi/adam/issues/178) 3.3, 3.5, 3.6 | P | CPU | yes | — |

## Case and scope

A Mach 3 stream starts impulsively past the unit cylinder and runs until its bow shock is steady. The set-up is that of
Lu, Shu, Tan and Zhang (2021, Example 3.11). The wall uses the sharp closure (`[solids] closure = silw`,
[numerics](../../numerics#sharp-closure-solids-closure-silw)) with its defaults. The case checks three things:

- **The steady bow shock.** Its stand-off on the stagnation line at $t = 20$ must be within 1 % of the inviscid
  solution of the same flow on a body-fitted grid, $\Delta/R$ = 0.6993. That reference comes from
  `ib-slip/polar_reference.py` (finite volumes on a polar grid, HLL, MUSCL), converged to 0.1 % in the radial and
  angular spacing and in the outer radius (#178 D12). The shock is where the density on the stagnation line first
  exceeds the mean of the free-stream and the normal-shock densities. The run must also keep the density and the
  pressure in the fluid positive and finite.
- **The impulsive start.** At CFL 0.5 and h = 1/40, to $t = 2$, the largest speed in the fluid must stay at most the
  unsteady escape speed of the stream, $u + 2c/(\gamma - 1)$ = 8 (the 1-D Riemann invariant). The steady-expansion
  limit $\sqrt{u^2 + 2c^2/(\gamma - 1)}$ = 3.74 holds for steady flow only, and is shown for context.
- **The wall's mass budget.** It is measured from the checkpoints, with and without the conservative wall fluxes
  (`silw_conservative`, E1, opt-in), as a fraction of the stream through the frontal width $2R$.

The papers that use the case for inverse Lax–Wendroff walls show contour plots only. No converged published stand-off
exists (the llm-wiki's *supersonic cylinder* benchmark; Sinclair & Cui 2017 give a fitted closure, 0.734 at Mach 3).
Billig's correlation (0.6485) is printed for context only (finding below).

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Equations | compressible Euler, ideal gas, $\gamma = 1.4$ | [models](../../models#compressible-euler) |
| Space | WENO5 (`weno-u-5`) flux splitting on characteristic variables, reflux | `compute_residuals_weno`, [`adam_flume_cpu_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/cpu/adam_flume_cpu_object.F90) |
| Time | SSP Runge–Kutta, 3 stages (`runge-kutta-ssp-33`), CFL 0.3 (0.5 for the start) | SELAH |
| Limiter | cell positivity limiter (`positivity_limiter = cell`) | [numerics](../../numerics) |
| Immersed boundary | analytical circle, Euler wall (`bc_type = 2`), `closure = silw` with its defaults: `silw_extrapolation = hybrid`, `silw_conservative = .false.` (E1 runs: `.true.`) | [numerics](../../numerics#sharp-closure-solids-closure-silw) |

## Initial and boundary conditions

| Item | Value |
|---|---|
| Domain | $(-3, 9)\times(-6, 6)$, uniform, 8 × 8 blocks, h = 1/40 and 1/80 |
| Body | the unit cylinder at the origin |
| Flow | uniform at $t = 0$: $\rho$ 1.4, $u$ 3, $p$ 1 (Mach 3) |
| Faces | inflow at $x = -3$ (the stream), extrapolation elsewhere |
| Run | to $t = 20$ (the start: to $t = 2$) |

## Input files

`src/tests/flume/verification/ib-slip/slip_cases.py cylinder-setup <dir> --h-inv K --tmax T --cfl C` writes the input;
`ib-slip/check.sh --legs iv7a` runs it and the oracle (`slip_cases.py cylinder-check`). The start is the same input at
CFL 0.5 to $t = 2$; `slip_cases.py cylinder-speed` measures its largest fluid speed per checkpoint.

## Results

![The Mach 3 cylinder with the sharp closure](/flume/ib-slip-cylinder.png)

*Left: the pressure at h = 1/80, $t = 20$. Right: the density on the stagnation line at h = 1/40 and 1/80, against the
body-fitted reference's stand-off (Billig's for context).*

| h | Stand-off at $t = 20$ | Against 0.6993 | Bound | Min $\rho$, $p$ in the fluid | Fallbacks | Nonlinear fills | |
|---|---|---|---|---|---|---|---|
| 1/40 | 0.7045 | +0.74 % | 1 % | 0.040, 0.011 | 91272 | 6852019 | pass |
| 1/80 | 0.6982 | −0.16 % | 1 % | 0.053, 0.014 | 159676 | 21985185 | pass |

*Measured: CPU, medooza, 32 ranks, CFL 0.3; h = 1/40 the 3.6 tree (develop c42b620f, job 1374125) and the night-2026-12-17
tree (develop 91d84126 with the switch report, job 1374174), the same digits; h = 1/80 the 3.6 tree (job 1374160). Fallbacks: ghost points filled with the wall state over the run; nonlinear fills: ghost-point
fills that took the nonlinear weights.*

### The impulsive start

![The largest fluid speed through the start](/flume/ib-slip-start.png)

*The largest speed in the fluid against time, CFL 0.5, h = 1/40, for the three extrapolations (log scale), with the
escape speed (the gate) and the steady-expansion limit. The `linear` run was stopped by its time limit.*

| Extrapolation | Largest speed (time) | Bound | At $t = 2$ | Fallbacks | |
|---|---|---|---|---|---|
| `hybrid` (default) | 4.41 ($t$ = 0.91) | 8 | 3.60 | 25775 | pass |
| `mr-weno` | 4.02 ($t$ = 0.91) | 8 | 3.66 | 23167 | pass |
| `linear` | above 8 from $t$ = 0.08; 614 at $t$ = 1.14 | 8 | not reached (stopped at $t$ = 1.42) | not counted | **fail** |

*Measured: CPU, medooza, 16 ranks, the night-2026-12-17 tree (develop 91d84126 with the switch report), job 1374173;
a checkpoint every 20 steps.*

![Where the hybrid extrapolation switches](/flume/ib-slip-switches.png)

*The ghost points of the cylinder at h = 1/40, coloured by the extrapolation the hybrid took: linear weights, the
nonlinear (MR-WENO) weights, or the fallback to the wall state. Left and middle: two steps of the start (CFL 0.5);
right: the steady flow near $t = 20$ (CFL 0.3).*

### The wall's mass budget

![Stand-off and wall mass budget, with and without E1](/flume/ib-slip-budget.png)

*Left: the stand-off against time, with the 1 % band around the reference. Right: the mass that has crossed the wall,
over the stream through $2R$ (the fluid mass minus the box's net inflow, integrated from the checkpoints); its slope is
the wall's leak as a fraction of the stream. Solid: E1 off (the default); dashed: E1 on.*

| Run | Stand-off at $t = 20$ | Against 0.6993 | Wall source over $9.9 \le t \le 20$ | |
|---|---|---|---|---|
| h = 1/40, E1 off | 0.7045, settled | +0.74 % | −0.16 % of the stream | pass |
| h = 1/40, E1 on | 0.7094, still moving | +1.45 % | +0.51 % | **fail** |
| h = 1/80, E1 off | 0.6982, settled | −0.16 % | −0.50 % | pass |
| h = 1/80, E1 on | 0.7029, oscillating | +0.51 % | +0.08 % | pass |

*Measured: as the first table (jobs 1374125, 1374160; E1 at h = 1/80, job 1374174). The checkpoint budget is good to
about 0.1 % of the stream.*

## Findings

- **The sharp closure converges onto the inviscid solution.** The stand-off moves from +0.74 % at h = 1/40 to −0.16 % at
  h = 1/80, against the body-fitted solution of the same equations. The legacy closure settles at 0.7152 at
  h = 1/40, +2.3 % (#178 3.3 report).
- **The start needs the switch.** Behind the cylinder the flow nearly empties and expands round the shoulders, so every
  closure exceeds the steady-expansion limit of 3.74; that limit does not bound an unsteady expansion. With the linear
  weights the extrapolation across the bow shock and the near-vacuum expansion feeds itself: the speed passes the
  escape speed by $t$ = 0.08 and reaches 614. The hybrid takes the nonlinear weights where Fu's detector (from SETH) flags
  a ghost point's samples, or where their density or pressure spans a ratio above 4. It peaks at 4.41, against 4.02
  with the nonlinear weights everywhere. On smooth flow it takes the linear weights: the supersonic vortex keeps its
  fifth order ([annulus](./annulus-vortex)).
- **Where it switches.** During the start the nonlinear weights are taken at about a third of the ghost points (246 of
  660 at $t$ = 0.28), in arcs at the front and the rear. At steady state they are
  taken at 94 of 660, all on the rear half, where the flow behind the body nearly empties; none on the front, where
  the bow shock stands off the wall and the flow next to the wall is smooth.
- **E1 does not help this case.** With E1 the stand-off at h = 1/40 is outside the tolerance and still moving at
  $t = 20$. Its wall source turns from a sink of 0.16 % into a source of 0.51 %: the faces the positivity limiter
  changes at the rear leak again, and E1 spreads the rear's defect over the whole body, the front included
  ([numerics](../../numerics#sharp-closure-solids-closure-silw)). At h = 1/80 E1 brings the wall source from −0.50 %
  to +0.08 % and the fallbacks from 159676 to 22797, but the stand-off moves away from the reference (+0.51 %
  against −0.16 % without E1) and oscillates between 0.702 and 0.704 from $t$ = 13 on: it passes the tolerance, and
  the solution without E1 is closer to the inviscid one. On the closed annulus, where nothing is limited, E1
  keeps mass and energy to round-off ([annulus](./annulus-vortex#mass-and-energy-of-the-fluid-cells)). E1 stays opt-in
  (#178 D4).
- **Billig against the inviscid solution.** The sharp closure settles 7.7 to 8.6 % above Billig's correlation, and so
  does the body-fitted reference (0.6993, +7.8 %): the gap is the inviscid solution's, not the immersed boundary's.
  Chaudhuri, Hadjadj and Chinnayya (2011, Table 3) found the same offset with a ghost-point immersed boundary at Mach 3.5
  ($\Delta/D$ = 0.30, +6.2 %). Akbarzadeh and Borazjani (2025, §3.3.2) found $x_b/D \approx$ 0.35 ($\Delta/R$ = 0.70)
  at Mach 3 with an inviscid slip wall and with a viscous wall-modelled LES alike, and note that the correlation
  under-predicts the measured stand-off from $M$ = 2.7 to 4.
- **Positivity at the rear wall.** Without a bound on the ghosts' wave speed the runs went non-finite beside the rear
  wall: the positivity limiter's Lax–Friedrichs backbone met a ghost of almost no density at a finite pressure.
  The ghost's $|u| + c$ is now at most twice the largest of its cloud; on smooth flow the bound never acts. The
  investigation is in the [R-4 report](https://github.com/szaghi/adam/issues/178#issuecomment-7779797441).

## Reproduce

```bash
src/tests/flume/verification/ib-slip/check.sh --legs iv7a --h-inv 40 --np 32 --keep    # --h-inv 80; --cfl 0.5 --tmax 2: the start
# E1: add `silw_conservative = .true.` to [solids] of the input slip_cases.py cylinder-setup writes
python src/tests/flume/verification/ib-slip/cylinder_budget.py <work dir> --series series.txt   # stand-off, speed, budget per checkpoint
ADAM_SILW_SWITCH_STEPS=17000 mpirun -np 32 exe/adam_flume_cpu cylinder-h040.ini                 # the switch report at step 17000
python src/tests/flume/verification/make_doc_figures.py --out docs/public/flume --runs <runs> \
  --only ib-slip-cylinder ib-slip-start ib-slip-switches ib-slip-budget --theme both
python src/tests/flume/verification/ib-slip/polar_reference.py --nr 400 --nth 432 --tmax 8 --init q200.npy  # the reference
```
