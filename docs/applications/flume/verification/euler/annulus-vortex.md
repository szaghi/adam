# Supersonic vortex between immersed walls: the wall order

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| IV-0 | Euler | [#178](https://github.com/szaghi/adam/issues/178) 0.1 | P | CPU, FNL | yes | — |

## Case and scope

The supersonic vortex of Aftosmis, Gaitonde and Tavares (1994) is an exact steady solution of the Euler equations
between two concentric circles: isentropic, irrotational, supersonic everywhere. Both circles are immersed solids: an
inner `analytical_circle` and an outer one with `inside = fluid`, whose solid is the outside of the circle. Every error
of a run therefore comes from the two curved walls and from the interior scheme, and the order observed between
resolutions measures the wall closure: the interior scheme is fifth order on this smooth flow, so a lower order is the
wall's.

This is the first case of the plan that replaces the immersed boundary's wall closure ([#178](https://github.com/szaghi/adam/issues/178),
from [#64](https://github.com/szaghi/adam/issues/64)): it records the order of the current closure, and the new one is
measured against it. No other committed case measures a wall order: [Shock over a cylinder](./shock-cylinder) checks
symmetry and positivity, and is blind to a symmetric wrong wall law.

What the case catches:
- **a wrong wall law**, symmetric or not: the error grows and the order drops (the negative control plants a no-slip
  mirror on the outer wall);
- **a wrong distance function, normal or inversion** of an inverted (`inside = fluid`) solid;
- **a loss of order of the wall closure**, once the closure claims one (`--order-min`).

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Equations | compressible Euler, ideal gas, $\gamma = 1.4$ | [models](../../models#compressible-euler) |
| Space | WENO5 (`weno-u-5`) flux splitting on characteristic variables | `compute_residuals_weno`, [`adam_flume_cpu_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/cpu/adam_flume_cpu_object.F90) |
| Time | SSP Runge–Kutta, 3 stages (`runge-kutta-ssp-33`), CFL 0.5 | [`adam_stepper_object.F90`](https://github.com/szaghi/adam/blob/develop/src/lib/common/adam_stepper_object.F90) (SELAH) |
| Immersed boundary | two analytical circles, Euler walls (`bc_type = 2`), the outer one `inside = fluid`; the sharp closure (the default since [#178](https://github.com/szaghi/adam/issues/178) 3.4, `[solids] closure = silw`) or the legacy one (`closure = legacy`: `n_eikonal` Jacobi extension sweeps, the normal momentum reflected, the cut spacing) | `compute_phi`, `evolve_eikonal`, `invert_eikonal`, [`adam_ib_object.F90`](https://github.com/szaghi/adam/blob/develop/src/lib/common/adam_ib_object.F90); [numerics](../../numerics#immersed-boundary-euler) |
| Initial condition | [`supersonic-vortex`](../../initial-conditions#supersonic-vortex) | `supersonic_vortex`, [`adam_flume_ic_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/common/adam_flume_ic_object.F90) |

## Initial and boundary conditions

| Item | Value |
|---|---|
| Domain | $[-1.5, 1.5]^2$, $z$ null |
| Grid | quadtree, $8 \times 8$ blocks of $N/8$ cells per side, $N$ = 64, 128, 256, 512 (uniform) |
| Walls | inner circle $r_i = 1$, outer circle $r_o = 1.384$, centred at the origin |
| Inner-wall state | $\rho_i = 1$, $p_i = 1/\gamma$ ($c_i = 1$), $M_i = 2.25$ (Mach 1.33 at the outer wall) |
| Boundaries | `extrapolation` on every box face (all box faces lie in the outer solid) |
| Final time | $t = 1$ (a third of a revolution at the inner wall) |
| Error | $|q - q_{exact}|$ at the cell centres over the fluid cells ($r_i < r < r_o$), $L_1$ as the mean over them, and $L_\infty$, for $\rho$, $p$ and the speed |

## Input files

| File | Role |
|---|---|
| `src/tests/flume/verification/ib-annulus/annulus.ini.in` | the case, a template filled per level by `check.sh` |
| `src/tests/flume/verification/ib-annulus/check.sh` | legs `a1` (the ladder; `--order-min P` asserts the finest-pair $L_1(\rho)$ order) and `defect` (the negative control), `--np N`, `--levels`; `FLUME_EXE` selects the backend |
| `src/tests/flume/verification/ib-annulus/annulus_oracle.py` | the exact solution, the errors over the fluid cells, the orders; `--compare` and `--ratio-min` for the control |
| `src/tests/flume/verification/make_doc_figures.py` (`fig_annulus`) | the figure, from the `a1` work directories |

```bash
cd src/tests/flume/verification/ib-annulus && ./check.sh --np 16             # CPU, legs a1, defect, r1 (the default closure)
./check.sh --np 16 --legs a1 --closure legacy                                # the legacy closure
./check.sh --backend fnl --np 4 --legs a1 --closure silw                     # FNL (#178 4.2)
./check.sh --np 16 --leg fractions                                           # the monitors' fractions (#178 5.1)
./check.sh --np 16 --leg budget --budget-order-min 4.5                       # the conservation defect (#178 5.2)
cd .. && python3 make_doc_figures.py --out ../../../../docs/public/flume --only annulus-vortex --theme both
```

## Results

![Supersonic vortex between immersed walls](/flume/annulus-vortex.png)

*Left: the density error over the fluid cells at $t = 1$, 256 cells per side, the default closure (the sharp one since
#178 3.4; $10^{-5}$ at most, along the Mach waves of the supersonic flow). Right: the $L_1$ errors of density, pressure
and speed against the resolution, the legacy closure (`closure = legacy`, solid) and the default (dashed). Drawn from
the G3 runs: the default ladder of job 1374332 and the legacy ladder of job 1374410 (CPU, medooza, 16 ranks).*

The table below is the legacy closure's measurement of #178 0.1 (the default then); the legacy ladder of the G3 runs
(the #178 3.4 tree) gives $L_1(\rho)$ orders 1.06, 0.82, 0.90 ($6.9\cdot10^{-3}$ at $N = 512$).

| $N$ | fluid cells | $L_1(\rho)$ | order | $L_\infty(\rho)$ | $L_1(p)$ | order | $L_1$(speed) | order |
|---|---|---|---|---|---|---|---|---|
| 64 | 1296 | $6.35\cdot10^{-2}$ | | $2.08\cdot10^{-1}$ | $7.44\cdot10^{-2}$ | | $2.49\cdot10^{-2}$ | |
| 128 | 5240 | $2.99\cdot10^{-2}$ | 1.09 | $1.32\cdot10^{-1}$ | $3.70\cdot10^{-2}$ | 1.01 | $1.31\cdot10^{-2}$ | 0.93 |
| 256 | 20952 | $1.76\cdot10^{-2}$ | 0.76 | $6.29\cdot10^{-2}$ | $2.26\cdot10^{-2}$ | 0.71 | $7.76\cdot10^{-3}$ | 0.75 |
| 512 | 83744 | $9.10\cdot10^{-3}$ | 0.95 | $4.01\cdot10^{-2}$ | $1.19\cdot10^{-2}$ | 0.93 | $4.87\cdot10^{-3}$ | 0.67 |

| Negative control (leg `defect`: the outer wall a no-slip mirror) | bound | measured |
|---|---|---|
| $L_1(\rho)$ against `a1`, $N = 256$ | $\ge 10\times$ | $11.4\times$ |
| $L_1(\rho)$ against `a1`, $N = 512$ | $\ge 10\times$ | $18.0\times$ |

*Measured: ADAM `c9453e51` + the night-2026-12-15 tree (#178 0.1), CPU gfortran 16.2.0 + Open MPI 5.0.11
(`iac_gnu`) on medooza (gnode02), 16 ranks, 2026-12-15 (`ib-annulus/check.sh --np 16`, job 1373734).*

### The sharp closure

`./check.sh --np 16 --closure silw --order-min 4.5` (the new simplified inverse Lax–Wendroff closure of
[#178](https://github.com/szaghi/adam/issues/178), [numerics](../../numerics#sharp-closure-solids-closure-silw)):

| $N$ | $L_1(\rho)$ | order | $L_\infty(\rho)$ | order | $L_1(p)$ | order | $L_1$(speed) | order |
|---|---|---|---|---|---|---|---|---|
| 64 | $2.79\cdot10^{-3}$ | | $2.17\cdot10^{-2}$ | | $8.47\cdot10^{-4}$ | | $8.82\cdot10^{-4}$ | |
| 128 | $2.60\cdot10^{-5}$ | 6.75 | $2.16\cdot10^{-4}$ | 6.65 | $2.84\cdot10^{-5}$ | 4.90 | $1.65\cdot10^{-5}$ | 5.74 |
| 256 | $9.78\cdot10^{-7}$ | 4.73 | $1.33\cdot10^{-5}$ | 4.03 | $9.73\cdot10^{-7}$ | 4.87 | $5.83\cdot10^{-7}$ | 4.82 |
| 512 | $2.94\cdot10^{-8}$ | 5.05 | $8.73\cdot10^{-7}$ | 3.93 | $2.88\cdot10^{-8}$ | 5.08 | $1.99\cdot10^{-8}$ | 4.88 |

*Measured: the sharp closure with its defaults (`silw_extrapolation = hybrid`, whose discontinuity tests never fire on
this flow, so the ghost values are those of the linear weights), CPU, medooza gnode02, 16 ranks: the night-2026-12-15
tree (jobs 1373746, 1373766) and, to every digit, develop 91d84126 (job 1374173). At $N = 512$ the density error is
$3\cdot10^{5}$ times smaller than the legacy closure's; the finest-pair $L_1$ order (5.05) passes the gate of #178 3.3
($\ge 4.5$, $L_\infty \ge 3.5$).*

**G3** ([#178](https://github.com/szaghi/adam/issues/178)): with the default closure (no `closure` key) every level
resolves to the sharp one ("closure: silw (the default)") and the ladder reproduces the table above (finest-pair
$L_1(\rho)$ order 5.05, job 1374332); on FNL (one A30 per rank, 4 ranks, `--backend fnl --closure silw`, job 1374344)
the orders are the same ($L_1(p)$ 5.08, speed 4.88 on the finest pair).

### Mass and energy of the fluid cells

The annulus is closed: nothing enters or leaves the fluid between the two walls, so the totals of the fluid cells are
constant for the exact solution. The staircase of faces between fluid and solid cells lets a little through
([numerics](../../numerics#sharp-closure-solids-closure-silw)); the opt-in conservative wall fluxes
(`[solids] silw_conservative = .true.`, #178 3.6) remove it.

![Mass and energy of the closed annulus](/flume/annulus-conservation.png)

*The relative change of the fluid cells' mass (left) and total energy (right) against time, $N$ = 64 to 512: the
defaults (dashed) and with the conservative wall fluxes (thin, solid, at round-off).*

| $N$ | mass drift at $t = 1$, defaults | order | total energy drift | order | with `silw_conservative` |
|---|---|---|---|---|---|
| 64 | $3.2\cdot10^{-4}$ | | $2.0\cdot10^{-4}$ | | $\le 4.4\cdot10^{-16}$ |
| 128 | $2.2\cdot10^{-6}$ | 7.2 | $2.8\cdot10^{-6}$ | 6.1 | the same |
| 256 | $1.1\cdot10^{-7}$ | 4.4 | $1.2\cdot10^{-7}$ | 4.6 | the same |
| 512 | $3.1\cdot10^{-9}$ | 5.1 | $3.6\cdot10^{-9}$ | 5.0 | the same |

*Measured: CPU, medooza, develop 91d84126 (defaults, job 1374173, 16 ranks) and the #178 3.6 tree with
`silw_conservative = .true.` (job 1374125, 32 ranks). The leak converges at about the wall order, which is why the
conservative fluxes are opt-in (#178 D4).*

### Conservation monitors (#178 5.1, 5.2)

With `[solids] conservation_history = .true.` the run writes the budget defect with exact fluid fractions $D_h$, the
walls' leak $L_h$ and the staircase identity ([numerics](../../numerics#conservation-monitors-of-the-solids)). The
`fractions` leg checks the fluid measure (the sum of the fractions times the cell areas) against $\pi(r_o^2 - r_i^2)$
and the identity at every level: $7.7\cdot10^{-16}$, $3.1\cdot10^{-16}$, $1.2\cdot10^{-15}$, $4.8\cdot10^{-15}$ relative for
$N$ = 64 to 512, identity at most $1.9\cdot10^{-15}$ (CPU, job 1374410; FNL on WSL to $1.1\cdot10^{-15}$ and
$4.6\cdot10^{-15}$ at $N$ = 64, 128). The `budget` leg runs every level to $t = 1$:

![The conservation monitors against time](/flume/ib-monitors.png)

| $N$ | $|D_h(T)|/M_h(0)$ | order |
|---|---|---|
| 64 | $1.26\cdot10^{-3}$ | |
| 128 | $7.05\cdot10^{-6}$ | 7.48 |
| 256 | $3.45\cdot10^{-7}$ | 4.35 |
| 512 | $9.91\cdot10^{-9}$ | 5.12 |

![The conservation defect under refinement](/flume/ib-conservation-order.png)

*The defect converges at the wall order (5, #178 3.3): the finest-pair order 5.12 passes IV-9's bound (the wall order
minus 0.5). The shock over a cylinder does not ([shock-cylinder](./shock-cylinder#the-conservation-defect-of-the-sharp-closure-178-5-2)):
order 1.3 once the shock reaches the wall. Measured: CPU, medooza, 32 ranks, job 1374730, with the cut cells inside the
solid at the closure's ghost values (#178 5.3; before it the monitors read their initial state, order 5.10, job
1374410).*

## Findings

- The sharp closure converges at the interior scheme's fifth order: the walls no longer limit the error. With the
  published MR-WENO extrapolation weights (`silw_extrapolation = mr-weno`) it is first order on this flow up to 256
  cells per side: the nonlinear weights pick the constant member on its strong smooth gradients (#178 3.1).
- The legacy closure is first order at the walls: $L_1$ orders 0.7-1.1 for density and pressure, and the speed's
  $L_\infty$ does not converge on the finest pair (the error peaks next to the outer wall). This is the baseline the
  sharp closure of [#178](https://github.com/szaghi/adam/issues/178) is measured against.
- The negative control separates a wrong wall law by more than an order of magnitude, and the gap grows with $N$ (the
  mirrored no-slip wall converges at order 0.3).
