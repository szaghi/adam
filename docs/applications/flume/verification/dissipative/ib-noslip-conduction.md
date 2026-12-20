# Conduction between isothermal immersed walls

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| IV-11a | Immersed no-slip walls | [#178](https://github.com/szaghi/adam/issues/178) 6.1 | P | CPU | yes | — |

## Case and scope

A gas at rest between two concentric isothermal cylinders. The inner one, $r_i = 1$, is held at $T_i = 1.2$; the outer
one, $r_o = 1.384$, at $T_o = 1.0$. These are the walls of the [supersonic vortex](../euler/annulus-vortex), here both
`wall = no-slip-isothermal` immersed walls of the sharp closure. The gas conducts heat to the exact steady state

$$T(r) = T_i + (T_o - T_i)\,\frac{\ln(r/r_i)}{\ln(r_o/r_i)},\qquad \mathbf u = 0,\qquad p\ \text{uniform},$$

an exact solution of the compressible Navier–Stokes equations: the momentum equations reduce to $\nabla p = 0$ and the
energy equation to $\nabla^2 T = 0$. It needs no source term and no moving wall.

What the case catches: the temperature's Dirichlet condition at a curved immersed wall. The closure's second normal
derivative of $T$ comes from the energy equation through the tangential second derivatives along the straight tangent
lines, so the wall's curvature enters there. It also checks the no-slip velocity: the fluid must stay at rest, any
spurious current shows. A wrong ghost temperature, a wrong sign of the curvature term or a wrong blend shows as a
departure from the log profile or as a stalled order.

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Equations | compressible Navier–Stokes, $\gamma = 1.4$, $R = 1$, $\mu = 0.00328$, $\kappa = 0.0164$, constant law | [models](../../models#compressible-euler) |
| Walls | `[solid_N] wall = no-slip-isothermal`, `wall_temperature`; the sharp closure's isothermal no-slip wall | `ns_isothermal_wall`, [`adam_flume_silw_ns_library.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/common/adam_flume_silw_ns_library.F90); [numerics](../../numerics#isothermal-no-slip-walls-of-the-sharp-closure) |
| Dissipative fluxes | `dissipative_order = 4` (the default) | [numerics](../../numerics#dissipative-fluxes-navier–stokes) |
| Inviscid fluxes | WENO5, characteristic variables | `compute_residuals_weno`, [`adam_flume_cpu_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/cpu/adam_flume_cpu_object.F90) |
| Time | `runge-kutta-ssp-33`, CFL 0.5, to $t = 40$ (several diffusion times $L^2\rho c_v/\kappa$, $L = r_o - r_i$) | SELAH |
| Grid | the IV-0 box $[-1.5, 1.5]^2$, $N$ = 64, 128, 256 cells per side, uniform | — |

## Initial and boundary conditions

Uniform rest at $T = 1.1$, $p = 1$ ($\rho = 1/1.1$). The box faces are extrapolation faces inside the outer solid, so
no fluid reaches them.

## Results

`src/tests/flume/verification/ib-viscous/check.sh --np 16 --legs conduction` (medooza, CPU, 16 ranks, job 1375724);
`conduction_oracle.py` compares $T = p/(\rho R)$ over the fluid cells with the exact profile:

| $N$ | fluid cells | $L_1$ relative error of $T$ | order | largest relative error | largest $\lvert\mathbf u\rvert / c$ |
|---|---|---|---|---|---|
| 64 | 1296 | $1.21\cdot10^{-5}$ | | $2.61\cdot10^{-4}$ | $5.3\cdot10^{-6}$ |
| 128 | 5240 | $1.94\cdot10^{-7}$ | 5.91 | $1.33\cdot10^{-6}$ | $1.9\cdot10^{-7}$ |
| 256 | 20952 | $9.48\cdot10^{-9}$ | 4.36 | $1.22\cdot10^{-7}$ | $2.3\cdot10^{-8}$ |

![Conduction between two isothermal no-slip immersed walls](/flume/ib-noslip-conduction.png)

*Left: the errors of $T$ at the steady state against $h$, with a slope-3 line through the finest point (the D7 wall
order floor of #178); the annotated orders are against $h$, the table's against the fluid cells. Right: $T$ against $r$
at $N = 256$ and the exact profile. Drawn by `make_doc_figures.py --only ib-noslip-conduction` from the leg's runs.
No ghost point took the fallback.*

The finest-pair order is 4.36, above the floor of 3 that the closure's second-degree Taylor polynomial guarantees.
With 8 cells across the gap the coarsest level is not in the asymptotic range, and its pair gives 5.91. The spurious
speed falls with the error, so the no-slip velocity holds the fluid at rest.

## Limits

- The walls are static and isothermal. The adiabatic wall (6.2), moving walls (the Taylor–Couette case of 6.4) and the
  device backend (6.5) are later steps.
- The flow is at rest at the steady state: the convective terms are exercised only during the transient.
