# Shock over a cylinder

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| V6 | Euler | M1 ([#35](https://github.com/szaghi/adam/issues/35)); M3 ([#47](https://github.com/szaghi/adam/issues/47)) | P | CPU, FNL | yes | `shock-cylinder-ib` |

## Case and scope

A Mach 2 planar shock runs into a cylinder imposed by the immersed boundary, in a channel with slip walls. The flow has
no closed form, but the setup is mirror symmetric about $y = 0.5$, and so is the exact solution. The oracle asserts what
the setup guarantees: the refinement, the symmetry and the positivity of the fluid.

The case exercises every immersed-boundary piece together: the distance function, the eikonal extrapolation into the
solid (Jacobi sweeps) and the Euler-wall inversion, the cut spacing of the fluid cells next to the surface, the solid
masks of the Runge–Kutta stages, and the solid AMR marker with the coarse–fine reflux of the refined ring.

What the case catches:
- **any defect that breaks the symmetry:** indexing and ordering errors in the distance function, the eikonal
  extrapolation, the cut spacing or the solid marker, stencils reading the wrong ghost, data races. A wrong wall law
  that is itself symmetric is not caught;
- **a solid marker that misses blocks:** every block crossed by the surface must be refined;
- **loss of positivity** next to the surface.

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Equations | compressible Euler, ideal gas, $\gamma = 1.4$ | [models](../../models#compressible-euler) |
| Space, `weno` | WENO5 (`weno-u-5`) flux splitting on characteristic variables | `compute_residuals_weno`, [`adam_flume_cpu_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/cpu/adam_flume_cpu_object.F90) |
| Space, `weno-riemann` | WENO5 interpolation (characteristic), HLLC, the 6th-order flux correction with the WENO-weight sensor | `compute_residuals_riemann`, [`adam_flume_cpu_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/cpu/adam_flume_cpu_object.F90); `compute_riemann_hllc`, [`adam_flume_euler_library.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/common/adam_flume_euler_library.F90) (imported from [RUTH](https://github.com/szaghi/RUTH), `ruth_euler_*_nv5`, since [#167](https://github.com/szaghi/adam/issues/167)) |
| Time | SSP Runge–Kutta, 3 stages (`runge-kutta-ssp-33`), CFL 0.5 | [`adam_stepper_object.F90`](https://github.com/szaghi/adam/blob/develop/src/lib/common/adam_stepper_object.F90) (SELAH) |
| Immersed boundary | analytical circle, Euler wall (`bc_type = 2`), the default `n_eikonal` (`ngc + 1` = 4 Jacobi sweeps, 2 until [#178](https://github.com/szaghi/adam/issues/178) 0.2) | `compute_phi_analytical_circle`, `evolve_eikonal`, `invert_eikonal`, [`adam_ib_object.F90`](https://github.com/szaghi/adam/blob/develop/src/lib/common/adam_ib_object.F90); [numerics](../../numerics#immersed-boundary-euler) |
| AMR | init-time solid marker (blocks crossed by the surface refined once), reflux at the 2:1 faces | `mark_by_solid`, [`adam_flume_common_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/common/adam_flume_common_object.F90); `accumulate_coarse_flux`, `accumulate_fine_flux`, [`adam_flux_register_object.F90`](https://github.com/szaghi/adam/blob/develop/src/lib/common/adam_flux_register_object.F90); [numerics](../../numerics#adaptive-mesh-refinement) |
| Boundaries | inflow at $x_{\min}$, extrapolation at $x_{\max}$, inviscid walls in $y$ | `set_boundary_conditions`, [`adam_flume_cpu_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/cpu/adam_flume_cpu_object.F90); [boundary conditions](../../boundary-conditions#wall-inviscid-slip-wall-by-mirroring-with-a-sign-vector) |
| FNL backend | the same kernels on the device | [`adam_flume_fnl_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/fnl/adam_flume_fnl_object.F90) |

## Initial and boundary conditions

| Item | Value |
|---|---|
| Domain | $[0, 1]^2$, $z$ null |
| Grid | octree (the 2:1 reflux restriction needs two tangential axes), 64 blocks of $16 \times 16 \times 4$ cells (base spacing $1/64$), the blocks crossed by the cylinder surface refined once (`delta_fine = 0.0078125`); measured: 176 blocks, 96 crossed by the surface, 32 coarse–fine faces |
| Ranks | 2 |
| Cylinder | centre $(0.5, 0.5)$, radius 0.13, axis $z$; its surface crosses the block faces $x = 0.375$ and $0.625$ at a shallow angle |
| Post-shock state, $x \le 0.2$ and inflow | $(\rho, u, p) = (3.7333, 1.25, 4.5)$ (Mach 2 shock) |
| Pre-shock state, $x > 0.2$ | $(\rho, u, p) = (1.4, 0, 1)$ (sound speed 1) |
| Initial condition | [`riemann-problem`](../../initial-conditions#riemann-problem-piecewise-constant-axis-aligned-regions), two regions, `amr_iterations = 1` |
| Boundaries | $x_{\min}$ `inflow` (post-shock state), $x_{\max}$ `extrapolation`, $y$ `wall-inviscid`, $z$ `extrapolation` |
| Final time | $t = 0.25$ (the shock has passed the cylinder; 270 steps) |

## Input files

| File | Role |
|---|---|
| `src/tests/flume/verification/shock-cylinder/shock-cylinder.ini` | the case (`[solids]`, `[solid_1] definition = analytical_circle`, an `[amr]` solid marker) |
| `src/tests/flume/verification/shock-cylinder/check.sh` | V6 (`--np N`, `--legs v6`; `FLUME_EXE` selects the backend), mirror tolerance $10^{-10}$ |
| `src/tests/flume/verification/shock-cylinder/shock_cylinder_oracle.py` | the refinement, mirror-symmetry and fluid-sanity checks; `--compare` for two runs |
| `src/tests/flume/verification/riemann-flux/check.sh --legs cylinder` | the same case on `weno-riemann` |
| `src/tests/flume/verification/make_doc_figures.py` (`fig_cylinder`) | the figure, from the HLLC work directory of `riemann-flux/` |

```bash
cd src/tests/flume/verification/shock-cylinder && ./check.sh                  # CPU
FLUME_EXE=$PWD/../../../../../exe/adam_flume_fnl ./check.sh                   # FNL
cd ../riemann-flux && ./check.sh --legs cylinder                              # weno-riemann HLLC
```

## Results

![Shock over a cylinder](/flume/shock-cylinder.png)

*Density with the block outlines (the refined ring on the surface) and Mach number at $t = 0.25$, `weno-riemann` HLLC.*

| Check | Bound | `weno`, CPU | `weno`, FNL | HLLC, CPU | HLLC, FNL |
|---|---|---|---|---|---|
| crossed blocks refined | all | pass | pass | pass | pass |
| relative asymmetry about $y = 0.5$ | $10^{-10}$ | $9.3\cdot10^{-12}$ | $6.5\cdot10^{-12}$ | $3.1\cdot10^{-12}$ | $1.5\cdot10^{-12}$ |
| min $\rho$, min $p$ in the fluid | positive, finite | 1.393, 0.995 | the same | 1.367, 0.970 | the same |
| CPU against FNL, relative, every field | — | $1.1\cdot10^{-11}$ | | | |

*Rows 1–3: Measured: ADAM `0bcdf870` + the night-2026-11-22 tree, CPU gfortran
16.2.0 + Open MPI 5.0.11 (`iac_gnu`) on medooza (gnode22), FNL nvfortran 26.9, CUDA 12.9 (`iac_nvf`) on NVIDIA A30,
2026-11-23 (`shock-cylinder/check.sh`, `riemann-flux/check.sh --legs cylinder`, jobs 1369376 CPU, 1369378 FNL), with
`n_eikonal = 2`. The CPU-against-FNL row was not re-measured. With the default 4 sweeps and the extension weights of
[#178](https://github.com/szaghi/adam/issues/178) 0.3 (the night-2026-12-15 tree, CPU, medooza gnode02, job 1373740),
`weno` CPU: asymmetry $8.2\cdot10^{-14}$, min $\rho$ 1.393, min $p$ 0.995; the other columns were not re-measured.*

**The sharp closure** (`[solids] closure = silw`, [#178](https://github.com/szaghi/adam/issues/178) 3.3; the CPU
backend), `weno` CPU, to $t = 0.25$:

| Sharp closure | relative asymmetry (bound $10^{-10}$) | min $\rho$, min $p$ | fallbacks over the run | fills with the nonlinear weights |
|---|---|---|---|---|
| defaults (`silw_extrapolation = hybrid`) | $1.3\cdot10^{-13}$ | 1.299, 0.994 | 0 | 1270336 |
| with `silw_conservative = .true.` | $2.7\cdot10^{-13}$ | 1.389, 0.995 | 0 | 1272640 |

*Measured: CPU, 4 ranks, `shock_cylinder_oracle.py`: the defaults on develop 91d84126 (medooza gnode02, job 1374173),
the conservative wall fluxes on the #178 3.6 tree (job 1374125). The hybrid extrapolation takes the nonlinear weights
where the shock crosses the ghost points' samples and needs no fallback. The closure's earlier settings (`linear`,
`mr-weno` everywhere) are measured in the
[#178 3.3 report](https://github.com/szaghi/adam/issues/178#issuecomment-7759968318).*

Since [#178](https://github.com/szaghi/adam/issues/178) 3.4 the sharp closure is the default; `shock-cylinder.ini` states
`closure = legacy`, the closure of the measurements above (the sharp closure's are the table above and IV-7a).

### The conservation defect of the sharp closure (#178 5.2)

`./check.sh --np 32 --legs budget --budget-order-min 4.5`: the input with `closure = silw` and the conservation monitors
on uniform grids (the solid marker off, `iu_ref_levels = max_level` = 2, 3, 4: $h$ = 1/64, 1/128, 1/256), to
$t = 0.25$ (medooza, CPU, 32 ranks, job 1374730):

| $h$ | $|D_h(T)|/M_h(0)$ | order | $L_h(T)/M_h(0)$ |
|---|---|---|---|
| 1/64 | $1.09\cdot10^{-2}$ | | $1.05\cdot10^{-2}$ |
| 1/128 | $3.76\cdot10^{-3}$ | 1.53 | $3.9\cdot10^{-3}$ |
| 1/256 | $1.55\cdot10^{-3}$ | 1.27 | $1.4\cdot10^{-3}$ |

*The defect stays at round-off ($10^{-13}$-$10^{-12}$ on the two finer grids) until the incident shock reaches the
cylinder ($t \approx 0.08$), then the walls' leak $L_h$ makes most of it, converging at about first order
([the monitors against time](./annulus-vortex#conservation-monitors-178-5-1-5-2)). IV-9's bound (the wall order of
3.3 minus 0.5) fails here, and the order falls further: $1.05\cdot10^{-3}$ at $h$ = 1/512, order 0.56 (job 1374956).
The opt-in `silw_conservative` of 3.6 removes the leak ($L_h$ at round-off) and leaves $2.8\cdot10^{-4}$,
$1.1\cdot10^{-4}$, $1.2\cdot10^{-4}$: the change of the content between the staircase and the true wall, which stops
converging (job 1374957). Neither it nor a per-step restoration of $M_h$ in the wall cells (#178 5.3, not kept)
brings the solution closer to the $h$ = 1/512 run. In the density L1 error between 0.75 and 4 cells from the wall at
$h$ = 1/64, 1/128, 1/256:
- without either: 0.091, 0.036, 0.030;
- with `silw_conservative`: 0.137, 0.084, 0.031;
- with the restoration: 0.114, 0.059, 0.055.

So the budget of a ghost-cell wall under shocks is closed only by cut cells: the leak is accepted for now (#178 D13)
and tracked in [#183](https://github.com/szaghi/adam/issues/183). The staircase
identity holds to $5\cdot10^{-13}$ on these grids. The cut cells inside the solid enter $M_h$ at the closure's ghost
values since #178 5.3; the monitors read them before at their initial density, which the shock leaves far below the
wall's, and gave $1.22\cdot10^{-2}$, $4.65\cdot10^{-3}$, $1.90\cdot10^{-3}$ (orders 1.40, 1.29, job 1374432): the
defect is the walls' leak either way. On the refined ring of the case's own input it does not (it reaches
$10^{-2}$ with either closure, while the total over every cell matches the domain faces exactly): across the 2:1 seams
the fluid cells exchange mass that is not the sum of their face fluxes, an open finding of #178 5.1, which is why the
leg runs on uniform grids.*

Related cases: [Conservation across AMR seams](./amr-conservation) checks the reflux this case relies on; the
regression case `shock-cylinder-ib` freezes the input at 120 steps.

## Findings

- The radius 0.13 makes the surface cross block faces at a shallow angle, so fluid and solid cells face each other
  across block faces. The case therefore depends on the all-solids $\phi$ summary in the ghost cells: with the former
  interior-only summary the solution moves by $3.9\cdot10^{-2}$.
- Both flux paths keep the symmetry to round-off and the fluid positive; HLLC is the more symmetric of the two.
- The symmetry check is blind to a wrong but symmetric wall law; the case verifies the immersed-boundary plumbing, not
  its accuracy.
