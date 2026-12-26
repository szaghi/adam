# FLUME overview

**FLUME** (**F**luid **L**aboratory for **U**nsteady **M**ultiphysics at **E**xascale) is the compressible-flow
application of ADAM: compressible Euler, Navier–Stokes and ideal MHD with external gravity, self-gravity and sink
particles, ideal, isothermal and barotropic gases, radiative cooling, passive scalars and immersed boundaries, solved
with high-order WENO finite differences on block-structured adaptive grids (static and runtime AMR, multi-realm forests),
on CPUs (MPI + OpenMP) and on GPUs (MPI + OpenACC, or OpenMP offload). It supersedes the deprecated CHASE.

![Orszag-Tang vortex](/flume/orszag-tang.png)

## What is implemented

| Area | Capabilities | Details |
|---|---|---|
| Physics | Compressible Euler (optionally with dual energy and up to 4 passive scalars); ideal MHD with mixed GLM or EGLM divergence cleaning (or without control, for diagnostics); ideal, isothermal or barotropic gas; rotating oblate polar stereographic frame (`[planetary]`); viscosity (constant, power law or Sutherland), heat conduction, biharmonic hyperviscosity and Ohmic resistivity; external gravity and self-gravity; optically thin radiative cooling; sink particles | [Physical models](./models) |
| Space | WENO/TENO flux splitting (`weno`, orders 3–9 and TENO5/TENO6, characteristic or conservative); WENO/TENO interpolation + Riemann flux + high-order correction (`weno-riemann`, LLF/HLL/HLLC/HLLC-Thornber/HLLC-APC for Euler, LLF/HLL/HLLD for MHD); entropy-conservative shallow-water flux (`rsw-ec6`); hybrid central/WENO (`hybrid-kep-weno`, Euler); cell-based positivity limiter | [Numerical methods](./numerics) |
| Time | SSP and low-storage Runge–Kutta; SELAH IMEX additive Runge–Kutta paired with full-column vertically implicit HEVI solver (`[hevi]`); CFL time step (with the GLM cleaning speed) | [Numerical methods](./numerics#time-integration) |
| Turbulence | Subgrid-scale models (`vreman`, `wale`, `sigma`); hybrid central/WENO; equilibrium and inverse-transformation wall models (`wall-modelled`); digital-filter turbulent inflow; mass-flow forcing (`[forcing]`); turbulence and wall histories | [Turbulence](./turbulence), [Boundary conditions](./boundary-conditions), [Verification](./verification/turbulence/) |
| Grid | Octree/quadtree of Cartesian blocks, AMR at initialisation and during the run (box, gradient, Löhner and solid markers), 2:1 coarse–fine faces with conservative reflux | [Numerical methods](./numerics#adaptive-mesh-refinement) |
| Geometry | Immersed boundary for static solids (Euler) | [Numerical methods](./numerics#immersed-boundary-euler) |
| Coupling | Multi-realm runs glued by a forest manifest | [Numerical methods](./numerics#multi-realm-runs) |
| Setup | 29 initial conditions (Riemann problems, vortices, Shu–Osher, Orszag–Tang, rotor, field loop, linear waves, exact viscous states, atmospheres, self-gravitating spheres and clouds, channel, boundary layer, Taylor–Green, isotropic turbulence, ...), 11 boundary conditions (no-slip, isothermal and modelled walls, hydrostatic faces under gravity, digital-filter inflow, non-reflecting faces, shock generator included) | [Initial conditions](./initial-conditions), [Boundary conditions](./boundary-conditions) |
| Input | One INI file per realm, every value checked | [Input reference](./input) |
| Output | XDMF + HDF5 checkpoints (ParaView), restart, slices, residual, conservation, div(B) and in-situ polar spectral / Ertel-PV / Lorenz-budget (`[polar_diagnostics]`) histories | [Input reference](./input#io) |
| Verification | Exact solutions, convergence orders, symmetry and conservation oracles on both backends | [Verification gallery](./verification/) |

**Status.** Milestones M1 to M13 are complete; the turbulence and STREAmS fronts are open:

| Milestone | Content |
|---|---|
| M1 [#35](https://github.com/szaghi/adam/issues/35) | compressible Euler |
| M2 [#41](https://github.com/szaghi/adam/issues/41) | ideal MHD with GLM |
| M3 [#47](https://github.com/szaghi/adam/issues/47) | the Riemann-solver scheme (`weno-riemann`, Euler and MHD), EGLM cleaning, the positivity-preserving limiter |
| M4 [#65](https://github.com/szaghi/adam/issues/65) | viscosity, heat conduction (no-slip walls) and Ohmic resistivity, conservative across AMR seams and realms |
| M5 [#74](https://github.com/szaghi/adam/issues/74) | runtime AMR (`[amr] frequency`, [setting it up](./input#setting-up-runtime-amr)), restarts across regrids |
| M6 [#68](https://github.com/szaghi/adam/issues/68) | seam accuracy and divergence at 2:1 faces |
| M7 [#73](https://github.com/szaghi/adam/issues/73) | external gravity |
| M8 [#81](https://github.com/szaghi/adam/issues/81) | self-gravity, periodic and isolated, uniform and AMR ([#87](https://github.com/szaghi/adam/issues/87)) |
| M9 [#91](https://github.com/szaghi/adam/issues/91) | dual energy (`euler-de`) and the Jeans refinement marker |
| M10 [#92](https://github.com/szaghi/adam/issues/92) | passive scalars |
| M11 [#93](https://github.com/szaghi/adam/issues/93) | optically thin radiative cooling |
| M12 [#94](https://github.com/szaghi/adam/issues/94) | sink particles |
| M13 [#100](https://github.com/szaghi/adam/issues/100) | isothermal and barotropic equations of state, Euler and MHD |
| Turbulence [#119](https://github.com/szaghi/adam/issues/119) (open) | subgrid-scale models, `hybrid-kep-weno`, wall models, digital-filter inflow, `[forcing]` ([turbulence](./turbulence), [verification](./verification/turbulence/)) |
| STREAmS roadmap [#121](https://github.com/szaghi/adam/issues/121) (open) | Sutherland viscosity ([input](./input#physics)), non-reflecting boundary and shock generator ([boundary conditions](./boundary-conditions), [verification](./verification/streams/)) |
| Saturn polar-polygon roadmap [#186](https://github.com/szaghi/adam/issues/186) | oblate polar stereographic RSW (`[planetary]`, `rsw-ec6`, `TENO5/6`, `HLLC-Thornber/APC`), 3-D horizontal-only quadtree AMR (`ratio = 4`) + HEVI-IMEX (`[hevi]`), in-situ polar azimuthal FFT / Ertel PV / Lorenz energy-budget diagnostics (`[polar_diagnostics]`) ([models](./models#rotating-polar-stereographic-frame), [verification](./verification/)) |

Every milestone runs on both backends.

## Quick start

Build (FoBiS, from the repository root):

```bash
fobis build --mode flume-cpu-gnu                         # CPU backend
fobis build --mode flume-fnl-nvf --varset local_nvf      # GPU backend (OpenACC, NVIDIA HPC SDK)
```

Run the Sod shock tube of the verification suite:

```bash
cd src/tests/flume/verification/sod
mpirun -np 2 ../../../../../exe/adam_flume_cpu sod-x.ini
```

The run writes `sod-x-<iteration>.xdmf` (open it with ParaView) and the residual and conservation histories. The
[input reference](./input) explains every key of `sod-x.ini`. To run the same problem with the Riemann-solver scheme,
change its `[numerics]` section to

```ini
[numerics]
scheme_space             = weno-riemann
reconstruction_variables = characteristic
riemann_solver           = hllc
flux_correction          = 6th
flux_correction_sensor   = weno
reflux                   = .true.
```

`./check.sh` in the same directory runs the three directions and compares them with the exact solution.

## Pages

- [Physical models](./models): equations and closures: Euler, dual energy, passive scalars, MHD with GLM/EGLM,
  dissipative terms, isothermal and barotropic gases, gravity and self-gravity, cooling, sinks, units, time-step bound.
- [Numerical methods](./numerics): finite differences, WENO, flux splitting, Riemann solvers and correction, positivity
  limiter, discretisation of the physics extensions, time integration, AMR and reflux, immersed boundary, multi-realm.
- [Turbulence](./turbulence): subgrid-scale models, hybrid central/WENO, wall models, digital-filter inflow, forcing,
  turbulence diagnostics.
- [Initial conditions](./initial-conditions) and [boundary conditions](./boundary-conditions): formulas, keys, examples.
- [Input reference](./input): every section and key, with two complete inputs.
- [Verification gallery](./verification/): the test cases with figures and measured results.
- Source layout (developer): [common](/developer/flume-source#common), [CPU backend](/developer/flume-source#cpu-backend), [FNL backend](/developer/flume-source#fnl-backend).

## Known limitations

- **Seam div(B).** A cell-centred $\mathbf{B}$ cannot be kept divergence-free across a 2:1 coarse–fine face (Tóth & Roe
  2002): the seams inject a truncation-level $\nabla\cdot\mathbf{B}$, which GLM keeps bounded; `seam_max_divb` in the div(B)
  history monitors it.
- **Positivity at very low plasma β.** The floors alone do not hold it: without the positivity limiter the
  flux-splitting scheme stops on the Balsara–Spicer blast ($\beta = 2.5\cdot10^{-4}$) at step 3 and on the Wu–Shu blast
  ($\beta = 2.51\cdot10^{-6}$) at step 1. With `[numerics] positivity_limiter = cell`
  ([#47](https://github.com/szaghi/adam/issues/47)) both schemes run both to the end
  ([positivity limiter](./verification/mhd/positivity-limiter)). On the flux-splitting path at $\beta \lesssim 10^{-3}$
  the point symmetry and the CPU–FNL agreement then hold only to a grid-scale instability
  ([#77](https://github.com/szaghi/adam/issues/77), [MHD blast symmetry](./verification/runtime-amr/mhd-blast-symmetry));
  where they matter, use `scheme_space = weno-riemann` with `riemann_solver = hlld`.
- **GLM damping and reflux.** With damping, $\int\psi$ is not conserved across 2:1 faces; the 8 physical integrals are.
- The GPU backend copies the coarse–fine seam faces to the host at every stage (the flux register is host-side), in
  one transfer for all the faces of a rank ([#90](https://github.com/szaghi/adam/issues/90)).
- Inter-realm seams join cells of the same size (`mirror`) or across a 2:1 jump (`refined`,
  [#52](https://github.com/szaghi/adam/issues/52); octrees, quadtrees and binary trees, the seam normal to a refined
  axis, [#71](https://github.com/szaghi/adam/issues/71)); all realms advance with one time step (no subcycling).
