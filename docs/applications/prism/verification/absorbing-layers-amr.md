# Absorbing layers on AMR

| Cases | Issues | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|
| `rmf-fwl`, `rmf-fwl-amr`, `rmf-pml-amr`; `fwl-relaxation` (6 runs) | [#31](https://github.com/szaghi/adam/issues/31), [#58](https://github.com/szaghi/adam/issues/58), [#95](https://github.com/szaghi/adam/issues/95) (P5.1), [#134](https://github.com/szaghi/adam/issues/134) (D9) | C, P | CPU, FNL | yes | `rmf-fwl` (digest, FNL only); `rmf-fwl-amr`, `rmf-pml-amr` (digest + residuals, CPU and FNL) |

## Case and scope

Three digest-goldened cases anchor the absorbing layers: the far-wave layer (`[fWLayer]`) and the perfectly matched
layer (`[PML]`) on the six faces of the four-coil `rmf` problem, on a uniform grid and after an initialization-time
refinement. They carry no oracle of their own: the digest pins the solution, and the defects they guard against moved
it far outside the tolerance.

What the cases catch:
- **the FNL host→device copy of the layer** (`rmf-fwl`, [#31](https://github.com/szaghi/adam/issues/31)): a
  buffered transposed copy through a staging buffer whose shape differed from the device destination made nvfortran
  pass a host temporary to the asynchronous copy (`CUDA_ERROR_INVALID_VALUE` at more than one rank);
- **a layer width that does not fit a block** ([#58](https://github.com/szaghi/adam/issues/58)): the layer is set by a
  physical `width`, and the cell count per face is derived, $C_\text{face} = \min(n_i, \lceil \text{width}/\Delta s\rceil)$;
- **per-block face data left on the pre-AMR blocks** (`rmf-fwl-amr`, `rmf-pml-amr`,
  [#95](https://github.com/szaghi/adam/issues/95) P5.1): the layer ranges, the PML support and its RK storage must be
  rebuilt on every change of the block set. Before the fix they stayed on the old blocks, 48 of the 96 face blocks per
  rank, and the initial condition was built with the stale layer.

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Equations | Maxwell, SI, 4 AC rectangular coils | [models](../models#models); [coils](../initial-conditions#coils) |
| Space, time | centred finite differences of order 6; SSP Runge–Kutta (5,4), CFL 0.4997 | [numerics](../numerics#time-integration) |
| Far-wave layer | six faces, `width = 0.045` m | [`adam_prism_fWLayer_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/prism/common/adam_prism_fWLayer_object.F90); [absorbing layers](../pml#far-wave-layer) |
| PML (`rmf-pml-amr`) | `CFS`, six faces, `width = 0.045` m, `gamma_max = 7.8e10`, `alfa_max = 2.5e8`, `k_max = 5` | [`adam_prism_pml_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/prism/common/adam_prism_pml_object.F90), [`adam_prism_pml_stepper_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/prism/common/adam_prism_pml_stepper_object.F90); [absorbing layers](../pml#perfectly-matched-layer) |
| Face data rebuild | after every change of the block set | `initialize_block_face_data`, [`adam_prism_common_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/prism/common/adam_prism_common_object.F90) |

## Initial and boundary conditions

| Item | `rmf-fwl` | `rmf-fwl-amr` | `rmf-pml-amr` |
|---|---|---|---|
| Domain | $[-0.24, 0.24]^3$ m | the same | the same |
| Grid | 64 blocks of $16^3$ (`iu_ref_levels = 2`), $\Delta x = 7.5\cdot10^{-3}$: the layer is 6 cells | plus a box marker fired at initialization (`amr_iterations = 1`) refining the slab $x < -0.13$ to level 3 | the same as `rmf-fwl-amr` |
| Layer | fWLayer, six faces | fWLayer, six faces | CFS PML, six faces |
| Initial condition | `vacuum`, 4 AC coils (`time_delay = 1e-8`) | the same | the same |
| Steps, ranks | 10, 2 | 5, 2 | 5, 2 |

## Input files

| File | Role |
|---|---|
| `src/tests/prism/regression/rmf-fwl/input.ini` | the uniform fWLayer case |
| `src/tests/prism/regression/rmf-fwl-amr/input.ini`, `rmf-pml-amr/input.ini` | the refined cases |
| `src/tests/prism/regression/<case>/golden/{cpu,fnl}/` | the digests `run.sh` compares |
| `src/tests/lint/check-removed-input-keys.sh` | rejects `[fWLayer] C` (the former cell count) in every committed input; `run.sh` runs it first |

```bash
REGRESSION_CASES="rmf-fwl rmf-fwl-amr rmf-pml-amr" src/tests/prism/regression/run.sh cpu --no-build
src/tests/prism/regression/run-fnl-local.sh --no-build                  # FNL, the whole sweep
```

## Results

| Case | Asserts | Bound | CPU | FNL |
|---|---|---|---|---|
| `rmf-fwl` | digest against the golden | `rtol = 1e-6`, `atol = 1e-3` | no golden (SKIP) | pass |
| `rmf-fwl-amr` | digest and residuals against the goldens | the same | pass | pass |
| `rmf-pml-amr` | digest and residuals against the goldens | the same | pass | pass |
| removed-keys lint | no `[fWLayer] C` in a committed input | none found | pass | — |

Related pages: [input validation and refusals](./refusals) for the inputs PRISM refuses; [hazards](../hazards#pml-constraints)
for the PML parameter sets. The PML reflection at normal incidence, against the thickness and the damping rate, is measured in
[PML reflection](./pml-reflection); against the angle of incidence it is an open analytic oracle
([#106](https://github.com/szaghi/adam/issues/106)).

## Time-step dependence of the far-wave layer

The far-wave layer keeps the characteristic of the tangential D and B that travels toward its face and damps the
returning one, which travels away from it. Until [#134](https://github.com/szaghi/adam/issues/134) it multiplied the
returning combination by its profile $f(x) \le 1$ once per step: a damping per unit time $\ln f/\Delta t$, with no limit
as $\Delta t \to 0$. Since D9 it is a relaxation with the time $\tau$ (`[fWLayer] tau`), whose exact flow over SELAH's
flow sub-step $h$ is the factor $f^{h/\tau}$, composed with the field step by SELAH's Lie splitting
([absorbing layers](../pml#far-wave-layer)). Two checks:

- **$\tau = \Delta t$ is the former filter, bit for bit.** `rmf-fwl` and `rmf-fwl-amr` carry their own time step as
  `tau` (6.250156792414455e-12 s and 3.1250783962072276e-12 s); `regression-ab.sh` of the executable before #134 2.5
  against the one after: bitwise on both cases, CPU and FNL, and both keep their goldens.
- **The relaxation flow converges in $\Delta t$ to the continuum; the former filter does not**
  (`src/tests/prism/verification/fwl-relaxation`). The `pml-restart` pulse ($B_z$, $\sigma = 4$ mm, 200×6×6 cells,
  $\Delta x = 1$ mm) starts at $x = 0.01$ m inside a 100-cell layer on $x^+$ ($x \in [0, 0.1]$ m) and leaves it toward
  $-x$; the run ends at $1.6\cdot10^{-10}$ s, before anything reaches a face. With $u_0(x)$ the energy of the first
  checkpoint, the continuum absorbs $A = 1 - \sum u_0 T^2/\sum u_0$, $T(x) = \exp\big(\int_0^x \ln f\,dx'/(c\tau)\big)$.
  `run.sh` runs CFL 0.125, 0.0625, 0.03125 with $\tau$ fixed at the coarse $\Delta t$ (`relax`) and with $\tau$ equal to
  each run's $\Delta t$ (`filter`, the former filter), and the pulse toward $+x$ (`control`). Criteria, fixed before
  the runs: every $A$ in $(0, 1]$; the control $|A| \le 10^{-5}$; the differences of `relax` shrink by at least 1.8 and
  those of `filter` do not; `relax` at $\Delta t/4$ within 2 % of the continuum.

| Run | $A(\Delta t)$ | $A(\Delta t/2)$ | $A(\Delta t/4)$ | differences | ratio |
|---|---|---|---|---|---|
| relaxation flow, $\tau = 2.0848\cdot10^{-13}$ s fixed | 0.277575 | 0.278240 | 0.278572 | $6.65\cdot10^{-4}$, $3.33\cdot10^{-4}$ | **2.000** |
| continuum, the same $\tau$ | 0.278733 | 0.278733 | 0.278733 | | |
| former filter, $\tau = \Delta t$ | 0.277575 | 0.464455 | 0.684474 | $1.87\cdot10^{-1}$, $2.20\cdot10^{-1}$ | 0.849 |
| continuum, $\tau = \Delta t$ | 0.278733 | 0.465142 | 0.684685 | | |
| control ($+x$) | $7.7\cdot10^{-11}$ | | | | |

*Measured: ADAM `4b056c04` + the night-2026-12-01 tree (#134 2.5), SELAH `ed451f4`, CPU gfortran 16.2.0 + Open MPI
5.0.11 (`iac_gnu`) on medooza, np 2, 2026-12-01 (`fwl-relaxation/run.sh`, job 1371169). Not run on FNL.*

![Absorbed energy of the far-wave layer against the time step](/prism/fwl-relaxation.png)

*The absorbed energy fraction against $\Delta t/\Delta t_0$ ($\Delta t_0$: CFL 0.125): the relaxation flow at fixed
$\tau$, the continuum, and the former filter, which absorbs more the smaller the step.*

The differences between the runs of the relaxation flow halve with $\Delta t$ (ratio 2.000: the first order of the Lie
splitting); their extrapolated limit, 0.278905, is 0.06 % above the continuum value, on this grid. The former filter
follows the continuum of its own $\tau = \Delta t$: it is a different layer at every step, and absorbs more the smaller
the step.

A pulse toward $+x$ with a face behind the layer does not measure it: the wave toward the face is not damped (the
control), and behind an open Neumann face what comes back is the face's own reflection, 0.0036 of the energy, the value
of a [bare Neumann face](./pml-reflection#results) ($(6.01\cdot10^{-2})^2$). Behind a PEC wall most of the energy stayed in the
domain, and the histories are consistent with a grid-scale wave leaving the wall at about $2.2\,c$, the group velocity of
the sixth-order scheme at $k\Delta x = \pi$; that was not investigated.

## Findings

- The fWLayer field now holds no device state and `copy_cpu_gpu` copies only `q`, whose staging buffer has the shape
  of its device destination, so the #31 crash cannot recur. The rule stands for every buffered transposed copy: pass a
  staging buffer only when its shape equals the destination's.
- On a refined grid the layer and the PML follow the final block set: both refined cases reproduce their goldens on
  both backends.
- These cases verify that the layers are applied where they should be, not how well they absorb; the absorption at
  normal incidence is measured in [PML reflection](./pml-reflection).
