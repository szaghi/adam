# The FFT Poisson solver

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| SV-2 | Self-gravity | M8 ([#81](https://github.com/szaghi/adam/issues/81)) · P2 | P | CPU, FNL | ELISHA | — |

## Case and scope

Self-gravity needs a Poisson solver that is exact for the *discrete* equation $L_h\Phi = 4\pi G(\rho - \bar\rho)$,
with $L_h$ the 7-point Laplacian the gravity stencils telescope against, so that the scheme is the one P0 analysed.
P2 wrote this as the condition of exact conservation; P4 found the condition weaker: any linear, symmetric solve
conserves $E + \tfrac12\rho\Phi$ and momentum exactly in the semi-discrete form (see [SV-6](./isolated-solver)). The
round-off residual remains a property of this solver, verified here.

## Where it is verified

Since [#136](https://github.com/szaghi/adam/issues/136) the Poisson solvers are [ELISHA](https://github.com/szaghi/ELISHA)'s,
the library extracted from ADAM's former FLAIL (bitwise the same solvers), and their verification moved with them: the
unit tests, the oracles, the figures and the commands of this case are ELISHA's
([SV-2](https://szaghi.github.io/ELISHA/verification/fft-poisson)), against analytic solutions, in its
CI and on medooza. ADAM checks its side of the wiring (the mesh it builds from the grid and the field, the packing, the
paths, the boundary values, the fixed options) with `test_elliptic_adapter` (modes `test-elliptic-adapter-gnu`,
`test-elliptic-adapter-fnl-nvf`), and FLUME's own results with the self-gravity runs of this section.

The findings below were measured on ADAM's former drivers (`test_poisson_*`, `poisson.sh`), on the solvers ELISHA now
holds unchanged; they stay here as the record.

## Findings

- The printed numbers do not depend on the rank count (np 1 and np 4 agree to every digit), and the potential is
  bitwise the same on two different GPU models.
- The solver is exact for $L_h$, and the scheme is second order through $L_h$.
- The residual grows from $10^{-15}$ to $4\cdot10^{-14}$ between $N = 16$ and 64: $L_h$ amplifies the round-off of
  $\Phi$ by $(k\Delta x)^{-2}$. That is the floor the conservation of P3 inherits.
- The solve is distributed over the z-planes since #84 E5d (it was serial on rank 0) and its result does not depend on
  the rank count, bitwise.
