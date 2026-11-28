# The isolated Poisson solver

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| SV-6 | Self-gravity | M8 ([#81](https://github.com/szaghi/adam/issues/81)) · P4 | P | CPU, FNL | ELISHA | `selfgravity-star` (through the star it solves for) |

## Case and scope

On a periodic domain a self-gravitating object feels its own images, and the mean density must be removed. Isolated
boundaries give the free-space potential, $\Phi \to 0$ at infinity, of the mass on the grid: what a star, a collapsing
cloud or a binary needs. P4 adds them to the FFT solver and verifies the solver (SV-6, this page), a star in
equilibrium (SV-7) and a collapsing one (SV-8, both on [the n = 1 polytrope](./polytrope)).

## Where it is verified

Since [#136](https://github.com/szaghi/adam/issues/136) the Poisson solvers are [ELISHA](https://github.com/szaghi/ELISHA)'s,
the library extracted from ADAM's former FLAIL (bitwise the same solvers), and their verification moved with them: the
unit tests, the oracles, the figures and the commands of this case are ELISHA's
([SV-6](https://szaghi.github.io/ELISHA/verification/isolated-solver)), against analytic solutions, in its
CI and on medooza. ADAM checks its side of the wiring (the mesh it builds from the grid and the field, the packing, the
paths, the boundary values, the fixed options) with `test_elliptic_adapter` (modes `test-elliptic-adapter-gnu`,
`test-elliptic-adapter-fnl-nvf`), and FLUME's own results with the self-gravity runs of this section.

The findings below were measured on ADAM's former drivers (`test_poisson_*`, `poisson.sh`), on the solvers ELISHA now
holds unchanged; they stay here as the record.

## Findings

- **The kernel series needs $G_2$ and $G_3$.** With $G_0 + G_1$ alone the composite residual was $7\cdot10^{-10}$,
  concentrated on the cube's faces, and summed over a $64^3$ source it showed as a residual of $3.4\cdot10^{-10}$ in
  $\Phi$; with $G_2$ and $G_3$ they are $1.0\cdot10^{-13}$ and $2.1\cdot10^{-11}$.
- **The residual is the kernel's, not round-off.** It is $10^{-14}$ while every offset lies inside the table ($16^3$,
  $32^3$) and $2\cdot10^{-11}$ at $64^3$, where the offsets reach the series: about $10^{-13}$ per offset, summed over
  the source cells. At $128^3$ (measured once, 6 ranks) it is $5\cdot10^{-11}$.
- **The polytrope converges at second order** (2.14, 1.92, 2.02 per pair from $16^3$ to $128^3$; the dip is the kink
  of its density at the surface). **The uniform sphere converges irregularly** (0.6, 2.1, 1.75): its surface cuts
  cells, and the bound only asserts better than first order.
- **Conservation needs symmetry, not a round-off residual.** The convolution with an even kernel is a symmetric linear
  map, which is what the exact exchange of $E$ and $W$ needs ([models](../../models#self-gravity)):
  [SV-8](./polytrope) measures it.
- The error is largest at the centre, where the potential is deepest.
