# The multigrid Poisson solver on AMR grids

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| SV-9, SV-12, SV-13 | Self-gravity | M8 ([#81](https://github.com/szaghi/adam/issues/81)) · P5a; [#87](https://github.com/szaghi/adam/issues/87) (follow-up) · P1, P2 | P | CPU only | ELISHA | — |

## Case and scope

On an AMR grid the exact $E + W$ exchange needs the composite Laplacian $A$ (finite-volume form, rows weighted by the
cell volume $V$) to be **symmetric**: $\Phi = 4\pi G\,K\rho$ with $VK$ symmetric, the AMR form of $K = K^T$ now that
the volumes differ. Accuracy needs it **consistent**: a bounded truncation error at the 2:1 faces and a converging
face gradient there, the face gravity the momentum and energy sources use. The coupling across a 2:1 face decides
both, and the usual choices give one or the other.

## Where it is verified

Since [#136](https://github.com/szaghi/adam/issues/136) the Poisson solvers are [ELISHA](https://github.com/szaghi/ELISHA)'s,
the library extracted from ADAM's former FLAIL (bitwise the same solvers), and their verification moved with them: the
unit tests, the oracles, the figures and the commands of this case are ELISHA's
([SV-9, SV-12, SV-13 and the face kinds](https://szaghi.github.io/ELISHA/verification/multigrid-amr); the face kinds and the James step on AMR: [face kinds](https://szaghi.github.io/ELISHA/verification/face-kinds), [James step](https://szaghi.github.io/ELISHA/verification/james-step)), against analytic solutions, in its
CI and on medooza. ADAM checks its side of the wiring (the mesh it builds from the grid and the field, the packing, the
paths, the boundary values, the fixed options) with `test_elliptic_adapter` (modes `test-elliptic-adapter-gnu`,
`test-elliptic-adapter-fnl-nvf`), and FLUME's own results with the self-gravity runs of this section.

The findings below were measured on ADAM's former drivers (`test_poisson_*`, `poisson.sh`), on the solvers ELISHA now
holds unchanged; they stay here as the record. Their iteration counts are FLAIL's V-cycle's: since #136 S9 FLUME runs
ELISHA's symmetric V-cycle, whose preconditioner is symmetric on AMR too ([the elliptic adapter](/developer/elliptic));
ELISHA measures 19-35 % fewer FCG iterations with it on AMR grids, and uniform grids are unchanged. FLUME's AMR runs
moved below the FCG tolerance: 1e-14 to 2e-11 of the fields' maxima after 20 steps (medooza job 1370782).

## Findings

- **S1 is refuted.** The P5-0 design comment claimed the symmetrisation costs nothing. Its potential is second order
  like the others, but its truncation grows as $1/h$ and the gravity at the seam does not converge. The potential's
  max-norm hides the defect; the gravity, the quantity the scheme uses, shows it.
- **M pays for symmetry with one order of seam gravity.** Its seam face gradient is first order (B's is second order
  in this model), and 10 times B's at $N = 48$. The error sits on the one layer of seam faces; the potential stays
  second order.
- **M's truncation is $O(1)$ at the seam but consistent:** bounded under refinement, the classical supra-convergence
  of cell-centred schemes.
- On FNL the FCG iteration and the V-cycle run on the device (#84 E6a, `adam_fnl_poisson_mg_object`: CSR rows,
  red-black sweeps per colour, transfers, dots by device reductions, GPU-aware halo exchange), the root on cuFFT
  (SV-10). The results equal the host's to round-off, and the iteration counts are the host's wherever both take the
  same root: 60 of 72 over the default, isolated, boundary-kind and sub-block suites at 1 and 2 ranks. The other 12
  are the coarsest levels of $64^3$ cells, which the host solves exactly (its root sized by the transform, E6b) and
  cuFFT coarsens to $32^3$ (E6: with the device multigrid a $128^3$ cuFFT root cost 2.4 to 6.8 times more per solve on
  3.9 M AMR cells); there FNL takes 2 to 4 more iterations (39 -> 42, 35 -> 38, 25 -> 27, 31 -> 35).
- **The levels inside the blocks trade iterations for the rank-0 gather** (E5c). Forced to one cell per block they
  add 1 to 13 FCG iterations on AMR and 13 on a uniform grid, where the exact coarsest level needs 1: the point
  smoother on SV-2's $1:2:3$ cells (the prototype `src/tests/poisson/mg_subblock_e5c.py` measures the same, 26 for
  white noise, against 8 on cubic cells; trilinear prolongation gains nothing over piecewise constant there). The
  default root of $32^3$ cells on the host keeps the exact coarsest level wherever it is cheap; above it the gather of
  the whole base grid per V-cycle, 70% of the isolated solve at $128^3$, goes: on 3.9 M AMR cells (medooza CPU) the
  isolated solve falls from 39.9 s to 6.5 s at 16 ranks and from 50.7 s to 31.2 s at one, the periodic one from 2.6 s
  to 2.3 s at 16 ranks but rises from 9.2 s to 12.7 s at one: there one FFT of the $128^3$ base level beats smoothing
  it with the generic CSR sweep. Since E5d the FFT is distributed, and E6b sizes the host's root by its transform:
  a periodic root of $128^3$ cells, a ghost-Dirichlet one of $64^3$ (medooza CPU, np 1 / 4 / 16, periodic
  12.4 / 3.9 / 2.5 -> 8.6 / 2.7 / 1.6 s, isolated 30.4 / 9.6 / 6.3 -> 26.8 / 8.5 / 5.2 s), which recovers the np-1 case
  without a stencil smoother. On FNL the root is $32^3$ (E6). A mutation with no off-diagonal
  in the levels below the coarsest fails 5 of the 6 configurations on the iteration bound.
- **Dirichlet boundaries cost nothing in symmetry or order** (SV-12): a boundary face adds $-w\Phi_C$ to its row and
  moves $wg$ to the right-hand side, so the rows stay symmetric ($6.7\cdot10^{-18}$) and consistent (the uniform
  truncation falls at second order). The coarsest level's odd extension is exact: one iteration on a uniform grid.
  Mixed boundaries are refused; the periodic legs are unchanged to every printed digit.
- **The James step is symmetric and second order on AMR** (SV-13), the P0 prototype's result in the library: on a
  uniform grid it is the discrete free-space solution (the FFT solver's, to $2.6\cdot10^{-13}$), on AMR the potential
  is second order (2.01 for the polytrope) and the solution map is symmetric to the solve tolerance, which the exact
  $E + W$ exchange needs. The cost is two composite solves and one padded FFT of the coarsest box per Poisson solve.
  The price is the boundary constraint: every leaf on the domain boundary at the coarsest level, fatal otherwise; the FLUME coupling
  (P3) lifts the run-time refusals.
