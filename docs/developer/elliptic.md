# The elliptic adapter (ELISHA)

ADAM's elliptic (Poisson) solves go through [ELISHA](https://github.com/szaghi/ELISHA), the library extracted from
ADAM's former FLAIL: the spectral (FFT) solver for uniform grids, periodic, with face kinds or isolated (the lattice
Green's function), and the hierarchical (multigrid-preconditioned FCG) solver for any 2:1 grid, with their device
backends (cuFFT, OpenACC). ADAM's side is one module, `src/lib/common/adam_elliptic_object.F90`, the realm component
`elliptic` ([#136](https://github.com/szaghi/adam/issues/136), D1), on the pattern of the SELAH adapter
(`adam_stepper_object`). Applications `use adam_elliptic_object` (or `adam_common_library`), never `elisha`.

## What the adapter does

| Method | ELISHA | Notes |
|---|---|---|
| `setup(grid, field, isolated, path, option_name, bc, dg_order, root_cells, tolerance, max_iterations)` | builds `elisha_mesh_object` (`nijk`, `ngc`, the level-0 blocks `nint((emax-emin)/block_dxyz(:,0))` and spacing `cell_dxyz(:,0)`, `emin`, the periodic and null axes, this rank's `field%coordinates`), then `elisha_solver_object%setup` | call it on the initial grid and after every regrid; `path` is `ELISHA_PATH_AUTO`, `_SPECTRAL` or `_HIERARCHICAL` (FLAIL's `auto`, `fft`, `multigrid`) |
| `solve(field, q, iv, factor, phi, energy, ghost)` | packs `q(iv,1:ni,1:nj,1:nk,b)` block-major (`i` fastest), then `solve_packed` | phi gets every ghost layer |
| `solve_packed(field, buf, factor, phi, energy, ghost)` | `solve_packed` | FLUME's FNL path packs the density on the device |
| `is_multigrid()`, `iterations()`, `diagnostics()` | `is_hierarchical()`, `diagnostics()` | PRISM's t0 log reads `pcg`, `iterations`, `residual` |
| `boundary_faces(kinds, dir, x)` | `boundary_faces` | the faces whose values `ghost` holds (hierarchical path) |
| `use_device_backend(spectral_only)` | the molds `elisha_spectral_solver_cufft_object`, `elisha_hierarchical_solver_oac_object` | FNL builds with `_CUFFT` only; without it the call stops |
| `release()`, `destroy()` | `destroy` | `release` keeps the communicator and the backend (PRISM after its t0 solves) |

The boundary kinds are ELISHA's (`ELISHA_BC_PERIODIC`, `_DIRICHLET`, `_NEUMANN`, `_DIRICHLET_GHOST`, `_ZERO_GHOSTS`,
`_FREE_GHOSTS`, the same values as FLAIL's), re-exported with `ELISHA_PATH_*` and `MG_SEAM_GHOST_SCALE`.

## The options it fixes (D9)

ADAM tracks ELISHA's head with no lock, and ELISHA's defaults moved once (v0.1.2: the symmetric V-cycle, the device
assembly). `setup` therefore always passes the V-cycle, the assembly and the level operators (`ELISHA_OPERATOR_CSR`, on
OpenACC too).

- **V-cycle: `ELISHA_VCYCLE_SYMMETRIC` since #136 S9.** Until then the adapter passed FLAIL's, `ELISHA_VCYCLE_ADAM`,
  bitwise FLAIL: it never applies the adjoint of the 2:1 seam coupling on the way down, so on AMR its preconditioner
  is not symmetric and FCG can stall (ELISHA's E1c case: 200 iterations at residual 0.12, 15 with the symmetric one).
  Uniform grids have no seam and are unchanged; the AMR self-gravity goldens were refreshed with S9.
- **Assembly: the device's on the OpenACC hierarchical backend since #136 S10** (`ELISHA_ASSEMBLY_DEVICE`, ELISHA's
  default there): the right-hand side, the stop's maxima, the ghost values and the energy are computed on the device
  instead of staged through the host, a round-off change (the device's summation order). The host solver has only the
  host assembly (`ELISHA_ASSEMBLY_HOST`); the option concerns the hierarchical solver only, so the spectral solves
  (PRISM's t0 ones included) are unaffected.
- **Level operators: CSR.** ELISHA's OpenACC default, the stencil form (10-15 % faster per its notes), differs from
  FLAIL FNL at round-off on AMR (1e-16 to 2e-15 in phi; CSR bitwise, medooza jobs 1370720, 1370721;
  [ELISHA#3](https://github.com/szaghi/ELISHA/issues/3)).

Changing one is a results change with its own golden refresh. `test_elliptic_adapter` checks that the adapter equals
ELISHA set up with these options bit for bit, and that FLAIL's V-cycle gives a different result on AMR, so a rename or
a change of an option's meaning fails the test first.

## Errors and non-convergence (D3, D11)

A refused setup or solve stops every rank with `<context>: ELISHA_ERR_<NAME>: <ELISHA's text>`; the context is the
client's input key and its value when given (`[gravity].(poisson_solver) = fft: ELISHA_ERR_MESH_LEVELS: ...`), and the
scripts match the code names, never the prose. An iterative solve that stops above its tolerance
(`ELISHA_ERR_NOT_CONVERGED`) is a warning on rank 0 with the iterations and the residual, and the run goes on with the
delivered phi, as FLAIL did.

## Tests

`src/tests/elliptic/test_elliptic_adapter.F90` (modes `test-elliptic-adapter-gnu`, `-fnl-nvf`) and
`test_elliptic_adapter_xfail.F90` (`test-elliptic-adapter-xfail-gnu`, a refused setup must stop). The solvers' own
verification (exactness, orders, face kinds, the James step, scaling) is ELISHA's:
[verification](https://szaghi.github.io/ELISHA/verification/).

## Performance

The applications' time with ELISHA against FLAIL (develop a9ddd29a), medooza, one node used exclusively, whole-run
wall time, the two executables interleaved (#136 S7). Measured before S9, with the adapter pinning FLAIL's V-cycle, the
host assembly and the CSR level operators (D9), so the solves did the same arithmetic as FLAIL's; ELISHA's speedups
that change results (the stencil level operators on OpenACC, the device assembly) are not taken.

CPU (gfortran 16.2, Open MPI 5.0.11; job 1370746, 3 runs each, mean in s). FLUME's cases are the regression inputs
with `it_max` and `time_max` times 10 (x10); PRISM's are the regression inputs as they are (the t0 solves, then 10
or 4 steps):

| Case | Solver | np | FLAIL | ELISHA |
|---|---|---|---|---|
| FLUME `selfgravity-star-amr`, x10 | multigrid, isolated (James step), AMR | 2 | 212.5 | 213.8 |
| | | 4 | 149.9 | 148.3 |
| FLUME `selfgravity-star`, x10 | FFT, isolated | 2 | 15.8 | 14.7 |
| | | 4 | 7.3 | 7.8 |
| FLUME `selfgravity-jeans`, x10 | FFT, periodic | 2 | 10.7 | 11.9 |
| | | 4 | 5.6 | 5.6 |
| PRISM `pic-open-t0` | t0 CG solves, free-space ghosts | 2 | 60.3 | 60.1 |
| PRISM `rmf-pec-t0` | t0 CG solves, PEC | 2 | 26.1 | 26.1 |

The PRISM rows are medians of 5 runs (job 1370765): both executables alternate between two levels (about 60 or 68 s,
26 or 31 s), which three runs (job 1370746) sampled unevenly. Every difference lies within that run-to-run spread.

FNL (nvfortran 26.9, A30; job 1370747, 3 runs each, mean in s; the GPU A/B of every regression case is bitwise, these
cases included):

| Case | Solver | np | FLAIL | ELISHA |
|---|---|---|---|---|
| FLUME `selfgravity-star-amr`, x10 | multigrid on the device, isolated (James step), AMR | 1 | 61.1 | 40.5 |
| | | 2 | 58.6 | 38.5 |
| FLUME `selfgravity-jeans`, x10 | cuFFT, periodic | 1 | 8.6 | 8.6 |
| | | 2 | 12.2 | 12.2 |
| PRISM `pic-open-t0` | t0 CG solves, free-space ghosts | 1 | 97.3 | 97.2 |
| | | 2 | 100.9 | 101.1 |
| PRISM `rmf-pec-t0` | t0 CG solves, PEC | 1 | 99.5 | 99.3 |
| | | 2 | 98.1 | 98.3 |

The FLUME multigrid run is 34 % faster on the A30 with the same results: ELISHA keeps the V-cycle's root on the device
(its audit C4, bitwise; FLAIL went through the host at every V-cycle), which the adapter takes because it changes no
result. ELISHA measures 0.65-0.68 of FLAIL's time on its isolated AMR solve alone.

**The symmetric V-cycle (#136 S9).** The same harness, S7's executables against S9's (jobs 1370779 CPU, 1370781
A30, 3 runs each, mean in s): fewer FCG iterations on AMR make the multigrid runs faster.

| Case | Backend | np | S7 (FLAIL's V-cycle) | S9 (symmetric) |
|---|---|---|---|---|
| FLUME `selfgravity-star-amr`, x10 | CPU | 2 | 214.4 | 193.3 |
| | CPU | 4 | 148.5 | 132.6 |
| | A30 | 1 | 38.1 | 36.5 |
| | A30 | 2 | 37.9 | 35.7 |
| FLUME `selfgravity-amr-stage`, x10 | A30 | 1 | 15.4 | 13.8 |
| | A30 | 2 | 21.7 | 19.3 |

The short CPU runs of `selfgravity-amr-stage` and `baro-jeans-box` (4 to 13 s) differ within their run-to-run spread.

**The device assembly (#136 S10).** S9's executables against S10's on the A30 (job 1370807, 3 runs each, mean in s):

| Case | np | S9 (host assembly) | S10 (device assembly) |
|---|---|---|---|
| FLUME `selfgravity-star-amr`, x10 | 1 | 36.6 | 36.0 |
| | 2 | 35.6 | 35.5 |
| FLUME `selfgravity-amr-stage`, x10 | 1 | 13.9 | 14.0 |
| | 2 | 19.4 | 19.4 |
| FLUME `baro-jeans-box`, x10 | 1 | 13.7 | 13.8 |
| | 2 | 19.1 | 19.2 |

Within 2 % either way: FLUME still hands the solver a host copy of the density and gets phi back on the host
(`solve_potential_gpu`), so the assembly moves only the right-hand side's and the energy's arithmetic to the device;
ELISHA's larger gain of the device assembly is for device-resident (`on_device`) solves.

The solvers' own timings and scaling (strong to 16 ranks, weak at 8, CPU and A30) are ELISHA's:
[performance](https://szaghi.github.io/ELISHA/guide/performance).
