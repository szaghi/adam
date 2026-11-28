# The elliptic adapter (ELISHA)

[ELISHA](https://github.com/szaghi/ELISHA) is ADAM's FLAIL extracted into a library: the spectral (FFT) solver for
uniform grids, periodic, with face kinds or isolated (the lattice Green's function), and the hierarchical
(multigrid-preconditioned FCG) solver for any 2:1 grid, with their device backends (cuFFT, OpenACC). ADAM's side is one
module, `src/lib/common/adam_elliptic_object.F90` ([#136](https://github.com/szaghi/adam/issues/136), D1), on the
pattern of the SELAH adapter (`adam_stepper_object`), the realm component `elliptic`. FLUME's self-gravity and PRISM's
t0 solves use it; FLAIL's library stays until #136 S6 deletes it. Applications `use adam_elliptic_object`, never
`elisha`.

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
assembly). `setup` therefore always passes the V-cycle (`ELISHA_VCYCLE_ADAM`), the assembly (`ELISHA_ASSEMBLY_HOST`)
and the level operators (`ELISHA_OPERATOR_CSR`, on OpenACC too): the settings under which ELISHA is bitwise FLAIL's.
ELISHA's OpenACC default, the stencil form of the level operators (10-15 % faster per its notes), differs from FLAIL
FNL at round-off on AMR (1e-16 to 2e-15 in phi; CSR bitwise, medooza jobs 1370720, 1370721): adopting it is a results
change, like the symmetric V-cycle and the device assembly.
Changing one is a results change with its own golden refresh (#136 S9, S10). `test_elliptic_adapter` checks that
ELISHA's own default V-cycle gives a different result on AMR, so a rename or a moved default fails the test first.

## Errors and non-convergence (D3, D11)

A refused setup or solve stops every rank with `<context>: ELISHA_ERR_<NAME>: <ELISHA's text>`; the context is the
client's input key and its value when given (`[gravity].(poisson_solver) = fft: ELISHA_ERR_MESH_LEVELS: ...`), and the
scripts match the code names, never the prose. An iterative solve that stops above its tolerance
(`ELISHA_ERR_NOT_CONVERGED`) is a warning on rank 0 with the iterations and the residual, and the run goes on with the
delivered phi, as FLAIL did.

## Tests

`src/tests/elliptic/test_elliptic_adapter.F90` (modes `test-elliptic-adapter-gnu`, `-gnu-debug`, `-fnl-nvf`) runs
FLAIL's facade and the adapter on the same realms and compares phi on every cell, the energy and the iterations,
bitwise: periodic uniform and AMR with a regrid, D(G) with face kinds, AMR with boundary values, AMR 2-D, the
hierarchical path forced on a uniform grid, isolated uniform and AMR (the James step); then D9 (ELISHA's own default
V-cycle gives a different phi on AMR) and D11 (one FCG iteration warns and returns phi).
`test_elliptic_adapter_xfail.F90` (`test-elliptic-adapter-xfail-gnu`): the spectral path on AMR must stop with
`ELISHA_ERR_MESH_LEVELS`. The solvers' own verification (exactness, orders, face kinds, the James step, scaling) is
ELISHA's: [verification](https://szaghi.github.io/ELISHA/verification/).
