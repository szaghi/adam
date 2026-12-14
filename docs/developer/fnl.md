# FNL library (GPU)

The FNL backend is ADAM's GPU layer, built on the [FUNDAL](https://github.com/szaghi/FUNDAL) device-memory library. The
same sources compile as OpenACC with nvfortran (`*-fnl-nvf` modes) or as OpenMP target offloading with amdflang
(`*-fnl-omp-amd` modes, `DEV_OMP`): every kernel carries an `!$acc` directive and its `!$omp` twin. Each mode also
defines the device macro of [HERALD](https://github.com/szaghi/HERALD), the MPI handler, next to FUNDAL's: `HERALD_OAC`
with `DEV_OAC`, `HERALD_OMP` with `DEV_OMP`, `HERALD_HIP` with `DEV_HIP`
([#158](https://github.com/szaghi/adam/issues/158)), so that HERALD binds the rank to its device with the same runtime.

Every subsystem has two parts: a **wrapper object** holding the device arrays, and a **kernel module** with the device
routines. The wrappers are plain types, not extensions of the common classes (the Poisson solvers excepted). Each is a
component of the application's FNL type, initialised from the realm's common objects passed as arguments. Equations,
coefficients and data structures are defined once in `src/lib/common` ([library objects](./library)) and mirrored to
the device.

`use adam_fnl_library` exposes the FNL API together with `adam_common_library` and `adam_fnl_device` (the
exceptions are listed in the [module summary](#module-summary)).

## Program-scope singletons

The FNL backend has no singleton of its own: its handler is `mpih` (`adam_mpih_global`), HERALD's `mpih_object`, as on
the CPU ([#158](https://github.com/szaghi/adam/issues/158) merged the former `mpih_fnl` into it). The device is bound
once per process: the forest calls the realm hook `initialize_process_context` once, before any realm, and the FNL
backends override it with `bind_device(verbose)` (`adam_fnl_device`, no module state). It initializes `mpih` with the
device (`do_device_init=.true.`), or binds through `mpih%device%initialize` when `mpih` is already up (a test
driver): HERALD's `initialize` is once-only and would ignore a late device request. HERALD binds device
`mod(node rank, devices)` and counts the ranks sharing it (`mpih%device%sharers`, the divisor of the block budget);
then FUNDAL's `dev_init(local_rank=mpih%node_myrank)` fills the state FUNDAL's data layer reads (`mydev`, the default
device of `dev_alloc`/`dev_free`) and binds the same device: the run stops if the two disagree. The block budget keeps
FUNDAL's `dev_memory_total`; one log line per rank prints both binders' devices and memories. `finalize_mpi_forest`
finalizes `mpih` (and MPI, which `mpih` started). The other FNL objects are components of the application's FNL type, one set per realm, initialised after the common
initialisation from the realm's own objects (PRISM, `adam_prism_fnl_object.F90`):

```fortran
call self%prism_common_object%initialize(filename=filename, memory_avail=memory_avail_, verbose=.true.)
call self%field_fnl%initialize(grid=self%adam%grid, field=self%adam%field, maps=self%adam%maps, verbose=.true.)
call self%ib_fnl%initialize(grid=self%adam%grid, field=self%adam%field, ib=self%ib)
```

The time integrator is not among them: the realm builds it (`ts`, SELAH's stepper on the device fields, see
[Runge-Kutta integration](#runge-kutta-integration)).

Application FNL objects follow the same pattern (PRISM's `coil_fnl`, `pic_fnl`, `pml_fnl`). The WENO reconstruction
needs no helper: SETH's kernels have compile-time coefficients ([#139](https://github.com/szaghi/adam/issues/139)).

## Design and memory model

### CPU and GPU array layout

The common library stores fields with the variable index fastest; on the device the block index moves to the front,
so threads mapped to adjacent blocks read adjacent memory:

```
CPU:  q_cpu(nv, ni, nj, nk, nb)   — stride-1 on nv
GPU:  q_gpu(nb, ni, nj, nk, nv)   — blocks contiguous
```

The device state arrays (`q_gpu`, `dq_gpu`, …) belong to the application's FNL type (e.g. `flume_fnl_object%q_gpu`);
`field_fnl%initialize(..., q_gpu=)` can allocate one in this layout. The application transposes between layouts with
FUNDAL's buffered transposed copies (`dev_memcpy_to_device(..., ij=[1,5], buf=)`) or with the device kernels
`pack_blocks_transposed_dev` / `unpack_blocks_transposed_dev` of `adam_fnl_field_kernels`. The staging buffer of a
buffered copy must have the destination's extent; otherwise nvfortran makes a host copy-in temporary and the copy
fails (use `dev_assign_to_device(..., ij=[1,5])` instead). The transposition happens only at I/O and AMR updates;
time integration uses the device layout alone.

### FUNDAL integration

| Utility | Purpose |
|---------|---------|
| `dev_alloc` | Allocate a device array |
| `dev_assign_to_device` | Copy a host array to the device |
| `dev_memcpy_to_device` | Raw copy to the device |
| `DEVICEVAR(array)` macro | Mark an array as device-resident (no implicit copy) |

`DEVICEVAR` is defined in `fundal.H` and used at the top of every kernel file: it tells the compiler that the array
lives on the device, so the OpenACC runtime inserts no host copy.

### Device code that the OpenMP-offload compilers must also take

Every kernel carries `!$acc` and `!$omp` directives alike, and the OpenMP twin is built by other compilers (AMD flang
on the MI300X). Two rules come from that port ([#157](https://github.com/szaghi/adam/issues/157), Giacomo Rossi):

- **No array constructor with variable elements in device code.** flang (AMD AFAR drop 23.2.1) lowers
  `base = [i, j, k]` through a heap temporary: on the device, a `malloc`/`free` of the OpenMP device runtime, whose
  heap is global and serialised by atomics. One such line in the seam fill's MP bound (`seam_mp_bound`) made the
  MI300X 2:1 ghost fill 7.8 times slower than the H100's; one in `compute_eigenvectors` doubled the face-flux kernel.
  nvfortran allocates nothing for the same line, so NVIDIA timings never show it. Assign the elements one by one
  (`base(1) = i ; base(2) = j ; base(3) = k`): the same values, bitwise. Constructors of literals and named constants
  (`[IA_U, IA_V, IA_W]`) are folded and pass. `src/tests/lint/check-device-array-constructors.sh`, run first by the
  FLUME and PRISM regression suites, rejects the variable form in procedures with `!$acc routine` or
  `!$omp declare target` and in the loop nests of kernel directives.
- **No call to an internal procedure (a `contains` of a program or procedure) from a target region**: flang does not
  lower it (`'fir.call' op using value defined outside the region`). Device routines live in modules.
- **No `private` array in a target region: the per-thread work goes in a device routine.** flang maps every array of a
  `private` or `firstprivate` clause of a target region to and from the host at each launch (a synchronous
  device-to-host copy per array, 20 to 270 µs; LCOMPILER-3473) and keeps it in scratch; a local of a `!$omp declare
  target` / `!$acc routine seq` module procedure costs nothing per launch and lives in registers where its bounds are
  constant. The FLUME face kernels follow this since [#175](https://github.com/szaghi/adam/issues/175): the per-face
  body is `face_flux_point_s<N>` / `riemann_face_point_s<N>` (one instance per stencil width, named through cpp macros
  in the agnostic includes), the kernels hold only scalars; measured on the MI355X: the Euler WENO-5 flux-splitting
  kernel from 2432 B of stack per thread to none and from 100.8 to 13.0 ms per step on the Couette profile, the step
  of the 8.1e7-cell window 0.81 → 0.20 s, bitwise. Keep the `private` clause for scalars only.
- **Direction-indexed private arrays want a compile-time direction.** A face routine that reads `qa(IA_U+d-1)` or the
  frame order `pv(:)` of the direction `d` indexes its private arrays with a run-time value, which keeps them in
  scratch. Since [#175](https://github.com/szaghi/adam/issues/175) step 2.3 the flux-splitting routines of the FLUME
  libraries (`compute_face_split_fluxes` and the MHD ones) are dispatchers: `select case(d)` on the launch-uniform
  kernel argument, each case calling the `_d` body with a literal, so the inlined body sees a constant. Measured on the
  MI355X with the inlined device link: the Euler WENO-5 flux-splitting kernel 2432 → 1152 B of stack and 263 → 212
  VGPRs, the width-10 one off the 512-VGPR ceiling (340), face kernels 0.68, the step 0.75 to 0.82. The interpolation
  routines of the `weno-riemann` path keep the run-time `d`: dispatched the same way, the HLLC kernel went to 350 VGPRs
  (half the occupancy) and 1.16 of its time, since its Riemann solver still takes the run-time direction.

### Device heap temporaries of nvfortran

nvfortran 26.9 also allocates on the device heap, for other statements than flang's
([#184](https://github.com/szaghi/adam/issues/184)): on the A30 build (CUDA 12.9, cc80) and on the workstation's
(CUDA 13.3, sm_89), with device link-time optimisation or without, two patterns of conforming code become a
`malloc`/`free` pair per thread, serialised by the device heap:

- **A whole array assigned from one of its own elements**, `alpha = alpha(1)`. Keep the value in a scalar
  (`a1 = max(a1, ...)`, then `alpha = a1`).
- **An array expression as the actual argument of an array dummy**, `f(q + d)`, `sq(a(:,0) - a(:,l))`. Compute it
  into a fixed-size local array and pass that. An automatic local array (`qt(n)`, `n` a dummy) is itself a heap
  array; for a dummy of run-time extent, read the expression component by component in the callee.

A non-contiguous section passed to an explicit-shape dummy is copied in and out, and through the heap when its shape
is not fixed at compile time (an `nv x nv` block of a larger array, a strided `dev(:,i,:)`: RUTH's device verification);
pass contiguous data. Contiguous sections, array-valued function results, `max(array, scalar)` and array constructors
allocate nothing with nvfortran (the reproducer of #184). In the sharp closure's MR-WENO extrapolation one such argument made
the finish 84 times slower ([#178](https://github.com/szaghi/adam/issues/178)). Which statements the compiler lowers
through the heap cannot be read from the source, so the check reads the device code:
`src/tests/lint/check-device-heap-calls.sh <executable>` extracts every device ELF (`cuobjdump -xelf all`),
disassembles it (`nvdisasm`) and fails on any call to `malloc` or `free` (or through a register), listing the device
function and the source line (the `-gpu=lto` builds carry the line table; an `.INC` line is reported under the parent
`.F90` name with the `.INC`'s own number). The FLUME and PRISM regression suites run it on their FNL executables after the build
(`run.sh fnl`).

### IB solid masking

Kernels that modify field variables skip the cells inside a solid (`phi_gpu(b,i,j,k,all_solids) < 0`), tested in the
innermost loop.

## Field

### `adam_fnl_field_object`

A plain type, initialised from the realm's `grid`, `field` and `maps`. It holds the device geometry and maps (its
`maps` component is a `maps_fnl_object`) and the device ghost exchange.

| Device array | Shape | Purpose |
|--------------|-------|---------|
| `x_cell_gpu`, `y_cell_gpu`, `z_cell_gpu` | `(nb, 1-ngc:ni+ngc)` per axis | Cell centroid coordinates |
| `dxyz_gpu` | `(nb, 3)` | Block spacing |
| `fec_1_6_array_gpu` | `(26)` | Face/edge/corner codes 1–26 → boundary faces 1–6 |

| Method | Purpose |
|--------|---------|
| `initialize(grid, field, maps[, nv_aux][, q_gpu][, verbose])` | Allocate the device arrays (and `q_gpu(nb,…,nv)` when passed) |
| `copy_cpu_gpu` | Copy the coordinates and maps to the device |
| `reduce_ghost_local_gpu`, `reduce_ghost_mpi_gpu` | Fold deposited ghosts back onto their owner cells, locally and across ranks |
| `update_ghost_local_gpu` | Intra-rank ghost update on the device |
| `update_ghost_mpi_gpu` | Pack on the device, MPI exchange, unpack on the device |
| `compute_q_gradient(b, ivar, dx, dy, dz, q_gpu, gradient)` | AMR criterion `max|∇q|/|q|` over block `b` |

`initialize`, `copy_cpu_gpu`, `update_ghost_mpi_gpu` and `compute_q_gradient` take the realm's CPU
`grid`/`field`/`maps` (and the per-rank `comm_map_*_ptr_ghost`) as arguments, so a multi-realm caller always
exchanges with its own decomposition.

### GPU-direct ghost exchange

`update_ghost_mpi_gpu` posts `MPI_Isend`/`MPI_Irecv` directly on the device ghost buffers and waits with
`MPI_Waitall`, with no global barrier before or after (removed 2026-11-25: after the wait the rank's buffers are done,
and MPI's non-overtaking rule matches every message to the receive of its own exchange; a rank with no message posts
nothing, so the exchange is not collective). The CPU exchange (`update_ghost_mpi`) keeps one barrier before its posts
([#161](https://github.com/szaghi/adam/issues/161)): over shared memory its messages go by rendezvous, which advances
only while both ranks are inside MPI, and without the barrier the CPU channel was 9-20 % slower per step. It posts on the device ghost buffers (`send_buffer_ghost_gpu`,
`recv_buffer_ghost_gpu`), which lets CUDA-aware MPI use GPUDirect RDMA. There is no host-staging fallback. Measured with `ucx_perftest` (33 MB,
[performance](/applications/flume/performance#another-machine-h100-nodes-with-gpudirect-rdma)): GPU to GPU between nodes
52.4 GB/s on ESA SpaceHPC (H100, GPUDirect RDMA through dma-buf), 1.5 GB/s on medooza (A30, no GPUDirect RDMA: UCX
stages the buffers through host memory). How fast the local fill moves its data against the GPU's copy rate, and what a
structured (slab) fill would gain, is measured in the [ghost-fill benchmark](/developer/ghost-fill-benchmark). On the WSL2
development box this path aborts with two or more ranks unless UCX is forced eager (`UCX_RNDV_THRESH=inf`); that
setting is WSL-only and a regression on a cluster. Details: [GPU5](/cookbook/gpu#gpu5-run-on-a-development-box-with-wsl2-not-on-a-cluster).

### `adam_fnl_field_kernels`

All routines carry `!$acc parallel loop independent` and `DEVICEVAR` on every device argument.

| Kernel | Purpose |
|--------|---------|
| `compute_q_gradient_dev` | Centred gradient magnitude, `reduction(max:)` |
| `compute_normL2_residuals_dev` | L2 norm `√(Σ dq²)` per variable, `reduction(+:)` |
| `copy_transpose_gpu_cpu_dev` | Transpose `(nb,ni,nj,nk,nv)` → `(nv,ni,nj,nk,nb)` on the device |
| `pack_blocks_transposed_dev`, `unpack_blocks_transposed_dev` | Layout transposition of the state |
| `populate_send_buffer_ghost_gpu_dev` | Pack ghosts into the MPI send buffer: copies, fine → coarse restrictions, coarse → fine seam interpolations; with the density guard on, a first kernel computes the guard's part once per fine ghost, at the cell's density row ([#157](https://github.com/szaghi/adam/issues/157) B3) |
| `receive_recv_buffer_ghost_gpu_dev` | Unpack the MPI receive buffer into ghosts |
| `update_ghost_local_gpu_dev` | Intra-rank block-to-block ghost update over a row map: copies, fine → coarse restrictions (mean, 6-point Lagrange, WENO) and coarse → fine seam interpolations; with the density guard on, a first kernel computes the guard's part once per fine ghost, then the guarded fill; with the guard off, a fill without the guard's code ([#157](https://github.com/szaghi/adam/issues/157)). The local fill passes it the heavy rows only |
| `update_ghost_local_copy_gpu_dev` | The local fill's copy rows ([#157](https://github.com/szaghi/adam/issues/157) C4): four int32 per row, `[b_src, l_src, b_dst, l_dst]`, `l` the 1-based linear index of the cell in its block, ghosts included, i fastest ([#173](https://github.com/szaghi/adam/issues/173); (i, j, k) recovered by division with the block's extents, which the maps keep and the caller checks against the field's shape), sorted with the receiving block fastest; one thread per (variable, row) |
| `seam_guard_density_gpu_dev`, `seam_guard_value_gpu_dev` | The density guard of the seam fill ([#101](https://github.com/szaghi/adam/issues/101)) in two parts, device twins of the CPU's `seam_guard_prepare` and `seam_guard_value`: the interpolated density of a fine ghost clamped to its bound (once per ghost), then its application to one variable |

## WENO reconstruction

The FNL library holds no WENO code: the device kernels of FLUME and RIPPLE call [SETH](https://github.com/szaghi/SETH)'s
WENO kernels, `acc routine seq` and `omp declare target` with compile-time coefficients, so no table is mirrored on the
device and no table argument crosses a kernel boundary ([#139](https://github.com/szaghi/adam/issues/139)). FLUME's face
kernels are one per stencil width (`..._s<N>_dev`, S a named constant), each calling SETH's kernel of that width
(`seth_weno<2S-1>_js`, `_interp_wr`); RIPPLE calls the library's run-time dispatcher `weno_reconstruct`. The former
`adam_fnl_weno_object` (the coefficient mirror and the unused ROR tables), `adam_fnl_weno_kernels` and
`adam_fnl_weno_width_kernels` were deleted in S6; on the device SETH's kernels were measured bitwise equal to them
(nvfortran 26.9) before the swap.

## Runge-Kutta integration

Every FNL backend (FLUME, PRISM, RIPPLE) integrates with [SELAH](https://github.com/szaghi/SELAH)'s device build through
the library adapter `adam_stepper_object` ([#132](https://github.com/szaghi/adam/issues/132), phases 3-5; ADAM's own
device integrator, `adam_fnl_rk_object` and its kernels, was deleted in phase 6): the application sets
`selah_layout = LAYOUT_V_LAST` before the realm initializes, and the realm builds `ts` on the `(b, i, j, k, v)` device
fields (`q_gpu`, `dq_gpu`, `phi_gpu`). The registers are device memory, zeroed at
allocation; the stage state, the residual register and the scratch registers are device pointers the FNL kernels take. The residual of a stage goes into `dq_gpu` (the per-stage reflux corrects it there) and
`ts%set_rhs` copies it into the residual register with SELAH's copy kernel. SELAH's kernels sum the stages in the order
of the deleted ADAM kernels, so FLUME FNL is bitwise the integration it replaced (every regression case and the #132 overlays,
A/B on an A30), except the step residual in the solid cells, now 0 ([#128](https://github.com/szaghi/adam/issues/128)
D4). The end_of_step seam ghosts reach each stage state through `seam_ghosts_to_state_dev` (#132 rule 1).

## Immersed boundary method

### `adam_fnl_ib_object`

A plain type, initialised from the realm's `grid`, `field` and `ib`. It holds the signed distance `phi_gpu` and runs
the eikonal wall enforcement. Sign convention: `phi < 0` inside the solid, `phi > 0` in the fluid.

| Device array | Shape | Purpose |
|--------------|-------|---------|
| `phi_gpu` | `(nb, ni, nj, nk, n_solids+1)` | Signed distance; the last slice is the union of all solids |
| `q_bcs_vars_gpu` | `(:,:)` | Wall state variables per solid |

| Method | Purpose |
|--------|---------|
| `initialize(grid, field, ib)` | Allocate `phi_gpu` and `q_bcs_vars_gpu`; copy the wall data to the device |
| `evolve_eikonal(dxyz_gpu, dq_gpu, q_gpu)` | Advance the eikonal extrapolation inside the solid; `dxyz_gpu` passed by the caller (`field_fnl%dxyz_gpu`) |
| `invert_eikonal(q_gpu)` | Wall condition at the surface: `BCS_VISCOUS` reverses the velocity, `BCS_EULER` reflects its normal component `u → u − 2(u·n̂)n̂` |

### `adam_fnl_ib_kernels`

| Kernel | Purpose |
|--------|---------|
| `compute_phi_analytical_sphere_dev` | `φ = −(‖x − xc‖ − R)` |
| `compute_phi_all_solids_dev` | `φ_all = max(φ₁, …, φ_ns)` |
| `compute_eikonal_dq_phi_dev` | `dq = |n_x|·Δq_x + |n_y|·Δq_y + |n_z|·Δq_z` inside the solid |
| `evolve_eikonal_q_phi_dev` | `q -= dq` inside the solid |
| `invert_eikonal_q_phi_dev` | Momentum reflection at the surface |
| `move_phi_dev`, `reduce_cell_order_phi_dev` | Level-set advection and order reduction near solids; used by no maintained application |


### `adam_fnl_ib_points_object`

The device twin of the sharp closure's point sets (#178 4.1; `adam_ib_points_object` in the
[library](./library#adam-ib-points-object)): the lists uploaded after every build of $\phi$ (`copy_phi_gpu`), each
device array at least one element long (a rank without ghost points or remote nodes passes them to no kernel), and the
gather of the remote cloud nodes (device pack, host `MPI_ALLTOALLV`, device buffer). FLUME's fill and scatter kernels
are in `adam_flume_fnl_silw_kernels`; the positivity factors and the time step mask the solid cells out under the sharp
closure (`ns`, the all-solids slot of `phi_gpu`, 0 without the mask), as the CPU kernels' `ib_phi`.

## Communication maps

### `adam_fnl_maps_object`

A plain type, the `maps` component of `field_fnl_object`, initialised from the realm's `maps`. It mirrors the
communication tables to the device, so ghost packing and unpacking need no CPU staging.

| Device array | Columns | Content |
|--------------|---------|---------|
| `local_map_ghost_cell_gpu` | 10 | `(b_src, b_dst, i_src, j_src, k_src, i_dst, j_dst, k_dst, mode, meta)` |
| `local_map_ghost_heavy_gpu` | 10 | The rows of `local_map_ghost_cell_gpu` with `mode` 8 or 4, in its order: the local fill's first launch (null if none) |
| `local_map_ghost_copy_gpu` | 4 (int32) | The `mode = 1` rows, `[b_src, ijk_src, b_dst, ijk_dst]`, sorted by destination cell then block: the local fill's second launch (null if none) |
| `local_map_ghost_cell_prol_gpu` | — | The `mode = 4` rows of `local_map_ghost_heavy_gpu` (null if none) |
| `seam_rho_gpu` | — | Scratch of the local fill, one value per heavy row: the clamped density of each `mode = 4` row (the guard's part, once per fine ghost) |
| `comm_map_send_ghost_cell_gpu` | 8 | `(b_src, i, j, k, v, buf_idx, mode, meta)`, one row per cell and variable, the variables of a cell contiguous and in order |
| `comm_map_send_density_rows_gpu` | — | The density rows of the `mode = 4` cells of the send map (null if none or the guard is off) |
| `seam_rho_send_gpu` | — | Scratch of the pack, one value per row: the clamped density at those rows |
| `comm_map_recv_ghost_cell_gpu` | 6 | `(buf_idx, b_dst, i, j, k, v_offset)` |
| `send_buffer_ghost_gpu`, `recv_buffer_ghost_gpu` | — | Packed MPI buffers |
| `local_map_bc_crown_gpu` | — | Boundary-condition crown map |
| `seam_mpi_send_cell_gpu`, `seam_mpi_recv_cell_gpu` | 7, 5 | Cross-rank inter-realm seam rows: send `[rank, b, i, j, k, kind, meta]`, receive `[rank, b, i, j, k]` (issues #40, #52) |
| `seam_mpi_send_rho_gpu` | — | Scratch of the seam pack, one value per send row: the clamped density of each `kind = 4` row (the guard's part, once per fine ghost); allocated with the rows at `copy_cpu_gpu`, not per pack |

`mode = 1`: one-to-one cells (same level); `mode = 8`: fine → coarse restriction at an AMR interface (the mean of the
2×2×2 fine cells, or the 6-point Lagrange or WENO restriction coded in `meta`); `mode = 4`: coarse → fine interpolation
of the seam ghost (regime of `[amr] seam_ghost_fill`, anchor and octant packed in `meta`). The local fill runs two
launches over two device copies of these rows, both derived from the CPU map at `copy_cpu_gpu` (#157 C4): the heavy rows
in the order of the map build (the children of a coarse anchor stay neighbours and share their footprints in the
caches), then the copy rows packed and sorted with the receiving block fastest (consecutive threads write consecutive
memory of the block-fastest field): the copies 4x faster, the tricubic 2:1 fill 34 % on an A30
([ghost-fill benchmark](/developer/ghost-fill-benchmark#applied-the-copy-rows-in-their-own-launch)). The rows never
overlap (each writes its own ghost from real cells, #22 F1), so the split and the order change no value. The full map
stays on the device for `reduce_ghost_local_gpu_dev` (uniform grids only). The copy rows name a cell by its block and
its linear index in the block (int32, [#173](https://github.com/szaghi/adam/issues/173)): `maps_fnl_object%copy_cpu_gpu`
takes the block's cells and ghosts (`nijk`, `ngc`) and keeps the extents, and the upload stops only on blocks of more than
2^31 cells (ghosts included) or more than 2^31 blocks. Until #173 each index was packed in 10 bits, which capped a block
at 508 cells per side (with 3 ghosts) and stopped #168's 2-D step at `m` = 54.

| Method | Purpose |
|--------|---------|
| `initialize(maps)` | Initialise and call `copy_cpu_gpu` |
| `copy_cpu_gpu(verbose)` | Copy every map to the device (`dev_assign_to_device`) |

## Finite difference/volume operators

The device operators are [GIDEON](https://github.com/szaghi/GIDEON)'s (#159): every kernel is `pure` with
`!$acc routine seq`, called from inside the parallel regions on private contiguous stencils gathered by the kernel
(`gideon_fd_curl_c(order, vy_x, vz_x, vx_y, vz_y, vx_z, vy_z, dxyz, c)`, `gideon_fd_gradient_c`,
`gideon_fd_divergence_c`, `gideon_fd_d1_c`, `gideon_fd_face_c`, `gideon_fv_face_c`). The window is the caller's: pass the
section `(1-s:1+s)` of a stencil buffer declared `(1-GIDEON_S_MAX:1+GIDEON_S_MAX)`, never the whole buffer. PRISM's
boundary closures read single coefficients at a run-time half stencil from `FD_D1(m,s)` and `FV_FACE(m,s)`
(`!$acc declare copyin` in GIDEON). See the [library page](./library.md#the-fd-fv-operators-gideon).

## Turbulence

### `adam_fnl_turbulence_kernels`

Device twins of `adam_turbulence_kernels` ([library objects](./library#adam-turbulence-object-adam-turbulence-library-adam-turbulence-kernels)):
`compute_mu_t_vreman_dev`, `compute_mu_t_wale_dev`, `compute_mu_t_sigma_dev`, on transposed arrays `(b, i, j, k, v)`.
They call the pointwise models of `adam_turbulence_library`; the body is `adam_fnl_turbulence_body.INC`.

## Poisson solvers

The device solvers are ELISHA's (`elisha_spectral_solver_cufft_object`, `elisha_hierarchical_solver_oac_object`):
FLUME's FNL backend and PRISM's take them through `elliptic%use_device_backend` (FNL builds with cuFFT); see
[the elliptic adapter](./elliptic) and [ELISHA's device backends](https://szaghi.github.io/ELISHA/). ADAM's own
device twins (`adam_fnl_poisson_fft_object`, `adam_fnl_poisson_mg_object`) were deleted with FLAIL (#136).

## Device binding

### `adam_fnl_device`

```fortran
call bind_device(verbose=verbose) ! once per process, collective on the node
```

The binding described in [Program-scope singletons](#program-scope-singletons): HERALD's (`mpih%device`), then FUNDAL's
`dev_init`, checked equal. FUNDAL's own MPI handler (`fundal_mpih_object`) is no longer used
([#158](https://github.com/szaghi/adam/issues/158)).

## Module summary

| Module | Role | Extends |
|--------|------|---------|
| `adam_fnl_library` | Aggregate entry point | — |
| `adam_fnl_field_object` | Device geometry, maps, ghost exchange | — |
| `adam_fnl_field_kernels` | Gradient, L2 norm, ghost pack/unpack, transposition | — |
| `adam_fnl_ib_object` | Signed distance and eikonal wall condition | — |
| `adam_fnl_ib_kernels` | Eikonal evolution, sphere distance, momentum inversion | — |
| `adam_fnl_maps_object` | Communication tables and MPI buffers | — |
| `adam_fnl_turbulence_kernels` | Subgrid-scale eddy viscosity | — |
| `adam_fnl_device` | `bind_device`: the device binding of the process (HERALD, then FUNDAL) | — |
