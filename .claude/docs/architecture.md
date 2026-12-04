# ADAM Architecture Reference

Comprehensive reference for class hierarchy, object ownership, key types, library structure, and design patterns.

---

## Inheritance Hierarchy

```
src/lib/common/  (CPU base layer)
├── mpih_object        (HERALD's type, #158)
├── grid_object
├── field_object
├── maps_object
├── tree_object  ←─ tree_node_object, tree_bucket_object
├── weno_object
├── stepper_object (ADAM's `[runge_kutta]` scheme on a SELAH stepper, #132; the only time integrator)
├── ib_object    ←─ analytical_sphere_object, analytical_rectangle_object
├── io_object
├── amr_object
├── adam_object  (owns: grid, tree, field, maps as VALUE components — issue #10 Step 1; b40dc451)
├── realm_object (formerly equation_object — issue #10 Step 6 rename, 356cac46; owns: adam, io, amr, ib, ts, weno, elliptic, slices)
└── forest_object (behavior-only orchestrator over realm(:) — issue #10 Step 6 Phase C, 2d74fb6d + a294681a)

src/lib/fnl/  (OpenACC GPU backend)
├── field_fnl_object  (composite, wraps field_object data on GPU)
├── ib_fnl_object     (composite, GPU phi and BC vars)
    (no GPU RK object: `stepper_object` keeps SELAH's registers on the device itself)

src/app/nasto/  (Navier-Stokes solver)
├── nasto_common_object   (standalone, does NOT extend realm_object)
│   ├── nasto_cpu_object  extends nasto_common_object
│   ├── nasto_nvf_object  extends nasto_common_object  [CUDA Fortran]
│   ├── nasto_gmp_object  extends nasto_common_object  [OpenMP offload]
│   └── nasto_fnl_object  extends nasto_common_object  [OpenACC]

src/app/prism/  (Maxwell equations solver)
├── prism_common_object   extends realm_object
│   ├── prism_cpu_object  extends prism_common_object
│   └── prism_fnl_object  extends prism_common_object  [OpenACC]

src/app/chase/
└── chase_common_object
    └── chase_cpu_object  extends chase_common_object
```

---

## Object Ownership (realm composition)

**Only one program-scope singleton exists:** `mpih` (`adam_mpih_global`, HERALD's `mpih_object`, re-exported by `adam_common_library` and by the convenience module `adam_globals`). #158 merged the FNL handler `mpih_fnl` into it: the FNL backends bind the device with `bind_device` (`adam_fnl_device`, stateless; HERALD's `mpih%device`, then FUNDAL's `dev_init`, checked equal), once per process from `initialize_process_context`. HERALD's `initialize` is once-only: a late `do_device_init=.true.` would be ignored, hence `bind_device` binds through `mpih%device%initialize` when `mpih` is already up.

The former `adam_{grid,field,maps,tree,weno,ib,rk}_global`, `adam_fnl_{field,ib,rk,weno}_global` and `adam_prism_fnl_{coil,fwlayer}_global` modules **were deleted** (issues #14/#15 and the FNL follow-up `b2cb77c5`). Every other object is a **per-realm component**:

| Where | Components |
|-------|-----------|
| `realm_object` | `io, amr, slices, elliptic, weno, ib, ts, adam` |
| `adam_object` (`self%adam`) | `grid, tree, field, maps` |
| app FNL type (e.g. `prism_fnl_object`) | `field_fnl, ib_fnl` (+ app-specific: `coil_fnl, pic_fnl, pml_fnl, …`); no WENO helper (SETH, #139) |

Rules:

- Library routines receive the objects they need **as arguments** (`update_ghost_local(grid=, maps=, q=)`, `ts%initialize(field=, grid=, ...)`, `ib%compute_phi(..., grid=, field=)`).
- Do not add new `*_global` modules or module-level mutable state: several realms coexist in one process (forest), and module state would be shared between them (PRISM's module-level `compute_fluxes_maxwell` pointer is a live example of that bug).
- FNL helpers are initialised **after** the common init, from the realm's own objects:

```fortran
! prism_fnl_object%initialize_process_context, once per process (the forest calls it before any realm)
call bind_device(verbose=verbose)
! prism_fnl_object%initialize_prism (adam_prism_fnl_object.F90), per realm
call self%prism_common_object%initialize(filename=filename, memory_avail=memory_avail_, verbose=.true.)
call self%field_fnl%initialize(grid=self%adam%grid, field=self%adam%field, maps=self%adam%maps, verbose=.true.)
call self%ib_fnl%initialize(grid=self%adam%grid, field=self%adam%field, ib=self%ib)
! no rk_fnl (deleted, #132): self%ts, initialized by the common layer, holds its registers on the device;
! no WENO helper: the WENO kernels are SETH's, compile-time coefficients (#139)
```

---

## Key Type Members

### `adam_object` (`src/lib/common/adam_adam_object.F90`)

`adam_object` owns `grid`, `tree`, `field`, `maps` as **value** components (issue #10 Step 1, `b40dc451`). The pointer-shim singletons that once aliased them were deleted; reach them as `self%adam%grid`, etc. (see "Object Ownership" above).

```fortran
type :: adam_object
   type(grid_object)  :: grid
   type(tree_object)  :: tree
   type(field_object) :: field
   type(maps_object)  :: maps
end type
```

### `realm_object` (`src/lib/common/adam_realm_object.F90`)

Renamed from `equation_object` in issue #10 Step 6 (commit `356cac46`). A **realm** has both *laws* (PDE, numerics, integrator, BCs) and *borders* (grid, tree, field, maps) — the name reflects the synthesis. Aggregator base class for per-realm solver state:

```fortran
type :: realm_object
   type(io_object)         :: io
   type(adam_object)       :: adam     ! owns grid/tree/field/maps as value components (Step 1)
   type(amr_object)        :: amr
   type(weno_object)       :: weno     ! issue #10 Step 2
   type(ib_object)         :: ib       ! issue #10 Step 2
   type(stepper_object)    :: ts       ! time integrator on SELAH (#132; replaced rk_object and the deleted
                                       ! blanesmoan/cfm/leapfrog components)
   type(slices_object)     :: slices
   type(elliptic_object)     :: elliptic     ! ELISHA's Poisson solvers through the adapter (issue #136; FLAIL until then)
   ! FDV scheme metadata (used by backend dispatch):
   character(:), allocatable :: fdv_scheme
   integer(I4P)              :: fdv_order, fdv_half_stencil, fdv_half_stencils(6)
   ! Forest-position context (set by forest%initialize_from_manifest before the
   ! realm's initialize_forest fires; consumed by realm-side forest TBPs):
   integer(I4P) :: realm_index   = 0_I4P
   integer(I4P) :: stage_active  = 0_I4P  ! 0 between steps; k while stepper stage k is open
   ! Scalar replica pointers (point into grid/field components):
   integer(I4P), pointer :: ngc, ni, nj, nk, nb, blocks_number, nv
   ! FDV operator procedure pointers (set at init by backend):
   procedure(compute_curl_interface),        pointer :: compute_curl
   procedure(compute_gradient_interface),    pointer :: compute_gradient
   procedure(compute_divergence_interface),  pointer :: compute_divergence
   procedure(compute_laplacian_interface),   pointer :: compute_laplacian
   procedure(compute_derivative1_interface), pointer :: compute_derivative1
   procedure(compute_derivative2_interface), pointer :: compute_derivative2
   procedure(compute_derivative4_interface), pointer :: compute_derivative4
contains
   ! Forest contract — `_forest`-suffixed TBPs the orchestrator dispatches.
   ! Default bodies are error_stop; every multi-realm participant overrides.
   ! Per-step contract (N=1 fast path uses advance_one_step_forest only):
   procedure, pass(self) :: initialize_process_context ! process-global MPI (+ device), forest calls it ONCE (#80 P3)
   procedure, pass(self), non_overridable :: initialize_forest ! per-realm init TEMPLATE (#80 P3): app implements hooks
   !   initialize_app_forest, restart_state_forest, initial_amr_iterations_forest, set_initial_state_forest,
   !   amr_update_initial_forest, rebalance_initial_forest, reset_time_forest, post_initial_state_forest
   procedure, pass(self) :: finalize_forest            ! per-realm shutdown
   procedure, pass(self) :: compute_local_dt_forest    ! report CFL dt → forest min-reduce
   procedure, pass(self) :: advance_one_step_forest    ! N=1 fast path: realm owns whole step
   procedure, pass(self) :: open_step_forest           ! N>1: per-step prologue
   procedure, pass(self) :: begin_stage_forest         ! N>1: open stage k; sets stage_active=k
   procedure, pass(self) :: end_stage_forest           ! N>1: residuals + assign for substage k
   procedure, pass(self) :: close_step_forest          ! N>1: per-step epilogue (clears stage_active)
   procedure, pass(self) :: fill_seam_from_peer_forest ! receive-side: copy peer interior → self ghosts
   procedure, pass(self) :: apply_reflux_to_stage_forest ! Berger-Colella reflux (α.r1 gates on stage==nrk)
   procedure, pass(self) :: stages_per_step_forest     ! report K (ts%stages())
   procedure, pass(self) :: coupling_descriptor_forest ! report (scheme_time, ts%scheme, nv) for β admissibility
   procedure, pass(self) :: is_done_forest             ! AND-reduced termination predicate
   procedure, pass(self) :: post_step_forest           ! per-step diagnostics / IO block
end type
```

### `forest_object` (`src/lib/common/adam_forest_object.F90`)

Added in issue #10 Step 6 Phase C (commits `2d74fb6d` + `a294681a`); extended through PRDs [#13](https://github.com/szaghi/adam/issues/13) (interface machinery A), [#16](https://github.com/szaghi/adam/issues/16) (α end-of-step barrier + asymmetric K), and [#18](https://github.com/szaghi/adam/issues/18) (β stage-coincident seam coupling). **Behavior-only orchestrator**: owns no derived-type state, receives an array of pointers to the realms, `type(realm_pointer), intent(inout) :: realm(:)` (element `is` is `realm(is)%ptr`), and orchestrates inter-realm operations via the `_forest`-suffixed TBPs above.

```fortran
type :: forest_object
   integer(I4P)               :: n = 0_I4P                 ! realm count
   type(flux_register_object) :: flux_register             ! Berger-Colella reflux register (α.r1: third axis = 1)
   ! NO derived-type-pointer components, ever (R1 of issue #10).
contains
   procedure, pass(self) :: initialize                 ! shared-INI: every realm reads the same file
   procedure, pass(self) :: initialize_from_manifest   ! manifest path: each realm reads its own INI
   procedure, pass(self) :: simulate                   ! entry: initialize → loop → finalize
   procedure, pass(self) :: simulate_from_manifest     ! entry: manifest variant
   procedure, pass(self) :: compute_global_dt          ! min-reduce realm(:)%compute_local_dt_forest + MPI_ALLREDUCE
   procedure, pass(self) :: evolve_one_step            ! one global timestep (Phase 0..5; per-seam α/β gating)
   procedure, pass(self) :: post_step                  ! iterate realm(:)%post_step_forest
   procedure, pass(self) :: is_done                    ! AND-reduce realm(:)%is_done_forest + MPI_ALLREDUCE
   procedure, pass(self) :: finalize                   ! sequence realm(:)%finalize_forest
   procedure, pass(self), private :: populate_inter_realm_topology  ! manifest → per-realm seam_local_* arrays
   procedure, pass(self), private :: check_beta_admissibility       ! enforce β contract on stage_coincident seams
   procedure, pass(self), private :: apply_reflux_corrections       ! dispatch realm(:)%apply_reflux_to_stage_forest
end type
```

`evolve_one_step` phase outline (N>1 path):

```
Phase 0 — open_step_forest      (per-realm prologue)
For k = 1..K_max:
  Phase 1 — begin_stage_forest  (per-realm, K-gated by k ≤ K_realm(is))
  Phase 2 — fill_seam_from_peer_forest  (per-seam, fires only for β seams)
  Phase 3 — end_stage_forest    (per-realm, K-gated)
            + flux_register%reduce_fine_sums + apply_reflux_corrections
Phase 4 — close_step_forest     (per-realm epilogue)
Phase 5 — fill_seam_from_peer_forest  (per-seam, fires only for α seams)
```

Each inter-realm seam carries a `coupling_cadence` (cached in `realm(is)%adam%maps%seam_local_cadence(p)`):

- `CADENCE_END_OF_STEP` (α default; AMReX `FillCoarsePatch` convention): mid-step peer ghosts are stale-by-one-step; one synchronized exchange at Phase 5. Admits asymmetric K. Cost: first-order seam coupling in time.
- `CADENCE_STAGE_COINCIDENT` (β; opt-in per seam): per-substage exchange at Phase 2. Admissibility (enforced by `check_beta_admissibility` at init): same `scheme_time`, `rk_scheme`, `physics%nv`, K on both endpoints. Mismatch → `error_stop`, no silent downgrade. Recovers single-realm bit-equivalence when admissible.

Driver pattern (manifest path, e.g. `src/app/prism/cpu/adam_prism_cpu.F90`):

```fortran
type(prism_cpu_object), allocatable, target :: realm(:)
type(realm_pointer),    allocatable         :: realm_pointers(:)
type(forest_object)                         :: forest
type(forest_manifest_t)                     :: manifest

if (is_forest_manifest(input_file_name)) then
   call read_forest_manifest(filename=input_file_name, manifest=manifest)
   allocate(realm(manifest%realms_number))
   call point_realms
   call forest%simulate_from_manifest(realm=realm_pointers, manifest=manifest)
else
   allocate(realm(1))                                    ! N=1 fast path
   call point_realms
   call forest%simulate(realm=realm_pointers, filename=input_file_name)
endif
contains
   subroutine point_realms
   integer :: i
   allocate(realm_pointers(size(realm)))
   do i = 1, size(realm)
      realm_pointers(i)%ptr => realm(i)                  ! monomorphic indexing: always the right element
   enddo
   endsubroutine point_realms
```

**Why pointers, not a polymorphic array** ([#96](https://github.com/szaghi/adam/issues/96)): nvfortran 25.11 and 26.9 can index a `class(realm_object) :: realm(:)` dummy with the declared type's stride (`storage_size(realm_object)`) instead of the dynamic one, so `realm(is)%foo(...)` runs on an address inside realm 1; which sites break depends on the optimizer and on type sizes (a dependency update moved it from `begin_stage_forest` to `stages_per_step_forest`), and component reads were hit too. The `associate` wrappers of `0062a237` patched sites one at a time; since #96 the forest never indexes a polymorphic array: the driver indexes its own monomorphic array to build the pointers, and the FNL forest objects contain no `pgf90_poly_element_addr` call. gfortran was never affected.

Tracked through:

| PRD | Scope | Status |
|---|---|---|
| [#10](https://github.com/szaghi/adam/issues/10) | Phase D inception — forest orchestrator design | shipped |
| [#13](https://github.com/szaghi/adam/issues/13) | Coarse-fine interface machinery (A/B/C) | A shipped; B & C deferred |
| [#16](https://github.com/szaghi/adam/issues/16) | α end-of-step barrier + asymmetric K | shipped (closed 2026-05-28) |
| [#18](https://github.com/szaghi/adam/issues/18) | β stage-coincident recovery + cross-config oracle | shipped (closed 2026-05-28) |

User-facing conceptual overview, manifest schema, and α/β cadence rationale are documented in `docs/concepts/forest.md` (the project VitePress site). Library-developer contract reference is in `docs/concepts/library.md` → "Forest orchestration (multi-realm)".

### `grid_object` (`src/lib/common/adam_grid_object.F90`)

```fortran
real(R8P)    :: domain_emin(3), domain_emax(3)    ! Domain bounding box
integer(I4P) :: ni, nj, nk                        ! Interior cells per block per direction
integer(I4P) :: ngc                               ! Ghost cell width (typ. 3 or 4)
integer(I4P) :: block_weight, weight_neighbor(26)
integer(I4P) :: bc_type(6)                        ! Face boundary condition types
logical      :: is_ijk_periodic(3)
logical      :: null_xyz(3)
real(R8P), allocatable :: block_dxyz(:,:)         ! [3, 0:MAX_REF_LEVELS]
real(R8P), allocatable :: cell_dxyz(:,:)
integer(I4P), allocatable :: nb_max(:)
real(R8P), allocatable :: lin_space_x(:,:), lin_space_y(:,:), lin_space_z(:,:)
```

### `field_object` (`src/lib/common/adam_field_object.F90`)

```fortran
integer(I4P) :: nv, nv_pic          ! Variable counts
integer(I4P) :: nb, blocks_number   ! Block capacity and actual count
integer(I4P) :: np                  ! Particles per block
! Morton-order block arrays:
integer(I8P), allocatable :: code(:)              ! [nb]
integer(I4P), allocatable :: coordinates(:,:)     ! [4, nb]  IJKL
real(R8P),    allocatable :: emin(:,:), emax(:,:) ! [3, nb]  block bounds
real(R8P),    allocatable :: dxyz(:,:)            ! [3, nb]  cell spacing
real(R8P),    allocatable :: x_cell(:,:), y_cell(:,:), z_cell(:,:)
! MPI:
integer(I4P), allocatable :: blocks_numbers(:), disp_count(:)
integer(I4P), allocatable :: refinements_needed(:), refinements_needed_all(:)
! Working storage:
real(R8P),    allocatable :: q_work(:,:,:,:,:)
real(R8P),    allocatable :: residuals(:)
! Scalar replicas (pointers into grid):
integer(I4P), pointer :: ngc, ni, nj, nk
```

### `weno_object` (`src/lib/common/adam_weno_object.F90`)

The `[weno]` configuration only; the kernels are SETH's (#139: every table, indicator and weight; `seth_weno<2S-1>_js*`).

```fortran
character(:), allocatable :: scheme            ! weno-u-1/3/5/7/9 (weno-c-* refused, #139 D6)
integer(I4P)              :: S                 ! Stencil half-width; order = 2S-1
character(:), allocatable :: weights           ! js (Jiang-Shu) or si (scale-invariant)
real(R8P)                 :: sigma             ! descaler switch: 0 js, 1 si
real(R8P)                 :: eps               ! regulariser, SETH_WENO_JS_EPS = 1e-6
```
Module procedures `weno_reconstruct`, `weno_reconstruct_wr`, `weno_reconstruct_interp_wr`: run-time dispatchers over
SETH's kernel of width S (RIPPLE); FLUME and PRISM call SETH per width from kernels compiled with S a constant.

### `ib_object` (`src/lib/common/adam_ib_object.F90`)

```fortran
integer(I4P)              :: solids_number
character(99), allocatable :: s_name(:), definition(:)
integer(I4P),  allocatable :: bc_type(:)           ! BCS_VISCOUS or BCS_EULER
real(R8P),     allocatable :: q(:,:)               ! BC variables
type(analytical_sphere_object),    allocatable :: sphere(:)
type(analytical_rectangle_object), allocatable :: rectangle(:)
integer(I4P)              :: n_eikonal             ! Eikonal pseudo-time steps
! Distance function (solids+1 for combined):
real(R8P), allocatable :: phi(:,:,:,:,:)           ! [solids+1, ni+2*ngc, nj+2*ngc, nk+2*ngc, nb]
```

### `stepper_object` (`src/lib/common/adam_stepper_object.F90`)

The realm's `ts`: ADAM's `[runge_kutta] scheme` (`runge-kutta-1/2/3`, `runge-kutta-ssp-11/22/33/54`,
`runge-kutta-yoshida`) mapped onto a SELAH scheme and storage form (`stepper_map`), and a SELAH `stepper` driven
through `begin_step` → `begin_stage(k)` → residual into `rhs_register()` → `end_stage(k)` → `finish_step`. SELAH owns
the tableaux, the stage states and the update; ADAM writes the residual. It replaced `rk_object`/`rk_fnl_object`
(#132 M7), and ADAM's leapfrog, Blanes-Moan and CFM integrators were deleted (PRISM refuses those `scheme_time`
values at initialization, pointing at SELAH). `scripts/check_time_separation.py` (CI) fails on any Runge-Kutta
combination written again in `src/app` or `src/lib`.

```fortran
character(:), allocatable      :: scheme, selah_scheme, form  ! ADAM name, SELAH scheme, SELAH storage form
type(stepper)                  :: st                          ! the SELAH stepper
real(R8P), pointer, contiguous :: regs(:,:,:,:,:,:)           ! registers (v, i, j, k, b, slot), FUNDAL-allocated
                                                              ! (device memory in a device build)
integer(I4P)                   :: nregs, nv, ni, nj, nk, ngc, nb
integer(I4P)                   :: layout                      ! (v, i, j, k, b) CPU or (b, i, j, k, v) FNL
```

Queries the apps use: `stages()`, `stage_state()`, `stage_time(k)`, `stage_weight(k)` (reflux),
`stage_euler_fraction(k)` (positivity limiter), `ssp_coefficient()`, `imag_axis_bound()`. PRISM's PML auxiliary
fields and its particles are SELAH companions of the same stepper (`prism_pml_stepper_object`, `pic_st`; #134 D5).

### `mpih_object` (HERALD, `src/third_party/HERALD/src/lib/herald_mpih_object.F90`, #158)

ADAM's own `adam_mpih_object` is deleted: `mpih` is an instance of HERALD's type (`use herald, only : mpih_object`).

```fortran
integer(I4P)              :: comm, node_comm         ! the handler's communicator, its node-local split
integer(I4P)              :: myrank, procs_number, node_myrank, node_procs_number
character(:), allocatable :: myrankstr
integer(I4P)              :: error
integer(I4P), allocatable :: req_send_recv(:)        ! (0:2*procs_number-1)
logical                   :: is_initialized, owns_mpi ! once-only initialize; finalize ends MPI only if owns_mpi
type(device_object)       :: device                  ! mydev, sharers, memory_total (device builds, #158 A3)
type(memory_object)       :: memory                  ! host budget: limit = min(MemTotal, cgroup), per_rank()
real(R8P)                 :: memory_avail            ! GiB: NOT the CPU block budget, use host_memory_avail()
```

### `field_fnl_object` (`src/lib/fnl/adam_fnl_field_object.F90`)

```fortran
type(maps_fnl_object) :: maps           ! GPU communication maps
! Device arrays (OpenACC device_resident):
integer(I4P), pointer :: fec_1_6_array_gpu(:) => null()
real(R8P),    pointer :: x_cell_gpu(:,:), y_cell_gpu(:,:), z_cell_gpu(:,:)
real(R8P),    pointer :: dxyz_gpu(:,:)
! Scalar replicas (point into the realm's CPU field_object):
integer(I4P), pointer :: ngc, ni, nj, nk, nb, blocks_number, nv
```

### `ib_fnl_object` (`src/lib/fnl/adam_fnl_ib_object.F90`)

```fortran
real(R8P), pointer :: q_bcs_vars_gpu(:,:)   ! BC variables on device
real(R8P), pointer :: phi_gpu(:,:,:,:,:)    ! [solids+1, ni+2ngc, nj+2ngc, nk+2ngc, nb]
```

### `nasto_common_object` (`src/app/nasto/common/adam_nasto_common_object.F90`)

Archived app: it does not build, and the `rk_object` it uses was deleted (#132: time integration is SELAH's).
Key members (composite, not extending `realm_object`):

```fortran
type(mpih_object)               :: mpih
type(adam_object)               :: adam
type(field_object),   pointer   :: field => null()
type(grid_object),    pointer   :: grid  => null()
type(amr_object)                :: amr
type(ib_object)                 :: ib
type(rk_object)                 :: rk
type(weno_object)               :: weno
type(slices_object)             :: slices
type(nasto_io_object)           :: io
type(nasto_physics_object)      :: physics
type(nasto_ic_object)           :: ic
type(nasto_bc_object)           :: bc
type(nasto_time_object)         :: time
real(R8P), allocatable :: q(:,:,:,:,:)      ! [nv, ni+2ngc, nj+2ngc, nk+2ngc, nb]
real(R8P), allocatable :: q_aux(:,:,:,:,:)
integer(I4P), pointer :: ngc, ni, nj, nk, nb, blocks_number, ns, nv, nv_aux
```

### `nasto_fnl_object` (`src/app/nasto/fnl/adam_nasto_fnl_object.F90`)

Extends `nasto_common_object`. Additional GPU members:

```fortran
real(R8P), pointer :: q_gpu(:,:,:,:,:)
real(R8P), pointer :: q_aux_gpu(:,:,:,:,:)
real(R8P), pointer :: dq_gpu(:,:,:,:,:)      ! eikonal RHS buffer
real(R8P), pointer :: flx_gpu(:,:,:,:,:)     ! x-fluxes
real(R8P), pointer :: fly_gpu(:,:,:,:,:)     ! y-fluxes
real(R8P), pointer :: flz_gpu(:,:,:,:,:)     ! z-fluxes
real(R8P), pointer :: q_bc_vars_gpu(:,:)
```

Key procedures: `initialize(self, filename)`, `simulate`, `integrate`, `compute_residuals`, `compute_dt`, `update_ghost`, `set_boundary_conditions`, `set_initial_conditions`, `load_restart_files`, `save_hdf5`, `save_restart_files`, AMR methods, `integrate_eikonal`.

### `prism_common_object` (`src/app/prism/common/adam_prism_common_object.F90`)

Extends `realm_object`. Additional PRISM-specific members:

```fortran
type(prism_numerics_object)            :: numerics
type(prism_physics_object)             :: physics
type(prism_ic_object)                  :: ic
type(prism_bc_object)                  :: bc
type(prism_time_object)                :: time
type(prism_fwlayer_object)             :: fwlayer
type(prism_coil_object)                :: coil
type(prism_external_fields_object)     :: external_fields
type(prism_pic_object)                 :: pic
type(stepper)                          :: pic_st   ! the particles, a SELAH companion of ts (#134 D5)
real(R8P), allocatable :: q(:,:,:,:,:)       ! [nv, ni+2ngc, nj+2ngc, nk+2ngc, nb]
real(R8P), allocatable :: dq(:,:,:,:,:)
real(R8P), allocatable :: curl(:,:,:,:,:), divergence(:,:,:,:,:)
real(R8P), allocatable :: energy_D(:), energy_B(:), coil_power(:)
integer(I4P), pointer  :: nv_c, nv_s, nv_cl  ! variable-count replicas
```

### `prism_fnl_object` (`src/app/prism/fnl/adam_prism_fnl_object.F90`)

Extends `prism_common_object`. Additional GPU members:

```fortran
real(R8P), pointer :: q_gpu(:,:,:,:,:)
real(R8P), pointer :: dq_gpu(:,:,:,:,:)
real(R8P), pointer :: flxyz_c_gpu(:,:,:,:,:,:,:)  ! cell-center fluxes [nv, ni+2ngc, nj+2ngc, nk+2ngc, nb, 2, 3]
real(R8P), pointer :: flx_f_gpu(:,:,:,:,:)         ! face fluxes x
real(R8P), pointer :: fly_f_gpu(:,:,:,:,:)
real(R8P), pointer :: flz_f_gpu(:,:,:,:,:)
real(R8P), pointer :: curl_gpu(:,:,:,:,:)
real(R8P), pointer :: divergence_gpu(:,:,:,:,:)
! Device FDV procedure pointers:
procedure(compute_curl_interface_dev),      pointer :: compute_curl_dev
procedure(compute_gradient_interface_dev),  pointer :: compute_gradient_dev
procedure(compute_divergence_interface_dev),pointer :: compute_divergence_dev
procedure(compute_laplacian_interface_dev), pointer :: compute_laplacian_dev
procedure(compute_residuals_interface_dev), pointer :: compute_residuals_dev
procedure(integrate_interface_dev),         pointer :: integrate_dev
```

Key procedures: `initialize_prism(self, filename)`, `simulate`, `compute_dt`, `compute_energy`, `compute_energy_error`, `update_ghost`, `apply_fwl_correction`, `compute_coils_current`, `save_simulation_data`.

---

## Library Aggregation Chain

```
adam_common_library
 ├── adam_adam_object, adam_field_object, adam_grid_object, adam_tree_object
 ├── adam_maps_object, adam_weno_object, adam_stepper_object, adam_time_object, adam_ib_object, herald (mpih_object)
 ├── adam_realm_object, adam_forest_object, adam_forest_manifest, adam_seam_exchange, adam_flux_register_object
 ├── adam_io_object, adam_amr_object, adam_refinement_plan_object, adam_parameters
 ├── adam_eos_ic_object, adam_elliptic_object (ELISHA), adam_slices_object
 ├── adam_turbulence_object, adam_turbulence_library, adam_turbulence_kernels
 ├── adam_tree_node_object, adam_tree_bucket_object
 ├── adam_riemann_euler_library  (the FD/FV operators are GIDEON's, `use gideon`, #159; FLUME's ideal-gas Euler
 │                                system layer and solvers are RUTH's, `use ruth`, #167)
 └── adam_mpih_global  (the only singleton, HERALD's mpih_object; also via `adam_globals`)

adam_fnl_library
 ├── adam_common_library  (full CPU layer)
 ├── adam_fnl_field_object, adam_fnl_ib_object
 ├── adam_fnl_maps_object, adam_fnl_device (bind_device)
 └── adam_fnl_field_kernels, adam_fnl_ib_kernels, adam_fnl_turbulence_kernels

adam_nasto_common_library
 ├── adam_nasto_bc_object, adam_nasto_common_object, adam_nasto_eos_object
 ├── adam_nasto_ic_object, adam_nasto_io_object, adam_nasto_physics_object, adam_nasto_time_object
 └── adam_nasto_parameters

adam_nasto_fnl_library
 ├── adam_nasto_common_library
 ├── adam_fnl_library
 └── adam_nasto_fnl_cns_kernels, adam_nasto_fnl_kernels

adam_prism_common_library
 ├── adam_prism_common_object, adam_prism_bc_object, adam_prism_coil_object
 ├── adam_prism_fwlayer_object, adam_prism_ic_object, adam_prism_numerics_object
 ├── adam_prism_physics_object, adam_prism_pic_object, adam_prism_particle_injection_object
 ├── adam_prism_external_fields_object, adam_prism_grms_object, adam_prism_probes_object
 ├── adam_prism_magnetic_field_at_center_domain_object, adam_prism_plasma_frequencies_object
 ├── adam_prism_pml_object, adam_prism_pml_stepper_object
 ├── adam_prism_time_object, adam_prism_riemann_library, adam_prism_parameters
 └── (uses adam_common_library via realm_object chain)

adam_prism_fnl_library
 ├── adam_prism_common_library
 ├── adam_fnl_library
 ├── adam_prism_fnl_coil_object, adam_prism_fnl_fwlayer_object (kernel only, no device state)
 ├── adam_prism_fnl_pic_object, adam_prism_fnl_pic_conserving_object
 ├── adam_prism_fnl_pml_object, adam_prism_fnl_plasma_frequencies_object, adam_prism_fnl_probes_object
 └── adam_prism_fnl_external_fields_kernels
```

---

## Design Patterns

### Object Access Pattern

```fortran
! Inside a realm TBP: reach library objects through self, pass them on as arguments
associate(ni=>self%adam%grid%ni, ngc=>self%adam%grid%ngc, nb=>self%adam%field%nb)
   call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=q)
endassociate
```

`mpih` is the only object reached by `use` of a global module.

### Scalar Replica Pointers

`realm_object` caches frequently used integers as pointer components (`ngc, ni, nj, nk, nb, blocks_number, nv`) pointing into `self%adam%grid` / `self%adam%field`; they are associated in `realm_object%initialize` and may be read as `self%ni` etc. FNL helper types keep the same kind of replicas into the realm's CPU objects.

### 5D Field Array Layout

All physical field arrays use shape `(nv, ni+2*ngc, nj+2*ngc, nk+2*ngc, nb)`:
- `nv` is stride-1 (innermost, contiguous) — variables loop innermost
- Ghost cell bounds: `1-ngc : ni+ngc` in each spatial direction
- `nb` blocks are independent — the outermost loop for block parallelism

### AMR Decoupling via Transfer Object

`refinement_plan_object` is a one-shot DTO produced by `tree%update()` and consumed once by `field%update()`, decoupling the tree and field AMR cycles. It carries block-to-refine / block-to-derefine index arrays.

### Write-Back Composition Exception

`prism_fnl_coil_object` and `prism_fnl_fwlayer_object` retain a CPU-side `pointer` member (`self%coil`, `self%fwlayer`) because their `copy_gpu_cpu` procedures must write results back to the host object. This is the only FNL pattern where a type holds a pointer to another type's data.

### `evolve_eikonal` API

`ib_fnl%evolve_eikonal` takes an explicit `dxyz_gpu(:,:)` parameter (not accessed via `field_fnl` internally) to avoid circular module dependencies. Callers pass `field_fnl%dxyz_gpu`.

---

## Backend Summary

| Backend | Macro | Compiler | GPU API | Applies to |
|---------|-------|----------|---------|------------|
| cpu | (none) | gfortran / ifort | — | NASTO, PRISM, CHASE |
| nvf | `_NVF` | nvfortran | CUDA Fortran | NASTO |
| fnl | `_FNL` | nvfortran | OpenACC (FUNDAL) | NASTO, PRISM |
| gmp | `_GMP` | nvfortran / ifort | OpenMP target | NASTO (experimental) |

Macros are mutually exclusive. Only one of `_NVF`, `_FNL`, `_GMP` is defined per build.
