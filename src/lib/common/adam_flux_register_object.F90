!< ADAM, flux register class definition
module adam_flux_register_object
!< ADAM, flux register class definition
!<
!< Berger-Colella reflux machinery for coarse-fine interfaces.
!< Accumulates per-stage fluxes on registered seam faces from both the
!< coarse and the fine side; at end-of-stage, applies the stage-weighted
!< correction `(Δt/Δx)·(F_coarse_used − Σ F_fine)` to the coarse-side
!< conserved variables.
!<
!< Integrator-agnostic vocabulary: the per-face accumulator's third axis is
!< nominally sized by `n_stages` (the realm's `stages_per_step_forest()`
!< return value). For RK realms this equals `ts%stages()`, but the
!< register API uses the neutral name so a non-RK integrator can register /
!< accumulate / correct against the same machinery without any vocabulary
!< mismatch.
!<
!< **α.r1 (current operating mode): third-axis collapsed to 1.** Under the
!< α end-of-step barrier seam coupling, per-stage RK-weighted reflux
!< refinement (Wang 2018) is dropped to admit asymmetric per-realm stage
!< counts (`K_realm(is) /= K_max`). The accumulator collapses to a single
!< end-of-step bucket: `F_coarse(:,:,1)` and `F_fine_sum(:,:,1)` hold the
!< realm-final-stage face flux, and the correction is applied once per
!< realm per step at `stage == stages_per_step_forest()`. The `n_stages`
!< argument on `register_face` is retained for API stability but **the
!< third-axis allocation is forced to 1 regardless of the value passed**;
!< the per-stage discipline at the call site lives in the caller (the
!< forest passes `n_stages=1`, PRISM's `accumulate_seam_fluxes_fv` passes
!< `stage=1` and weights each stage's accumulation by `ts%stage_weight(stage_idx)`). This is
!< the AMReX `Reflux` cadence; same-K and asymmetric-K both reduce to the
!< same Berger-Colella end-of-step correction.
!<
!< See `docs/concepts/forest.md` for the conceptual overview of seam coupling
!< cadence and `src/lib/common/README.md` → "Forest orchestration" for the
!< contract surface.
!<
!< Two seam kinds share the same accumulator topology:
!<
!<   - `SEAM_KIND_INTRA_REALM_AMR` — fine-coarse adjacency between two AMR
!<     levels inside one realm. Fine and coarse sides typically co-resident
!<     on the same rank (ADAM keeps levels co-resident by construction).
!<   - `SEAM_KIND_INTER_REALM` — face coupling between two realms in a
!<     forest. Fine and coarse sides may live on different ranks; cross-
!<     rank seam transport is not yet implemented.
!<
!< Lifecycle (driven by `forest_object`):
!<
!<   - init / regrid:    `register_face` populates `face(:)`
!<   - per step (top):   `reset` zeroes accumulators
!<   - per stage:        `accumulate_*_flux` collect contributions from
!<                       `compute_residuals_*`
!<   - end of stage:     `apply_reflux` reduces (MPI) and corrects the
!<                       coarse `q`
!<
!< Memory cost is O(seam-area × nv × n_stages), bounded by the surface
!< area of the AMR boundaries — independent of the interior cell count.
!<
!< Architectural invariants:
!<   - All accumulators are intrinsic-typed arrays; no derived-type
!<     pointer components reachable from kernels.
!<   - The register owns no field data — only the per-face flux skin.
!<     Field pointers (`q`, `dq`) are threaded in by callers, not stored.

! ADAM classes, libraries, parameters
use :: adam_parameters
! ADAM singleton objects
use :: adam_mpih_global, only : mpih
! third party modules
use :: mpi
use :: penf

implicit none
private
public :: flux_register_object
public :: restrict_fine_face_to_quadrant
public :: face_tangential_ratios
public :: reflux_cell_destination
public :: reflux_cell_residuals
public :: flux_register_face_t
public :: SEAM_KIND_INTRA_REALM_AMR, SEAM_KIND_INTER_REALM, SEAM_KIND_INTER_REALM_REFINED

!< Seam-kind codes (see [[flux_register_face_t]]%seam_kind).
!<
!< Encoded as small integers (rather than a Fortran enum) for the same reason
!< the FACE_* codes in `adam_maps_object` are: they participate in checkpoint
!< dumps and INI-level diagnostics, so stable integer values are wanted.
integer(I4P), parameter :: SEAM_KIND_INTRA_REALM_AMR = 1_I4P !< Coarse-fine AMR jump inside one realm.
integer(I4P), parameter :: SEAM_KIND_INTER_REALM    = 2_I4P !< Inter-realm seam between two realms in a forest.
integer(I4P), parameter :: SEAM_KIND_INTER_REALM_REFINED = 3_I4P !< Inter-realm seam with a 2:1 jump (issue #52): the
                                                               !< fine skins are restricted into quadrants.

type :: flux_register_face_t
   !< Per-seam-face flux accumulator.
   !<
   !< One entry per coarse face touching a fine-side neighbourhood: either a
   !< fine-level patch (`SEAM_KIND_INTRA_REALM_AMR`) or another realm
   !< (`SEAM_KIND_INTER_REALM`). For a 2:1 refinement in 3D, the coarse face
   !< is covered by 4 fine faces; `fine_block(:)` lists them.
   !<
   !< Both accumulators (`F_coarse`, `F_fine_sum`) are sized
   !< `(nv, nface_cells, 1)` under the α.r1 single-stage end-of-step contract
   !< (see module-level note). The third axis is retained dimensionally so
   !< the `accumulate_*_flux(face_index, stage, flux_face)` API survives
   !< unchanged; α-mode callers always pass `stage = 1`. The fine side
   !< accumulates into the same coarse-face skin via 2:1 averaging at the
   !< time of accumulation, so the two arrays are pointwise-comparable.
   integer(I4P) :: seam_kind    = 0_I4P  !< SEAM_KIND_* (set by `register_face`).
   integer(I4P) :: coarse_realm = 0_I4P  !< Realm owning the coarse side (1-based; 0 sentinel = unset).
   integer(I4P) :: coarse_rank  = -1_I4P !< MPI rank owning the coarse block (issue #28 D4; -1 sentinel = unset).
                                         !< `coarse_block` is a LOCAL field slot on THIS rank only — the apply
                                         !< hooks must gate on `coarse_rank == mpih%myrank` before touching it.
   integer(I4P) :: coarse_block = 0_I4P  !< Block index on the coarse side (owner-rank-LOCAL).
   integer(I4P) :: coarse_face  = 0_I4P  !< Face code (FACE_X_MAX..FACE_Z_MIN from adam_maps_object).
   integer(I4P) :: fine_realm   = 0_I4P  !< Realm owning the fine side (1-based; 0 sentinel = unset).
   integer(I4P), allocatable :: fine_block(:)        !< Fine blocks covering this coarse face (size 4 for 2:1 refinement in 3D).
   integer(I4P) :: nface_cells  = 0_I4P  !< Coarse cells covered by this face (coarse-side count).
   real(R8P), allocatable :: F_coarse(:,:,:)         !< Coarse-side end-of-step flux: (nv, nface_cells, 1) under α.r1.
   real(R8P), allocatable :: F_fine_sum(:,:,:)       !< Fine-side end-of-step accumulator: (nv, nface_cells, 1) under α.r1.
   logical,   allocatable :: troubled(:)             !< Face cells flagged troubled in any stage of the step (nface_cells),
                                                     !< written by the coarse owner under a `troubled` reflux policy
                                                     !< (issue #68 E1): the reflux corrects only these cells.
endtype flux_register_face_t

type :: flux_register_object
   !< Flux register class definition.
   !<
   !< Owns the collection of registered seam faces. Lives on the forest (one
   !< instance per forest, shared across realms) so that the cross-realm
   !< reduce in `apply_reflux` has a single ownership point. Intra-realm AMR
   !< faces and inter-realm faces share the same `face(:)` array — they
   !< differ only in their `seam_kind` tag.
   logical :: is_initialized_ = .false. !< Flag: register has been initialized.
   integer(I4P) :: nfaces            = 0_I4P !< Number of registered faces (size of `face(:)` after `initialize`).
   type(flux_register_face_t), allocatable :: face(:) !< All registered seam faces; unallocated until `initialize`.
   contains
      ! public methods
      procedure, pass(self) :: initialize
                                                      !< Allocate `face(:)` with `nfaces` capacity (called once after topology is
                                                      !< known).
      procedure, pass(self) :: register_face          !< Populate one entry in `face(:)`; called by topology pass at init/regrid.
      procedure, pass(self) :: accumulate_coarse_flux
                                                      !< Add a coarse-side per-stage flux to F_coarse on the matching face
                                                      !< (called by compute_residuals_* on coarse-side seam faces).
      procedure, pass(self) :: accumulate_fine_flux
                                                      !< Add a fine-side per-stage flux to F_fine_sum on the matching face
                                                      !< (called by compute_residuals_* on fine-side seam faces).
      procedure, pass(self) :: accumulate_fine_overlaps
                                                      !< Scatter a fine-side block-face skin into every register face it
                                                      !< overlaps (inter-realm mirror seams, issue #51).
      procedure, pass(self) :: reduce_fine_sums
                                                      !< MPI-reduce F_fine_sum across ranks so coarse owner has complete sum (Phase
                                                      !< A v1: no-op for replicated forest).
      procedure, pass(self) :: reset                  !< Zero F_coarse and F_fine_sum on every face; called at top-of-step.
      procedure, pass(self) :: destroy                !< Deallocate `face(:)` and reset state to uninitialized.
endtype flux_register_object

contains
   ! public methods
   subroutine initialize(self, nfaces)
   !< Allocate `face(:)` with `nfaces` capacity.
   !<
   !< Called once after the topology pass has counted how many seam faces
   !< exist. `register_face` is then called `nfaces` times to populate the
   !< entries.
   !<
   !< Idempotent: a re-initialization with the same forest topology yields
   !< the same allocation; under a regrid that changes block layouts, the
   !< caller is expected to call `destroy` first, then `initialize` with
   !< the new face count. (No regrid hook yet; this is the
   !< schema-reserved path for AMR-active follow-ups.)
   !<
   !< Calling with `nfaces == 0` is valid: it flips `is_initialized_` so
   !< the lifecycle hooks (`reset`, `apply_reflux`) become safe no-ops on
   !< the empty register. This is the N=1 single-realm path.
   class(flux_register_object), intent(inout) :: self    !< The register.
   integer(I4P),                intent(in)    :: nfaces  !< Number of seam faces to register.

   if (self%is_initialized_) call self%destroy
   self%nfaces = nfaces
   if (nfaces > 0_I4P) allocate(self%face(1:nfaces))
   self%is_initialized_ = .true.
   endsubroutine initialize

   subroutine register_face(self, face_index, seam_kind, coarse_realm, coarse_rank, coarse_block, coarse_face, &
                            fine_realm, fine_block, nface_cells, nv, n_stages)
   !< Populate one entry in `face(:)`; called by topology pass at init/regrid.
   !<
   !< For each coarse-fine adjacency discovered during topology population
   !< (in `forest_object%populate_inter_realm_topology` for inter-realm seams,
   !< and in the analogous AMR-jump walk for intra-realm seams), the topology
   !< pass calls this routine to fill in the corresponding `face(face_index)`
   !< entry. The accumulator arrays `F_coarse` and `F_fine_sum` are allocated
   !< here with shape (nv, nface_cells, n_stages) and zeroed.
   !<
   !< Same-resolution case (current rmf-2realm with COUPLING_MIRROR and no
   !< intra-realm AMR jumps): `coarse_realm` and `fine_realm` are the two
   !< sides of the seam; the labels are conventional — both sides carry the
   !< same resolution, both fluxes are nominally equal, and the resulting
   !< correction is expected to be round-off zero in expectation. The
   !< accumulator structure is identical to the true coarse-fine AMR case;
   !< the same-resolution case just exercises the value-zero branch.
   !<
   !< **α.r1 storage convention.** The `n_stages` argument is validated
   !< (`>= 1`) for API hygiene but the third-axis allocation is **forced to
   !< `1`** regardless of the value passed: the single end-of-step Berger-
   !< Colella correction is the same expression whether the realm uses
   !< SSP-RK-3 or SSP-RK-5, and same-K Wang-2018 per-stage refinement is
   !< deferred (see module-level note). Callers under α should pass
   !< `n_stages = 1_I4P` to make intent explicit, but passing the realm's
   !< `stages_per_step_forest()` is also accepted (the surplus depth is
   !< silently dropped). When per-stage storage is reintroduced (γ research
   !< RFC #17 or a future Wang-2018 path), this routine grows a sizing
   !< branch and the contract goes back to per-stage.
   class(flux_register_object), intent(inout)           :: self          !< The register.
   integer(I4P),                intent(in)              :: face_index    !< Index into `face(:)` to populate (1-based, 1..nfaces).
   integer(I4P),                intent(in)              :: seam_kind     !< SEAM_KIND_*.
   integer(I4P),                intent(in)              :: coarse_realm  !< Realm owning the coarse side (1-based).
   integer(I4P),                intent(in)              :: coarse_rank   !< MPI rank owning the coarse block (issue #28 D4).
   integer(I4P),                intent(in)              :: coarse_block  !< Block index on the coarse side (owner-rank-LOCAL).
   integer(I4P),                intent(in)              :: coarse_face   !< Face code (FACE_X_MAX..FACE_Z_MIN).
   integer(I4P),                intent(in)              :: fine_realm    !< Realm owning the fine side (1-based).
   integer(I4P),                intent(in),    optional :: fine_block(:) !< Fine blocks covering the coarse face;
                                                                         !< absent ↔ no fine-side blocks recorded
                                                                         !< (same-resolution mirror seam).
                                                                         !< Caller must NOT pass an empty array literal
                                                                         !< `[integer(I4P) ::]`: nvfortran 26.x propagates
                                                                         !< the null data pointer through the descriptor
                                                                         !< (debug: "Null pointer for zs$array"; release:
                                                                         !< silent corruption surfacing N kernels later as
                                                                         !< CUDA_ERROR_INVALID_VALUE).
   integer(I4P),                intent(in)              :: nface_cells   !< Coarse cells covered by this face.
   integer(I4P),                intent(in)              :: nv            !< Number of variables (state-vector width).
   integer(I4P),                intent(in)              :: n_stages      !< Realm's `stages_per_step_forest()` (advisory under α.r1:
                                                                          !< the third-axis allocation is forced to `1` regardless).

   if (.not. self%is_initialized_) &
      call mpih%error_stop(msg='flux_register_object%register_face: called before initialize')
   if (face_index < 1_I4P .or. face_index > self%nfaces) &
      call mpih%error_stop(msg='flux_register_object%register_face: face_index out of range')
   if (nface_cells < 1_I4P) &
      call mpih%error_stop(msg='flux_register_object%register_face: nface_cells must be >= 1')
   if (nv < 1_I4P) &
      call mpih%error_stop(msg='flux_register_object%register_face: nv must be >= 1')
   if (n_stages < 1_I4P) &
      call mpih%error_stop(msg='flux_register_object%register_face: n_stages must be >= 1')

   associate(slot => self%face(face_index))
   slot%seam_kind    = seam_kind
   slot%coarse_realm = coarse_realm
   slot%coarse_rank  = coarse_rank
   slot%coarse_block = coarse_block
   slot%coarse_face  = coarse_face
   slot%fine_realm   = fine_realm
   slot%nface_cells  = nface_cells
   if (allocated(slot%fine_block)) deallocate(slot%fine_block)
   if (present(fine_block)) then
      if (size(fine_block) > 0_I4P) then
         allocate(slot%fine_block(1:size(fine_block)))
         slot%fine_block = fine_block
      endif
   endif
   ! No allocation ↔ no fine-side blocks recorded for this face.
   if (allocated(slot%F_coarse  )) deallocate(slot%F_coarse  )
   if (allocated(slot%F_fine_sum)) deallocate(slot%F_fine_sum)
   if (allocated(slot%troubled  )) deallocate(slot%troubled  )
   ! α.r1: third axis forced to 1 — see register_face docstring. The
   ! `n_stages` arg above is validated for API hygiene only.
   allocate(slot%F_coarse  (1:nv, 1:nface_cells, 1:1))
   allocate(slot%F_fine_sum(1:nv, 1:nface_cells, 1:1))
   allocate(slot%troubled  (1:nface_cells))
   slot%F_coarse   = 0._R8P
   slot%F_fine_sum = 0._R8P
   slot%troubled   = .false.
   end associate
   endsubroutine register_face

   subroutine accumulate_coarse_flux(self, face_index, stage, flux_face)
   !< Add a coarse-side per-stage flux contribution to `F_coarse(:,:,stage)`.
   !<
   !< Called by PRISM's `compute_residuals_fv_centered` when processing a
   !< face that has been identified as a coarse-side seam face. The
   !< `face_index` is looked up via a precomputed
   !< `seam_face_index(b, face_code)` table owned by the residual routine;
   !< the lookup is O(1).
   !<
   !< Accumulation is additive: a face may receive contributions from
   !< multiple `accumulate_*_flux` calls within one stage (e.g. if the
   !< FV scheme processes the same face from both the cell-i and cell-(i+1)
   !< side); the register holds the running sum.
   class(flux_register_object), intent(inout) :: self          !< The register.
   integer(I4P),                intent(in)    :: face_index    !< Index into `face(:)` of the seam face being updated.
   integer(I4P),                intent(in)    :: stage         !< Integrator stage 1..n_stages.
   real(R8P),                   intent(in)    :: flux_face(:,:)!< Per-face flux contribution shaped (nv, nface_cells).

   if (face_index < 1_I4P .or. face_index > self%nfaces) &
      call mpih%error_stop(msg='flux_register_object%accumulate_coarse_flux: face_index out of range')
   if (.not. allocated(self%face(face_index)%F_coarse)) &
      call mpih%error_stop(msg='flux_register_object%accumulate_coarse_flux: F_coarse not allocated; was register_face called?')
   if (stage < 1_I4P .or. stage > size(self%face(face_index)%F_coarse, dim=3)) &
      call mpih%error_stop(msg='flux_register_object%accumulate_coarse_flux: stage out of range')
   self%face(face_index)%F_coarse(:,:,stage) = self%face(face_index)%F_coarse(:,:,stage) + flux_face(:,:)
   endsubroutine accumulate_coarse_flux

   subroutine accumulate_fine_flux(self, face_index, stage, flux_face)
   !< Add a fine-side per-stage flux contribution to `F_fine_sum(:,:,stage)`.
   !<
   !< Called by PRISM's `compute_residuals_fv_centered` when processing a
   !< face identified as a fine-side seam face. The contribution is assumed
   !< to be already mapped to the coarse-face skin (same-resolution case:
   !< identity mapping; AMR case: 2:1 averaging of 4 fine faces into one
   !< coarse slot, performed by the caller before this call). Storing the
   !< coarse-skin-shaped contribution directly keeps the register topology
   !< simple at the cost of caller-side averaging discipline for AMR.
   class(flux_register_object), intent(inout) :: self          !< The register.
   integer(I4P),                intent(in)    :: face_index    !< Index into `face(:)` of the seam face being updated.
   integer(I4P),                intent(in)    :: stage         !< Integrator stage 1..n_stages.
   real(R8P),                   intent(in)    :: flux_face(:,:)
                                                               !< Per-face flux contribution shaped (nv, nface_cells); already
                                                               !< mapped to the coarse-face skin.

   if (face_index < 1_I4P .or. face_index > self%nfaces) &
      call mpih%error_stop(msg='flux_register_object%accumulate_fine_flux: face_index out of range')
   if (.not. allocated(self%face(face_index)%F_fine_sum)) &
      call mpih%error_stop(msg='flux_register_object%accumulate_fine_flux: F_fine_sum not allocated; was register_face called?')
   if (stage < 1_I4P .or. stage > size(self%face(face_index)%F_fine_sum, dim=3)) &
      call mpih%error_stop(msg='flux_register_object%accumulate_fine_flux: stage out of range')
   self%face(face_index)%F_fine_sum(:,:,stage) = self%face(face_index)%F_fine_sum(:,:,stage) + flux_face(:,:)
   endsubroutine accumulate_fine_flux

   subroutine accumulate_fine_overlaps(self, overlaps, inner_n, skin, weight)
   !< Scatter the fine-side skin of one block face of an inter-realm mirror seam into the register faces it overlaps
   !< (issue #51): the seam blocks of the two realms need not line up, so a block face may cover several register faces
   !< (each partly) or share one with other blocks. Each overlap row `[cursor, register offset inner, outer, block offset
   !< inner, outer, extent inner, outer, register inner count]` (`maps%seam_overlap`) copies its rectangle of `weight *
   !< skin` into a register-shaped slab, zero elsewhere, accumulated into `F_fine_sum`. A block that lines up with its
   !< register face has one row covering the whole skin: the 1:1 accumulation, bit for bit.
   class(flux_register_object), intent(inout) :: self           !< The register.
   integer(I4P),                intent(in)    :: overlaps(1:,1:) !< Overlap rows (8, rows) of this block face.
   integer(I4P),                intent(in)    :: inner_n        !< Inner cell count of the block-face skin.
   real(R8P),                   intent(in)    :: skin(1:,1:)    !< Block-face skin (nv, inner_n*outer_n), inner fastest.
   real(R8P),                   intent(in)    :: weight         !< Stage weight.
   real(R8P), allocatable                     :: slab(:,:)      !< Register-shaped contribution (nv_reg, nface_cells).
   integer(I4P)                               :: r, ii, jj      !< Row and overlap cell counters.
   integer(I4P)                               :: f              !< Register face.
   integer(I4P)                               :: nv             !< Skin variables.

   nv = int(size(skin, dim=1), I4P)
   do r = 1_I4P, int(size(overlaps, dim=2), I4P)
      f = overlaps(1, r)
      if (f < 1_I4P .or. f > self%nfaces) &
         call mpih%error_stop(msg='flux_register_object%accumulate_fine_overlaps: register face out of range')
      if (.not. allocated(self%face(f)%F_fine_sum)) cycle
      allocate(slab(size(self%face(f)%F_fine_sum, dim=1), self%face(f)%nface_cells))
      slab = 0._R8P
      do jj = 0_I4P, overlaps(7, r) - 1_I4P
         do ii = 0_I4P, overlaps(6, r) - 1_I4P
            slab(1:nv, (overlaps(3, r) + jj) * overlaps(8, r) + overlaps(2, r) + ii + 1_I4P) = &
               weight * skin(:, (overlaps(5, r) + jj) * inner_n + overlaps(4, r) + ii + 1_I4P)
         enddo
      enddo
      call self%accumulate_fine_flux(face_index=f, stage=1_I4P, flux_face=slab)
      deallocate(slab)
   enddo
   endsubroutine accumulate_fine_overlaps

   subroutine reduce_fine_sums(self)
   !< Complete the per-face accumulators across MPI ranks (issue #28 D3).
   !<
   !< Blocks are MPI-distributed inside a realm, and after #28 D1 the
   !< accumulation is ownership-disjoint: every (block, face) contribution is
   !< accumulated by EXACTLY ONE rank (the block's owner), all other ranks
   !< hold zeros in that slot. An in-place SUM-allreduce of each face's
   !< accumulators is therefore the exact completion — the coarse owner
   !< receives the fine halves accumulated on other ranks, and every rank
   !< ends holding the same complete register, which makes the end-of-step
   !< diagnostics rank-invariant and lets the ownership-gated apply
   !< (#28 D4) read complete data.
   !<
   !< Both kinds of register face are REPLICATED: the intra-realm AMR pass and
   !< the inter-realm seam pass both walk the replicated trees, so every rank
   !< holds the same face list under the same cursors (issue #40: the
   !< inter-realm faces used to be registered rank-locally and were skipped
   !< here, so a seam whose two sides sat on different ranks lost its fine
   !< sum), and the per-face collectives match across ranks by construction.
   !<
   !< The reduce happens here (not in `apply_reflux_corrections` on
   !< `forest_object`) because it is purely register-internal: it
   !< exchanges accumulator data between ranks owning parts of the
   !< same face entry, without any realm-side q access.
   class(flux_register_object), intent(inout) :: self !< The register.
   integer(I4P)                               :: f    !< Face counter.
   integer(I4P)                               :: n    !< Accumulator element count.
   integer(I4P)                               :: ierr !< MPI error code.

   if (.not. self%is_initialized_) return
   if (self%nfaces == 0_I4P)        return
   if (.not. allocated(self%face))  return
   if (mpih%procs_number <= 1_I4P)  return
   do f = 1_I4P, self%nfaces
      if (.not. allocated(self%face(f)%F_coarse))   cycle
      if (.not. allocated(self%face(f)%F_fine_sum)) cycle
      n = int(size(self%face(f)%F_coarse), I4P)
      call MPI_ALLREDUCE(MPI_IN_PLACE, self%face(f)%F_coarse,   n, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE, self%face(f)%F_fine_sum, n, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, ierr)
   enddo
   endsubroutine reduce_fine_sums

   subroutine reset(self)
   !< Zero `F_coarse` and `F_fine_sum`, and clear the troubled flags, on every registered face.
   !<
   !< Called by `forest_object%evolve_one_step` at top-of-step. After this
   !< call, every face's accumulators are zero; per-stage flux contributions
   !< land into clean slots.
   !<
   !< **Skeleton commit:** safe no-op when `face(:)` is unallocated (the
   !< case in this commit, since `initialize` does not allocate yet).
   class(flux_register_object), intent(inout) :: self !< The register.
   integer(I4P)                               :: i    !< Counter over faces.

   if (.not. allocated(self%face)) return
   do i=1, self%nfaces
      if (allocated(self%face(i)%F_coarse))   self%face(i)%F_coarse   = 0._R8P
      if (allocated(self%face(i)%F_fine_sum)) self%face(i)%F_fine_sum = 0._R8P
      if (allocated(self%face(i)%troubled  )) self%face(i)%troubled   = .false.
   enddo
   endsubroutine reset

   subroutine destroy(self)
   !< Deallocate `face(:)` and reset state to uninitialized.
   class(flux_register_object), intent(inout) :: self !< The register.
   integer(I4P)                               :: i    !< Counter over faces.

   if (allocated(self%face)) then
      do i=1, size(self%face, dim=1)
         if (allocated(self%face(i)%fine_block)) deallocate(self%face(i)%fine_block)
         if (allocated(self%face(i)%F_coarse  )) deallocate(self%face(i)%F_coarse  )
         if (allocated(self%face(i)%F_fine_sum)) deallocate(self%face(i)%F_fine_sum)
         if (allocated(self%face(i)%troubled  )) deallocate(self%face(i)%troubled  )
      enddo
      deallocate(self%face)
   endif
   self%nfaces = 0_I4P
   self%is_initialized_ = .false.
   endsubroutine destroy
   pure subroutine reflux_cell_destination(axis, sgn, n, c, ijk)
   !< Return the coarse cell `ijk` that register face cell `c` corrects, on the face of normal `axis` and side `sgn` of a
   !< block of `n` interior cells (issue #172).
   !<
   !< The face's cells are numbered as the register lays out its skins: the inner tangential axis (the lower-numbered of
   !< the two: y on x faces, x on y and z faces) fastest; the destination is the interior cell next to the face. This is
   !< a second implementation of that layout, written from the register's documentation and not calling the reflux
   !< application's own mapping, so that a reflux check built on it is not blind to a mapping error of the application.
   integer(I4P), intent(in)  :: axis   !< Face normal axis, 1..3.
   integer(I4P), intent(in)  :: sgn    !< Face side, +1 maximum, -1 minimum.
   integer(I4P), intent(in)  :: n(3)   !< Interior cells of the block per axis.
   integer(I4P), intent(in)  :: c      !< Face cell, 1..n(t1)*n(t2).
   integer(I4P), intent(out) :: ijk(3) !< Destination cell.
   integer(I4P)              :: t1, t2 !< Inner and outer tangential axes.

   t1 = merge(2_I4P, 1_I4P, axis == 1_I4P)
   t2 = merge(2_I4P, 3_I4P, axis == 3_I4P)
   ijk(axis) = merge(n(axis), 1_I4P, sgn > 0_I4P)
   ijk(t1)   = 1_I4P + mod(c - 1_I4P, n(t1))
   ijk(t2)   = 1_I4P + (c - 1_I4P) / n(t1)
   endsubroutine reflux_cell_destination

   pure subroutine reflux_cell_residuals(nv, n, nb, nf, f_block, f_axis, f_sgn, f_cells, delta, dt, dxyz, q0, q1, &
                                         expected, expected_abs, residual, contributions)
   !< Compare, cell by cell, the reflux correction a coarse cell received with the one its seam faces owe it (issue #172).
   !<
   !< For each face `f` (block `f_block(f)`, normal `f_axis(f)`, side `f_sgn(f)`, `f_cells(f)` face cells) and each of
   !< its cells `c`, the destination is `reflux_cell_destination` and the owed correction, integrated over the cell, is
   !< `f_sgn dt A delta(:,c,f)`, with `A` the face area (the product of the two tangential spacings of the block) and
   !< `delta` the flux mismatch `F_coarse - F_fine` the reflux corrects (the caller's policies applied). A cell with
   !< several seam faces (an edge cell, a corner cell) sums them. The applied correction is `V (q1 - q0)`, `V` the cell
   !< volume, from the states before and after the reflux; `residual` is applied minus owed, on every interior cell of
   !< every block, so a correction that reaches a cell no face owes anything shows up where `contributions` is 0.
   !< `expected_abs` sums the magnitudes of the owed corrections, for a round-off bound. A global sum cannot see an equal
   !< and opposite error (a correction scaled by the wrong step on two cells of opposite sign, two destinations swapped):
   !< this comparison does.
   integer(I4P), intent(in)  :: nv                                   !< Variables number.
   integer(I4P), intent(in)  :: n(3)                                 !< Interior cells per block, per axis.
   integer(I4P), intent(in)  :: nb                                   !< Blocks number.
   integer(I4P), intent(in)  :: nf                                   !< Faces number.
   integer(I4P), intent(in)  :: f_block(nf)                          !< Coarse block of each face.
   integer(I4P), intent(in)  :: f_axis(nf)                           !< Normal axis of each face.
   integer(I4P), intent(in)  :: f_sgn(nf)                            !< Side of each face, +1 maximum, -1 minimum.
   integer(I4P), intent(in)  :: f_cells(nf)                          !< Face cells of each face.
   real(R8P),    intent(in)  :: delta(:,:,:)                         !< Flux mismatch (nv, face cells, nf).
   real(R8P),    intent(in)  :: dt                                   !< Time step the update used.
   real(R8P),    intent(in)  :: dxyz(3,nb)                           !< Cell spacings of each block.
   real(R8P),    intent(in)  :: q0(nv,n(1),n(2),n(3),nb)             !< State before the reflux, interior cells.
   real(R8P),    intent(in)  :: q1(nv,n(1),n(2),n(3),nb)             !< State after the reflux, interior cells.
   real(R8P),    intent(out) :: expected(nv,n(1),n(2),n(3),nb)       !< Owed correction, integrated over the cell.
   real(R8P),    intent(out) :: expected_abs(nv,n(1),n(2),n(3),nb)   !< Sum of the magnitudes of the owed corrections.
   real(R8P),    intent(out) :: residual(nv,n(1),n(2),n(3),nb)       !< Applied minus owed, integrated over the cell.
   integer(I4P), intent(out) :: contributions(n(1),n(2),n(3),nb)     !< Face cells owing a correction to each cell.
   integer(I4P)              :: ijk(3)                               !< Destination cell.
   real(R8P)                 :: area, vol                            !< Face area, cell volume.
   integer(I4P)              :: f, c, b, i, j, k                     !< Counters.

   expected = 0._R8P
   expected_abs = 0._R8P
   contributions = 0_I4P
   do f=1, nf
      b = f_block(f)
      area = 1._R8P
      do i=1, 3
         if (i /= f_axis(f)) area = area * dxyz(i,b)
      enddo
      do c=1, f_cells(f)
         call reflux_cell_destination(axis=f_axis(f), sgn=f_sgn(f), n=n, c=c, ijk=ijk)
         expected(:,ijk(1),ijk(2),ijk(3),b) = expected(:,ijk(1),ijk(2),ijk(3),b) + &
                                              real(f_sgn(f), R8P) * dt * area * delta(1:nv,c,f)
         expected_abs(:,ijk(1),ijk(2),ijk(3),b) = expected_abs(:,ijk(1),ijk(2),ijk(3),b) + &
                                                  abs(dt * area * delta(1:nv,c,f))
         contributions(ijk(1),ijk(2),ijk(3),b) = contributions(ijk(1),ijk(2),ijk(3),b) + 1_I4P
      enddo
   enddo
   do b=1, nb
      vol = dxyz(1,b) * dxyz(2,b) * dxyz(3,b)
      do k=1, n(3)
         do j=1, n(2)
            do i=1, n(1)
               residual(:,i,j,k,b) = vol * (q1(:,i,j,k,b) - q0(:,i,j,k,b)) - expected(:,i,j,k,b)
            enddo
         enddo
      enddo
   enddo
   endsubroutine reflux_cell_residuals

   pure function face_tangential_ratios(fec, refine_ratio) result(ratios)
   !< Refinement ratios of the (inner, outer) tangential axes of face `fec` (1..6: -x, +x, -y, +y, -z, +z), the axis
   !< order of the face skins (x faces: y, z; y faces: x, z; z faces: x, y) and of `restrict_fine_face_to_quadrant`.
   integer(I4P), intent(in) :: fec             !< Face (1..6).
   integer(I4P), intent(in) :: refine_ratio(3) !< Refinement ratio per axis (`maps%refine_ratio`).
   integer(I4P)             :: ratios(2)       !< Ratios of the inner and outer tangential axes.

   select case(fec)
   case(1_I4P, 2_I4P)
      ratios = [refine_ratio(2), refine_ratio(3)]
   case(3_I4P, 4_I4P)
      ratios = [refine_ratio(1), refine_ratio(3)]
   case default
      ratios = [refine_ratio(1), refine_ratio(2)]
   endselect
   endfunction face_tangential_ratios

   ! coarse-fine seam reflux helper (moved here from adam_prism_cpu_object, issue #23 R3:
   ! pure 2:1 face-flux restriction needed by BOTH backends' seam-flux accumulation;
   ! unit-tested by test_amr_reflux_restrict)
   pure subroutine restrict_fine_face_to_quadrant(fine_face, inner_n, outer_n, ioff, joff, slab, inner_ratio, outer_ratio)
   !< 2:1-restrict one fine block's tangential face flux into its (ioff,joff)
   !< quadrant of the coarse-face skin slab (#13 §7.5 M3).
   !<
   !< `fine_face(1:nv, 1:inner_n, 1:outer_n)` is the fine block's face flux on the
   !< two tangential axes (inner fastest). Each coarse cell of the quadrant gets
   !< the arithmetic mean of the 2x2 fine cells under it; the coarse-skin slab is
   !< sized `(1:nv, 1:inner_n*outer_n)` with the linear index `c = (oc-1)*inner_n+ic`
   !< (the SAME convention `accumulate_seam_fluxes_fv` packs the coarse face with),
   !< and only this block's quadrant is written — cells outside stay untouched, so
   !< the four fine blocks of a 2:1 face fill disjoint quadrants that together
   !< cover the whole coarse face exactly once.
   !<
   !< Along a tangential axis the tree does not refine (`inner_ratio` or
   !< `outer_ratio` = 1: z of a quadtree, issue #46) the fine and coarse cells
   !< coincide: no offset, no averaging along it (a 2x1 mean, two fine blocks per
   !< face). Both ratios default to 2 (the octree).
   !<
   !< Conservative averaging (the 0.25 factor) is the face-FLUX restriction of
   !< Berger-Colella 1989 §4 and Olivares 2019 Eq. 26-27: the coarse-face flux per
   !< unit area is replaced by the mean of the fine-face fluxes covering it, so the
   !< composite update telescopes to round-off (conservation) for any scheme. For
   !< cell averages (FV) that mean is also a consistent coarse flux. For point-value
   !< finite differences it is not: the coarse and fine numerical fluxes approximate
   !< different grid-dependent functions, and the mean of the fine ones is an O(H^2)
   !< flux error, which caps the composite solution at second order (issue #68 F1, C3).
   real(R8P),    intent(in)           :: fine_face(:,:,:) !< Fine face flux (nv, inner_n, outer_n).
   integer(I4P), intent(in)           :: inner_n, outer_n !< Coarse-face tangential cell counts.
   integer(I4P), intent(in)           :: ioff, joff       !< Quadrant offset along (inner, outer) ∈ {0,1}.
   real(R8P),    intent(inout)        :: slab(:,:)        !< Coarse-skin slab (nv, inner_n*outer_n); quadrant written.
   integer(I4P), intent(in), optional :: inner_ratio      !< Refinement ratio along the inner axis (2 default, or 1).
   integer(I4P), intent(in), optional :: outer_ratio      !< Refinement ratio along the outer axis (2 default, or 1).
   integer(I4P)                       :: ic, oc, v, c_coarse, nv_ !< Counters / coarse linear index.
   integer(I4P)                       :: fi, fo, di, do_  !< Fine cell indices and offsets.
   integer(I4P)                       :: ri, ro           !< Ratios along the inner and outer axes.
   real(R8P)                          :: mean_factor      !< 1 / (ri ro), exact.

   ri = 2_I4P ; if (present(inner_ratio)) ri = inner_ratio
   ro = 2_I4P ; if (present(outer_ratio)) ro = outer_ratio
   mean_factor = 1._R8P / real(ri * ro, R8P)
   nv_ = int(size(fine_face, dim=1), I4P)
   do oc = 1_I4P, outer_n/ro
      do ic = 1_I4P, inner_n/ri
         c_coarse = (joff*outer_n/2_I4P + oc - 1_I4P) * inner_n + (ioff*inner_n/2_I4P + ic)
         do v = 1_I4P, nv_
            slab(v, c_coarse) = 0._R8P
            do do_ = 0_I4P, ro - 1_I4P
               fo = ro*oc - ro + 1_I4P + do_
               do di = 0_I4P, ri - 1_I4P
                  fi = ri*ic - ri + 1_I4P + di
                  slab(v, c_coarse) = slab(v, c_coarse) + fine_face(v, fi, fo)
               enddo
            enddo
            slab(v, c_coarse) = mean_factor * slab(v, c_coarse)
         enddo
      enddo
   enddo
   endsubroutine restrict_fine_face_to_quadrant

endmodule adam_flux_register_object
