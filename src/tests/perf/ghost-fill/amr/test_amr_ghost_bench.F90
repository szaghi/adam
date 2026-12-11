!< AMR ghost-fill benchmark (2:1 neighbourhoods): ADAM's local ghost fill on a real 2:1 grid against descriptor kernels.
module amr_ghost_bench_kernels
!< The benchmark's own device routines, in a module: flang does not lower a call to an internal procedure (a `contains` of
!< the program) from inside a target region ("'fir.call' op using value defined outside the region"), see
!< docs/developer/fnl.md; nvfortran accepts both forms.
use :: adam_fnl_field_kernels,          only : interp_seam_value_gpu_dev
use :: adam_seam_interpolation_library, only : SEAM_DENSITY_GUARD, SEAM_SUB_COINCIDENT, seam_meta_unpack, seam_mp_bound, &
                                               seam_bracket_nodes, seam_bracket_range
use :: penf,                            only : I4P, R8P

implicit none
private
public :: interp_seam_ghost_b8641a59, guard_density_nomp, guard_value_nomp

contains
   pure function interp_seam_ghost_b8641a59(regime, meta, ngc, q_gpu, v, b_send, i_send, j_send, k_send, density_var) &
      result(value_)
   !< VERBATIM COPY of adam_fnl_field_kernels' interp_seam_ghost_gpu_dev at b8641a59 (before #157 B1), for V0p.
   !< Device twin of `field_object%interp_seam_ghost`: the interpolant of `interp_seam_value_gpu_dev`, with the guard of
   !< issue #101 (the density, followed by the three momenta: the density clamped to the MP bound of the coarse cells'
   !< densities, `seam_mp_bound`, the velocity m/rho to the MP bound of their velocities, the momentum rho times it; a
   !< ghost whose clamped density is still below `SEAM_DENSITY_GUARD` times the anchor's takes in every variable the
   !< anchor cell's value, the injection value). Each thread recomputes the density of its ghost, so the rows of one
   !< ghost decide alike whatever their order; the guard reads only the tricubic donor footprint, real cells. The
   !< footprint buffers are constant-bound locals (see `interp_seam_value_gpu_dev`).
   integer(I4P), intent(in) :: regime           !< Active fill regime (SEAM_FILL_*).
   integer(I4P), intent(in) :: meta             !< Packed interpolation metadata (see seam_meta_pack).
   integer(I4P), intent(in) :: ngc              !< Ghost cells number (bounds of q_gpu).
   real(R8P),    intent(in) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Field variables, FNL layout (b,i,j,k,v).
   integer(I4P), intent(in) :: v                !< Variable index.
   integer(I4P), intent(in) :: b_send           !< Donor block index.
   integer(I4P), intent(in) :: i_send           !< Anchor donor cell, i.
   integer(I4P), intent(in) :: j_send           !< Anchor donor cell, j.
   integer(I4P), intent(in) :: k_send           !< Anchor donor cell, k.
   integer(I4P), intent(in) :: density_var      !< Density index for the guard, 0 for none (`maps%seam_density_var`).
   real(R8P)                :: value_           !< Fine-ghost value.
   real(R8P)                :: rho              !< Interpolated (then clamped) density of the ghost.
   real(R8P)                :: fp_rho(1:4,1:4,1:4) !< Tricubic footprint of the density.
   real(R8P)                :: fp_u(1:4,1:4,1:4) !< Tricubic footprint of the velocity component of v.
   real(R8P)                :: lo, hi           !< MP bound.
   real(R8P)                :: u                !< Velocity component of v (clamped).
   integer(I4P)             :: sub(1:3)         !< Octant sub-position per direction.
   integer(I4P)             :: p4(1:3)          !< Tricubic anchor position per direction.
   integer(I4P)             :: p3(1:3)          !< Compatible anchor position per direction (unused).
   integer(I4P)             :: p6(1:3)          !< Quintic anchor position per direction (unused).
   integer(I4P)             :: ii, jj, kk       !< Footprint counters.
   integer(I4P)             :: g_lo(1:3), g_hi(1:3) !< Footprint nodes gathered per direction.
   integer(I4P)             :: b_lo(1:3), b_hi(1:3) !< Bracketing nodes per direction (seam_bracket_nodes).
   integer(I4P)             :: n2(1:3)          !< Bracketing nodes (unused here).
   logical                  :: edge(1:3)        !< Edge flags (unused here).
   !$acc routine seq
   !$omp declare target

   value_ = interp_seam_value_gpu_dev(regime=regime, meta=meta, ngc=ngc, q_gpu=q_gpu, v=v, b_send=b_send, &
                                      i_send=i_send, j_send=j_send, k_send=k_send)
   if (density_var > 0_I4P) then
      call seam_meta_unpack(meta=meta, sub=sub, p4=p4, p3=p3, p6=p6)
      ! the footprint nodes seam_mp_bound reads: all 4 along a refined direction, the anchor along an unrefined one
      g_lo = merge(p4, 1_I4P, sub == SEAM_SUB_COINCIDENT)
      g_hi = merge(p4, 4_I4P, sub == SEAM_SUB_COINCIDENT)
      fp_rho = 0._R8P
      fp_u = 0._R8P
      rho = value_
      if (v /= density_var) rho = interp_seam_value_gpu_dev(regime=regime, meta=meta, ngc=ngc, q_gpu=q_gpu,          &
                                                            v=density_var, b_send=b_send, i_send=i_send, j_send=j_send, &
                                                            k_send=k_send)
      do kk=g_lo(3), g_hi(3)
         do jj=g_lo(2), g_hi(2)
            do ii=g_lo(1), g_hi(1)
               fp_rho(ii,jj,kk) = q_gpu(b_send, i_send+ii-p4(1), j_send+jj-p4(2), k_send+kk-p4(3), density_var)
            enddo
         enddo
      enddo
      call seam_bracket_nodes(sub=sub, anchor_pos=p4, n2=n2, edge=edge, b_lo=b_lo, b_hi=b_hi)
      ! the bracketing cells' range lies inside the MP bound: a value inside it is never clamped (the bound skipped)
      call seam_bracket_range(footprint=fp_rho, anchor_pos=p4, b_lo=b_lo, b_hi=b_hi, lo=lo, hi=hi)
      if (.not.(rho >= lo .and. rho <= hi)) then
         call seam_mp_bound(footprint=fp_rho, sub=sub, anchor_pos=p4, lo=lo, hi=hi)
         ! explicit comparisons, not min/max: a NaN is kept alike by every compiler (gfortran and nvfortran differ)
         if (rho < lo) rho = lo
         if (rho > hi) rho = hi
      endif
      if (.not.(rho > SEAM_DENSITY_GUARD * q_gpu(b_send, i_send, j_send, k_send, density_var))) then
         value_ = q_gpu(b_send, i_send, j_send, k_send, v)
      elseif (v == density_var) then
         value_ = rho
      elseif (v > density_var .and. v <= density_var + 3_I4P) then
         u = value_ / rho
         do kk=b_lo(3), b_hi(3)
            do jj=b_lo(2), b_hi(2)
               do ii=b_lo(1), b_hi(1)
                  fp_u(ii,jj,kk) = q_gpu(b_send, i_send+ii-p4(1), j_send+jj-p4(2), k_send+kk-p4(3), v) / fp_rho(ii,jj,kk)
               enddo
            enddo
         enddo
         call seam_bracket_range(footprint=fp_u, anchor_pos=p4, b_lo=b_lo, b_hi=b_hi, lo=lo, hi=hi)
         if (.not.(u >= lo .and. u <= hi)) then
            do kk=g_lo(3), g_hi(3)
               do jj=g_lo(2), g_hi(2)
                  do ii=g_lo(1), g_hi(1)
                     fp_u(ii,jj,kk) = q_gpu(b_send, i_send+ii-p4(1), j_send+jj-p4(2), k_send+kk-p4(3), v) / &
                                      fp_rho(ii,jj,kk)
                  enddo
               enddo
            enddo
            call seam_mp_bound(footprint=fp_u, sub=sub, anchor_pos=p4, lo=lo, hi=hi)
            if (u < lo) u = lo
            if (u > hi) u = hi
         endif
         value_ = rho * u
      endif
   endif
   endfunction interp_seam_ghost_b8641a59

   pure function guard_density_nomp(meta, ngc_, qd, b, i, j, k, rho_in) result(rho)
   !< seam_guard_density_gpu_dev without the MP bound (diagnostic): the density clamped to its bracketing cells' range.
   integer(I4P), intent(in) :: meta, ngc_, b, i, j, k
   real(R8P),    intent(in) :: qd(1:,1-ngc_:,1-ngc_:,1-ngc_:,1:)
   real(R8P),    intent(in) :: rho_in
   real(R8P)                :: rho, fp(1:4,1:4,1:4), lo, hi
   integer(I4P)             :: sub(3), p4(3), p3(3), p6(3), n2(3), b_lo(3), b_hi(3), ii, jj, kk
   logical                  :: edge(3)
   !$acc routine seq
   !$omp declare target

   call seam_meta_unpack(meta=meta, sub=sub, p4=p4, p3=p3, p6=p6)
   call seam_bracket_nodes(sub=sub, anchor_pos=p4, n2=n2, edge=edge, b_lo=b_lo, b_hi=b_hi)
   fp = 0._R8P
   fp(p4(1),p4(2),p4(3)) = qd(b, i, j, k, 1)
   do kk=b_lo(3), b_hi(3) ; do jj=b_lo(2), b_hi(2) ; do ii=b_lo(1), b_hi(1)
      fp(ii,jj,kk) = qd(b, i+ii-p4(1), j+jj-p4(2), k+kk-p4(3), 1)
   enddo ; enddo ; enddo
   call seam_bracket_range(footprint=fp, anchor_pos=p4, b_lo=b_lo, b_hi=b_hi, lo=lo, hi=hi)
   rho = rho_in
   if (rho < lo) rho = lo
   if (rho > hi) rho = hi
   endfunction guard_density_nomp

   pure function guard_value_nomp(meta, ngc_, qd, v, b, i, j, k, rho, value_in) result(value_)
   !< seam_guard_value_gpu_dev without the MP bound (diagnostic): a velocity clamped to its bracketing cells' range.
   integer(I4P), intent(in) :: meta, ngc_, v, b, i, j, k
   real(R8P),    intent(in) :: qd(1:,1-ngc_:,1-ngc_:,1-ngc_:,1:)
   real(R8P),    intent(in) :: rho, value_in
   real(R8P)                :: value_, fp(1:4,1:4,1:4), lo, hi, u
   integer(I4P)             :: sub(3), p4(3), p3(3), p6(3), n2(3), b_lo(3), b_hi(3), ii, jj, kk
   logical                  :: edge(3)
   !$acc routine seq
   !$omp declare target

   value_ = value_in
   if (.not.(rho > SEAM_DENSITY_GUARD * qd(b, i, j, k, 1))) then
      value_ = qd(b, i, j, k, v)
   elseif (v == 1) then
      value_ = rho
   elseif (v <= 4) then
      call seam_meta_unpack(meta=meta, sub=sub, p4=p4, p3=p3, p6=p6)
      call seam_bracket_nodes(sub=sub, anchor_pos=p4, n2=n2, edge=edge, b_lo=b_lo, b_hi=b_hi)
      u = value_in / rho
      fp = 0._R8P
      do kk=b_lo(3), b_hi(3) ; do jj=b_lo(2), b_hi(2) ; do ii=b_lo(1), b_hi(1)
         fp(ii,jj,kk) = qd(b, i+ii-p4(1), j+jj-p4(2), k+kk-p4(3), v) / qd(b, i+ii-p4(1), j+jj-p4(2), k+kk-p4(3), 1)
      enddo ; enddo ; enddo
      call seam_bracket_range(footprint=fp, anchor_pos=p4, b_lo=b_lo, b_hi=b_hi, lo=lo, hi=hi)
      if (u < lo) u = lo
      if (u > hi) u = hi
      value_ = rho * u
   endif
   endfunction guard_value_nomp
endmodule amr_ghost_bench_kernels

program test_amr_ghost_bench
!< AMR ghost-fill benchmark (2:1 neighbourhoods, 2026-11-25): ADAM's local ghost fill on a real 2:1 grid, built by
!< ADAM's own tree, grid and maps objects, against kernels that run over ADAM's descriptor table instead of its
!< per-cell rows. The uniform benchmark (`../ghost_fill_bench.F90`) showed the per-cell map costs a factor 3-5.5 on
!< same-level copies; this one asks whether that holds where a row is an interpolation or a restriction stencil.
!<
!< The grid: the unit cube, octree, blocks of b^3 cells (5 variables, ngc 3), refined uniformly to level `base`, then one
!< more level on every block inside the box [0,s]^3 (s = `box`): 2:1 faces, edges and corners around the box. Domain
!< boundaries are not exchanged (their ghosts are boundary-condition rows, not local ones). The density guard of the
!< seam fill (#101, `maps%seam_density_var` = 1) is on, as in FLUME. The field is smooth and positive.
!<
!< ADAM builds a table `maps%local_map_ghost(f, 1:13)`: one descriptor per (receiver block, donor block, region), its
!< ranges, its index shifts and its refinement relation (`portion`: 0 same level, > 0 finer donor, < 0 coarser donor),
!< then expands it into `maps%local_map_ghost_cell`, one row per ghost cell with its seam metadata, deduplicated so the
!< last descriptor covering a ghost wins (#22 F1). Only the rows go to the GPU. Variants:
!<   V0   update_ghost_local_gpu_dev on the rows: today, the real kernel, one launch over ADAM's rows (since #157 A1 the
!<        rows are sorted by kind, and since #157 B2 the density guard's part of every fine ghost is computed once, by a
!<        first kernel over the prolongation rows);
!<   V0p  the kernel before #157 B2 on the same rows: the guard recomputed for every (fine ghost, variable) by a
!<        verbatim copy of interp_seam_ghost_gpu_dev at b8641a59 (interp_seam_ghost_b8641a59, below); the before of B2
!<        in the same run, and its bitwise check;
!<   V0s  the same kernel on the rows split by kind, one launch per kind (copy / prolongation / restriction): how much
!<        of today's cost is the mixing (warp divergence between a copy and a 216-point stencil);
!<   D1   one kernel per kind over the descriptors: the work items of each descriptor decoded from its ranges, the seam
!<        metadata computed on the device by ADAM's own pure routines, the value by ADAM's own operators
!<        (interp_seam_ghost_gpu_dev, restrict_seam_high_order_gpu_dev, the mean as in V0);
!<   D2   D1 with the descriptors batched into shape classes (same kind, ranges and shifts: only the blocks differ), the
!<        member innermost so that consecutive threads touch consecutive blocks (the uniform benchmark's V3/V5 layout);
!<   V0ng V0 with the density guard off (timing of the interpolation alone, and the reference of D3);
!<   D3   prolongation per coarse anchor (tricubic only, guard off): the union of its children's 4^3 footprints gathered
!<        once, then every child interpolated by ADAM's seam_interpolate_tricubic on its slice: the reads the 8 children
!<        of one anchor share are made once; bitwise equal to V0ng's prolongation.
!< Overlapping descriptors: an owner mask (int32 per stored cell of every block, built on the host from the descriptor
!< order) gives each ghost the descriptor that wins; D1/D2 write a ghost only from its owner. This is ADAM's
!< last-writer rule, so every variant must equal V0 bit for bit; each is checked after its timing.
!<
!< Usage: test_amr_ghost_bench b base box fill restriction nrep mem_gb [fields]
!<   fields: the block-sized fields realm_object%initialize budgets per block (default 170, its own default): the
!<   block capacity is 0.85 mem_gb / (fields x block bytes); a larger grid needs fewer fields or more memory
!<   fill:        tricubic | quintic | weno6 | quintic-mp        restriction: mean | lagrange6 | weno6
!< Output: the grid and its descriptor and row counts by kind, then per variant the median time of a fill (and per kind
!< for V0s, D1, D2), and the bitwise check.

#include "fundal.H"
use :: adam_common_library,             only : realm_object
use :: adam_parameters,                 only : TO_BE_REFINED, TO_NOT_TOUCH
use :: adam_mpih_global,                only : mpih
use :: adam_fnl_field_object,           only : field_fnl_object
use :: adam_fnl_field_kernels,          only : update_ghost_local_copy_gpu_dev
use :: adam_fnl_field_kernels,          only : update_ghost_local_gpu_dev, interp_seam_ghost_gpu_dev, &
                                               interp_seam_value_gpu_dev, seam_guard_density_gpu_dev,  &
                                               seam_guard_value_gpu_dev, restrict_seam_high_order_gpu_dev
use :: adam_fnl_device,                 only : bind_device
use :: adam_seam_interpolation_library, only : SEAM_FILL_TRICUBIC, seam_interpolate_tricubic, SEAM_DENSITY_GUARD, &
                                               seam_meta_unpack, seam_mp_bound, seam_bracket_nodes, seam_bracket_range
use :: adam_seam_interpolation_library, only : SEAM_RESTRICT_MEAN, SEAM_SUB_COINCIDENT, seam_shift_anchor_pos,      &
                                               seam_tricubic_centered_pos, seam_compatible_centered_pos,            &
                                               seam_quintic_centered_pos, seam_meta_pack, seam_restriction_code,   &
                                               seam_restriction_meta_pack
use :: amr_ghost_bench_kernels,         only : interp_seam_ghost_b8641a59, guard_density_nomp, guard_value_nomp
use :: fundal
use :: iso_c_binding,                   only : c_ptr, c_loc, c_f_pointer
use :: mpi
use :: penf,                            only : I4P, I8P, R8P, str

implicit none

integer(I4P), parameter :: NV = 5_I4P              !< Variables (FLUME Euler).
integer(I4P), parameter :: KCOPY = 0_I4P           !< Kind: same-level copy.
integer(I4P), parameter :: KREST = 1_I4P           !< Kind: fine->coarse restriction (finer donor).
integer(I4P), parameter :: KPROL = 2_I4P           !< Kind: coarse->fine prolongation (coarser donor).
character(len=13), parameter :: KNAME(0:2) = [character(len=13) :: 'copy', 'restriction', 'prolongation']

type(realm_object)          :: realm                !< The realm.
type(field_fnl_object)      :: field_fnl            !< FNL field helper.
real(R8P), pointer          :: q_gpu(:,:,:,:,:)     !< Device field (b, i, j, k, v).
real(R8P),    allocatable   :: q(:,:,:,:,:)         !< Host field (v, i, j, k, b).
real(R8P),    allocatable   :: q_t(:,:,:,:,:)       !< Host transposed field (b, i, j, k, v), the initial state.
real(R8P),    allocatable   :: q_ref(:,:,:,:,:)     !< V0's result (b, i, j, k, v).
real(R8P),    allocatable   :: q_chk(:,:,:,:,:)     !< A variant's result.
integer(I4P)                :: b, nb, ngc, n, base, nrep, ri, rj, rk, fill, restr, ierr, nfields
real(R8P)                   :: box, mem_gb
character(len=32)           :: arg, fill_name, restr_name
character(:), allocatable   :: filename
! descriptors (from maps%local_map_ghost), host and device
integer(I4P)                :: nf                   !< Descriptors.
integer(I4P), allocatable   :: dbr(:), dbs(:), dkind(:), dlo(:,:), dhi(:,:), ddl(:,:)
integer(I4P), allocatable   :: owner(:,:,:,:)       !< Winning descriptor per stored cell of every block (0: none).
! D1: per kind, the descriptor list and the prefix of its work items
integer(I4P)                :: d1n(0:2)             !< Descriptors per kind.
integer(I4P), allocatable   :: d1l(:), d1p(:)       !< Concatenated lists and prefixes (kind segments).
integer(I4P)                :: d1o(0:3)             !< Segment offsets into d1l.
integer(I4P)                :: d1w(0:2)             !< Work items per kind.
integer(I4P), allocatable   :: d3p(:)               !< D3: prefix of the anchors of the prolongation descriptors.
integer(I4P)                :: d3w                  !< D3: anchors.
! D2: shape classes
integer(I4P)                :: ncls                 !< Classes.
integer(I4P), allocatable   :: crep(:), cnm(:), cmo(:), cmem(:), cpre(:) !< Representative, members, member offset, members, prefix.
integer(I4P)                :: c2o(0:3)             !< Class segment offsets per kind.
integer(I4P)                :: c2w(0:2)             !< Work items per kind.
! V0s: rows split by kind
integer(I8P), pointer       :: rows_k0(:,:) => null(), rows_k1(:,:) => null(), rows_k2(:,:) => null()
integer(I4P)                :: nrows_k(0:2)
real(R8P),    pointer       :: rho_k(:) => null()   !< The guard's scratch of rows_k2 (V0s).
integer(I4P), pointer       :: prol_k(:) => null()  !< The flag-4 rows of rows_k2: all of them (V0s).
integer(I4P), pointer       :: no_rows(:) => null() !< No flag-4 rows (V0s copy and restriction launches, V0ng).
! V0k: ADAM's rows sorted by kind (copy, restriction, prolongation), stably
integer(I8P), pointer       :: rows_kind(:,:) => null()
integer(I4P), pointer       :: prol_kind(:) => null()
real(R8P),    pointer       :: rho_kind(:) => null()
! C (#157 C): compact rows, three int32 per row: the donor and receiver cell offsets in one variable plane of q_gpu
! (b fastest), and 0 for a copy or the row's index in ADAM's map for a restriction or a prolongation (its stencil reads
! the full row); in ADAM's order (Ca) and sorted by receiver offset, so that the receiving block runs fastest (Cb)
integer(I4P), pointer       :: ca_s(:) => null(), ca_r(:) => null(), ca_x(:) => null()
integer(I4P), pointer       :: cb_s(:) => null(), cb_r(:) => null(), cb_x(:) => null()
integer(I4P), pointer       :: cc_s(:) => null(), cc_r(:) => null(), cc_x(:) => null()
integer(I4P), pointer       :: ce_s(:) => null(), ce_r(:) => null(), ce_x(:) => null() !< Ce: prolongations, restrictions,
                                                                                     !< then copies, block fastest.
integer(I4P), pointer       :: cf_s(:) => null(), cf_r(:) => null(), cf_x(:) => null() !< Cf: the heavy rows in ADAM's
                                                                                     !< order, then the copies, block fastest.
integer(I4P), pointer       :: cg_s(:) => null(), cg_r(:) => null(), cg_x(:) => null() !< Cg: the copies, block fastest, then
                                                                                     !< the heavy rows in ADAM's order.
real(R8P),    pointer       :: q_flat(:) => null()  !< q_gpu seen as one array (the same device memory).
integer(I4P), pointer       :: hh_s(:) => null(), hh_r(:) => null(), hh_x(:) => null() !< The heavy rows alone, ADAM's
                                                                                     !< order (Ch's first launch).
integer(I4P), pointer       :: kp(:,:) => null()          !< Kp: the copy rows as (donor b, donor ijk, receiver b,
                                                          !< receiver ijk), ijk packed 10 bits each (+512), sorted as Kb.
integer(I4P), pointer       :: kl(:,:) => null()          !< Kl, Kf (#173): the copy rows as (donor b, donor l, receiver b,
                                                          !< receiver l), l the 1-based linear index of the cell in its
                                                          !< block (ghosts included, i fastest), sorted as Kb.
integer(I8P), pointer       :: heavy_rows(:,:) => null() !< Ci: ADAM's rows without the copies, ADAM's order.
integer(I4P), pointer       :: full_prol(:) => null()    !< C*: the flag-4 rows of ADAM's full map (since #157 C4 the
real(R8P),    pointer       :: full_rho(:) => null()     !< maps' own list and scratch index its heavy rows), scratch.
integer(I4P), pointer       :: heavy_prol(:) => null()   !< Ci: its flag-4 rows.
real(R8P),    pointer       :: heavy_rho(:) => null()    !< Ci: the guard's scratch per row.
integer(I4P), pointer       :: ka_s(:) => null(), ka_r(:) => null() !< The copy rows alone, ADAM's order (Ka).
integer(I4P), pointer       :: kb_s(:) => null(), kb_r(:) => null() !< The copy rows alone, receiver block fastest (Kb).
integer(I4P), pointer       :: kd_s(:) => null(), kd_r(:) => null() !< The copy rows alone, donor block fastest (Kd).
integer(I4P)                :: plane                !< Cells of one variable plane of q_gpu (with the ghosts).
real(R8P),    allocatable   :: t(:)

call mpih%initialize(do_mpi_init=.true., do_device_init=.false.)
call bind_device()
call get_args()
call build_realm()
call describe()
call build_device_state()
allocate(t(nrep))

call time_v0()
call build_compact()
call time_c()
call time_k()
call time_v0p()
call time_v0k()
call time_v0s()
call time_d(2_I4P)
call time_d(1_I4P)
call time_v0ng_d3()
call time_parts()
call mpih%finalize

contains

   subroutine get_args()
   !< b base box fill restriction nrep mem_gb.
   character(len=32) :: a(8)
   integer(I4P)      :: k

   a = [character(len=32) :: '24', '3', '0.5', 'tricubic', 'mean', '30', '8.0', '170']
   do k=1, min(8, command_argument_count())
      call get_command_argument(k, a(k))
   enddo
   read(a(1), *) n ; read(a(2), *) base ; read(a(3), *) box ; fill_name = a(4) ; restr_name = a(5)
   read(a(6), *) nrep ; read(a(7), *) mem_gb ; read(a(8), *) nfields
   endsubroutine get_args

   subroutine build_realm()
   !< Write the input, build the realm, refine uniformly to `base`, refine the box once more, fill the interior.
   integer(I4P) :: i, j, k
   real(R8P)    :: x, y, z, pi

   filename = 'amr-ghost-bench.ini'
   call write_input()
   call realm%initialize(filename=filename, memory_avail=mem_gb, nv=NV, fields_number=nfields)
   ngc = realm%adam%grid%ngc
   allocate(q(NV,1-ngc:n+ngc,1-ngc:n+ngc,1-ngc:n+ngc,1:realm%adam%field%nb))
   q = 1._R8P
   call realm%adam%refine_uniform(refinement_levels=realm%adam%tree%iu_ref_levels, q=q, do_mpi_redistribute=.true., &
                                  do_blocks_reorder=.false.)
   realm%adam%field%refinements_needed = [(TO_NOT_TOUCH, b=1, realm%adam%field%blocks_number)]
   do b=1, realm%adam%field%blocks_number
      if (all(realm%adam%field%emax(:,b) <= box + 1.e-12_R8P)) realm%adam%field%refinements_needed(b) = TO_BE_REFINED
   enddo
   call realm%adam%amr_update(q=q, is_marked_by_field=.true., do_mpi_redistribute=.true., do_blocks_reorder=.false.)
   nb = realm%adam%field%blocks_number
   pi = acos(-1._R8P)
   q = -1._R8P
   do b=1, nb ; do k=1, n ; do j=1, n ; do i=1, n
      x = realm%adam%field%x_cell(i,b) ; y = realm%adam%field%y_cell(j,b) ; z = realm%adam%field%z_cell(k,b)
      q(1,i,j,k,b) = 1._R8P + 0.2_R8P * sin(2*pi*x) * sin(2*pi*y) * sin(2*pi*z)  ! density, positive
      q(2,i,j,k,b) = 0.3_R8P * cos(2*pi*x) * sin(2*pi*z)
      q(3,i,j,k,b) = 0.2_R8P * sin(2*pi*y)
      q(4,i,j,k,b) = -0.1_R8P * cos(2*pi*z)
      q(5,i,j,k,b) = 2.5_R8P + 0.1_R8P * cos(2*pi*(x + y + z))
   enddo ; enddo ; enddo ; enddo
   ri = realm%adam%maps%refine_ratio(1) ; rj = realm%adam%maps%refine_ratio(2) ; rk = realm%adam%maps%refine_ratio(3)
   fill = realm%adam%maps%seam_ghost_fill ; restr = realm%adam%maps%seam_restriction
   endsubroutine build_realm

   subroutine write_input()
   !< The sections realm_object%initialize reads; [amr] carries the seam regimes under test.
   integer(I4P) :: u

   open(newunit=u, file=filename, action='write', status='replace')
   write(u, '(A)') '[IO]'
   write(u, '(A)') 'output_basename = amr-ghost-bench'
   write(u, '(A)') 'it_save = 999999'
   write(u, '(A)') 'restart = .false.'
   write(u, '(A)') 'restart_basename = amr-ghost-bench-restart'
   write(u, '(A)') 'restart_save = 999999'
   write(u, '(A)') 'residuals_save = 999999'
   write(u, '(A)') 'save_memory_status = .false.'
   write(u, '(A)') 'save_residual_fields = .false.'
   write(u, '(A)') 'save_curl_fields = .false.'
   write(u, '(A)') 'save_divergence_fields = .false.'
   write(u, '(A)') 'save_gradient_fields = .false.'
   write(u, '(A)') 'save_laplacian_fields = .false.'
   write(u, '(A)') '[grid]'
   write(u, '(A)') 'ni = '//trim(str(n, .true.))
   write(u, '(A)') 'nj = '//trim(str(n, .true.))
   write(u, '(A)') 'nk = '//trim(str(n, .true.))
   write(u, '(A)') 'ngc = 3'
   write(u, '(A)') 'emin_x = 0.0'
   write(u, '(A)') 'emin_y = 0.0'
   write(u, '(A)') 'emin_z = 0.0'
   write(u, '(A)') 'emax_x = 1.0'
   write(u, '(A)') 'emax_y = 1.0'
   write(u, '(A)') 'emax_z = 1.0'
   write(u, '(A)') 'null_x = .false.'
   write(u, '(A)') 'null_y = .false.'
   write(u, '(A)') 'null_z = .false.'
   write(u, '(A)') '[amr]'
   write(u, '(A)') 'max_level = '//trim(str(base + 1, .true.))
   write(u, '(A)') 'ratio = 8'
   write(u, '(A)') 'iu_ref_levels = '//trim(str(base, .true.))
   write(u, '(A)') 'i_prune = 0'
   write(u, '(A)') 'j_prune = 0'
   write(u, '(A)') 'k_prune = 0'
   write(u, '(A)') 'l_prune = -1'
   write(u, '(A)') 'frequency = 999999'
   write(u, '(A)') 'iters = 1'
   write(u, '(A)') 'markers_number = 0'
   write(u, '(A)') 'seam_ghost_fill = '//trim(fill_name)
   write(u, '(A)') 'seam_restriction = '//trim(restr_name)
   write(u, '(A)') '[field]'
   write(u, '(A)') 'nv = '//trim(str(NV, .true.))
   write(u, '(A)') '[runge_kutta]'
   write(u, '(A)') 'scheme = runge-kutta-ssp-33'
   write(u, '(A)') '[weno]'
   write(u, '(A)') 'scheme = weno-u-5'
   write(u, '(A)') 'ror_number = 0'
   write(u, '(A)') 'ror_threshold = 0.9'
   write(u, '(A)') 'ror_vars_number = 0'
   write(u, '(A)') 'enable_ror_stats = .false.'
   write(u, '(A)') 'ib_reduction_extent = 0'
   write(u, '(A)') 'ib_reduced_order = 2'
   write(u, '(A)') '[fdv]'
   write(u, '(A)') 'fdv_scheme = fd'
   write(u, '(A)') 'fdv_order = 2'
   write(u, '(A)') '[solids]'
   write(u, '(A)') 'number = 0'
   write(u, '(A)') 'n_eikonal = 0'
   write(u, '(A)') '[slices]'
   write(u, '(A)') 'slices_number = 0'
   close(u)
   endsubroutine write_input

   subroutine describe()
   !< The grid, the descriptors and rows by kind, the duplicates the dedupe removed; build owner, D1 and D2 tables.
   integer(I8P) :: covered(0:2), cells
   integer(I4P) :: f, k, i, j, kk, ic, jc, kc, rr(3), lo(3), hi(3), dl(3), m, c, w
   integer(I4P), allocatable :: key(:,:), order(:)
   logical      :: same

   associate(lmg => realm%adam%maps%local_map_ghost, cellmap => realm%adam%maps%local_map_ghost_cell)
   nf = size(lmg, dim=1)
   allocate(dbr(nf), dbs(nf), dkind(nf), dlo(3,nf), dhi(3,nf), ddl(3,nf))
   rr = [ri, rj, rk]
   do f=1, nf
      dbr(f) = int(lmg(f,1), I4P) ; dbs(f) = int(lmg(f,2), I4P)
      dlo(:,f) = int(lmg(f,5:7), I4P) ; dhi(:,f) = int(lmg(f,8:10), I4P) ; ddl(:,f) = int(lmg(f,11:13), I4P)
      if (lmg(f,4) == 0) then
         dkind(f) = KCOPY
      elseif (lmg(f,4) > 0) then
         dkind(f) = KREST
      else
         dkind(f) = KPROL
      endif
   enddo
   ! owner mask: the last descriptor covering a receiver cell wins (the dedupe's last-writer rule)
   allocate(owner(nb,1-ngc:n+ngc,1-ngc:n+ngc,1-ngc:n+ngc)) ; owner = 0 ; covered = 0
   do f=1, nf
      do kk=dlo(3,f), dhi(3,f) ; do j=dlo(2,f), dhi(2,f) ; do i=dlo(1,f), dhi(1,f)
         if (dkind(f) /= KPROL) then
            owner(dbr(f),i,j,kk) = f ; covered(dkind(f)) = covered(dkind(f)) + 1
         else
            do kc=0,rk-1 ; do jc=0,rj-1 ; do ic=0,ri-1
               lo = [ri*i + ddl(1,f) + ic, rj*j + ddl(2,f) + jc, rk*kk + ddl(3,f) + kc]
               if (any(lo < 1-ngc) .or. any(lo > n+ngc)) cycle
               owner(dbr(f),lo(1),lo(2),lo(3)) = f ; covered(KPROL) = covered(KPROL) + 1
            enddo ; enddo ; enddo
         endif
      enddo ; enddo ; enddo
   enddo
   ! rows by kind (column 9: 1 copy, 4 prolongation, 8 restriction)
   nrows_k(0) = count(cellmap(:,9) == 1) ; nrows_k(2) = count(cellmap(:,9) == 4) ; nrows_k(1) = count(cellmap(:,9) == 8)
   cells = int(nb, I8P) * int(n, I8P)**3
   print '(A,I3,A,I2,A,F5.3,A,A,A,A)', '# b ', n, ' base level ', base, ' box ', box, ' fill ', trim(fill_name), &
         ' restriction ', trim(restr_name)
   print '(A,I7,A,F9.3,A,I3,A,I3)', '# blocks ', nb, ' cells ', real(cells, R8P) / 1e6_R8P, ' M, levels ', base, '-', base+1
   print '(A,I8,A,3I8,A)', '# descriptors ', nf, ' (copy, restriction, prolongation: ', count(dkind == KCOPY), &
         count(dkind == KREST), count(dkind == KPROL), ')'
   print '(A,I10,A,3I10,A)', '# rows ', size(cellmap, dim=1), ' (copy, restriction, prolongation: ', nrows_k(0), &
         nrows_k(1), nrows_k(2), ')'
   print '(A,3I10,A)', '# cells the descriptors cover (copy, restriction, prolongation) ', covered, &
         ' (minus the rows: the duplicates the dedupe removed)'
   ! D1 tables: per kind the descriptor list and the prefix of its work items (cells; anchors x r^3 for prolongation)
   d1n = [count(dkind == KCOPY), count(dkind == KREST), count(dkind == KPROL)]
   d1o(0) = 0 ; d1o(1) = d1n(0) ; d1o(2) = d1n(0) + d1n(1) ; d1o(3) = nf
   allocate(d1l(nf), d1p(0:nf+2))
   m = 0
   do k=0, 2
      do f=1, nf
         if (dkind(f) == k) then ; m = m + 1 ; d1l(m) = f ; endif
      enddo
   enddo
   do k=0, 2
      w = 0
      d1p(d1o(k) + k) = 0
      do m=d1o(k)+1, d1o(k+1)
         f = d1l(m)
         w = w + product(dhi(:,f) - dlo(:,f) + 1) * merge(ri*rj*rk, 1, k == KPROL)
         d1p(m + k) = w
      enddo
      d1w(k) = w
   enddo
   ! D3 table: the anchors of each prolongation descriptor (no r^3 factor)
   allocate(d3p(0:d1n(2)))
   d3p(0) = 0
   do m=1, d1n(2)
      f = d1l(d1o(2) + m)
      d3p(m) = d3p(m-1) + product(dhi(:,f) - dlo(:,f) + 1)
   enddo
   d3w = d3p(d1n(2))
   ! D2 tables: shape classes (kind, lo, hi, dl), members sorted by receiver block
   allocate(key(10,nf), order(nf))
   do f=1, nf
      key(:,f) = [dkind(f), dlo(:,f), dhi(:,f), ddl(:,f)]
   enddo
   order = [(f, f=1, nf)]
   call sort_by_key(order)
   allocate(crep(nf), cnm(nf), cmo(nf+1), cmem(nf), cpre(0:nf+2))
   ncls = 0 ; c2o = 0
   do m=1, nf
      f = order(m)
      same = .false.
      if (ncls > 0) same = all(key(:,f) == key(:,crep(ncls)))
      if (.not.same) then
         ncls = ncls + 1 ; crep(ncls) = f ; cnm(ncls) = 0 ; cmo(ncls) = m - 1
      endif
      cnm(ncls) = cnm(ncls) + 1 ; cmem(m) = f
   enddo
   cmo(ncls+1) = nf
   do k=0, 2
      c2o(k+1) = c2o(k)
      do c=1, ncls
         if (dkind(crep(c)) == k) c2o(k+1) = c2o(k+1) + 1
      enddo
   enddo
   do k=0, 2
      w = 0
      cpre(c2o(k) + k) = 0
      do c=c2o(k)+1, c2o(k+1)
         f = crep(c)
         w = w + product(dhi(:,f) - dlo(:,f) + 1) * merge(ri*rj*rk, 1, k == KPROL) * cnm(c)
         cpre(c + k) = w
      enddo
      c2w(k) = w
   enddo
   print '(A,I6,A,3I6,A)', '# shape classes ', ncls, ' (copy, restriction, prolongation: ', c2o(1)-c2o(0), &
         c2o(2)-c2o(1), c2o(3)-c2o(2), ')'
   endassociate
   endsubroutine describe

   subroutine sort_by_key(order)
   !< Sort the descriptors by (kind, lo, hi, dl), then receiver block: classes become contiguous runs (merge sort).
   integer(I4P), intent(inout) :: order(:)
   integer(I4P), allocatable   :: tmp(:)
   integer(I4P)                :: width, lo, mid, hi, a, z, k

   allocate(tmp(size(order)))
   width = 1
   do while (width < size(order))
      lo = 1
      do while (lo <= size(order))
         mid = min(lo + width - 1, size(order)) ; hi = min(lo + 2 * width - 1, size(order))
         a = lo ; z = mid + 1 ; k = lo
         do while (k <= hi)
            if (z > hi) then
               tmp(k) = order(a) ; a = a + 1
            elseif (a > mid) then
               tmp(k) = order(z) ; z = z + 1
            elseif (less(order(a), order(z)) .or. .not.less(order(z), order(a))) then
               tmp(k) = order(a) ; a = a + 1
            else
               tmp(k) = order(z) ; z = z + 1
            endif
            k = k + 1
         enddo
         lo = hi + 1
      enddo
      order = tmp
      width = 2 * width
   enddo
   endsubroutine sort_by_key

   logical function less(f, g)
   !< Key order: kind, lo, hi, dl, then the receiver block.
   integer(I4P), intent(in) :: f, g
   integer(I4P)             :: a(11), z(11), k

   a = [dkind(f), dlo(:,f), dhi(:,f), ddl(:,f), dbr(f)]
   z = [dkind(g), dlo(:,g), dhi(:,g), ddl(:,g), dbr(g)]
   less = .false.
   do k=1, 11
      if (a(k) /= z(k)) then
         less = a(k) < z(k) ; return
      endif
   enddo
   endfunction less

   subroutine build_device_state()
   !< The device field and its initial state; the per-kind row maps (V0s); the descriptor tables (D1, D2).
   integer(I8P), allocatable :: tmp(:,:)
   integer(I4P)              :: k, r, flag(0:2)

   realm%adam%maps%seam_density_var = 1_I4P ! the density guard of the seam fill, on as in FLUME (#101)
   nullify(q_gpu)
   call field_fnl%initialize(grid=realm%adam%grid, field=realm%adam%field, maps=realm%adam%maps, q_gpu=q_gpu)
   allocate(q_t(1:realm%adam%field%nb,1-ngc:n+ngc,1-ngc:n+ngc,1-ngc:n+ngc,1:NV))
   do b=1, realm%adam%field%nb
      q_t(b,:,:,:,:) = reshape(q(:,:,:,:,b), [n+2*ngc, n+2*ngc, n+2*ngc, NV], order=[4, 1, 2, 3])
   enddo
   flag = [1, 8, 4]
   associate(cellmap => realm%adam%maps%local_map_ghost_cell)
   do k=0, 2
      tmp = cellmap(pack([(b, b=1, size(cellmap, dim=1))], cellmap(:,9) == flag(k)), :)
      select case(k)
      case(0) ; call dev_assign_to_device(dst=rows_k0, src=tmp)
      case(1) ; call dev_assign_to_device(dst=rows_k1, src=tmp)
      case(2) ; call dev_assign_to_device(dst=rows_k2, src=tmp)
      endselect
   enddo
   endassociate
   if (nrows_k(2) > 0) then
      call dev_assign_to_device(dst=rho_k, src=spread(0._R8P, dim=1, ncopies=nrows_k(2)))
      call dev_assign_to_device(dst=prol_k, src=[(b, b=1, nrows_k(2))])
   endif
   ! explicit loops: a reallocating assignment from vector-subscripted sections crashed (nvfortran 26.9)
   if (allocated(tmp)) deallocate(tmp)
   allocate(tmp(size(realm%adam%maps%local_map_ghost_cell, dim=1), size(realm%adam%maps%local_map_ghost_cell, dim=2)))
   r = 0
   do k=0, 2
      do b=1, size(realm%adam%maps%local_map_ghost_cell, dim=1)
         if (realm%adam%maps%local_map_ghost_cell(b,9) /= flag(k)) cycle
         r = r + 1
         tmp(r,:) = realm%adam%maps%local_map_ghost_cell(b,:)
      enddo
   enddo
   call dev_assign_to_device(dst=rows_kind, src=tmp)
   if (nrows_k(2) > 0) then
      call dev_assign_to_device(dst=prol_kind, src=[(b, b=size(tmp, dim=1)-nrows_k(2)+1, size(tmp, dim=1))])
      call dev_assign_to_device(dst=rho_kind, src=spread(0._R8P, dim=1, ncopies=size(tmp, dim=1)))
   endif
   !$acc enter data copyin(dbr, dbs, dkind, dlo, dhi, ddl, owner, d1l, d1p, d1o, crep, cnm, cmo, cmem, cpre, c2o, d3p)
   !$omp target enter data map(to: dbr, dbs, dkind, dlo, dhi, ddl, owner, d1l, d1p, d1o, crep, cnm, cmo, cmem, cpre, c2o, d3p)
   endsubroutine build_device_state

   subroutine reset()
   !< The initial state on the device: every ghost back to -1.
   call dev_memcpy_to_device(dst=q_gpu, src=q_t)
   endsubroutine reset

   subroutine fetch(dst)
   !< The device field into dst.
   real(R8P), allocatable, intent(inout) :: dst(:,:,:,:,:)

   if (.not.allocated(dst)) allocate(dst, mold=q_t)
   call dev_memcpy_from_device(dst=dst, src=q_gpu)
   endsubroutine fetch

   real(R8P) function wall()
   !< Wall clock, s.
   integer(I8P) :: c, rate

   call system_clock(c, rate)
   wall = real(c, R8P) / real(rate, R8P)
   endfunction wall

   real(R8P) function median(a)
   !< Median of the timings.
   real(R8P), intent(in) :: a(:)
   real(R8P)             :: s(size(a)), x
   integer(I4P)          :: k, l

   s = a
   do k=2, size(s)
      x = s(k) ; l = k - 1
      do while (l >= 1)
         if (s(l) <= x) exit
         s(l+1) = s(l) ; l = l - 1
      enddo
      s(l+1) = x
   enddo
   median = s((size(s) + 1) / 2)
   endfunction median

   subroutine time_v0()
   !< V0: ADAM's kernel on its rows.
   integer(I4P) :: r
   real(R8P)    :: t0

   call reset()
   ! V0 is the first variant timed: fill for one second first, or the GPU is not yet at speed (on an A30 three fills
   ! left V0 38 % slower than the same fill timed at the end of the run, V0b)
   t0 = wall()
   do while (wall() - t0 < 1._R8P)
      call field_fnl%update_ghost_local_gpu(q_gpu=q_gpu) ; !$acc wait
   enddo
   do r=1, nrep
      !$acc wait
      t0 = wall() ; call field_fnl%update_ghost_local_gpu(q_gpu=q_gpu) ; !$acc wait
      t(r) = wall() - t0
   enddo
   call fetch(q_ref)
   print '(A,F10.3,A)', 'V0  ADAM rows, one launch       median ', median(t)*1e3_R8P, ' ms'
   endsubroutine time_v0

   subroutine build_compact()
   !< The compact rows of the C variants from ADAM's rows: Ca in ADAM's order; Cb sorted by receiver offset (within one
   !< variable plane: the receiving block fastest, then i, j, k); Cc sorted by kind, then receiver offset. Every row
   !< writes one ghost and reads real cells only (#22 F1), so any order gives the same values.
   integer(I4P), allocatable :: s_(:), r_(:), x_(:), ord(:), key2(:)
   integer(I4P)              :: nr, m, nbt, nt, k
   integer(I8P)              :: kk
   type(c_ptr)               :: cp
   integer(I8P), allocatable :: hm(:,:) !< Ci: the heavy rows.
   integer(I8P), allocatable :: hl(:,:) !< Kl, Kf: the copy rows with the linear cell index (#173).
   integer(I4P)              :: h, np4  !< Ci: heavy rows, flag-4 rows.

   nbt = size(q_gpu, dim=1) ; nt = n + 2 * ngc
   if (int(nbt, I8P) * int(nt, I8P)**3 * int(NV, I8P) >= int(huge(1_I4P), I8P)) error stop 'C: field too large for int32'
   plane = nbt * nt**3
   cp = c_loc(q_gpu)
   call c_f_pointer(cp, q_flat, [plane * NV])
   associate(cm => realm%adam%maps%local_map_ghost_cell)
   nr = size(cm, dim=1)
   allocate(s_(nr), r_(nr), x_(nr), ord(nr), key2(nr))
   do m=1, nr
      s_(m) = int(cm(m,1) - 1 + nbt * ((cm(m,3) + ngc - 1) + nt * ((cm(m,4) + ngc - 1) + nt * (cm(m,5) + ngc - 1))), I4P)
      r_(m) = int(cm(m,2) - 1 + nbt * ((cm(m,6) + ngc - 1) + nt * ((cm(m,7) + ngc - 1) + nt * (cm(m,8) + ngc - 1))), I4P)
      x_(m) = 0 ; if (cm(m,9) /= 1) x_(m) = m
      key2(m) = 0 ; if (cm(m,9) == 8) key2(m) = 1 ; if (cm(m,9) == 4) key2(m) = 2
   enddo
   endassociate
   call dev_assign_to_device(dst=ca_s, src=s_) ; call dev_assign_to_device(dst=ca_r, src=r_)
   call dev_assign_to_device(dst=ca_x, src=x_)
   ord = [(m, m=1, nr)]
   call sort_rows(ord, r_)
   call dev_assign_to_device(dst=cb_s, src=s_(ord)) ; call dev_assign_to_device(dst=cb_r, src=r_(ord))
   call dev_assign_to_device(dst=cb_x, src=x_(ord))
   ord = [(m, m=1, nr)]
   do m=1, nr ; kk = int(key2(m), I8P) * int(plane, I8P) + int(r_(m), I8P) ; enddo
   call sort_rows_kind(ord, r_, key2)
   call dev_assign_to_device(dst=cc_s, src=s_(ord)) ; call dev_assign_to_device(dst=cc_r, src=r_(ord))
   call dev_assign_to_device(dst=cc_x, src=x_(ord))
   ! Ce: the heavy rows first (prolongation, restriction), so that they start first and no tail is left, then the copies
   ord = [(m, m=1, nr)]
   call sort_rows_kind(ord, r_, 2 - key2)
   call dev_assign_to_device(dst=ce_s, src=s_(ord)) ; call dev_assign_to_device(dst=ce_r, src=r_(ord))
   call dev_assign_to_device(dst=ce_x, src=x_(ord))
   ! Cf, Cg: the heavy rows keep ADAM's order (the children of an anchor stay neighbours: their footprints are shared in
   ! the caches), the copies sorted by receiver offset; heavy rows first (Cf) or last (Cg)
   do m=1, nr ; key2(m) = merge(m, r_(m), x_(m) /= 0) ; enddo
   ord = [(m, m=1, nr)]
   call sort_rows_kind(ord, key2, merge(0, 1, x_ /= 0))
   call dev_assign_to_device(dst=cf_s, src=s_(ord)) ; call dev_assign_to_device(dst=cf_r, src=r_(ord))
   call dev_assign_to_device(dst=cf_x, src=x_(ord))
   ord = [(m, m=1, nr)]
   call sort_rows_kind(ord, key2, merge(1, 0, x_ /= 0))
   call dev_assign_to_device(dst=cg_s, src=s_(ord)) ; call dev_assign_to_device(dst=cg_r, src=r_(ord))
   call dev_assign_to_device(dst=cg_x, src=x_(ord))
   ! C*: the flag-4 rows of the full map and a scratch per row (run_c indexes the full map)
   if (count(realm%adam%maps%local_map_ghost_cell(:,9) == 4) > 0) then
      call dev_assign_to_device(dst=full_prol, src=pack([(m, m=1, nr)], realm%adam%maps%local_map_ghost_cell(:,9) == 4))
      call dev_assign_to_device(dst=full_rho, src=spread(0._R8P, dim=1, ncopies=nr))
   endif
   ! Ci: ADAM's rows without the copies (int64, ADAM's order), for ADAM's own kernel, its flag-4 rows and scratch
   associate(cm => realm%adam%maps%local_map_ghost_cell)
      allocate(hm(count(cm(:,9) /= 1), size(cm, dim=2)))
      h = 0 ; np4 = 0
      do m=1, size(cm, dim=1)
         if (cm(m,9) == 1) cycle
         h = h + 1 ; hm(h,:) = cm(m,:) ; if (cm(m,9) == 4) np4 = np4 + 1
      enddo
      call dev_assign_to_device(dst=heavy_rows, src=hm)
      if (np4 > 0) then
         call dev_assign_to_device(dst=heavy_prol, src=pack([(m, m=1, h)], hm(:,9) == 4))
         call dev_assign_to_device(dst=heavy_rho, src=spread(0._R8P, dim=1, ncopies=h))
      endif
   endassociate
   ! the heavy rows alone, ADAM's order (Ch: their launch, then the copies' launch Kb)
   call dev_assign_to_device(dst=hh_s, src=pack(s_, x_ /= 0)) ; call dev_assign_to_device(dst=hh_r, src=pack(r_, x_ /= 0))
   call dev_assign_to_device(dst=hh_x, src=pack(x_, x_ /= 0))
   ! Kp: the copy rows packed for the 5-D field, receiver offset order
   associate(cm => realm%adam%maps%local_map_ghost_cell)
      ord = [(m, m=1, size(r_))]
      call sort_rows(ord, r_)
      if (allocated(hm)) deallocate(hm)
      if (allocated(hl)) deallocate(hl)
      allocate(hm(4, count(x_ == 0)), hl(4, count(x_ == 0))) ; h = 0
      do m=1, size(ord)
         if (x_(ord(m)) /= 0) cycle
         h = h + 1
         hm(1,h) = cm(ord(m),1) ; hm(3,h) = cm(ord(m),2)
         hm(2,h) = (cm(ord(m),3) + 512) + 1024 * ((cm(ord(m),4) + 512) + 1024 * (cm(ord(m),5) + 512))
         hm(4,h) = (cm(ord(m),6) + 512) + 1024 * ((cm(ord(m),7) + 512) + 1024 * (cm(ord(m),8) + 512))
         ! Kl, Kf (#173): the same rows with the linear cell index l = i0 + nt (j0 + nt k0) + 1, i0 = i + ngc - 1
         hl(1,h) = hm(1,h) ; hl(3,h) = hm(3,h)
         hl(2,h) = (cm(ord(m),3) + ngc - 1) + nt * ((cm(ord(m),4) + ngc - 1) + nt * (cm(ord(m),5) + ngc - 1)) + 1
         hl(4,h) = (cm(ord(m),6) + ngc - 1) + nt * ((cm(ord(m),7) + ngc - 1) + nt * (cm(ord(m),8) + ngc - 1)) + 1
      enddo
      call dev_assign_to_device(dst=kp, src=int(hm, I4P))
      call dev_assign_to_device(dst=kl, src=int(hl, I4P))
      deallocate(hm, hl)
   endassociate
   ! the copy rows alone (flag 1): ADAM's order, receiver offset order, donor offset order
   nr = count(x_ == 0)
   call dev_assign_to_device(dst=ka_s, src=pack(s_, x_ == 0)) ; call dev_assign_to_device(dst=ka_r, src=pack(r_, x_ == 0))
   ord = [(m, m=1, size(r_))]
   call sort_rows(ord, r_)
   call dev_assign_to_device(dst=kb_s, src=pack(s_(ord), x_(ord) == 0))
   call dev_assign_to_device(dst=kb_r, src=pack(r_(ord), x_(ord) == 0))
   ord = [(m, m=1, size(r_))]
   call sort_rows(ord, s_)
   call dev_assign_to_device(dst=kd_s, src=pack(s_(ord), x_(ord) == 0))
   call dev_assign_to_device(dst=kd_r, src=pack(r_(ord), x_(ord) == 0))
   k = nr
   endsubroutine build_compact

   subroutine sort_rows(ord, key)
   !< Stable merge sort of ord by key(ord).
   integer(I4P), intent(inout) :: ord(:)
   integer(I4P), intent(in)    :: key(:)
   integer(I4P), allocatable   :: k2(:)

   allocate(k2(size(key))) ; k2 = 0
   call sort_rows_kind(ord, key, k2)
   endsubroutine sort_rows

   subroutine sort_rows_kind(ord, key, key0)
   !< Stable merge sort of ord by (key0, key).
   integer(I4P), intent(inout) :: ord(:)
   integer(I4P), intent(in)    :: key(:), key0(:)
   integer(I4P), allocatable   :: tmp(:)
   integer(I4P)                :: width, lo, mid, hi, a, z, k
   logical                     :: take_a

   allocate(tmp(size(ord)))
   width = 1
   do while (width < size(ord))
      lo = 1
      do while (lo <= size(ord))
         mid = min(lo + width - 1, size(ord)) ; hi = min(lo + 2 * width - 1, size(ord))
         a = lo ; z = mid + 1 ; k = lo
         do while (k <= hi)
            if (z > hi) then
               take_a = .true.
            elseif (a > mid) then
               take_a = .false.
            else
               take_a = key0(ord(a)) < key0(ord(z)) .or. &
                        (key0(ord(a)) == key0(ord(z)) .and. key(ord(a)) <= key(ord(z)))
            endif
            if (take_a) then
               tmp(k) = ord(a) ; a = a + 1
            else
               tmp(k) = ord(z) ; z = z + 1
            endif
            k = k + 1
         enddo
         lo = hi + 1
      enddo
      ord = tmp
      width = 2 * width
   enddo
   endsubroutine sort_rows_kind

   subroutine time_c()
   !< The C variants (guard on, as V0): Ca, Cb, Cc, each checked bit for bit against V0.
   integer(I4P) :: r, w
   real(R8P)    :: t0
   character(len=40), parameter :: label(9) = [character(len=40) :: 'Ca  compact rows, ADAM order', &
                                               'Cb  compact rows, receiver block fastest', &
                                               'Cc  compact rows, by kind, block fastest', &
                                               'Ce  compact rows, heavy first, then copies', &
                                               'Cf  heavy rows in ADAM order, then copies', &
                                               'Cg  copies, then heavy rows in ADAM order', &
                                               'Ch  heavy rows launch, then copies (Kb)', &
                                               'Ci  ADAM kernel on heavy rows, then Kb', &
                                               'Cj  ADAM kernel on heavy rows, then Kp']

   do w=1, 9
      call reset()
      do r=1, nrep+3
         !$acc wait
         t0 = wall()
         select case(w)
         case(1) ; call run_c(ca_s, ca_r, ca_x, field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, q_flat)
         case(2) ; call run_c(cb_s, cb_r, cb_x, field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, q_flat)
         case(3) ; call run_c(cc_s, cc_r, cc_x, field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, q_flat)
         case(4) ; call run_c(ce_s, ce_r, ce_x, field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, q_flat)
         case(5) ; call run_c(cf_s, cf_r, cf_x, field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, q_flat)
         case(6) ; call run_c(cg_s, cg_r, cg_x, field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, q_flat)
         case(7) ; call run_c(hh_s, hh_r, hh_x, field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, q_flat)
                   call run_copy(kb_s, kb_r, q_flat)
         case(8) ; call update_ghost_local_gpu_dev(ngc=ngc, seam_ghost_fill=fill, seam_restriction=restr, ri=ri, rj=rj, &
                                                   rk=rk, l_map_ghost_cell_gpu=heavy_rows, q_gpu=q_gpu, seam_density_var=1, &
                                                   prolongation_rows_gpu=heavy_prol, seam_rho_gpu=heavy_rho)
                   call run_copy(kb_s, kb_r, q_flat)
         case(9) ; call update_ghost_local_gpu_dev(ngc=ngc, seam_ghost_fill=fill, seam_restriction=restr, ri=ri, rj=rj, &
                                                   rk=rk, l_map_ghost_cell_gpu=heavy_rows, q_gpu=q_gpu, seam_density_var=1, &
                                                   prolongation_rows_gpu=heavy_prol, seam_rho_gpu=heavy_rho)
                   call run_copy_packed(kp, q_gpu)
         endselect
         !$acc wait
         if (r > 3) t(r-3) = wall() - t0
      enddo
      call fetch(q_chk)
      print '(A,A,F10.3,A,L1)', label(w), ' median ', median(t)*1e3_R8P, ' ms  bitwise vs V0 ', all(q_chk == q_ref)
      if (.not.all(q_chk == q_ref)) print '(A,I12)', '   cells that differ: ', count(q_chk /= q_ref)
   enddo
   endsubroutine time_c

   subroutine time_parts()
   !< The production fill's two launches timed apart (#157 C4), and V0 again at the end of the run (order effects).
   integer(I4P) :: r, w
   real(R8P)    :: t0
   character(len=44), parameter :: label(5) = [character(len=44) :: 'P1  ADAM heavy launch on the maps heavy rows', &
                                               'P2  ADAM copy kernel on the maps copy rows', &
                                               'V0b ADAM fill again (end of run)', &
                                               'X1  heavy launch, guard MP path off (diag)', &
                                               'X0  heavy launch, the same harness kernel   ']

   do w=1, 5
      call reset()
      do r=1, nrep+3
         !$acc wait
         t0 = wall()
         select case(w)
         case(1) ; call update_ghost_local_gpu_dev(ngc=ngc, seam_ghost_fill=fill, seam_restriction=restr, ri=ri, rj=rj,  &
                                                   rk=rk, l_map_ghost_cell_gpu=field_fnl%maps%local_map_ghost_heavy_gpu, &
                                                   q_gpu=q_gpu, seam_density_var=1,                                  &
                                                   prolongation_rows_gpu=field_fnl%maps%local_map_ghost_cell_prol_gpu,&
                                                   seam_rho_gpu=field_fnl%maps%seam_rho_gpu)
         case(2) ; call update_ghost_local_copy_gpu_dev(ngc=ngc, extent=field_fnl%maps%copy_extent,               &
                                                        copy_rows_gpu=field_fnl%maps%local_map_ghost_copy_gpu, q_gpu=q_gpu)
         case(3) ; call field_fnl%update_ghost_local_gpu(q_gpu=q_gpu)
         case(4) ; call run_heavy_nomp(field_fnl%maps%local_map_ghost_heavy_gpu, field_fnl%maps%local_map_ghost_cell_prol_gpu, &
                                       field_fnl%maps%seam_rho_gpu, q_gpu, .true.)
         case(5) ; call run_heavy_nomp(field_fnl%maps%local_map_ghost_heavy_gpu, field_fnl%maps%local_map_ghost_cell_prol_gpu, &
                                       field_fnl%maps%seam_rho_gpu, q_gpu, .false.)
         endselect
         !$acc wait
         if (r > 3) t(r-3) = wall() - t0
      enddo
      print '(A,A,F10.3,A)', label(w), ' median ', median(t)*1e3_R8P, ' ms'
   enddo
   endsubroutine time_parts

   subroutine run_heavy_nomp(m, prol, rho_s, qd, nomp)
   !< Diagnostic, not bitwise: the heavy launch of the C4 fill (restriction and prolongation rows, the guard once per
   !< ghost) with the guard's MP path switched off: a density or a velocity outside its bracketing cells' range is
   !< clamped to that range instead of the MP bound. Bounds what removing the MP path's divergence from the launch
   !< could gain (#157, after B5).
   integer(I8P), pointer, intent(in) :: m(:,:)
   integer(I4P), pointer, intent(in) :: prol(:)
   real(R8P),    pointer             :: rho_s(:)
   real(R8P),    intent(inout)       :: qd(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   logical,      intent(in)          :: nomp   !< The MP path off (X1), or the library's guard (X0, the control).
   integer(I4P)          :: ic, jc, kc, mf, v, p, b_send, b_recv, i_send, j_send, k_send, i_recv, j_recv, k_recv, flag
   integer(I4P)          :: fill_, restr_, ri_, rj_, rk_, ngc_, meta
   logical               :: nomp_
   real(R8P)             :: value_, rho, interpolant

   if (.not.associated(m)) return
   fill_ = fill ; restr_ = restr ; ri_ = ri ; rj_ = rj ; rk_ = rk ; ngc_ = ngc ; nomp_ = nomp
   if (associated(prol)) then
      !$acc parallel loop independent gang vector DEVICEVAR(m, qd, rho_s, prol) firstprivate(fill_, ngc_, nomp_) &
      !$acc& private(mf, meta, b_send, i_send, j_send, k_send, value_, rho)
      !$omp OMPLOOP DEVICEPTR(m, qd, rho_s, prol) firstprivate(fill_, ngc_, nomp_) &
      !$omp& private(mf, meta, b_send, i_send, j_send, k_send, value_, rho)
      do p=1, size(prol, dim=1)
         mf = prol(p)
         b_send = int(m(mf,1), I4P) ; i_send = int(m(mf,3), I4P) ; j_send = int(m(mf,4), I4P)
         k_send = int(m(mf,5), I4P) ; meta = int(m(mf,10), I4P)
         value_ = interp_seam_value_gpu_dev(regime=fill_, meta=meta, ngc=ngc_, q_gpu=qd, v=1, b_send=b_send, &
                                            i_send=i_send, j_send=j_send, k_send=k_send)
         if (nomp_) then
            rho = guard_density_nomp(meta, ngc_, qd, b_send, i_send, j_send, k_send, value_)
         else
            rho = seam_guard_density_gpu_dev(meta=meta, ngc=ngc_, q_gpu=qd, b_send=b_send, i_send=i_send, &
                                             j_send=j_send, k_send=k_send, density_var=1, rho_in=value_)
         endif
         rho_s(mf) = rho
      enddo
   endif
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(m, qd, rho_s) &
   !$acc& firstprivate(fill_, restr_, ri_, rj_, rk_, ngc_, nomp_) private(meta, value_, rho, interpolant)
   !$omp OMPLOOP collapse(2) DEVICEPTR(m, qd, rho_s) firstprivate(fill_, restr_, ri_, rj_, rk_, ngc_, nomp_) &
   !$omp& private(meta, value_, rho, interpolant, ic, jc, kc, b_send, b_recv, i_send, j_send, k_send, i_recv, j_recv, k_recv, flag)
   do v=1, NV
      do mf=1, size(m, dim=1)
         b_send = int(m(mf,1), I4P) ; b_recv = int(m(mf,2), I4P)
         i_send = int(m(mf,3), I4P) ; j_send = int(m(mf,4), I4P) ; k_send = int(m(mf,5), I4P)
         i_recv = int(m(mf,6), I4P) ; j_recv = int(m(mf,7), I4P) ; k_recv = int(m(mf,8), I4P)
         flag = int(m(mf,9), I4P) ; meta = int(m(mf,10), I4P)
         if (flag == 4) then
            interpolant = 0._R8P
            if (v /= 1) interpolant = interp_seam_value_gpu_dev(regime=fill_, meta=meta, ngc=ngc_, q_gpu=qd, v=v, &
                                                                b_send=b_send, i_send=i_send, j_send=j_send, k_send=k_send)
            rho = rho_s(mf)
            if (nomp_) then
               value_ = guard_value_nomp(meta, ngc_, qd, v, b_send, i_send, j_send, k_send, rho, interpolant)
            else
               value_ = seam_guard_value_gpu_dev(meta=meta, ngc=ngc_, q_gpu=qd, v=v, b_send=b_send, i_send=i_send, &
                                                 j_send=j_send, k_send=k_send, density_var=1, rho=rho, &
                                                 value_in=interpolant)
            endif
            qd(b_recv,i_recv,j_recv,k_recv,v) = value_
         elseif (restr_ /= SEAM_RESTRICT_MEAN .and. meta /= 0) then
            qd(b_recv,i_recv,j_recv,k_recv,v) = restrict_seam_high_order_gpu_dev(meta=meta, ngc=ngc_, q_gpu=qd, &
                                                   v=v, b_send=b_send, i_send=i_send, j_send=j_send, k_send=k_send)
         else
            qd(b_recv,i_recv,j_recv,k_recv,v) = 0._R8P
            do kc=0,rk_-1 ; do jc=0,rj_-1 ; do ic=0,ri_-1
               qd(b_recv,i_recv,j_recv,k_recv,v) = qd(b_recv,i_recv,j_recv,k_recv,v) + &
                                                      qd(b_send,i_send+ic,j_send+jc,k_send+kc,v)
            enddo ; enddo ; enddo
            qd(b_recv,i_recv,j_recv,k_recv,v) = qd(b_recv,i_recv,j_recv,k_recv,v) / real(ri_*rj_*rk_, R8P)
         endif
      enddo
   enddo
   endsubroutine run_heavy_nomp



   subroutine time_k()
   !< The copy rows alone over compact rows (Ka, Kb, Kd; Kp packed; Kl, Kf by linear cell index, #173), against V0s's copy launch (ADAM's kernel on the flag-1 rows),
   !< each checked bit for bit on the copied ghosts against V0s's copy launch from the same initial state.
   integer(I4P) :: r, w
   real(R8P)    :: t0
   real(R8P), allocatable :: q_k(:,:,:,:,:)
   character(len=40), parameter :: label(0:6) = [character(len=40) :: 'K0  copy rows, ADAM kernel (V0s copy)', &
                                                'Ka  copy rows, compact, ADAM order', &
                                                'Kb  copy rows, compact, receiver fastest', &
                                                'Kd  copy rows, compact, donor fastest', &
                                                'Kp  copy rows, packed b+ijk, receiver fastest', &
                                                'Kl  copy rows, b+l, 5-D field, divisions', &
                                                'Kf  copy rows, b+l, flat field, int64']

   do w=0, 6
      call reset()
      do r=1, nrep+3
         !$acc wait
         t0 = wall()
         select case(w)
         case(0) ; call run_rows(0)
         case(1) ; call run_copy(ka_s, ka_r, q_flat)
         case(2) ; call run_copy(kb_s, kb_r, q_flat)
         case(3) ; call run_copy(kd_s, kd_r, q_flat)
         case(4) ; call run_copy_packed(kp, q_gpu)
         case(5) ; call run_copy_lin(kl, q_gpu)
         case(6) ; call run_copy_flat(kl, q_flat, size(q_gpu, dim=1))
         endselect
         !$acc wait
         if (r > 3) t(r-3) = wall() - t0
      enddo
      if (w == 0) then
         call fetch(q_k)
         print '(A,A,F10.3,A)', label(w), ' median ', median(t)*1e3_R8P, ' ms'
      else
         call fetch(q_chk)
         print '(A,A,F10.3,A,L1)', label(w), ' median ', median(t)*1e3_R8P, ' ms  bitwise vs K0 ', all(q_chk == q_k)
      endif
   enddo
   endsubroutine time_k

   subroutine run_copy(cs, cr, qf)
   !< Copy rows over compact offsets: one thread per (variable, row), the row fastest.
   integer(I4P), pointer, intent(in) :: cs(:), cr(:)
   real(R8P),    pointer             :: qf(:)
   integer(I4P)                      :: v, p, plane_

   plane_ = plane
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(cs, cr, qf) firstprivate(plane_)
   !$omp OMPLOOP collapse(2) DEVICEPTR(cs, cr, qf) firstprivate(plane_)
   do v=1, NV
      do p=1, size(cs, dim=1)
         qf(cr(p) + 1 + (v - 1) * plane_) = qf(cs(p) + 1 + (v - 1) * plane_)
      enddo
   enddo
   endsubroutine run_copy

   subroutine run_copy_packed(cp, qd)
   !< Copy rows packed as (donor b, donor ijk, receiver b, receiver ijk) on the 5-D field: one thread per (variable,
   !< row), the row fastest.
   integer(I4P), pointer, intent(in) :: cp(:,:)
   real(R8P),    intent(inout)       :: qd(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P)                      :: v, p, bs, ps, br, pr

   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(cp, qd) private(bs, ps, br, pr)
   !$omp OMPLOOP collapse(2) DEVICEPTR(cp, qd) private(bs, ps, br, pr)
   do v=1, NV
      do p=1, size(cp, dim=2)
         bs = cp(1,p) ; ps = cp(2,p) ; br = cp(3,p) ; pr = cp(4,p)
         qd(br, ibits(pr, 0, 10) - 512, ibits(pr, 10, 10) - 512, ibits(pr, 20, 10) - 512, v) = &
            qd(bs, ibits(ps, 0, 10) - 512, ibits(ps, 10, 10) - 512, ibits(ps, 20, 10) - 512, v)
      enddo
   enddo
   endsubroutine run_copy_packed

   subroutine run_copy_lin(cl, qd)
   !< Kl (#173 D1 B): copy rows (donor b, donor l, receiver b, receiver l) on the 5-D field, (i, j, k) recovered from the
   !< linear cell index by division with the block's extents: one thread per (variable, row), the row fastest.
   integer(I4P), pointer, intent(in) :: cl(:,:)
   real(R8P),    intent(inout)       :: qd(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P)                      :: v, p, ls, lr, e1, e12, g

   e1 = size(qd, dim=2) ; e12 = size(qd, dim=2) * size(qd, dim=3) ; g = ngc   ! ADAM's kernel's arithmetic (#173)
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(cl, qd) private(ls, lr) firstprivate(e1, e12, g)
   !$omp OMPLOOP collapse(2) DEVICEPTR(cl, qd) private(ls, lr) firstprivate(e1, e12, g)
   do v=1, NV
      do p=1, size(cl, dim=2)
         ls = cl(2,p) - 1 ; lr = cl(4,p) - 1
         qd(cl(3,p), mod(lr, e1) + 1 - g, mod(lr, e12) / e1 + 1 - g, lr / e12 + 1 - g, v) = &
            qd(cl(1,p), mod(ls, e1) + 1 - g, mod(ls, e12) / e1 + 1 - g, ls / e12 + 1 - g, v)
      enddo
   enddo
   endsubroutine run_copy_lin

   subroutine run_copy_flat(cl, qf, nb)
   !< Kf (#173 D1 A): copy rows (donor b, donor l, receiver b, receiver l) on the flat field (the block-fastest layout:
   !< element b + nb (l - 1) + plane (v - 1), in int64): one thread per (variable, row), the row fastest.
   integer(I4P), pointer, intent(in) :: cl(:,:)
   real(R8P),    pointer             :: qf(:)
   integer(I4P), intent(in)          :: nb
   integer(I4P)                      :: v, p
   integer(I8P)                      :: nb_, plane_

   nb_ = int(nb, I8P) ; plane_ = int(plane, I8P)
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(cl, qf) firstprivate(nb_, plane_)
   !$omp OMPLOOP collapse(2) DEVICEPTR(cl, qf) firstprivate(nb_, plane_)
   do v=1, NV
      do p=1, size(cl, dim=2)
         qf(int(cl(3,p), I8P) + nb_ * int(cl(4,p) - 1, I8P) + plane_ * int(v - 1, I8P)) = &
            qf(int(cl(1,p), I8P) + nb_ * int(cl(2,p) - 1, I8P) + plane_ * int(v - 1, I8P))
      enddo
   enddo
   endsubroutine run_copy_flat

   subroutine run_c(cs, cr, cx, m, qd, qf)
   !< A fill over compact rows: pass A, the guard's density of every prolongation row once (ADAM's first kernel, by
   !< ADAM's routines, into the maps' scratch at the row's index); pass B, one thread per (variable, row), a copy by the
   !< two offsets, a restriction or a prolongation by ADAM's routines on the full row. The field is a dummy argument (a
   !< deviceptr on the host-associated q_gpu faulted), seen whole (qd) and flat (qf, the same memory).
   integer(I4P), pointer, intent(in) :: cs(:), cr(:), cx(:)
   integer(I8P), pointer, intent(in) :: m(:,:)
   real(R8P),    intent(inout)       :: qd(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    pointer             :: qf(:)
   real(R8P),    pointer             :: rho_s(:)
   integer(I4P), pointer             :: prol(:)
   integer(I4P)          :: ic, jc, kc, mf, v, p, x, b_send, b_recv, i_send, j_send, k_send, i_recv, j_recv, k_recv
   integer(I4P)          :: fill_, restr_, ri_, rj_, rk_, ngc_, plane_, meta
   real(R8P)             :: value_, rho, interpolant

   fill_ = fill ; restr_ = restr ; ri_ = ri ; rj_ = rj ; rk_ = rk ; ngc_ = ngc ; plane_ = plane
   rho_s => full_rho ; prol => full_prol
   if (associated(prol)) then
      !$acc parallel loop independent gang vector DEVICEVAR(m, qd, rho_s, prol) firstprivate(fill_, ngc_) &
      !$acc& private(mf, meta, b_send, i_send, j_send, k_send, value_, rho)
      !$omp OMPLOOP DEVICEPTR(m, qd, rho_s, prol) firstprivate(fill_, ngc_) &
      !$omp& private(mf, meta, b_send, i_send, j_send, k_send, value_, rho)
      do p=1, size(prol, dim=1)
         mf = prol(p)
         b_send = int(m(mf,1), I4P) ; i_send = int(m(mf,3), I4P) ; j_send = int(m(mf,4), I4P)
         k_send = int(m(mf,5), I4P) ; meta = int(m(mf,10), I4P)
         value_ = interp_seam_value_gpu_dev(regime=fill_, meta=meta, ngc=ngc_, q_gpu=qd, v=1, b_send=b_send, &
                                            i_send=i_send, j_send=j_send, k_send=k_send)
         rho = seam_guard_density_gpu_dev(meta=meta, ngc=ngc_, q_gpu=qd, b_send=b_send, i_send=i_send, j_send=j_send, &
                                          k_send=k_send, density_var=1, rho_in=value_)
         rho_s(mf) = rho
      enddo
   endif
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(cs, cr, cx, m, qd, qf, rho_s) &
   !$acc& firstprivate(fill_, restr_, ri_, rj_, rk_, ngc_, plane_) private(meta, value_, rho, interpolant)
   !$omp OMPLOOP collapse(2) DEVICEPTR(cs, cr, cx, m, qd, qf, rho_s) firstprivate(fill_, restr_, ri_, rj_, rk_, ngc_, plane_) &
   !$omp& private(meta, value_, rho, interpolant, x, ic, jc, kc, b_send, b_recv, i_send, j_send, k_send, i_recv, j_recv, k_recv)
   do v=1, NV
      do p=1, size(cs, dim=1)
         x = cx(p)
         if (x == 0) then
            qf(cr(p) + 1 + (v - 1) * plane_) = qf(cs(p) + 1 + (v - 1) * plane_)
         else
            b_send = int(m(x,1), I4P) ; b_recv = int(m(x,2), I4P)
            i_send = int(m(x,3), I4P) ; j_send = int(m(x,4), I4P) ; k_send = int(m(x,5), I4P)
            i_recv = int(m(x,6), I4P) ; j_recv = int(m(x,7), I4P) ; k_recv = int(m(x,8), I4P)
            meta = int(m(x,10), I4P)
            if (m(x,9) == 4) then
               interpolant = 0._R8P
               if (v /= 1) interpolant = interp_seam_value_gpu_dev(regime=fill_, meta=meta, ngc=ngc_, q_gpu=qd, v=v, &
                                                                   b_send=b_send, i_send=i_send, j_send=j_send,     &
                                                                   k_send=k_send)
               rho = rho_s(x)
               value_ = seam_guard_value_gpu_dev(meta=meta, ngc=ngc_, q_gpu=qd, v=v, b_send=b_send, i_send=i_send, &
                                                 j_send=j_send, k_send=k_send, density_var=1, rho=rho,             &
                                                 value_in=interpolant)
               qd(b_recv,i_recv,j_recv,k_recv,v) = value_
            elseif (restr_ /= SEAM_RESTRICT_MEAN .and. meta /= 0) then
               qd(b_recv,i_recv,j_recv,k_recv,v) = restrict_seam_high_order_gpu_dev(meta=meta, ngc=ngc_, q_gpu=qd, &
                                                      v=v, b_send=b_send, i_send=i_send, j_send=j_send, k_send=k_send)
            else
               qd(b_recv,i_recv,j_recv,k_recv,v) = 0._R8P
               do kc=0,rk_-1 ; do jc=0,rj_-1 ; do ic=0,ri_-1
                  qd(b_recv,i_recv,j_recv,k_recv,v) = qd(b_recv,i_recv,j_recv,k_recv,v) + &
                                                         qd(b_send,i_send+ic,j_send+jc,k_send+kc,v)
               enddo ; enddo ; enddo
               qd(b_recv,i_recv,j_recv,k_recv,v) = qd(b_recv,i_recv,j_recv,k_recv,v) / real(ri_*rj_*rk_, R8P)
            endif
         endif
      enddo
   enddo
   endsubroutine run_c

   subroutine time_v0k()
   !< V0k: ADAM's kernel on ADAM's rows sorted by kind (#157 A1, measured: sorting leaves the prolongations as the tail
   !< of the launch), guard on (checked against V0) and off (V0kng, against V0ng's fill: printed by time_v0ng_d3).
   integer(I4P) :: r, g
   real(R8P)    :: t0, tg(0:1)

   do g=1, 0, -1
      call reset()
      do r=1, nrep+3
         !$acc wait
         t0 = wall()
         if (g == 1) then
            call update_ghost_local_gpu_dev(ngc=ngc, seam_ghost_fill=fill, seam_restriction=restr, ri=ri, rj=rj, rk=rk, &
                                            l_map_ghost_cell_gpu=rows_kind, q_gpu=q_gpu, seam_density_var=1,         &
                                            prolongation_rows_gpu=prol_kind, seam_rho_gpu=rho_kind)
         else
            call update_ghost_local_gpu_dev(ngc=ngc, seam_ghost_fill=fill, seam_restriction=restr, ri=ri, rj=rj, rk=rk, &
                                            l_map_ghost_cell_gpu=rows_kind, q_gpu=q_gpu, seam_density_var=0,         &
                                            prolongation_rows_gpu=no_rows, seam_rho_gpu=rho_kind)
         endif
         !$acc wait
         if (r > 3) t(r-3) = wall() - t0
      enddo
      tg(g) = median(t)
      if (g == 1) call fetch(q_chk)
   enddo
   print '(A,F10.3,A,L1,A,F10.3,A)', 'V0k ADAM rows by kind          median ', tg(1)*1e3_R8P, ' ms  bitwise vs V0 ', &
         all(q_chk == q_ref), '  (guard off: V0kng ', tg(0)*1e3_R8P, ' ms)'
   endsubroutine time_v0k

   subroutine time_v0p()
   !< V0p: the kernel before #157 B2 (the guard per variable) on ADAM's rows; checked bit for bit against V0.
   integer(I4P) :: r
   real(R8P)    :: t0

   call reset()
   do r=1, 3 ; call run_v0p(field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, 1) ; enddo
   do r=1, nrep
      !$acc wait
      t0 = wall() ; call run_v0p(field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, 1) ; !$acc wait
      t(r) = wall() - t0
   enddo
   call fetch(q_chk)
   print '(A,F10.3,A,L1)', 'V0p ADAM rows, guard per variable median ', median(t)*1e3_R8P, ' ms  bitwise vs V0 ', &
         all(q_chk == q_ref)
   ! the same kernel with the guard off (V0png): the b8641a59 guard-off fill, against V0ng in the same run
   call reset()
   do r=1, 3 ; call run_v0p(field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, 0) ; enddo
   do r=1, nrep
      !$acc wait
      t0 = wall() ; call run_v0p(field_fnl%maps%local_map_ghost_cell_gpu, q_gpu, 0) ; !$acc wait
      t(r) = wall() - t0
   enddo
   print '(A,F10.3,A)', 'V0png ADAM rows, b8641a59 guard off median ', median(t)*1e3_R8P, ' ms'
   if (.not.all(q_chk == q_ref)) print '(A,I12)', '   cells that differ: ', count(q_chk /= q_ref)
   endsubroutine time_v0p

   subroutine run_v0p(m, qd, dv)
   !< update_ghost_local_gpu_dev as it was before #157 B2 (b8641a59): one launch, every flag-4 (fine ghost, variable)
   !< pair through interp_seam_ghost_b8641a59, the guard's part recomputed per variable. The field and the map are dummy
   !< arguments: a deviceptr on the host-associated q_gpu faulted.
   integer(I8P), pointer, intent(in) :: m(:,:)
   real(R8P),    intent(inout)       :: qd(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P), intent(in)          :: dv    !< Density guard (1) or none (0).
   integer(I4P)          :: ic, jc, kc, mf, v, b_send, b_recv, i_send, j_send, k_send, i_recv, j_recv, k_recv, flag
   integer(I4P)          :: fill_, restr_, ri_, rj_, rk_, ngc_

   fill_ = fill ; restr_ = restr ; ri_ = ri ; rj_ = rj ; rk_ = rk ; ngc_ = ngc
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(m, qd) firstprivate(fill_, restr_, ri_, rj_, rk_, ngc_)
   !$omp OMPLOOP collapse(2) DEVICEPTR(m, qd) firstprivate(fill_, restr_, ri_, rj_, rk_, ngc_) &
   !$omp& private(ic, jc, kc, b_send, b_recv, i_send, j_send, k_send, i_recv, j_recv, k_recv, flag)
   do v=1, NV
      do mf=1, size(m, dim=1)
         b_send = m(mf,1) ; b_recv = m(mf,2)
         i_send = m(mf,3) ; j_send = m(mf,4) ; k_send = m(mf,5)
         i_recv = m(mf,6) ; j_recv = m(mf,7) ; k_recv = m(mf,8)
         flag   = m(mf,9)
         if (flag == 1) then
            qd(b_recv,i_recv,j_recv,k_recv,v) = qd(b_send,i_send,j_send,k_send,v)
         elseif (flag == 4) then
            qd(b_recv,i_recv,j_recv,k_recv,v) = interp_seam_ghost_b8641a59(regime=fill_, meta=int(m(mf,10), I4P), &
                                                      ngc=ngc_, q_gpu=qd, v=v, b_send=b_send, i_send=i_send,     &
                                                      j_send=j_send, k_send=k_send, density_var=dv)
         elseif (restr_ /= SEAM_RESTRICT_MEAN .and. m(mf,10) /= 0) then
            qd(b_recv,i_recv,j_recv,k_recv,v) = restrict_seam_high_order_gpu_dev(meta=int(m(mf,10), I4P), ngc=ngc_, &
                                                      q_gpu=qd, v=v, b_send=b_send, i_send=i_send, j_send=j_send, &
                                                      k_send=k_send)
         else
            qd(b_recv,i_recv,j_recv,k_recv,v) = 0._R8P
            do kc=0,rk_-1 ; do jc=0,rj_-1 ; do ic=0,ri_-1
               qd(b_recv,i_recv,j_recv,k_recv,v) = qd(b_recv,i_recv,j_recv,k_recv,v) + &
                                                      qd(b_send,i_send+ic,j_send+jc,k_send+kc,v)
            enddo ; enddo ; enddo
            qd(b_recv,i_recv,j_recv,k_recv,v) = qd(b_recv,i_recv,j_recv,k_recv,v) / real(ri_*rj_*rk_, R8P)
         endif
      enddo
   enddo
   endsubroutine run_v0p

   subroutine run_rows(k)
   !< ADAM's kernel on the rows of one kind.
   integer(I4P), intent(in) :: k

   select case(k)
   case(0) ; if (nrows_k(0) > 0) call update_ghost_local_gpu_dev(ngc=ngc, seam_ghost_fill=fill, seam_restriction=restr,  &
                                           ri=ri, rj=rj, rk=rk, l_map_ghost_cell_gpu=rows_k0, q_gpu=q_gpu, seam_density_var=1, &
                                           prolongation_rows_gpu=no_rows, seam_rho_gpu=rho_k)
   case(1) ; if (nrows_k(1) > 0) call update_ghost_local_gpu_dev(ngc=ngc, seam_ghost_fill=fill, seam_restriction=restr,  &
                                           ri=ri, rj=rj, rk=rk, l_map_ghost_cell_gpu=rows_k1, q_gpu=q_gpu, seam_density_var=1, &
                                           prolongation_rows_gpu=no_rows, seam_rho_gpu=rho_k)
   case(2) ; if (nrows_k(2) > 0) call update_ghost_local_gpu_dev(ngc=ngc, seam_ghost_fill=fill, seam_restriction=restr,  &
                                           ri=ri, rj=rj, rk=rk, l_map_ghost_cell_gpu=rows_k2, q_gpu=q_gpu, seam_density_var=1, &
                                           prolongation_rows_gpu=prol_k, seam_rho_gpu=rho_k)
   endselect
   endsubroutine run_rows

   subroutine time_v0s()
   !< V0s: ADAM's kernel on the rows split by kind, one launch per kind; the per-kind times, then the whole.
   integer(I4P) :: r, k
   real(R8P)    :: t0, tk(0:2)

   call reset()
   do k=0, 2
      do r=1, 2 ; call run_rows(k) ; enddo
      do r=1, nrep
         !$acc wait
         t0 = wall() ; call run_rows(k) ; !$acc wait
         t(r) = wall() - t0
      enddo
      tk(k) = median(t)
   enddo
   do r=1, nrep
      !$acc wait
      t0 = wall() ; call run_rows(0) ; call run_rows(1) ; call run_rows(2) ; !$acc wait
      t(r) = wall() - t0
   enddo
   call fetch(q_chk)
   print '(A,F10.3,A,3F10.3,A,L1)', 'V0s ADAM rows, one launch/kind   median ', median(t)*1e3_R8P, &
         ' ms  (copy, restr, prol ', tk*1e3_R8P, ')  bitwise ', all(q_chk == q_ref)
   endsubroutine time_v0s

   subroutine time_d(variant)
   !< D1 (variant 1) or D2 (variant 2): the descriptor kernels per kind; the per-kind times, then the whole.
   integer(I4P), intent(in) :: variant
   integer(I4P)             :: r, k
   real(R8P)                :: t0, tk(0:2)
   character(len=40)        :: label

   call reset()
   do k=0, 2
      do r=1, 2 ; call run_desc(variant, k, q_gpu) ; enddo
      do r=1, nrep
         !$acc wait
         t0 = wall() ; call run_desc(variant, k, q_gpu) ; !$acc wait
         t(r) = wall() - t0
      enddo
      tk(k) = median(t)
   enddo
   do r=1, nrep
      !$acc wait
      t0 = wall()
      do k=0, 2 ; call run_desc(variant, k, q_gpu) ; enddo
      !$acc wait
      t(r) = wall() - t0
   enddo
   call fetch(q_chk)
   if (variant == 1) then
      label = 'D1  descriptors, one launch/kind'
   else
      label = 'D2  shape classes, one launch/kind'
   endif
   print '(A,A,F10.3,A,3F10.3,A,L1)', label(1:34), ' median ', median(t)*1e3_R8P, ' ms  (copy, restr, prol ', &
         tk*1e3_R8P, ')  bitwise ', all(q_chk == q_ref)
   if (.not.all(q_chk == q_ref)) print '(A,I12)', '   cells that differ: ', count(q_chk /= q_ref)
   endsubroutine time_d

   subroutine time_v0ng_d3()
   !< V0ng (guard off): the whole fill and its prolongation rows; D3 (tricubic only): the prolongation per anchor,
   !< checked bit for bit against V0ng's prolongation.
   integer(I4P) :: r
   real(R8P)    :: t0, tall, tprol
   real(R8P), allocatable :: q_ng(:,:,:,:,:)

   call reset()
   do r=1, 3 ; call field_fnl%update_ghost_local_gpu(q_gpu=q_gpu, seam_guard=.false.) ; enddo
   do r=1, nrep
      !$acc wait
      t0 = wall() ; call field_fnl%update_ghost_local_gpu(q_gpu=q_gpu, seam_guard=.false.) ; !$acc wait
      t(r) = wall() - t0
   enddo
   tall = median(t)
   ! V0ng's prolongation rows alone, from the initial state (the reference of D3)
   call reset()
   do r=1, nrep
      !$acc wait
      t0 = wall()
      if (nrows_k(2) > 0) call update_ghost_local_gpu_dev(ngc=ngc, seam_ghost_fill=fill, seam_restriction=restr, ri=ri, &
                                  rj=rj, rk=rk, l_map_ghost_cell_gpu=rows_k2, q_gpu=q_gpu, seam_density_var=0, &
                                  prolongation_rows_gpu=no_rows, seam_rho_gpu=rho_k)
      !$acc wait
      t(r) = wall() - t0
   enddo
   tprol = median(t)
   call fetch(q_ng)
   print '(A,F10.3,A,F10.3,A)', 'V0ng ADAM rows, guard off         median ', tall*1e3_R8P, ' ms  (prolongation rows ', &
         tprol*1e3_R8P, ')'
   if (fill /= SEAM_FILL_TRICUBIC .or. d3w == 0) return
   call reset()
   do r=1, 2 ; call run_d3(q_gpu) ; enddo
   do r=1, nrep
      !$acc wait
      t0 = wall() ; call run_d3(q_gpu) ; !$acc wait
      t(r) = wall() - t0
   enddo
   call fetch(q_chk)
   print '(A,F10.3,A,L1)', 'D3  prolongation per anchor (tricubic, guard off) median ', median(t)*1e3_R8P, &
         ' ms  bitwise vs V0ng prolongation ', all(q_chk == q_ng)
   endsubroutine time_v0ng_d3

   subroutine run_d3(qd)
   !< Tricubic prolongation per coarse anchor: gather the union of the children's footprints, interpolate each child.
   real(R8P), intent(inout) :: qd(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P) :: v, w, lo_, hi_, mid, m, f, loc, cnt(3), e(3), i, j, kk, ic, jc, kc, d, sub(3), p4(3), rcv(3)
   integer(I4P) :: olo(3), ohi(3), ii, jj, kq, nijk(3), rr(3), s0
   logical      :: alive(0:1,0:1,0:1)
   real(R8P)    :: fpu(-3:3,-3:3,-3:3), fp4(4,4,4)

   nijk = [n, n, n] ; rr = [ri, rj, rk] ; s0 = d1o(2)
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(qd) present(dbr, dbs, dlo, dhi, ddl, owner, d1l, d3p) &
   !$acc& private(lo_, hi_, mid, m, f, loc, cnt, e, i, j, kk, ic, jc, kc, d, sub, p4, rcv, olo, ohi, ii, jj, kq, alive, &
   !$acc&         fpu, fp4)
   !$omp OMPLOOP collapse(2) DEVICEPTR(qd) &
   !$omp& private(lo_, hi_, mid, m, f, loc, cnt, e, i, j, kk, ic, jc, kc, d, sub, p4, rcv, olo, ohi, ii, jj, kq, alive, &
   !$omp&         fpu, fp4)
   do v=1, NV
      do w=0, d3w-1
         lo_ = 1 ; hi_ = d1n(2)
         do while (lo_ < hi_)
            mid = (lo_ + hi_) / 2
            if (d3p(mid) <= w) then
               lo_ = mid + 1
            else
               hi_ = mid
            endif
         enddo
         m = lo_ ; f = d1l(s0 + m) ; loc = w - d3p(m - 1)
         cnt = dhi(:,f) - dlo(:,f) + 1
         e(1) = mod(loc, cnt(1)) ; e(2) = mod(loc / cnt(1), cnt(2)) ; e(3) = loc / (cnt(1) * cnt(2))
         i = dlo(1,f) + e(1) ; j = dlo(2,f) + e(2) ; kk = dlo(3,f) + e(3)
         ! the children this anchor writes, and the union of their footprint offsets
         olo = 99 ; ohi = -99
         do kc=0, rk-1 ; do jc=0, rj-1 ; do ic=0, ri-1
            rcv(1) = rr(1)*i + ddl(1,f) + ic ; rcv(2) = rr(2)*j + ddl(2,f) + jc ; rcv(3) = rr(3)*kk + ddl(3,f) + kc
            alive(ic,jc,kc) = all(rcv >= 1-ngc) .and. all(rcv <= n+ngc)
            if (alive(ic,jc,kc)) alive(ic,jc,kc) = owner(dbr(f),rcv(1),rcv(2),rcv(3)) == f
            if (.not.alive(ic,jc,kc)) cycle
            sub(1) = ic + 1 ; sub(2) = jc + 1 ; sub(3) = kc + 1
            do d=1, 3
               p4(d) = seam_shift_anchor_pos(anchor=merge(i, merge(j, kk, d == 2), d == 1), n_cells=nijk(d),           &
                                             p_centered=seam_tricubic_centered_pos(sub(d)), footprint_n=4)
               olo(d) = min(olo(d), 1 - p4(d)) ; ohi(d) = max(ohi(d), 4 - p4(d))
            enddo
         enddo ; enddo ; enddo
         if (olo(1) > ohi(1)) cycle
         do kq=olo(3), ohi(3) ; do jj=olo(2), ohi(2) ; do ii=olo(1), ohi(1)
            fpu(ii,jj,kq) = qd(dbs(f), i+ii, j+jj, kk+kq, v)
         enddo ; enddo ; enddo
         do kc=0, rk-1 ; do jc=0, rj-1 ; do ic=0, ri-1
            if (.not.alive(ic,jc,kc)) cycle
            sub(1) = ic + 1 ; sub(2) = jc + 1 ; sub(3) = kc + 1
            do d=1, 3
               p4(d) = seam_shift_anchor_pos(anchor=merge(i, merge(j, kk, d == 2), d == 1), n_cells=nijk(d),           &
                                             p_centered=seam_tricubic_centered_pos(sub(d)), footprint_n=4)
            enddo
            do kq=1, 4 ; do jj=1, 4 ; do ii=1, 4
               fp4(ii,jj,kq) = fpu(ii-p4(1), jj-p4(2), kq-p4(3))
            enddo ; enddo ; enddo
            rcv(1) = rr(1)*i + ddl(1,f) + ic ; rcv(2) = rr(2)*j + ddl(2,f) + jc ; rcv(3) = rr(3)*kk + ddl(3,f) + kc
            qd(dbr(f),rcv(1),rcv(2),rcv(3),v) = seam_interpolate_tricubic(footprint=fp4, sub=sub, anchor_pos=p4)
         enddo ; enddo ; enddo
      enddo
   enddo
   endsubroutine run_d3

   subroutine run_desc(variant, k, qd)
   !< One kind, over the descriptors: D1 flat (one work item per cell of a descriptor), D2 by shape class (the
   !< members innermost). The value of each ghost: the copy, ADAM's restriction (mean or high order with the meta of
   !< restriction_meta) or ADAM's interpolation (the meta of the row expansion), written only by its owner descriptor.
   integer(I4P), intent(in)    :: variant, k
   real(R8P),    intent(inout) :: qd(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P) :: v, w, lo_, hi_, mid, s, f, loc, e(3), cnt(3), i, j, kk, ic, jc, kc, anchor(3), rcv(3), sub(3), d
   integer(I4P) :: p4(3), p3(3), p6(3), code(3), nijk(3), rr(3), seg0, seg1, pre0, c, nmem, mm, meta, nw
   real(R8P)    :: val

   nw = merge(d1w(k), c2w(k), variant == 1)
   if (nw == 0) return
   nijk = [n, n, n] ; rr = [ri, rj, rk]
   if (variant == 1) then
      seg0 = d1o(k) + 1 ; seg1 = d1o(k+1) ; pre0 = k  ! d1p(m + k) is the prefix after descriptor m of kind k
   else
      seg0 = c2o(k) + 1 ; seg1 = c2o(k+1) ; pre0 = k
   endif
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(qd)                                              &
   !$acc& present(dbr, dbs, dlo, dhi, ddl, owner, d1l, d1p, crep, cnm, cmo, cmem, cpre)                                 &
   !$acc& private(lo_, hi_, mid, s, f, loc, e, cnt, i, j, kk, ic, jc, kc, anchor, rcv, sub, d, p4, p3, p6, code, c,    &
   !$acc&         nmem, mm, meta, val)
   !$omp OMPLOOP collapse(2) DEVICEPTR(qd) &
   !$omp& private(lo_, hi_, mid, s, f, loc, e, cnt, i, j, kk, ic, jc, kc, anchor, rcv, sub, d, p4, p3, p6, code, c,    &
   !$omp&         nmem, mm, meta, val)
   do v=1, NV
      do w=0, nw-1
         ! the descriptor (D1) or class (D2) holding work item w: binary search of the kind's prefix segment
         lo_ = seg0 ; hi_ = seg1
         do while (lo_ < hi_)
            mid = (lo_ + hi_) / 2
            if (variant == 1) then
               s = d1p(mid + pre0)
            else
               s = cpre(mid + pre0)
            endif
            if (s <= w) then
               lo_ = mid + 1
            else
               hi_ = mid
            endif
         enddo
         if (variant == 1) then
            f = d1l(lo_) ; loc = w - d1p(lo_ - 1 + pre0)
         else
            c = lo_ ; nmem = cnm(c) ; loc = w - cpre(c - 1 + pre0)
            mm = mod(loc, nmem) ; loc = loc / nmem ; f = cmem(cmo(c) + 1 + mm)
         endif
         cnt = dhi(:,f) - dlo(:,f) + 1
         if (k == KPROL) then
            sub = 0
            sub(1) = mod(loc, ri) ; loc = loc / ri ; sub(2) = mod(loc, rj) ; loc = loc / rj ; sub(3) = mod(loc, rk)
            loc = loc / rk
         endif
         e(1) = mod(loc, cnt(1)) ; e(2) = mod(loc / cnt(1), cnt(2)) ; e(3) = loc / (cnt(1) * cnt(2))
         i = dlo(1,f) + e(1) ; j = dlo(2,f) + e(2) ; kk = dlo(3,f) + e(3)
         select case(k)
         case(KCOPY)
            if (owner(dbr(f),i,j,kk) == f) qd(dbr(f),i,j,kk,v) = qd(dbs(f),i+ddl(1,f),j+ddl(2,f),kk+ddl(3,f),v)
         case(KREST)
            if (owner(dbr(f),i,j,kk) == f) then
               anchor(1) = rr(1)*i + ddl(1,f) ; anchor(2) = rr(2)*j + ddl(2,f) ; anchor(3) = rr(3)*kk + ddl(3,f) ! first fine donor
               meta = 0
               if (restr /= SEAM_RESTRICT_MEAN) then
                  do d=1, 3
                     code(d) = seam_restriction_code(first=anchor(d), n_cells=nijk(d), ratio=rr(d))
                  enddo
                  if (all(code >= 0)) meta = seam_restriction_meta_pack(code=code, regime=restr)
               endif
               if (meta /= 0) then
                  qd(dbr(f),i,j,kk,v) = restrict_seam_high_order_gpu_dev(meta=meta, ngc=ngc, q_gpu=qd, v=v,         &
                                           b_send=dbs(f), i_send=anchor(1), j_send=anchor(2), k_send=anchor(3))
               else
                  val = 0._R8P
                  do kc=0,rk-1 ; do jc=0,rj-1 ; do ic=0,ri-1
                     val = val + qd(dbs(f),anchor(1)+ic,anchor(2)+jc,anchor(3)+kc,v)
                  enddo ; enddo ; enddo
                  qd(dbr(f),i,j,kk,v) = val / real(ri*rj*rk, R8P)
               endif
            endif
         case(KPROL)
            rcv(1) = rr(1)*i + ddl(1,f) + sub(1) ; rcv(2) = rr(2)*j + ddl(2,f) + sub(2) ; rcv(3) = rr(3)*kk + ddl(3,f) + sub(3)
            if (all(rcv >= 1-ngc) .and. all(rcv <= n+ngc)) then
               if (owner(dbr(f),rcv(1),rcv(2),rcv(3)) == f) then
                  anchor(1) = i ; anchor(2) = j ; anchor(3) = kk
                  sub = sub + 1
                  do d=1, 3
                     if (rr(d) == 1) then
                        sub(d) = SEAM_SUB_COINCIDENT ; p4(d) = 2 ; p3(d) = 2
                        p6(d) = seam_quintic_centered_pos(sub(d))
                     else
                        p4(d) = seam_shift_anchor_pos(anchor=anchor(d), n_cells=nijk(d),                          &
                                                      p_centered=seam_tricubic_centered_pos(sub(d)), footprint_n=4)
                        p3(d) = seam_shift_anchor_pos(anchor=anchor(d), n_cells=nijk(d),                          &
                                                      p_centered=seam_compatible_centered_pos(sub(d)), footprint_n=3)
                        p6(d) = seam_shift_anchor_pos(anchor=anchor(d), n_cells=nijk(d),                          &
                                                      p_centered=seam_quintic_centered_pos(sub(d)), footprint_n=6)
                     endif
                  enddo
                  meta = seam_meta_pack(sub=sub, p4=p4, p3=p3, p6=p6)
                  qd(dbr(f),rcv(1),rcv(2),rcv(3),v) = interp_seam_ghost_gpu_dev(regime=fill, meta=meta, ngc=ngc,    &
                                                         q_gpu=qd, v=v, b_send=dbs(f), i_send=i, j_send=j, k_send=kk, &
                                                         density_var=1)
               endif
            endif
         endselect
      enddo
   enddo
   endsubroutine run_desc
endprogram test_amr_ghost_bench
