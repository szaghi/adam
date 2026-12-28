!< ADAM, PRISM charge-conserving PIC current (londrillo, totorica, esirkepov_Q<N>), FNL backend.

#include "fundal.H"

module adam_prism_fnl_pic_conserving_object
!< ADAM, PRISM charge-conserving PIC current (londrillo, totorica, esirkepov_Q<N>), FNL backend.
!<
!< Device port of the CPU charge-conserving current chain of `prism_cpu_object` (integrate_rk_ssp_pic_charge_conserving and
!< the helpers it calls). Host-side twins of the CPU matrix builders/factorization live here (private) so the CPU backend is
!< left untouched; the arithmetic of every kernel follows the CPU routine named in its header line.
!<
!< Multi-block and multi-rank (single refinement level): every solver works on a *virtual block*, the whole domain seen as
!< one `NX x NY x NZ` block (NX = nbx*ni, ...). The conserving operators are global along grid lines (the inverse of the
!< londrillo line matrix is dense, the matched face flux is a prefix sum from the domain boundary, the P/Q
!< filters reach up to 7/5 cells), so a single-block solve of the whole domain is the reference result: on the virtual block the
!< phase-1 single-block kernels run unchanged and the multi-block result equals the single-block one by construction.
!< The real blocks are touched only at the two interfaces: (i) inputs, Esirkepov directly in global cell indices, the
!< matched rho through the regular block deposit + `reduce_ghost_local_gpu` + gather of the block interiors; (ii) outputs, J (and the filtered rho) scattered from the virtual block to every real cell, ghosts
!< included, so interface ghosts get the neighbour values and physical ghosts the single-block odd/zero values.
!< With one block the virtual block is the block itself (same origin, spacing and cell centers): phase-1 arithmetic.
!< Several ranks: the virtual block is replicated on every rank. Each rank adds the sources of its own particles on the
!< virtual cells (block interiors and in-domain ghosts, so that no ghost fold is needed), the complete sources are summed
!< over the ranks (`reduce_virtual`, MPI_Allreduce staged through the host), every rank runs the same virtual solve and
!< scatters the result on its own blocks. The per-particle cleanup sums the particle currents of each rank, then reduces
!< the virtual current.
!<
!< Per-block path (issue #112, M3 F3): the box path of totorica and the even esirkepov_Q<N> (matched current, matched
!< charge, coherent gather) does not use the virtual block. Each particle deposits in the block that holds it, ghosts
!< included; reduce_ghost_local_gpu / reduce_ghost_mpi_gpu fold the ghosts onto their owners (periodic images included);
!< Q, P and P^T run as the exact passes of matched_factors (each reads at most 3 ghost cells), in place on the blocks,
!< with the face ghosts of their axis refreshed before every pass through ghost maps restricted to them (prepare_blocks).
!< Work, memory and communication follow the blocks of the rank. The virtual block remains for londrillo, the tail
!< cleanup and the odd esirkepov_Q<N>.
!<
!< Device layouts (FNL convention, block index first):
!<+ real q-like fields: `[nb, 1-ngc:ni+ngc, 1-ngc:nj+ngc, 1-ngc:nk+ngc, nv]`;
!<+ virtual fields: the same with nb=1 and NX, NY, NZ (H, scratches, line buffers, the virtual current `jv_gpu`);
!<+ directional charge changes H: `[1, NX, NY, NZ, 3]` (interior only, the CPU solvers never read H ghosts);
!<+ particles: `[particle, variable]` (coalesced across particles).
!<
!< Like the CPU reference, a particle whose support touches the domain boundary stops the run (zero-flux closure, no
!< particle boundary conditions).

! ADAM classes, libraries, parameters
use :: adam_common_library
! ADAM FNL classes, libraries, parameters
use :: adam_fnl_library
! PRISM common classes, libraries, parameters
use :: adam_prism_common_library
use :: adam_prism_pic_bc_object, only : wall_fold_mask
! PRISM FNL classes
use :: adam_prism_fnl_pic_object
! third party modules
use :: fundal
use :: gideon, only : FV_FACE
use :: mpi
use :: penf
use :: selah, only : box, box_interior, stepper, selah_copy

implicit none
private
public :: prism_fnl_pic_conserving_object
public :: CONSERVING_SOLVER_LONDRILLO
public :: CONSERVING_SOLVER_MODIFIED
public :: conserving_layout
public :: conserving_layout_from

! host staging of reduce_virtual, kept between the calls and grown to the largest virtual array (issue #112: 46 calls per
! SSP54 step used to allocate and free a whole-domain host buffer each); one per process, the calls are sequential
real(R8P), allocatable, target, save :: virtual_host_buffer(:)

integer(I4P), parameter :: CONSERVING_SOLVER_LONDRILLO = 2_I4P !< Esirkepov face fluxes + inverse reconstruction.
integer(I4P), parameter :: CONSERVING_SOLVER_MODIFIED  = 3_I4P !< Matched current, totorica or esirkepov_Q<N> (P/Q kernels).

integer(I4P), parameter :: SHAPE_NGP      = 0_I4P !< NGP particle shape.
integer(I4P), parameter :: SHAPE_CIC      = 1_I4P !< CIC particle shape.
integer(I4P), parameter :: SHAPE_TSC      = 2_I4P !< TSC particle shape.
integer(I4P), parameter :: SHAPE_CUBIC    = 3_I4P !< Cubic particle shape.
integer(I4P), parameter :: SHAPE_QUARTIC  = 4_I4P !< Quartic particle shape.
integer(I4P), parameter :: SHAPE_QUINTIC  = 5_I4P !< Quintic particle shape.
integer(I4P), parameter :: SHAPE_SEXTIC   = 6_I4P !< Sextic particle shape.
integer(I4P), parameter :: SHAPE_GAUSSIAN = 7_I4P !< Gaussian particle shape.

integer(I4P), parameter :: MAX_SPAN = 32_I4P !< Max 1D cells touched by one particle trajectory (gang-private weights).
integer(I4P), parameter :: LQ_SPAN = MAX_SPAN + 10_I4P !< Box cells widened by the Q taps (box current, nq <= 10).
integer(I4P), parameter :: LP_SPAN = MAX_SPAN + 14_I4P !< Box cells widened by the P taps (box current, radius <= 7).

integer(I4P), parameter :: ERR_OUTSIDE  = 1_I4P !< Particle outside the domain.
integer(I4P), parameter :: ERR_CHARGE   = 3_I4P !< Particle charge changed during the trajectory.
integer(I4P), parameter :: ERR_BOUNDARY = 4_I4P !< Particle shape touches the domain boundary.
integer(I4P), parameter :: ERR_FILTER   = 5_I4P !< esirkepov_Q<N> P filter support reaches the domain boundary.
integer(I4P), parameter :: ERR_SPAN     = 6_I4P !< Trajectory support wider than MAX_SPAN (FNL-only limit).
integer(I4P), parameter :: ERR_GAUSS    = 7_I4P !< Empty Gaussian deposition support.
integer(I4P), parameter :: ERR_PU       = 8_I4P !< B-spline weights do not sum to one on the deposition stencil.
integer(I4P), parameter :: ERR_BLOCK    = 9_I4P !< Per-block path: trajectory box beyond the block and its ghosts.
integer(I4P), parameter :: ERR_LINEAR   = 10_I4P !< t0 current limit: a shape without derivative (NGP, filtered B-spline).

! per-block path (issue #112, M3 F3)
integer(I4P), parameter :: MAX_PASS_WIDTH = 3_I4P   !< Ghost cells a filter pass reads on either side (matched_factors).
! the variables the exchanges of the filter passes move (issue #112 B1): their own ghost maps, built for that many variables
integer(I4P), parameter :: PASS_SET_J   = 1_I4P     !< The current J (3 variables, P and Q).
integer(I4P), parameter :: PASS_SET_RHO = 2_I4P     !< The charge rho (1 variable, P).
integer(I4P), parameter :: PASS_SET_GQ  = 3_I4P     !< The gathered E, B (6 variables, P^T).
integer(I4P), parameter :: PASS_SETS    = 3_I4P     !< Pass sets.
integer(I4P), parameter :: PASS_SET_NV(PASS_SETS) = [3_I4P, 1_I4P, 6_I4P] !< Variables of each pass set.
integer(I4P), parameter :: CLOSE_FACES    = 1_I4P   !< Pass closure: face fluxes (Q), even mirror of the faces or zero.
integer(I4P), parameter :: CLOSE_EVEN     = 2_I4P   !< Pass closure: centers (Q), even mirror or zero.
integer(I4P), parameter :: CLOSE_ODD      = 3_I4P   !< Pass closure: centers (P, P^T), odd mirror or zero.

real(R8P), parameter :: TAU_TAIL = 1.e-11_R8P !< Relative tail threshold of the particle current cleanup (CPU twin).
real(R8P), parameter :: TAU_PU   = 1.e-10_R8P !< Max |raw B-spline weight sum - 1| before the closure (CPU twin).

type :: conserving_layout
   !< The device arrays of the conserving current outside the block slots, decided from the input alone (issue #130): the
   !< object allocates from it and the blocks budget reserves its device_bytes before the grid exists, so the allocations
   !< and the reserve cannot drift apart. Every condition on an allocation lives here.
   integer(I4P) :: n(3)          = 0_I4P   !< Virtual block cells (whole domain, finest uniform level).
   integer(I4P) :: ngc           = 0_I4P   !< Ghost cells.
   integer(I4P) :: nrk           = 0_I4P   !< Field stages.
   integer(I4P) :: capacity      = 0_I4P   !< Particle capacity of a rank.
   logical      :: londrillo     = .false. !< Londrillo line solves: factored line matrices.
   logical      :: box_current   = .false. !< Matched current per particle on its box (no tail cleanup): no line scratch.
   logical      :: tail_cleanup  = .false. !< Per-particle tail cleanup: stage targets history and single-particle sources.
   logical      :: shifted       = .false. !< Odd esirkepov_Q<N>: rho deposited from shifted positions.
   logical      :: dual          = .false. !< Coherent gather of an odd Q: the particles at x-dx/2.
   logical      :: boxed_reduce  = .false. !< Multi-rank sums of the particle box: device packing buffer.
   logical      :: blocks        = .false. !< Matched current, charge and gather on the blocks (issue #112, M3 F3).
   ! block-slot fields (issue #130, 8-bis): counted by the budget as block fields, not in device_bytes
   integer(I4P) :: nv              = 0_I4P   !< Field variables.
   logical      :: coherent        = .false. !< Coherent matched gather: E, B filtered by P^T on the slots (gq_gpu, 6).
   logical      :: external_gather = .false. !< External fields: a copy of the field on the slots (gather_gpu, nv).
   contains
      procedure, pass(self) :: slot_fields  !< Block fields on the block slots.
      procedure, pass(self) :: block_current_fields !< Block fields of the per-block stage currents (interior only).
      procedure, pass(self) :: cells        !< Virtual block interior cells.
      procedure, pass(self) :: pack_values  !< Values of the packing buffer of the boxed sums.
      procedure, pass(self) :: device_bytes !< Device bytes of the arrays outside the block slots.
endtype conserving_layout

type :: prism_fnl_pic_conserving_object
   !< Charge-conserving PIC current, device state and kernels.
   logical      :: enabled      = .false. !< Conserving current active.
   logical      :: prepared     = .false. !< Geometry-dependent caches built.
   integer(I4P) :: solver       = 0_I4P   !< Selected solver (CONSERVING_SOLVER_*).
   integer(I4P) :: shape        = 0_I4P   !< Particle shape (SHAPE_*).
   logical      :: filter_deposition = .false. !< Binomial filter on deposition.
   logical      :: tail_cleanup = .false. !< Matched-current per-particle tail cleanup.
   logical      :: is_periodic(3) = .false. !< Periodic particle closure along each axis (host pic%bc).
   logical      :: is_absorbing(6) = .false. !< Wall (absorbing or reflecting) closure of each face (host pic%bc%is_wall):
                                           !< the filters close as at a PEC sink (a reflection is two sinks).
   logical      :: absorbing = .false.     !< Some face is a wall: the line sources carry boundary slots.
   integer(I4P) :: reflect_mask = 0_I4P    !< Faces whose wall can fold the raw deposit, bit f-1 for face f (reflecting PEC
                                           !< faces, inner planes of the PML faces; host pic%bc%fold_faces).
   integer(I4P) :: wall_fold(9) = 0_I4P    !< Per-particle fold data (wall_fold_mask, reflect_fold_dev): selector, faces and
                                           !< classes reflected, global face index of the walls (x-, x+, y-, y+, z-, z+).
   real(R8P)    :: mirror_sign(6,6) = 0._R8P !< Mirror signs (component, face) of D, B at the reflecting faces (gather).
   logical      :: box_current = .false.  !< Matched current and charge built per particle on its box (no tail cleanup).
   real(R8P)    :: sigma        = 0._R8P  !< Gaussian width.
   real(R8P)    :: cutoff_sigma = 0._R8P  !< Gaussian cutoff in sigma units.
   integer(I4P) :: gaussian_support_cells = -1_I4P !< Gaussian support radius in cells.
   integer(I4P) :: fdv_order    = 0_I4P   !< FD order.
   integer(I4P) :: hs           = 0_I4P   !< FD half stencil.
   integer(I4P) :: ni = 0_I4P, nj = 0_I4P, nk = 0_I4P, ngc = 0_I4P !< Virtual block sizes (whole domain), ghost cells.
   integer(I4P) :: nb = 1_I4P            !< Virtual blocks (always 1).
   integer(I4P) :: blocks_number = 1_I4P !< Virtual blocks (always 1).
   integer(I4P) :: bni = 0_I4P, bnj = 0_I4P, bnk = 0_I4P !< Real block sizes.
   integer(I4P) :: bnb = 0_I4P           !< Real allocated blocks.
   integer(I4P) :: bblocks = 0_I4P       !< Real actual blocks (cache key).
   real(R8P)    :: vemin(3) = 0._R8P     !< Virtual block origin (domain minimum).
   real(R8P)    :: vdx(3) = 0._R8P       !< Cell size (single refinement level).
   integer(I4P) :: nv = 0_I4P            !< Field variables number.
   integer(I4P) :: particle_number = 0_I4P !< Particles number owned by this rank.
   integer(I4P) :: particle_number_global = 0_I4P !< Particles number, all ranks.
   integer(I4P) :: particle_capacity = 0_I4P !< Particle arrays capacity of this rank (issue #112).
   integer(I4P) :: nrk = 0_I4P           !< RK stages number.
   integer(I4P) :: esirkepov_q = 0_I4P   !< Q filter coefficients of esirkepov_Q<N>.
   character(len=:), allocatable :: solver_name !< Input name of the solver (messages).
   integer(I4P) :: radius = 0_I4P, qfirst = 0_I4P, nq = 0_I4P !< Modified P/Q kernels geometry.
   real(R8P)    :: shift(3) = 0._R8P     !< Base-shape position shift: dx/2 for the odd Q (dual nodes), 0 otherwise.
   real(R8P)    :: p(-7:7) = 0._R8P      !< Modified P kernel (cell centers / transverse lines).
   real(R8P)    :: qw(0:9) = 0._R8P      !< Modified Q kernel (normal faces to centers).
   real(R8P)    :: residual_max = 0._R8P !< Max current-solver residual of the current step.
   logical      :: coherent = .false.    !< Coherent matched gather (field_weighting_model totorica or esirkepov_Q<N>).
   integer(I4P) :: gradius = 0_I4P       !< Coherent gather: taps of its P kernel.
   logical      :: factorized = .false.  !< P, Q and the gather P^T applied as the passes of matched_factors (#112 M3 F2).
   integer(I4P) :: fnf(3) = 0_I4P        !< Passes of P (1), Q (2) and the gather P^T (3).
   integer(I4P) :: ffirst(3,3) = 0_I4P   !< First offset of pass f of kernel k, (f,k).
   integer(I4P) :: fntaps(3,3) = 0_I4P   !< Taps of pass f of kernel k, (f,k).
   real(R8P)    :: fw(0:6,3,3) = 0._R8P  !< Taps of pass f of kernel k, (t,f,k); on the device fw_gpu(t+7(f-1)+21(k-1)+1).
   real(R8P)    :: gshift(3) = 0._R8P    !< Coherent gather: dx/2 for the odd esirkepov_Q<N> (dual nodes), 0 otherwise.
   integer(I4P) :: vbox_lo(3) = 1_I4P    !< Particle box of the boxed reduce_virtual, lower virtual cells (issue #111).
   integer(I4P) :: vbox_hi(3) = 0_I4P    !< Particle box of the boxed reduce_virtual, upper virtual cells.
   logical      :: vbox_empty = .true.   !< No rank holds particles: a boxed reduce_virtual has nothing to sum.
   type(conserving_layout) :: layout     !< The device arrays outside the block slots (issue #130).
   logical      :: blocks = .false.      !< Matched current, charge and gather on the blocks of the rank (#112 M3 F3).
   type(maps_object)     :: pmaps(3,MAX_PASS_WIDTH,PASS_SETS)     !< Per-block path: ghost maps of the face ghosts
                                                                   !< (axis, width, pass set).
   type(maps_fnl_object) :: pmaps_fnl(3,MAX_PASS_WIDTH,PASS_SETS) !< Device copies of pmaps.
   integer(I4P)          :: gdepth = 0_I4P               !< Per-block path: ghost depth the gather reads (0: every ghost).
   type(maps_object)     :: gmaps                        !< Per-block path: the ghosts of gq the gather reads (6 variables).
   type(maps_fnl_object) :: gmaps_fnl                    !< Device copy of gmaps.
   ! issue #112 A1: the active blocks of the per-block path, those within reach of a particle: the filter passes, their
   ! exchanges and the gather maps run on them only (update_active_blocks, once per step; every block until then)
   integer(I4P)              :: nbs(3) = 0_I4P         !< Block lattice of the virtual block, blocks per axis.
   integer(I4P), allocatable :: off_host(:,:)          !< Real block origin in the virtual block, cells [bnb,3] (host).
   logical,      allocatable :: lat_active(:,:,:)      !< Active lattice slots (unallocated: every block active).
   logical                   :: act_stale = .true.     !< The active list and the restricted maps miss the active set.
   integer(I4P)              :: act_build = -1_I4P     !< The maps build the active list and the restricted maps follow.
   integer(I4P)              :: nact = 0_I4P           !< Active local blocks.
   ! issue #112 A4: what the active set rules out without a collective of its own
   logical,      allocatable :: lat_coil(:,:,:)        !< Lattice slots holding interior coil support cells (unallocated:
                                                       !< unknown, or no coils).
   integer(I4P)              :: lat_build = 0_I4P      !< Changes of lat_active (the wall list follows it).
   integer(I4P)              :: wall_build = -1_I4P    !< lat_build the wall list was built on.
   integer(I4P)              :: wall_nw = 0_I4P        !< Low-wall cells within active slots, summed over the ranks.
   ! device data
   integer(I4P), pointer :: act_gpu(:)                => null() !< Active local blocks [nact].
   integer(I4P), pointer :: widx_gpu(:,:)             => null() !< Low-wall cells within active slots [3,wall_nw]: d,t1,t2.
   integer(I4P), pointer :: bflag_gpu(:)              => null() !< Blocks holding a particle, scratch [bnb].
   integer(I4P), pointer :: off_gpu(:,:)              => null() !< Real block origin in the virtual block, cells [bnb,3].
   real(R8P),    pointer :: vx_gpu(:)                 => null() !< Virtual x cell centers [NX].
   real(R8P),    pointer :: vy_gpu(:)                 => null() !< Virtual y cell centers [NY].
   real(R8P),    pointer :: vz_gpu(:)                 => null() !< Virtual z cell centers [NZ].
   real(R8P),    pointer :: jv_gpu(:,:,:,:,:)         => null() !< Virtual current [1,ghosts...,3].
   real(R8P),    pointer :: p_gpu(:)                  => null() !< P kernel [-7:7].
   real(R8P),    pointer :: qw_gpu(:)                 => null() !< Q kernel [0:9].
   real(R8P),    pointer :: fv1_gpu(:)                => null() !< FV_FACE(1:hs,hs), face reconstruction coefficients.
   real(R8P),    pointer :: h_gpu(:,:,:,:,:,:)        => null() !< Stage directional charge changes [nb,ni,nj,nk,3,nrk].
   real(R8P),    pointer :: hs_gpu(:,:,:,:,:)         => null() !< A stage current, scratch [nb,ni,nj,nk,3].
   real(R8P),    pointer :: hb_gpu(:,:,:,:,:,:)       => null() !< Boundary slots of the absorbing faces [1,na,nb,2,3,nrk]:
                                                                  !< the normal charge change beyond the low/high face of
                                                                  !< each line (dir 1: j,k; 2: i,k; 3: i,j).
   real(R8P),    pointer :: hbs_gpu(:,:,:,:,:)        => null() !< A stage slot set, scratch [1,na,nb,2,3].
   real(R8P),    pointer :: hf_a_gpu(:,:,:,:)         => null() !< Transversally filtered slots, scratch [1,na,nb,2].
   real(R8P),    pointer :: hf_b_gpu(:,:,:,:)         => null() !< Transversally filtered slots, scratch [1,na,nb,2].
   real(R8P),    pointer :: q_next_gpu(:,:)           => null() !< Particle stage target [np,8].
   real(R8P),    pointer :: q_ref_gpu(:,:)            => null() !< Particle reference (step start / t0 minus) [np,8].
   real(R8P),    pointer :: q_hist_gpu(:,:,:)         => null() !< Particle stage targets history [np,8,nrk].
   real(R8P),    pointer :: q_mixed_gpu(:,:)          => null() !< Shifted positions, odd esirkepov_Q<N> rho [np,8].
   real(R8P),    pointer :: work_a_gpu(:,:,:,:)       => null() !< Interior scratch [nb,ni,nj,nk].
   real(R8P),    pointer :: work_b_gpu(:,:,:,:)       => null() !< Interior scratch [nb,ni,nj,nk].
   real(R8P),    pointer :: line_gpu(:)               => null() !< Line-major scratch for line solves/scans.
   real(R8P),    pointer :: gather_gpu(:,:,:,:,:)     => null() !< Real-block field copy, external-field gather [bnb,...,nv].
   real(R8P),    pointer :: gp_gpu(:)                 => null() !< Coherent gather P kernel [-7:7].
   real(R8P),    pointer :: fw_gpu(:)                 => null() !< Factorized passes of P, Q, P^T [63] (fw, #112 M3 F2).
   real(R8P),    pointer :: gq_gpu(:,:,:,:,:)         => null() !< Coherent gather: E, B filtered by P^T [bnb,...,6].
   real(R8P),    pointer :: jh_gpu(:,:,:,:,:,:)       => null() !< Per-block path: stage currents [bnb,bni,bnj,bnk,3,nrk].
   real(R8P),    pointer :: jhs_gpu(:,:,:,:,:)        => null() !< Per-block path: a stage current, scratch [bnb,...,3].
   real(R8P),    pointer :: wb_gpu(:,:,:,:)           => null() !< Per-block path: the low-wall planes of hb_gpu that the
                                                                  !< ranks sum, packed [1,planes cells,1,1].
   real(R8P),    pointer :: q_dual_gpu(:,:)           => null() !< Coherent gather: stage particles at x-dx/2 [np,8].
   real(R8P),    pointer :: jp_gpu(:,:,:,:,:)         => null() !< Single-particle virtual current, cleanup [1,ghosts...,3].
   real(R8P),    pointer :: src_gpu(:,:,:,:,:)        => null() !< Single-particle source, cleanup [nb,ni,nj,nk,3].
   real(R8P),    pointer :: src_stage_gpu(:,:,:,:,:,:)=> null() !< Single-particle stage sources [nb,ni,nj,nk,3,nrk].
   real(R8P),    pointer :: mat_x_gpu(:,:,:)          => null() !< Factored x-line matrices [ni,ni,nb].
   real(R8P),    pointer :: mat_y_gpu(:,:,:)          => null() !< Factored y-line matrices [nj,nj,nb].
   real(R8P),    pointer :: mat_z_gpu(:,:,:)          => null() !< Factored z-line matrices [nk,nk,nb].
   integer(I4P), pointer :: piv_x_gpu(:,:)            => null() !< x-line pivots [ni,nb].
   integer(I4P), pointer :: piv_y_gpu(:,:)            => null() !< y-line pivots [nj,nb].
   integer(I4P), pointer :: piv_z_gpu(:,:)            => null() !< z-line pivots [nk,nb].
   real(R8P),    pointer :: pack_gpu(:)               => null() !< Packed particle box of the boxed reduce_virtual (#111).
   contains
      procedure, pass(self) :: allocated_bytes             !< Device bytes of the layout arrays allocated now.
      procedure, pass(self) :: allocated_slot_bytes        !< Device bytes of the arrays on the block slots.
      procedure, pass(self) :: allocated_block_current_bytes !< Device bytes of the per-block stage currents.
      procedure, pass(self) :: destroy                     !< Free device data.
      procedure, pass(self) :: initialize                  !< Initialize from host configuration.
      procedure, pass(self) :: prepare                     !< Build geometry-dependent caches.
      procedure, pass(self) :: allocate_gather             !< Allocate the external-field gather copy.
      procedure, pass(self) :: initialize_coherent_gather  !< Kernels and buffers of the coherent matched gather.
      procedure, pass(self) :: coherent_field_weighting    !< Gather E, B with P^T and the base shape.
      procedure, pass(self) :: copy_field                  !< Copy a q-like device field.
      procedure, pass(self) :: copy_particles              !< Copy a device particle array.
      procedure, pass(self) :: build_centered_trajectory   !< t=0 virtual trajectory q_pic -/+ dt/2 v.
      procedure, pass(self) :: esirkepov_displacement      !< Esirkepov directional charge change.
      procedure, pass(self) :: combine_stage_source        !< H_s <- (H_s - sum_r c_r H_r)/c_s (SELAH).
      procedure, pass(self) :: solve_dispatch              !< Select the configured current solver.
      procedure, pass(self) :: solve_lines                 !< Londrillo line solves.
      procedure, pass(self) :: solve_modified              !< Matched current (totorica, esirkepov_Q<N>).
      procedure, pass(self) :: solve_modified_with_cleanup !< Per-particle modified current with tail cleanup.
      procedure, pass(self) :: deposit_modified_charge     !< Unfiltered deposit + P_c filter of rho.
      procedure, pass(self) :: deposit_matched_current_box !< Matched current per particle on its box, folded.
      procedure, pass(self) :: store_box_current           !< Real q(J) = virtual stage current of the box solver.
      procedure, pass(self) :: impose_current_ghosts       !< Odd/zero current ghosts on the physical faces of real blocks.
      procedure, pass(self) :: zero_slots                  !< Zero the boundary slots of a stage (absorbing faces).
      procedure, pass(self) :: filter_slots                !< Transverse P filter of the boundary slots of a line direction.
      procedure, pass(self) :: reduce_virtual4             !< Sum a rank-4 virtual-block array over the ranks.
      procedure, pass(self) :: reduce_virtual5             !< Sum a rank-5 virtual-block array over the ranks.
      generic               :: reduce_virtual => reduce_virtual4, reduce_virtual5 !< Sum a virtual-block array over the ranks.
      procedure, pass(self) :: set_particle_box            !< Global box of the virtual cells the particles reach.
      procedure, pass(self) :: prepare_blocks              !< Per-block path: the restricted ghost maps of the passes.
      procedure, pass(self) :: update_active_blocks        !< Per-block path: the blocks within reach of a particle.
      procedure, pass(self), private :: build_pass_set     !< Per-block path: the restricted ghost maps of a pass set.
      procedure, pass(self) :: active_reach                !< Per-block path: cells a particle's current and gather reach.
      procedure, pass(self) :: coil_overlap_possible       !< Per-block path: an active slot holds coil support cells.
      procedure, pass(self) :: deposit_matched_current_blocks !< Per-block path: matched current, folded and filtered.
      procedure, pass(self) :: combine_block_current       !< Per-block path: the stage current.
      procedure, pass(self) :: store_block_current         !< Per-block path: the current ghosts.
      procedure, pass(self) :: deposit_matched_charge_blocks !< Per-block path: matched charge, folded and filtered.
      procedure, pass(self) :: coherent_field_weighting_blocks !< Per-block path: coherent matched gather.
      procedure, pass(self), private :: store_block_ghosts !< Per-block path: the ghosts of a scalar.
      procedure, pass(self) :: pass_width                  !< Ghost cells a filter pass reads.
      procedure, pass(self), private :: block_exchange     !< Per-block path: face ghosts of one axis.
      procedure, pass(self), private :: block_fold         !< Per-block path: ghost deposits onto their owners.
      procedure, pass(self), private :: block_pass         !< Per-block path: one filter pass, in place.
      procedure, pass(self), private :: block_filters_current !< Per-block path: Q_d P_e1 P_e2 of the current.
      procedure, pass(self), private :: load_wall_fluxes   !< Per-block path: low-wall fluxes into ghost 0.
      procedure, pass(self), private :: zero_block_variables !< Per-block path: zero some variables of q.
      procedure, pass(self), private :: reduce_wall_fluxes !< Per-block path: the low-wall fluxes summed over the ranks.
      procedure, pass(self), private :: mirror_reflecting_ghosts !< Per-block gather: (D, B) images beyond reflecting faces.
      procedure, pass(self), private :: wall_cells_active  !< Per-block path: the low-wall cells within active slots.
      ! private methods
      procedure, pass(self), private :: build_virtual_geometry  !< Virtual block of the whole domain.
      procedure, pass(self), private :: scatter_current         !< Real q(J) = virtual J, ghosts included.
      procedure, pass(self), private :: impose_virtual_ghosts   !< Odd/zero current ghosts of the virtual block.
      procedure, pass(self), private :: deposit_matched_charge_box !< Matched rho per particle, folded.
      procedure, pass(self), private :: check_source_support    !< Particle source inside its trajectory support box.
      procedure, pass(self), private :: transposed_filter_axis  !< P^T convolution of the coherent gather along one axis.
      procedure, pass(self), private :: factorized_passes       !< P, Q or P^T along axes as the passes of matched_factors.
endtype prism_fnl_pic_conserving_object

contains
   ! conserving_layout
   function conserving_layout_from(pic, periodic, n, ngc, nrk, ranks, nv, external) result(layout)
   !< The device arrays of the conserving current, from the input (issue #130): the blocks budget calls it before the grid
   !< exists, the object at its initialization on the virtual block it built.
   type(prism_pic_object), intent(in) :: pic         !< Host PIC object (input loaded, particle capacity set).
   logical,                intent(in) :: periodic(3) !< Periodic particle closure along each axis.
   integer(I4P),           intent(in) :: n(3)        !< Virtual block cells (whole domain, finest uniform level).
   integer(I4P),           intent(in) :: ngc         !< Ghost cells.
   integer(I4P),           intent(in) :: nrk         !< Field stages.
   integer(I4P),           intent(in) :: ranks       !< MPI processes.
   integer(I4P),           intent(in) :: nv          !< Field variables.
   logical,                intent(in) :: external    !< External fields applied.
   type(conserving_layout)            :: layout      !< Layout.

   layout%n            = n
   layout%ngc          = ngc
   layout%nrk          = nrk
   layout%capacity     = pic%particle_capacity
   layout%londrillo    = trim(pic%current_conserving_solver) == LONDRILLO_CURRENT_CONSERVING_SOLVER
   ! the matched currents without the tail cleanup are built per particle on the trajectory boxes (periodic and absorbing
   ! faces alike; the line solves of the summed source equal them to roundoff, at the cost of whole-domain sweeps)
   layout%box_current  = pic%matched_current() .and. (.not.pic%esirkepov_tail_cleanup)
   layout%tail_cleanup = pic%esirkepov_tail_cleanup
   layout%shifted      = (.not.layout%londrillo) .and. mod(pic%esirkepov_q, 2_I4P) == 1_I4P
   layout%dual         = pic%matched_gather() .and. mod(pic%gather_q, 2_I4P) == 1_I4P
   ! the boxed sums: the matched current and charge on the particle boxes, and the coherent gather
   layout%boxed_reduce = ranks > 1_I4P .and. (layout%box_current .or. pic%matched_gather())
   ! issue #112, M3 F3: the box path on the blocks of each rank (even Q and totorica: the odd Q shift the base shape and
   ! keep the virtual block); its sums are the ghost folds and exchanges of the blocks
   layout%blocks       = layout%box_current .and. (.not.layout%shifted) .and. (.not.layout%dual)
   if (layout%blocks) layout%boxed_reduce = .false.
   layout%nv              = nv
   layout%coherent        = pic%matched_gather()
   layout%external_gather = external
   endfunction conserving_layout_from

   pure function slot_fields(self) result(fields)
   !< Block fields (ghosts included) the conserving current allocates on the block slots: gq_gpu and gather_gpu.
   class(conserving_layout), intent(in) :: self   !< Layout.
   integer(I4P)                         :: fields !< Block fields.

   fields = 0_I4P
   if (self%coherent)        fields = fields + 6_I4P
   if (self%external_gather) fields = fields + self%nv
   endfunction slot_fields

   pure function block_current_fields(self) result(fields)
   !< Block fields (counted with their ghosts, an upper bound) of the stage currents of the per-block path, jh_gpu and
   !< jhs_gpu: 3 (nrk + 1) interior components on the block slots (issue #112, M3 F3).
   class(conserving_layout), intent(in) :: self   !< Layout.
   integer(I4P)                         :: fields !< Block fields.

   fields = 0_I4P
   if (self%blocks) fields = 3_I4P*(self%nrk + 1_I4P)
   endfunction block_current_fields

   pure function cells(self) result(c)
   !< Virtual block interior cells.
   class(conserving_layout), intent(in) :: self !< Layout.
   integer(I8P)                         :: c    !< Cells.

   c = product(int(self%n, I8P))
   endfunction cells

   pure function pack_values(self) result(n)
   !< Values of the packing buffer of the boxed sums: reduce_virtual4/5 pack a box of at most half of an interior array.
   class(conserving_layout), intent(in) :: self !< Layout.
   integer(I4P)                         :: n    !< Values.

   n = int(self%cells()/2_I8P, I4P)
   endfunction pack_values

   pure function device_bytes(self) result(bytes)
   !< Device bytes of the conserving current outside the block slots, array by array as initialize, prepare and
   !< initialize_coherent_gather allocate them (the kernels and the virtual geometry, below a few KB, left out).
   class(conserving_layout), intent(in) :: self  !< Layout.
   integer(I8P)                         :: bytes !< Bytes.
   integer(I8P)                         :: c, cg, cap, nrk, n(3), pv

   c   = self%cells()
   cg  = product(int(self%n + 2*self%ngc, I8P))
   cap = int(self%capacity, I8P)
   nrk = int(self%nrk, I8P)
   n   = int(self%n, I8P)
   pv  = int(PIC_VARIABLES_NUMBER, I8P)
   bytes = 0_I8P
   if (.not.self%blocks) bytes = 8_I8P*(3_I8P*nrk + 3_I8P + 2_I8P)*c              ! h, hs, work_a/b
   if (.not.self%box_current) bytes = bytes + 8_I8P*(3_I8P*cg + product(n + 1_I8P)) ! jv, line
   if (cap > 0_I8P) then
      bytes = bytes + 8_I8P*pv*cap*2_I8P                                         ! q_next, q_ref
      if (self%tail_cleanup) bytes = bytes + 8_I8P*pv*cap*nrk                    ! q_hist
      if (self%shifted)      bytes = bytes + 8_I8P*pv*cap                        ! q_mixed
      if (self%dual)         bytes = bytes + 8_I8P*pv*cap                        ! q_dual
   endif
   if (self%tail_cleanup) then
      bytes = bytes + 8_I8P*3_I8P*cg                                             ! jp
      if (cap > 1_I8P) bytes = bytes + 8_I8P*3_I8P*(1_I8P + nrk)*c               ! src, src_stage
   endif
   if (self%londrillo) bytes = bytes + 8_I8P*sum(n*n) + 4_I8P*sum(n)             ! mat, piv
   if (self%boxed_reduce) bytes = bytes + 8_I8P*int(self%pack_values(), I8P)     ! pack
   endfunction device_bytes

   ! public methods
   function allocated_block_current_bytes(self) result(bytes)
   !< Device bytes of the stage currents of the per-block path on the block slots, jh_gpu and jhs_gpu (issue #112, M3 F3).
   class(prism_fnl_pic_conserving_object), intent(in) :: self  !< Conserving current object.
   integer(I8P)                                       :: bytes !< Bytes.

   bytes = 0_I8P
   if (associated(self%jh_gpu))  bytes = bytes + size(self%jh_gpu, kind=I8P)*storage_size(1._R8P, kind=I8P)/8_I8P
   if (associated(self%jhs_gpu)) bytes = bytes + size(self%jhs_gpu, kind=I8P)*storage_size(1._R8P, kind=I8P)/8_I8P
   endfunction allocated_block_current_bytes

   function allocated_slot_bytes(self) result(bytes)
   !< Device bytes of the arrays on the block slots allocated now, gq_gpu and gather_gpu (issue #130, 8-bis).
   class(prism_fnl_pic_conserving_object), intent(in) :: self  !< Conserving current object.
   integer(I8P)                                       :: bytes !< Bytes.

   bytes = 0_I8P
   if (associated(self%gq_gpu))     bytes = bytes + size(self%gq_gpu, kind=I8P)*storage_size(1._R8P, kind=I8P)/8_I8P
   if (associated(self%gather_gpu)) bytes = bytes + size(self%gather_gpu, kind=I8P)*storage_size(1._R8P, kind=I8P)/8_I8P
   endfunction allocated_slot_bytes

   function allocated_bytes(self, pending) result(bytes)
   !< Device bytes of the arrays of the layout allocated now, array by array (issue #130): the end-of-initialization check
   !< of conserving_layout%device_bytes. The londrillo line matrices are built at the first prepare (the t0 current or
   !< the first step): before it, their layout bytes are returned in `pending`.
   class(prism_fnl_pic_conserving_object), intent(in)            :: self    !< Conserving current object.
   integer(I8P),                           intent(out), optional :: pending !< Layout bytes not allocated yet.
   integer(I8P)                                                  :: bytes   !< Bytes.
   integer(I8P)                                                  :: n(3)    !< Virtual block cells.

   bytes = 0_I8P
   if (associated(self%h_gpu))         bytes = bytes + r8(size(self%h_gpu, kind=I8P))
   if (associated(self%hs_gpu))        bytes = bytes + r8(size(self%hs_gpu, kind=I8P))
   if (associated(self%work_a_gpu))    bytes = bytes + r8(size(self%work_a_gpu, kind=I8P))
   if (associated(self%work_b_gpu))    bytes = bytes + r8(size(self%work_b_gpu, kind=I8P))
   if (associated(self%line_gpu))      bytes = bytes + r8(size(self%line_gpu, kind=I8P))
   if (associated(self%q_next_gpu))    bytes = bytes + r8(size(self%q_next_gpu, kind=I8P))
   if (associated(self%q_ref_gpu))     bytes = bytes + r8(size(self%q_ref_gpu, kind=I8P))
   if (associated(self%q_hist_gpu))    bytes = bytes + r8(size(self%q_hist_gpu, kind=I8P))
   if (associated(self%q_mixed_gpu))   bytes = bytes + r8(size(self%q_mixed_gpu, kind=I8P))
   if (associated(self%q_dual_gpu))    bytes = bytes + r8(size(self%q_dual_gpu, kind=I8P))
   if (associated(self%jv_gpu))        bytes = bytes + r8(size(self%jv_gpu, kind=I8P))
   if (associated(self%jp_gpu))        bytes = bytes + r8(size(self%jp_gpu, kind=I8P))
   if (associated(self%src_gpu))       bytes = bytes + r8(size(self%src_gpu, kind=I8P))
   if (associated(self%src_stage_gpu)) bytes = bytes + r8(size(self%src_stage_gpu, kind=I8P))
   if (associated(self%mat_x_gpu))     bytes = bytes + r8(size(self%mat_x_gpu, kind=I8P))
   if (associated(self%mat_y_gpu))     bytes = bytes + r8(size(self%mat_y_gpu, kind=I8P))
   if (associated(self%mat_z_gpu))     bytes = bytes + r8(size(self%mat_z_gpu, kind=I8P))
   if (associated(self%piv_x_gpu))     bytes = bytes + i4(size(self%piv_x_gpu, kind=I8P))
   if (associated(self%piv_y_gpu))     bytes = bytes + i4(size(self%piv_y_gpu, kind=I8P))
   if (associated(self%piv_z_gpu))     bytes = bytes + i4(size(self%piv_z_gpu, kind=I8P))
   if (associated(self%pack_gpu))      bytes = bytes + r8(size(self%pack_gpu, kind=I8P))
   if (present(pending)) then
      pending = 0_I8P
      if (self%layout%londrillo .and. .not.self%prepared) then
         n = int(self%layout%n, I8P)
         pending = r8(sum(n*n)) + i4(sum(n))
      endif
   endif
   contains
      pure function r8(m) result(b)
      integer(I8P), intent(in) :: m
      integer(I8P)             :: b
      b = m*storage_size(1._R8P, kind=I8P)/8_I8P
      endfunction r8
      pure function i4(m) result(b)
      integer(I8P), intent(in) :: m
      integer(I8P)             :: b
      b = m*storage_size(1_I4P, kind=I8P)/8_I8P
      endfunction i4
   endfunction allocated_bytes

   subroutine destroy(self)
   !< Free device data owned by this object.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self !< Conserving current object.
   integer(I4P)                                          :: a, w, k !< Counters.

   call free_r1(self%p_gpu)
   call free_r1(self%qw_gpu)
   call free_r1(self%gp_gpu)
   call free_r1(self%fw_gpu)
   call free_r2(self%q_dual_gpu)
   call free_r5(self%gq_gpu)
   call free_r1(self%fv1_gpu)
   call free_r1(self%line_gpu)
   call free_r1(self%vx_gpu)
   call free_r1(self%vy_gpu)
   call free_r1(self%vz_gpu)
   call free_i2(self%off_gpu)
   call free_r2(self%q_next_gpu)
   call free_r2(self%q_ref_gpu)
   call free_r2(self%q_mixed_gpu)
   call free_r3(self%q_hist_gpu)
   call free_r3(self%mat_x_gpu)
   call free_r3(self%mat_y_gpu)
   call free_r3(self%mat_z_gpu)
   call free_r4(self%work_a_gpu)
   call free_r4(self%work_b_gpu)
   call free_r5(self%gather_gpu)
   call free_r5(self%jp_gpu)
   call free_r5(self%jv_gpu)
   call free_r5(self%src_gpu)
   call free_r6(self%h_gpu)
   call free_r5(self%hs_gpu)
   call free_r6(self%hb_gpu)
   call free_r5(self%hbs_gpu)
   call free_r4(self%hf_a_gpu)
   call free_r4(self%hf_b_gpu)
   call free_r6(self%src_stage_gpu)
   call free_i2(self%piv_x_gpu)
   call free_i2(self%piv_y_gpu)
   call free_i2(self%piv_z_gpu)
   call free_r1(self%pack_gpu)
   call free_r6(self%jh_gpu)
   call free_r4(self%wb_gpu)
   call free_r5(self%jhs_gpu)
   do k=1, PASS_SETS
      do w=1, MAX_PASS_WIDTH
         do a=1, 3
            call self%pmaps_fnl(a,w,k)%destroy
            self%pmaps(a,w,k)%parent_build = -1_I4P
         enddo
      enddo
   enddo
   call self%gmaps_fnl%destroy
   self%gmaps%parent_build = -1_I4P
   call free_i1(self%act_gpu)
   call free_i1(self%bflag_gpu)
   call free_i2(self%widx_gpu)
   if (allocated(self%off_host))   deallocate(self%off_host)
   if (allocated(self%lat_active)) deallocate(self%lat_active)
   if (allocated(self%lat_coil))   deallocate(self%lat_coil)
   self%wall_build = -1_I4P
   self%wall_nw    = 0_I4P
   self%nbs       = 0_I4P
   self%act_stale = .true.
   self%act_build = -1_I4P
   self%nact      = 0_I4P
   self%gdepth   = 0_I4P
   self%blocks   = .false.
   self%enabled  = .false.
   self%prepared = .false.
   self%coherent = .false.
   contains
      subroutine free_r1(a)
      real(R8P), pointer, intent(inout) :: a(:)
      if (associated(a)) then ; call dev_free(a, mydev) ; nullify(a) ; endif
      endsubroutine free_r1
      subroutine free_r2(a)
      real(R8P), pointer, intent(inout) :: a(:,:)
      if (associated(a)) then ; call dev_free(a, mydev) ; nullify(a) ; endif
      endsubroutine free_r2
      subroutine free_r3(a)
      real(R8P), pointer, intent(inout) :: a(:,:,:)
      if (associated(a)) then ; call dev_free(a, mydev) ; nullify(a) ; endif
      endsubroutine free_r3
      subroutine free_r4(a)
      real(R8P), pointer, intent(inout) :: a(:,:,:,:)
      if (associated(a)) then ; call dev_free(a, mydev) ; nullify(a) ; endif
      endsubroutine free_r4
      subroutine free_r5(a)
      real(R8P), pointer, intent(inout) :: a(:,:,:,:,:)
      if (associated(a)) then ; call dev_free(a, mydev) ; nullify(a) ; endif
      endsubroutine free_r5
      subroutine free_r6(a)
      real(R8P), pointer, intent(inout) :: a(:,:,:,:,:,:)
      if (associated(a)) then ; call dev_free(a, mydev) ; nullify(a) ; endif
      endsubroutine free_r6
      subroutine free_i1(a)
      integer(I4P), pointer, intent(inout) :: a(:)
      if (associated(a)) then ; call dev_free(a, mydev) ; nullify(a) ; endif
      endsubroutine free_i1
      subroutine free_i2(a)
      integer(I4P), pointer, intent(inout) :: a(:,:)
      if (associated(a)) then ; call dev_free(a, mydev) ; nullify(a) ; endif
      endsubroutine free_i2
   endsubroutine destroy

   subroutine initialize(self, pic, grid, field, nb, nv, nrk, fdv_order, hs, external)
   !< Initialize from the host configuration and allocate the step-invariant device buffers.
   !< Twin of the CPU validation in prism_cpu_object%initialize plus the allocations of integrate_rk_ssp_pic_charge_conserving.
   !< The virtual block (whole domain) is built here: the blocks must already be in place (uniform refinement included).
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(prism_pic_object),                 intent(in)    :: pic       !< Host PIC object.
   type(grid_object),                      intent(in)    :: grid      !< Grid.
   type(field_object),                     intent(in)    :: field     !< Host field (block geometry).
   integer(I4P),                           intent(in)    :: nb        !< Allocated real blocks.
   integer(I4P),                           intent(in)    :: nv        !< Field variables number.
   integer(I4P),                           intent(in)    :: nrk       !< RK stages number.
   integer(I4P),                           intent(in)    :: fdv_order !< FD order.
   integer(I4P),                           intent(in)    :: hs        !< FD half stencil.
   logical,                                intent(in)    :: external  !< External fields applied (gather_gpu).
   integer(I4P)                                          :: np, ni, nj, nk, ngc, nl, ierr, n, f

   call self%destroy
   self%enabled = .true.
   select case(trim(pic%current_conserving_solver))
   case(LONDRILLO_CURRENT_CONSERVING_SOLVER)                                     ; self%solver = CONSERVING_SOLVER_LONDRILLO
   case(TOTORICA_CURRENT_CONSERVING_SOLVER, ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER); self%solver = CONSERVING_SOLVER_MODIFIED
   case default
      call mpih%error_stop(msg=': unsupported current_conserving_solver '//trim(pic%current_conserving_solver))
   endselect
   select case(trim(pic%particle_weighting_model))
   case('NGP')      ; self%shape = SHAPE_NGP
   case('CIC')      ; self%shape = SHAPE_CIC
   case('TSC')      ; self%shape = SHAPE_TSC
   case('cubic')    ; self%shape = SHAPE_CUBIC
   case('quartic')  ; self%shape = SHAPE_QUARTIC
   case('quintic')  ; self%shape = SHAPE_QUINTIC
   case('sextic')   ; self%shape = SHAPE_SEXTIC
   case('Gaussian') ; self%shape = SHAPE_GAUSSIAN
   case default
      call mpih%error_stop(msg=': unsupported particle weighting in Esirkepov current')
   endselect
   self%esirkepov_q            = pic%esirkepov_q
   self%solver_name            = pic%conserving_solver_name()
   self%filter_deposition      = pic%filter_deposition
   self%tail_cleanup           = pic%esirkepov_tail_cleanup
   self%is_periodic            = pic%bc%is_periodic
   ! a reflecting face closes the filters as an absorbing one (the reflection is the sum of two sinks, whose wall fluxes
   ! cancel); only the raw deposit folds back (reflect_fold_dev) and the gather ghosts take the mirror images
   self%is_absorbing           = pic%bc%is_wall
   self%absorbing              = any(pic%bc%is_wall)
   ! the faces whose wall can fold and, per particle, those that reflect it (wall_fold_mask: by the face, its class or its
   ! wall marker); the gather ghosts hold the mirror images only beyond a PEC face that reflects every particle
   self%reflect_mask           = pic%bc%fold_faces
   self%wall_fold              = [pic%bc%wall_selector, pic%bc%face_reflects, pic%bc%species_reflects, pic%bc%wall_index]
   do f=1, 6
      self%mirror_sign(:,f) = 0._R8P
      if (pic%bc%images_in_ghosts(f)) self%mirror_sign(:,f) = pic%bc%mirror_signs(f)
   enddo
   self%sigma                  = pic%sigma
   self%cutoff_sigma           = pic%cutoff_sigma
   self%gaussian_support_cells = pic%gaussian_support_cells
   self%fdv_order              = fdv_order
   self%hs                     = hs
   self%bni = grid%ni ; self%bnj = grid%nj ; self%bnk = grid%nk ; self%ngc = grid%ngc
   self%bnb = nb ; self%nv = nv ; self%nrk = nrk
   self%nb = 1_I4P ; self%blocks_number = 1_I4P
   call self%build_virtual_geometry(field=field, grid=grid)
   ! per-particle arrays at the capacity of the rank (issue #112); the particles in them are set by sync_particle_number
   self%particle_capacity = pic%particle_capacity
   self%particle_number = min(pic%particle_number, self%particle_capacity)
   self%particle_number_global = pic%particle_number_global
   np = self%particle_capacity ; ni = self%ni ; nj = self%nj ; nk = self%nk ; ngc = self%ngc
   ! what is allocated below: the layout the blocks budget reserved, on the virtual block actually built
   self%layout = conserving_layout_from(pic=pic, periodic=pic%bc%is_periodic, n=[ni, nj, nk], ngc=ngc, nrk=nrk, &
                                        ranks=mpih%procs_number, nv=nv, external=external)

   if (self%tail_cleanup .and. self%solver /= CONSERVING_SOLVER_MODIFIED) &
      call mpih%error_stop(msg=': esirkepov_tail_cleanup requires totorica or an esirkepov_Q<N> solver')
   ! periodic particle closure: the matched currents built on the trajectory boxes only (CPU twin:
   ! check_conserving_single_block)
   if (any(self%is_periodic)) then
      if (self%solver /= CONSERVING_SOLVER_MODIFIED) &
         call mpih%error_stop(msg=': '//self%solver_name//' does not support periodic faces yet (totorica and '// &
                                  'esirkepov_Q<N> do)')
      if (self%tail_cleanup) &
         call mpih%error_stop(msg=': esirkepov_tail_cleanup does not support periodic faces (and the matched current '// &
                                  'built on the trajectory boxes has no tails: disable it)')
   endif
   self%box_current = self%layout%box_current
   if (self%shape == SHAPE_GAUSSIAN) then
      if (self%sigma <= 0._R8P .or. self%cutoff_sigma <= 0._R8P .or. self%gaussian_support_cells < 0_I4P) &
         call mpih%error_stop(msg=': invalid Gaussian width, cutoff or support in Esirkepov current')
   endif
   if (ngc > min(ni,nj,nk)) &
      call mpih%error_stop(msg=': esirkepov needs at least ngc interior cells per direction')
   self%shift = 0._R8P
   if (self%solver == CONSERVING_SOLVER_MODIFIED) then
      call pic%check_esirkepov_q_order(fdv_order=fdv_order)
      if (trim(pic%current_conserving_solver) == TOTORICA_CURRENT_CONSERVING_SOLVER) then
         call totorica_kernels(hs=hs, p=self%p, qw=self%qw, radius=self%radius, qfirst=self%qfirst, nq=self%nq)
      else
         call modified_kernels(esirkepov_q=self%esirkepov_q, p=self%p, qw=self%qw, radius=self%radius, &
                               qfirst=self%qfirst, nq=self%nq)
      endif
      ! odd Q: the base shape lives on the dual nodes x_c+dx/2, i.e. the regular shape of the particle at x-dx/2
      if (self%layout%shifted) self%shift = 0.5_R8P*self%vdx
      ! uploaded 1-based: p_gpu(s+8) = p(s), qw_gpu(t+1) = qw(t)
      call dev_assign_to_device(src=[self%p],  dst=self%p_gpu)
      call dev_assign_to_device(src=[self%qw], dst=self%qw_gpu)
      ! issue #112, M3 F2: P and Q as passes of <= 7 taps (box path only: the line solves keep their kernels)
      ! the per-block path always runs the passes (each reads at most 3 ghost cells)
      self%factorized = pic%factorized_filters .or. self%layout%blocks
      if (self%factorized) then
         call matched_factors(solver=pic%current_conserving_solver, q=self%esirkepov_q, hs=hs, kernel='P', &
                              nf=self%fnf(1), first=self%ffirst(:,1), ntaps=self%fntaps(:,1), w=self%fw(:,:,1))
         call matched_factors(solver=pic%current_conserving_solver, q=self%esirkepov_q, hs=hs, kernel='Q', &
                              nf=self%fnf(2), first=self%ffirst(:,2), ntaps=self%fntaps(:,2), w=self%fw(:,:,2))
         call dev_assign_to_device(src=reshape(self%fw, [63]), dst=self%fw_gpu)
      endif
   endif
   ! issue #112, M3 F3: the box path on the blocks of each rank
   self%blocks = self%layout%blocks
   if (self%blocks) then
      do n=1, 2
         do f=1, self%fnf(n)
            if (self%pass_width(kernel=n, f=f) > min(self%ngc, MAX_PASS_WIDTH)) &
               call mpih%error_stop(msg=': the matched filters on the blocks need ngc >= '// &
                                        trim(str(self%pass_width(kernel=n, f=f),.true.)))
         enddo
      enddo
      ! ngc above what the field solver (hs) and the particles (stencil + 2: the particle is up to one cell outside its block
      ! during the stages) need costs memory and exchanges on every variable
      if (self%ngc > max(hs, pic%stencil_radius_cells() + 2_I4P)) &
         call mpih%print_message('warning: ngc = '//trim(str(self%ngc,.true.))//' is more than the field solver and the '// &
                                 'matched PIC need ('//trim(str(max(hs, pic%stencil_radius_cells()+2_I4P),.true.))// &
                                 '): memory and ghost exchanges on every variable for nothing')
      ! the sliding window of block_pass: at most 8 taps, the last one at the output cell or beyond
      do n=1, 2
         do f=1, self%fnf(n)
            if (self%fntaps(f,n) > 7_I4P .or. self%ffirst(f,n) + self%fntaps(f,n) - 1_I4P < 0_I4P) &
               call mpih%error_stop(msg=': a matched filter pass does not fit the per-block sliding window')
         enddo
      enddo
      ! the low-wall planes the ranks sum (a few faces, not counted by the layout budget, as hb_gpu)
      if (self%absorbing) then
         nl = 0
         if (self%is_absorbing(1) .and. .not.self%is_periodic(1)) nl = nl + nj*nk
         if (self%is_absorbing(3) .and. .not.self%is_periodic(2)) nl = nl + ni*nk
         if (self%is_absorbing(5) .and. .not.self%is_periodic(3)) nl = nl + ni*nj
         call alloc_r4(self%wb_gpu, [1,max(1,nl),1,1], 'wb_gpu')
      endif
      call alloc_r6(self%jh_gpu, [self%bnb,self%bni,self%bnj,self%bnk,3,nrk], [1,1,1,1,1,1], 'jh_gpu')
      call alloc_r5(self%jhs_gpu, [self%bnb,self%bni,self%bnj,self%bnk,3], [1,1,1,1,1], 'jhs_gpu')
   endif
   ! Stencil coefficients uploaded once: the kernels do not read the module tables FV_FACE/FD_D1, whose device copy
   ! (`!$acc declare copyin` of a parameter) is not reliably initialized when no other kernel references it.
   call dev_assign_to_device(src=FV_FACE(1:hs,hs), dst=self%fv1_gpu)
   ! FNL-only limit: the Esirkepov weights of one trajectory live in gang-private arrays of MAX_SPAN cells
   if (2_I4P*(support_radius(self)+1_I4P)+2_I4P > MAX_SPAN) &
      call mpih%error_stop(msg=': particle support too wide for the FNL Esirkepov current (MAX_SPAN='// &
                               trim(str(MAX_SPAN,.true.))//')')

   ! the virtual block (sources, scratches) only off the per-block path
   if (.not.self%layout%blocks) then
      call alloc_r6(self%h_gpu, [1,ni,nj,nk,3,nrk], [1,1,1,1,1,1], 'h_gpu')
      call alloc_r5(self%hs_gpu, [1,ni,nj,nk,3], [1,1,1,1,1], 'hs_gpu')
   endif
   if (self%absorbing) then
      ! absorbing PEC faces: the boundary slots of the line sources (a few faces, not counted by the layout budget)
      call alloc_r6(self%hb_gpu, [1,max(ni,nj),max(nj,nk),2,3,nrk], [1,1,1,1,1,1], 'hb_gpu')
      call alloc_r5(self%hbs_gpu, [1,max(ni,nj),max(nj,nk),2,3], [1,1,1,1,1], 'hbs_gpu')
      call alloc_r4(self%hf_a_gpu, [1,max(ni,nj),max(nj,nk),2], 'hf_a_gpu')
      call alloc_r4(self%hf_b_gpu, [1,max(ni,nj),max(nj,nk),2], 'hf_b_gpu')
   endif
   if (.not.self%layout%blocks) then
      call alloc_r4(self%work_a_gpu, [1,ni,nj,nk], 'work_a_gpu')
      call alloc_r4(self%work_b_gpu, [1,ni,nj,nk], 'work_b_gpu')
   endif
   ! the line scratch serves the line solves and scans only (issue #112)
   if (.not.self%layout%box_current) then
      nl = (ni+1)*(nj+1)*(nk+1)
      call dev_alloc(fptr_dev=self%line_gpu, ubounds=[nl], lbounds=[1], init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate line_gpu in prism_fnl_pic_conserving_object')
   endif
   if (np > 0_I4P) then
      call alloc_r2(self%q_next_gpu,  [np,PIC_VARIABLES_NUMBER], 'q_next_gpu')
      call alloc_r2(self%q_ref_gpu,   [np,PIC_VARIABLES_NUMBER], 'q_ref_gpu')
      ! stage targets history: read only by the tail cleanup (issue #112: 8 nrk doubles per particle otherwise unused)
      if (self%layout%tail_cleanup) call alloc_r3(self%q_hist_gpu,  [np,PIC_VARIABLES_NUMBER,nrk], 'q_hist_gpu')
      ! odd esirkepov_Q: shifted positions of the rho deposit
      if (self%layout%shifted) call alloc_r2(self%q_mixed_gpu, [np,PIC_VARIABLES_NUMBER], 'q_mixed_gpu')
   endif
   ! the virtual current with ghosts serves the line solves only: the box path stores its current from
   ! h directly (store_box_current, issue #112 M3 F1)
   if (.not.self%layout%box_current) &
      call alloc_r5(self%jv_gpu, [1,ni+ngc,nj+ngc,nk+ngc,3], [1,1-ngc,1-ngc,1-ngc,1], 'jv_gpu')
   if (self%layout%tail_cleanup) then
      call alloc_r5(self%jp_gpu, [1,ni+ngc,nj+ngc,nk+ngc,3], [1,1-ngc,1-ngc,1-ngc,1], 'jp_gpu')
      if (np > 1_I4P) then
         call alloc_r5(self%src_gpu, [1,ni,nj,nk,3], [1,1,1,1,1], 'src_gpu')
         call alloc_r6(self%src_stage_gpu, [1,ni,nj,nk,3,nrk], [1,1,1,1,1,1], 'src_stage_gpu')
      endif
   endif
   ! the packing of the boxed sums at its largest, a box of half the virtual block (reduce_virtual4/5 sum a larger box
   ! whole): allocated here, never during the run (issue #130)
   if (self%layout%boxed_reduce) then
      call dev_alloc(fptr_dev=self%pack_gpu, ubounds=[self%layout%pack_values()], lbounds=[1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate pack_gpu in prism_fnl_pic_conserving_object')
   endif
   contains
      subroutine alloc_r2(a, ub, label)
      real(R8P), pointer, intent(inout) :: a(:,:)
      integer(I4P),       intent(in)    :: ub(2)
      character(*),       intent(in)    :: label
      call dev_alloc(fptr_dev=a, ubounds=ub, lbounds=[1,1], init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate '//label//' in prism_fnl_pic_conserving_object')
      endsubroutine alloc_r2
      subroutine alloc_r3(a, ub, label)
      real(R8P), pointer, intent(inout) :: a(:,:,:)
      integer(I4P),       intent(in)    :: ub(3)
      character(*),       intent(in)    :: label
      call dev_alloc(fptr_dev=a, ubounds=ub, lbounds=[1,1,1], init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate '//label//' in prism_fnl_pic_conserving_object')
      endsubroutine alloc_r3
      subroutine alloc_r4(a, ub, label)
      real(R8P), pointer, intent(inout) :: a(:,:,:,:)
      integer(I4P),       intent(in)    :: ub(4)
      character(*),       intent(in)    :: label
      call dev_alloc(fptr_dev=a, ubounds=ub, lbounds=[1,1,1,1], init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate '//label//' in prism_fnl_pic_conserving_object')
      endsubroutine alloc_r4
      subroutine alloc_r5(a, ub, lb, label)
      real(R8P), pointer, intent(inout) :: a(:,:,:,:,:)
      integer(I4P),       intent(in)    :: ub(5), lb(5)
      character(*),       intent(in)    :: label
      call dev_alloc(fptr_dev=a, ubounds=ub, lbounds=lb, init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate '//label//' in prism_fnl_pic_conserving_object')
      endsubroutine alloc_r5
      subroutine alloc_r6(a, ub, lb, label)
      real(R8P), pointer, intent(inout) :: a(:,:,:,:,:,:)
      integer(I4P),       intent(in)    :: ub(6), lb(6)
      character(*),       intent(in)    :: label
      call dev_alloc(fptr_dev=a, ubounds=ub, lbounds=lb, init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate '//label//' in prism_fnl_pic_conserving_object')
      endsubroutine alloc_r6
   endsubroutine initialize

   subroutine prepare(self, field, grid, force)
   !< Build the geometry-dependent caches: virtual block geometry and the factored line matrices.
   !< Twin of CPU ensure_londrillo_current_solver_cache (host factorization, one upload).
   !< The matrices span whole virtual lines (the domain extent), one per direction (single refinement level).
   class(prism_fnl_pic_conserving_object), intent(inout)        :: self  !< Conserving current object.
   type(field_object),                     intent(in)           :: field !< Host field.
   type(grid_object),                      intent(in)           :: grid  !< Grid.
   logical,                                intent(in), optional :: force !< Rebuild even if already prepared.
   real(R8P),    allocatable                                    :: mat(:,:,:), face_map(:,:)
   integer(I4P), allocatable                                    :: piv(:,:)
   integer(I4P)                                                 :: dir, n, b, face, col, nvirt(3)
   logical                                                      :: force_

   force_ = .false. ; if (present(force)) force_ = force
   if (self%prepared .and. (.not. force_) .and. self%bblocks == field%blocks_number) return
   nvirt = [self%ni, self%nj, self%nk]
   call self%build_virtual_geometry(field=field, grid=grid)
   if (any([self%ni, self%nj, self%nk] /= nvirt)) &
      call mpih%error_stop(msg=': the FNL conserving PIC virtual block changed size (refinement level change is unsupported)')
   if (self%layout%londrillo) then
      do dir=1, 3
         select case(dir)
         case(1) ; n = self%ni
         case(2) ; n = self%nj
         case(3) ; n = self%nk
         endselect
         allocate(mat(1:n,1:n,1:self%nb), piv(1:n,1:self%nb))
         mat = 0._R8P ; piv = 0_I4P
         do b=1, self%blocks_number
            allocate(face_map(0:n,1:n))
            call build_centered_reconstruction_matrix(hs=self%hs, n=n, a=face_map)
            do face=1, n-1
               mat(face,1:n,b) = face_map(face,1:n)
            enddo
            do col=1, n
               mat(n,col,b) = (-1._R8P)**col
            enddo
            deallocate(face_map)
            call factorize_matrix_pivot(a=mat(:,:,b), pivot=piv(:,b), n=n)
         enddo
         select case(dir)
         case(1)
            call dev_assign_to_device(src=mat, dst=self%mat_x_gpu) ; call dev_assign_to_device(src=piv, dst=self%piv_x_gpu)
         case(2)
            call dev_assign_to_device(src=mat, dst=self%mat_y_gpu) ; call dev_assign_to_device(src=piv, dst=self%piv_y_gpu)
         case(3)
            call dev_assign_to_device(src=mat, dst=self%mat_z_gpu) ; call dev_assign_to_device(src=piv, dst=self%piv_z_gpu)
         endselect
         deallocate(mat, piv)
      enddo
   endif
   self%prepared = .true.
   endsubroutine prepare

   subroutine allocate_gather(self)
   !< Allocate the field copy used to gather with external fields (CPU twin: q_gather).
   class(prism_fnl_pic_conserving_object), intent(inout) :: self !< Conserving current object.
   integer(I4P)                                          :: ierr !< Error status.

   if (associated(self%gather_gpu)) return
   call dev_alloc(fptr_dev=self%gather_gpu, ubounds=[self%bnb,self%bni+self%ngc,self%bnj+self%ngc,self%bnk+self%ngc,self%nv], &
                  lbounds=[1,1-self%ngc,1-self%ngc,1-self%ngc,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate gather_gpu in prism_fnl_pic_conserving_object')
   endsubroutine allocate_gather

   subroutine initialize_coherent_gather(self, pic)
   !< Kernels and buffers of the coherent gather of totorica and esirkepov_Q<N> (pic%set_coherent_gather already ran). CPU
   !< twin: the gather_* state of prism_pic_object.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self !< Conserving current object.
   type(prism_pic_object),                 intent(in)    :: pic  !< Host PIC object.
   integer(I4P)                                          :: ierr !< Error status.
   integer(I4P)                                          :: n, t !< Pass and tap counters.

   if (.not.self%layout%coherent) return
   self%coherent = .true.
   self%gradius  = pic%gather_radius
   self%gshift   = 0._R8P
   if (self%layout%dual) self%gshift = 0.5_R8P*self%vdx
   ! uploaded 1-based: gp_gpu(s+8) = gather_p(s)
   call dev_assign_to_device(src=[pic%gather_p], dst=self%gp_gpu)
   ! issue #112, M3 F2: P^T as the transposes of the passes of P (pic%gather_pass, kernels on the offsets -3..3), each a
   ! forward pass with the taps reversed: output_m = sum_o p(o) input_{m-o} = sum_t p(3-t) input_{m-3+t}
   if (pic%factorized_filters .or. self%layout%blocks) then
      self%factorized = .true.
      self%fnf(3) = pic%gather_nf
      do n=1, pic%gather_nf
         self%ffirst(n,3) = -3_I4P ; self%fntaps(n,3) = 7_I4P
         do t=0, 6
            self%fw(t,n,3) = pic%gather_pass(3-t,n)
         enddo
      enddo
      call dev_assign_to_device(src=reshape(self%fw, [63]), dst=self%fw_gpu)
   endif
   ! the per-block path exchanges the ghosts of gq through ghost maps of 6 variables (issue #112 B1)
   call dev_alloc(fptr_dev=self%gq_gpu, ubounds=[self%bnb,self%bni+self%ngc,self%bnj+self%ngc,self%bnk+self%ngc,6], &
                  lbounds=[1,1-self%ngc,1-self%ngc,1-self%ngc,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate gq_gpu in prism_fnl_pic_conserving_object')
   if (self%particle_capacity > 0_I4P .and. self%layout%dual) then
      call dev_alloc(fptr_dev=self%q_dual_gpu, ubounds=[self%particle_capacity,PIC_VARIABLES_NUMBER], lbounds=[1,1], &
                     init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate q_dual_gpu in prism_fnl_pic_conserving_object')
   endif
   endsubroutine initialize_coherent_gather

   subroutine deposit_matched_charge_box(self, pic_fnl, q, nv)
   !< Matched charge rho = P S rho^P built particle by particle and folded into the virtual block along the periodic axes,
   !< summed over the ranks, then scattered to every real cell (ghosts beyond a periodic face take the periodic image,
   !< physical ghosts 0). CPU twin: deposit_matched_charge_box. Used without the tail cleanup. Absorbing faces: the
   !< weights beyond the wall are dropped (charge gone to ground) and P closes with the odd mirror of the centers.
   !<
   !< P is linear and shift invariant, so it commutes with the sum over the particles: the base shape S rho^P is deposited
   !< particle by particle, then P is applied once along every axis on the virtual block (box_filter_axis, circular along
   !< the periodic axes). Parallel mapping: one gang per particle, the three 1D weights computed sequentially, the deposit
   !< one vector lane per cell, atomic.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self    !< Conserving current object.
   type(prism_fnl_pic_object),             intent(inout) :: pic_fnl !< Device PIC helper.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Real field.
   integer(I4P),                           intent(in)    :: nv      !< Charge density slot.
   real(R8P),    pointer                                 :: wa(:,:,:,:), wb(:,:,:,:), q_pic(:,:)
   integer(I4P), pointer                                 :: off(:,:)
   real(R8P)                                             :: w(MAX_SPAN,3), xc(MAX_SPAN)
   real(R8P)                                             :: dxyz(3), x(3), emin(3), cutoff_limit, charge_density, sigma
   real(R8P)                                             :: value, e1, e2, e3, d1, d2, d3, s1, s2, s3
   integer(I4P)                                          :: part, d, m, li, lj, lk, perr, ierr, rad, radius, shp
   integer(I4P)                                          :: ni, nj, nk, nx, ny, nz, nbl, ngc, np, b, i, j, k, gi, gj, gk
   integer(I4P)                                          :: ii, jj, kk, ic(3), lo(3), rr(3), nn(3), rmask
   integer(I4P)                                          :: pm, wsel, frefl, srefl, wl1, wh1, wl2, wh2, wl3, wh3
   logical                                               :: px, py, pz, per(3), keep
   logical                                               :: al1, al2, al3, ah1, ah2, ah3, lowo(3), higho(3)
   real(R8P)                                             :: sgn

   nx = self%ni ; ny = self%nj ; nz = self%nk ; np = self%particle_number ; rmask = self%reflect_mask
   wsel = self%wall_fold(1) ; frefl = self%wall_fold(2) ; srefl = self%wall_fold(3)
   wl1 = self%wall_fold(4) ; wh1 = self%wall_fold(5) ; wl2 = self%wall_fold(6)
   wh2 = self%wall_fold(7) ; wl3 = self%wall_fold(8) ; wh3 = self%wall_fold(9)
   al1 = self%is_absorbing(1) ; ah1 = self%is_absorbing(2) ; al2 = self%is_absorbing(3)
   ah2 = self%is_absorbing(4) ; al3 = self%is_absorbing(5) ; ah3 = self%is_absorbing(6)
   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; nbl = self%bblocks ; ngc = self%ngc
   wa => self%work_a_gpu ; wb => self%work_b_gpu ; off => self%off_gpu
   e1 = self%vemin(1) ; e2 = self%vemin(2) ; e3 = self%vemin(3)
   d1 = self%vdx(1)   ; d2 = self%vdx(2)   ; d3 = self%vdx(3)
   s1 = self%shift(1) ; s2 = self%shift(2) ; s3 = self%shift(3)
   px = self%is_periodic(1) ; py = self%is_periodic(2) ; pz = self%is_periodic(3)
   rad = support_radius(self) ; radius = self%radius ; shp = self%shape ; sigma = self%sigma
   cutoff_limit = self%cutoff_sigma + 64._R8P*epsilon(self%cutoff_sigma)*max(1._R8P, abs(self%cutoff_sigma))
   !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(wa)
   !$omp OMPLOOP collapse(3) DEVICEPTR(wa)
   do k=1, nz
   do j=1, ny
   do i=1, nx
      wa(1,i,j,k) = 0._R8P
   enddo
   enddo
   enddo
   ierr = 0_I4P
   if (np > 0_I4P) then
      q_pic => pic_fnl%q_pic_gpu
      !$acc parallel loop gang DEVICEVAR(q_pic,wa) &
      !$acc& firstprivate(nx,ny,nz,rad,radius,shp,sigma,cutoff_limit,e1,e2,e3,d1,d2,d3,s1,s2,s3,px,py,pz) &
      !$acc& firstprivate(al1,al2,al3,ah1,ah2,ah3,rmask,wsel,frefl,srefl,wl1,wh1,wl2,wh2,wl3,wh3) &
      !$acc& private(nn,per,w,xc,dxyz,x,emin,ic,lo,rr,perr,charge_density,lowo,higho,pm) reduction(max:ierr)
      !$omp OMPLOOP DEVICEPTR(q_pic,wa) &
      !$omp& firstprivate(nx,ny,nz,rad,radius,shp,sigma,cutoff_limit,e1,e2,e3,d1,d2,d3,s1,s2,s3,px,py,pz) &
      !$omp& firstprivate(al1,al2,al3,ah1,ah2,ah3,rmask,wsel,frefl,srefl,wl1,wh1,wl2,wh2,wl3,wh3) &
      !$omp& private(nn,per,w,xc,dxyz,x,emin,ic,lo,rr,perr,charge_density,lowo,higho,pm) reduction(max:ierr)
      do part=1, np
         perr = 0_I4P
         nn(1) = nx ; nn(2) = ny ; nn(3) = nz
         lowo(1) = al1 ; lowo(2) = al2 ; lowo(3) = al3 ; higho(1) = ah1 ; higho(2) = ah2 ; higho(3) = ah3
         per(1) = px ; per(2) = py ; per(3) = pz
         dxyz(1) = d1 ; dxyz(2) = d2 ; dxyz(3) = d3
         emin(1) = e1 ; emin(2) = e2 ; emin(3) = e3
         x(1) = q_pic(part,1) - s1 ; x(2) = q_pic(part,2) - s2 ; x(3) = q_pic(part,3) - s3
         pm = 0_I4P
         if (rmask /= 0_I4P) pm = wall_fold_mask(wsel, q_pic(part,7), q_pic(part,PIC_VAR_WALL), rmask, frefl, srefl)
         !$acc loop seq
         do d=1, 3
            ic(d) = ceiling((x(d) - emin(d)) / dxyz(d), kind=I4P)
            lo(d) = ic(d) - rad
            rr(d) = 2_I4P*rad + 1_I4P
            if (.not.per(d)) then
               if ((lo(d) <= radius .and. .not.lowo(d)) .or. (nn(d)-(ic(d)+rad) <= radius .and. .not.higho(d))) &
                  perr = ERR_FILTER
            endif
         enddo
         if (perr == 0_I4P) then
            !$acc loop seq
            do d=1, 3
               !$acc loop seq
               do m=1, rr(d)
                  xc(m) = emin(d) + (real(lo(d)+m-1_I4P, R8P) - 0.5_R8P)*dxyz(d)
               enddo
               call shape_weights_dev(shp=shp, filter=.false., sigma=sigma, cutoff_limit=cutoff_limit, &
                                      radius=rad, x=x(d), ic=ic(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                      w=w(:,d), perr=perr)
            enddo
         endif
         if (perr /= 0_I4P) then
            ierr = max(ierr, perr)
         else
            charge_density = q_pic(part,7) / (d1*d2*d3)
            !$acc loop vector collapse(3) private(value,ii,jj,kk,sgn,keep)
            do lk=1, rr(3)
            do lj=1, rr(2)
            do li=1, rr(1)
               value = charge_density*w(li,1)*w(lj,2)*w(lk,3)
               if (value /= 0._R8P) then
                  ii = lo(1) + li - 1_I4P
                  jj = lo(2) + lj - 1_I4P
                  kk = lo(3) + lk - 1_I4P
                  if (pm /= 0_I4P) then ! walls reflecting the particle: the even fold of the centers
                     sgn = 1._R8P ; keep = .true.
                     call reflect_fold_dev(ii, 1_I4P, 0_I4P, pm, wl1, wh1, sgn, keep)
                     call reflect_fold_dev(jj, 2_I4P, 0_I4P, pm, wl2, wh2, sgn, keep)
                     call reflect_fold_dev(kk, 3_I4P, 0_I4P, pm, wl3, wh3, sgn, keep)
                  endif
                  if (px) ii = modulo(ii-1_I4P, nx) + 1_I4P
                  if (py) jj = modulo(jj-1_I4P, ny) + 1_I4P
                  if (pz) kk = modulo(kk-1_I4P, nz) + 1_I4P
                  if (ii >= 1_I4P .and. ii <= nx .and. jj >= 1_I4P .and. jj <= ny .and. kk >= 1_I4P .and. kk <= nz) then
                     !$acc atomic update
                     !$omp atomic update
                     wa(1,ii,jj,kk) = wa(1,ii,jj,kk) + value
                  endif
               endif
            enddo
            enddo
            enddo
         endif
      enddo
   endif
   call check_particle_error(ierr)
   ! P along every axis, on the grid (factorized: the same passes as the current, result in work_b as below; absorbing
   ! faces: the full P with the odd mirror of the centers, as the current)
   if (self%factorized .and. .not.self%absorbing) then
      call self%factorized_passes(kernel=[1_I4P,1_I4P,1_I4P], axis=[1_I4P,2_I4P,3_I4P], src=1_I4P, last=2_I4P)
   else
      call box_filter_axis(self=self, input=self%work_a_gpu, output=self%work_b_gpu, axis=1_I4P, w=self%p_gpu, &
                           woff=8_I4P-radius, first=-radius, ntaps=2_I4P*radius+1_I4P)
      call box_filter_axis(self=self, input=self%work_b_gpu, output=self%work_a_gpu, axis=2_I4P, w=self%p_gpu, &
                           woff=8_I4P-radius, first=-radius, ntaps=2_I4P*radius+1_I4P)
      call box_filter_axis(self=self, input=self%work_a_gpu, output=self%work_b_gpu, axis=3_I4P, w=self%p_gpu, &
                           woff=8_I4P-radius, first=-radius, ntaps=2_I4P*radius+1_I4P)
   endif
   ! outside the particle box every rank holds zero
   call self%set_particle_box(qa=pic_fnl%q_pic_gpu, np=np)
   call self%reduce_virtual(a=self%work_b_gpu, boxed=.true.)
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q,wb,off) &
   !$acc& firstprivate(nv,nx,ny,nz,px,py,pz) private(gi,gj,gk)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q,wb,off) firstprivate(nv,nx,ny,nz,px,py,pz) private(gi,gj,gk)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      gi = off(b,1) + i ; gj = off(b,2) + j ; gk = off(b,3) + k
      if (px) gi = modulo(gi-1_I4P, nx) + 1_I4P
      if (py) gj = modulo(gj-1_I4P, ny) + 1_I4P
      if (pz) gk = modulo(gk-1_I4P, nz) + 1_I4P
      if (gi >= 1 .and. gi <= nx .and. gj >= 1 .and. gj <= ny .and. gk >= 1 .and. gk <= nz) then
         q(b,i,j,k,nv) = wb(1,gi,gj,gk)
      else
         q(b,i,j,k,nv) = 0._R8P
      endif
   enddo
   enddo
   enddo
   enddo
   endsubroutine deposit_matched_charge_box

   subroutine coherent_field_weighting(self, pic_fnl, field_fnl, field, grid, pic_fields_gpu, q, q_pic_gpu, nv, b_ext)
   !< Gather E and B with the transpose of the matched charge operator: P^T on the fields, then the unfiltered base shape
   !< (on the dual nodes x_c+dx/2 for the odd esirkepov_Q<N>), the adjoint of deposit_modified_charge. CPU twin:
   !< coherent_field_weighting of prism_pic_object.
   !<
   !< Multi-block, multi-rank: as the charge deposit, P^T runs on the virtual block. Each field component is copied from
   !< the real interiors (every virtual cell has one owner block on one rank, the others add zero), summed over the ranks,
   !< filtered, and scattered back to every real cell, ghosts included (interface ghosts get the neighbour values, physical
   !< ghosts 0, the zero extension of the single-block filter). Along a periodic axis P^T is circular and the ghosts beyond
   !< the face take the periodic image.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self              !< Conserving current object.
   type(prism_fnl_pic_object),             intent(inout) :: pic_fnl           !< Device PIC helper.
   type(field_fnl_object),                 intent(in)    :: field_fnl         !< Device field helper.
   type(field_object),                     intent(in)    :: field             !< Host field.
   type(grid_object),                      intent(in)    :: grid              !< Grid.
   real(R8P),                              intent(inout) :: pic_fields_gpu(:,:) !< Fields at the particles [np,6].
   real(R8P),                              intent(in)    :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Real field.
   real(R8P),                              intent(in)    :: q_pic_gpu(:,:)    !< Gather particles [np,8].
   integer(I4P),                           intent(in)    :: nv                !< Field variables number.
   real(R8P), optional,                    intent(in)    :: b_ext(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
                                                                              !< Split DC coils field [nb,i,j,k,3], added
                                                                              !< to B (interior cells).
   integer(I4P), pointer                                 :: off(:,:)
   real(R8P),    pointer                                 :: wa(:,:,:,:), wb(:,:,:,:), gq(:,:,:,:,:), q_dual(:,:)
   integer(I4P)                                          :: b, i, j, k, v, n, ni, nj, nk, nbl, ngc, nx, ny, nz, gi, gj, gk, np
   real(R8P)                                             :: s1, s2, s3
   real(R8P)                                             :: ml1, mh1, ml2, mh2, ml3, mh3, fac
   logical                                               :: old_filter
   logical                                               :: px, py, pz

   if (.not.self%coherent) call mpih%error_stop(msg=': coherent gather kernels not initialized in conserving_fnl')
   px = self%is_periodic(1) ; py = self%is_periodic(2) ; pz = self%is_periodic(3)
   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; nbl = self%bblocks ; ngc = self%ngc
   nx = self%ni ; ny = self%nj ; nz = self%nk ; np = self%particle_number
   off => self%off_gpu ; wa => self%work_a_gpu ; wb => self%work_b_gpu ; gq => self%gq_gpu
   ! the fields are summed only on the particle box: beyond it each rank keeps its own blocks, which no particle gathers
   call self%set_particle_box(qa=q_pic_gpu, np=np)
   do v=1, 6
      !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(wa)
      !$omp OMPLOOP collapse(3) DEVICEPTR(wa)
      do k=1, nz
      do j=1, ny
      do i=1, nx
         wa(1,i,j,k) = 0._R8P
      enddo
      enddo
      enddo
      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q,wa,off) firstprivate(v)
      !$omp OMPLOOP collapse(4) DEVICEPTR(q,wa,off) firstprivate(v)
      do k=1, nk
      do j=1, nj
      do i=1, ni
      do b=1, nbl
         wa(1,off(b,1)+i,off(b,2)+j,off(b,3)+k) = q(b,i,j,k,v)
      enddo
      enddo
      enddo
      enddo
      if (present(b_ext) .and. v > 3) then ! the total field: the split DC coils field plus the evolved one
         !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(b_ext,wa,off) firstprivate(v)
         !$omp OMPLOOP collapse(4) DEVICEPTR(b_ext,wa,off) firstprivate(v)
         do k=1, nk
         do j=1, nj
         do i=1, ni
         do b=1, nbl
            wa(1,off(b,1)+i,off(b,2)+j,off(b,3)+k) = wa(1,off(b,1)+i,off(b,2)+j,off(b,3)+k) + b_ext(b,i,j,k,v-3)
         enddo
         enddo
         enddo
         enddo
      endif
      call self%reduce_virtual(a=self%work_a_gpu, boxed=.true.)
      if (self%factorized) then
         call self%factorized_passes(kernel=[3_I4P,3_I4P,3_I4P], axis=[1_I4P,2_I4P,3_I4P], src=1_I4P, last=2_I4P)
      else
         call self%transposed_filter_axis(input=self%work_a_gpu, output=self%work_b_gpu, axis=1_I4P)
         call self%transposed_filter_axis(input=self%work_b_gpu, output=self%work_a_gpu, axis=2_I4P)
         call self%transposed_filter_axis(input=self%work_a_gpu, output=self%work_b_gpu, axis=3_I4P)
      endif
      ! beyond a reflecting face: the mirror image with the sign of component v (prism_pic_bc_object%mirror_signs, CPU
      ! twin: coherent_field_weighting), 0 at the other faces
      ml1 = self%mirror_sign(v,1) ; mh1 = self%mirror_sign(v,2) ; ml2 = self%mirror_sign(v,3)
      mh2 = self%mirror_sign(v,4) ; ml3 = self%mirror_sign(v,5) ; mh3 = self%mirror_sign(v,6)
      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(gq,wb,off) firstprivate(v,nx,ny,nz,px,py,pz) &
      !$acc& firstprivate(ml1,mh1,ml2,mh2,ml3,mh3) private(gi,gj,gk,fac)
      !$omp OMPLOOP collapse(4) DEVICEPTR(gq,wb,off) firstprivate(v,nx,ny,nz,px,py,pz,ml1,mh1,ml2,mh2,ml3,mh3) &
      !$omp& private(gi,gj,gk,fac)
      do k=1-ngc, nk+ngc
      do j=1-ngc, nj+ngc
      do i=1-ngc, ni+ngc
      do b=1, nbl
         gi = off(b,1) + i ; gj = off(b,2) + j ; gk = off(b,3) + k
         ! beyond a periodic face the ghost is the periodic image (a particle there gathers it)
         if (px) gi = modulo(gi-1_I4P, nx) + 1_I4P
         if (py) gj = modulo(gj-1_I4P, ny) + 1_I4P
         if (pz) gk = modulo(gk-1_I4P, nz) + 1_I4P
         fac = 1._R8P
         if (gi < 1 .and. ml1 /= 0._R8P) then
            gi = 1 - gi ; fac = fac*ml1
         elseif (gi > nx .and. mh1 /= 0._R8P) then
            gi = 2*nx + 1 - gi ; fac = fac*mh1
         endif
         if (gj < 1 .and. ml2 /= 0._R8P) then
            gj = 1 - gj ; fac = fac*ml2
         elseif (gj > ny .and. mh2 /= 0._R8P) then
            gj = 2*ny + 1 - gj ; fac = fac*mh2
         endif
         if (gk < 1 .and. ml3 /= 0._R8P) then
            gk = 1 - gk ; fac = fac*ml3
         elseif (gk > nz .and. mh3 /= 0._R8P) then
            gk = 2*nz + 1 - gk ; fac = fac*mh3
         endif
         if (gi >= 1 .and. gi <= nx .and. gj >= 1 .and. gj <= ny .and. gk >= 1 .and. gk <= nz) then
            gq(b,i,j,k,v) = fac*wb(1,gi,gj,gk)
         else
            gq(b,i,j,k,v) = 0._R8P
         endif
      enddo
      enddo
      enddo
      enddo
   enddo
   old_filter = pic_fnl%filter_deposition
   pic_fnl%filter_deposition = .false.
   if (np > 0_I4P .and. any(self%gshift /= 0._R8P)) then
      ! odd filters: the base shape on the dual nodes, read as the particles at x-dx/2; then restore the real lookup
      q_dual => self%q_dual_gpu
      s1 = self%gshift(1) ; s2 = self%gshift(2) ; s3 = self%gshift(3)
      !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(q_dual,q_pic_gpu) firstprivate(s1,s2,s3)
      !$omp OMPLOOP collapse(2) DEVICEPTR(q_dual,q_pic_gpu) firstprivate(s1,s2,s3)
      do v=1, PIC_VARIABLES_NUMBER
      do n=1, np
         select case(v)
         case(1)      ; q_dual(n,v) = q_pic_gpu(n,v) - s1
         case(2)      ; q_dual(n,v) = q_pic_gpu(n,v) - s2
         case(3)      ; q_dual(n,v) = q_pic_gpu(n,v) - s3
         case default ; q_dual(n,v) = q_pic_gpu(n,v)
         endselect
      enddo
      enddo
      call pic_fnl%particle_cartesian_grid_index_dev(field_fnl=field_fnl, field=field, grid=grid, q_pic_gpu=q_dual)
      call pic_fnl%field_weighting_dev(field_fnl=field_fnl, field=field, grid=grid, pic_fields_gpu=pic_fields_gpu, &
                                       q_gpu=gq, q_pic_gpu=q_dual, nv=nv)
      call pic_fnl%particle_cartesian_grid_index_dev(field_fnl=field_fnl, field=field, grid=grid, q_pic_gpu=q_pic_gpu)
   else
      call pic_fnl%field_weighting_dev(field_fnl=field_fnl, field=field, grid=grid, pic_fields_gpu=pic_fields_gpu, &
                                       q_gpu=gq, q_pic_gpu=q_pic_gpu, nv=nv)
   endif
   pic_fnl%filter_deposition = old_filter
   endsubroutine coherent_field_weighting

   subroutine copy_field(self, src, dst)
   !< dst = src, full real-block q-like device field (ghosts included).
   class(prism_fnl_pic_conserving_object), intent(in)    :: self !< Conserving current object.
   real(R8P),                              intent(in)    :: src(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Source.
   real(R8P),                              intent(inout) :: dst(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Destination.
   integer(I4P)                                          :: b, i, j, k, v, ngc, ni, nj, nk, nbl, nvv

   ngc = self%ngc ; ni = self%bni ; nj = self%bnj ; nk = self%bnk ; nbl = self%bblocks ; nvv = size(src, dim=5)
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(src,dst)
   !$omp OMPLOOP collapse(5) DEVICEPTR(src,dst)
   do v=1, nvv
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      dst(b,i,j,k,v) = src(b,i,j,k,v)
   enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine copy_field

   subroutine copy_particles(self, src, dst)
   !< dst = src, device particle arrays [np,8].
   class(prism_fnl_pic_conserving_object), intent(in)    :: self     !< Conserving current object.
   real(R8P),                              intent(in)    :: src(1:,1:) !< Source.
   real(R8P),                              intent(inout) :: dst(1:,1:) !< Destination.
   integer(I4P)                                          :: n, v, np

   np = self%particle_number
   if (np == 0_I4P) return
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(src,dst)
   !$omp OMPLOOP collapse(2) DEVICEPTR(src,dst)
   do v=1, PIC_VARIABLES_NUMBER
   do n=1, np
      dst(n,v) = src(n,v)
   enddo
   enddo
   endsubroutine copy_particles

   subroutine build_centered_trajectory(self, q_pic, dt)
   !< q_ref = q_pic - dt/2 v, q_next = q_pic + dt/2 v (positions only). CPU twin: initialize_pic_conserving_current_time_zero.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self         !< Conserving current object.
   real(R8P),                              intent(in)    :: q_pic(1:,1:) !< Particles [np,8].
   real(R8P),                              intent(in)    :: dt           !< Virtual time step.
   real(R8P), pointer                                    :: q_minus(:,:), q_plus(:,:)
   integer(I4P)                                          :: n, v, np

   np = self%particle_number
   if (np == 0_I4P) return
   q_minus => self%q_ref_gpu
   q_plus  => self%q_next_gpu
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(q_pic,q_minus,q_plus)
   !$omp OMPLOOP collapse(2) DEVICEPTR(q_pic,q_minus,q_plus)
   do v=1, PIC_VARIABLES_NUMBER
   do n=1, np
      if (v <= 3) then
         q_minus(n,v) = q_pic(n,v) - 0.5_R8P*dt*q_pic(n,v+3)
         q_plus(n,v)  = q_pic(n,v) + 0.5_R8P*dt*q_pic(n,v+3)
      else
         q_minus(n,v) = q_pic(n,v)
         q_plus(n,v)  = q_pic(n,v)
      endif
   enddo
   enddo
   endsubroutine build_centered_trajectory

   subroutine esirkepov_displacement(self, field_fnl, q_ref, q_to, h, p_first, p_last, stage, linear, dt)
   !< Symmetric Esirkepov density decomposition. CPU twin: compute_pic_esirkepov_displacement.
   !<
   !< Absorbing PEC faces (stage present): the shape beyond a face is truncated; the normal charge change of a cell beyond
   !< one face only goes to the boundary slot hb_gpu(:,t1,t2,side,dir,stage) of its line, the rest is dropped.
   !<
   !< Parallel mapping: one gang per particle, one vector lane per cell of the particle's trajectory box. The six 1D weight
   !< vectors (3 directions x 2 endpoints) are computed once per gang into gang-private arrays (CPU recomputes them inside
   !< the triple loop for the non-Gaussian/non-quartic shapes: same values, fewer evaluations). Different particles may
   !< overlap, hence the atomic updates.
   !<
   !< Cells are virtual-block (global) indices: a trajectory box may straddle any number of real blocks, only the domain
   !< boundary (and MAX_SPAN) limits it.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self           !< Conserving current object.
   type(field_fnl_object),                 intent(in)    :: field_fnl      !< Device field helper (unused: virtual geometry).
   real(R8P),                              intent(in)    :: q_ref(1:,1:)   !< Trajectory start [np,8].
   real(R8P),                              intent(in)    :: q_to(1:,1:)    !< Trajectory end [np,8].
   real(R8P),                              intent(inout) :: h(1:,1:,1:,1:,1:) !< Directional charge change [1,NX,NY,NZ,3].
   integer(I4P),                           intent(in)    :: p_first        !< First particle.
   integer(I4P),                           intent(in)    :: p_last         !< Last particle.
   integer(I4P), optional,                 intent(in)    :: stage          !< Stage slot of the boundary slots.
   logical,      optional,                 intent(in)    :: linear         !< t0 current: the dt -> 0 limit of the chord.
   real(R8P),    optional,                 intent(in)    :: dt             !< With linear: the first CFL step.
   real(R8P), pointer                                    :: vx_gpu(:), vy_gpu(:), vz_gpu(:), hb(:,:,:,:,:,:)
   logical                                               :: al1, al2, al3, ah1, ah2, ah3, absorbing, inside
   logical                                               :: lowo(3), higho(3)
   integer(I4P)                                          :: st, nout, dout, t1, t2, side
   real(R8P)                                             :: val
   real(R8P)                                             :: wref(MAX_SPAN,3), wto(MAX_SPAN,3), xc(MAX_SPAN)
   real(R8P)                                             :: dxyz(3), xr(3), xt(3), cutoff_limit, charge_density
   real(R8P)                                             :: a0, a1, da, b0, b1, db, c0, c1, dc, sigma
   real(R8P)                                             :: e1, e2, e3, d1, d2, d3, s1, s2, s3
   integer(I4P)                                          :: p, d, m, i, j, k, perr, ierr
   integer(I4P)                                          :: cr(3), ct(3), lo(3), hi(3), rr(3), rad, rmod
   integer(I4P)                                          :: ni, nj, nk, shp, nn(3)
   logical                                               :: modified, filter_esk
   logical                                               :: lin
   real(R8P)                                             :: dtl, hx, hy, hz

   ! linear (CPU twin: compute_pic_esirkepov_displacement linear): h_d = rho_q dt v_d dw_d/dx w_e1 w_e2 of the particles
   ! at q_ref, the first order in dt of the decomposition of the chord (dt: the step the line solve divides by)
   lin = .false. ; if (present(linear)) lin = linear
   dtl = 0._R8P ; if (present(dt)) dtl = dt
   if (lin .and. .not.present(dt)) call mpih%error_stop(msg=': esirkepov_displacement linear needs dt')
   call zero_h(self=self, h=h)
   absorbing = self%absorbing .and. present(stage)
   st = 1_I4P ; if (present(stage)) st = stage
   if (absorbing) call self%zero_slots(stage=st)
   al1 = self%is_absorbing(1) ; ah1 = self%is_absorbing(2) ; al2 = self%is_absorbing(3)
   ah2 = self%is_absorbing(4) ; al3 = self%is_absorbing(5) ; ah3 = self%is_absorbing(6)
   if (.not.absorbing) then
      al1 = .false. ; ah1 = .false. ; al2 = .false. ; ah2 = .false. ; al3 = .false. ; ah3 = .false.
   endif
   hb => self%h_gpu ; if (absorbing) hb => self%hb_gpu
   if (p_last < p_first) return
   vx_gpu => self%vx_gpu ; vy_gpu => self%vy_gpu ; vz_gpu => self%vz_gpu
   ni = self%ni ; nj = self%nj ; nk = self%nk ; shp = self%shape
   e1 = self%vemin(1) ; e2 = self%vemin(2) ; e3 = self%vemin(3)
   d1 = self%vdx(1)   ; d2 = self%vdx(2)   ; d3 = self%vdx(3)
   s1 = self%shift(1) ; s2 = self%shift(2) ; s3 = self%shift(3)
   modified   = self%solver == CONSERVING_SOLVER_MODIFIED
   filter_esk = self%filter_deposition .and. (.not. modified)
   rad  = support_radius(self) ; if (filter_esk) rad = rad + 1_I4P
   rmod = 0_I4P ; if (modified) rmod = self%radius
   sigma = self%sigma
   cutoff_limit = self%cutoff_sigma + 64._R8P*epsilon(self%cutoff_sigma)*max(1._R8P, abs(self%cutoff_sigma))
   ierr = 0_I4P

   !$acc parallel loop gang DEVICEVAR(q_ref,q_to,h,vx_gpu,vy_gpu,vz_gpu,hb) &
   !$acc& firstprivate(ni,nj,nk,rad,rmod,shp,modified,filter_esk,sigma,cutoff_limit,e1,e2,e3,d1,d2,d3,s1,s2,s3) &
   !$acc& firstprivate(al1,al2,al3,ah1,ah2,ah3,absorbing,st,lin,dtl) &
   !$acc& private(nn,wref,wto,xc,dxyz,xr,xt,cr,ct,lo,hi,rr,perr,charge_density,lowo,higho) reduction(max:ierr)
   !$omp OMPLOOP DEVICEPTR(q_ref,q_to,h,vx_gpu,vy_gpu,vz_gpu,hb) &
   !$omp& firstprivate(ni,nj,nk,rad,rmod,shp,modified,filter_esk,sigma,cutoff_limit,e1,e2,e3,d1,d2,d3,s1,s2,s3) &
   !$omp& firstprivate(al1,al2,al3,ah1,ah2,ah3,absorbing,st,lin,dtl) &
   !$omp& private(nn,wref,wto,xc,dxyz,xr,xt,cr,ct,lo,hi,rr,perr,charge_density,lowo,higho) reduction(max:ierr)
   do p=p_first, p_last
      perr = 0_I4P
      nn(1) = ni ; nn(2) = nj ; nn(3) = nk
      ! the faces where the shape may pass the domain (absorbing): low/high of each axis
      lowo(1) = al1 ; lowo(2) = al2 ; lowo(3) = al3 ; higho(1) = ah1 ; higho(2) = ah2 ; higho(3) = ah3
      dxyz(1) = d1 ; dxyz(2) = d2 ; dxyz(3) = d3
      ! base-shape positions (shifted by dx/2 on the dual nodes of the odd esirkepov_Q filters)
      xr(1) = q_ref(p,1) - s1 ; xr(2) = q_ref(p,2) - s2 ; xr(3) = q_ref(p,3) - s3
      xt(1) = q_to(p,1)  - s1 ; xt(2) = q_to(p,2)  - s2 ; xt(3) = q_to(p,3)  - s3
      if (lin) then
         xt(1) = xr(1) ; xt(2) = xr(2) ; xt(3) = xr(3)
      endif
      ! find_pic_position_cell for both endpoints, virtual-block cells
      cr(1) = ceiling((xr(1) - e1) / d1, kind=I4P) ; ct(1) = ceiling((xt(1) - e1) / d1, kind=I4P)
      cr(2) = ceiling((xr(2) - e2) / d2, kind=I4P) ; ct(2) = ceiling((xt(2) - e2) / d2, kind=I4P)
      cr(3) = ceiling((xr(3) - e3) / d3, kind=I4P) ; ct(3) = ceiling((xt(3) - e3) / d3, kind=I4P)
      !$acc loop seq
      do d=1, 3
         if ((min(cr(d),ct(d)) < 1_I4P .and. .not.lowo(d)) .or. (max(cr(d),ct(d)) > nn(d) .and. .not.higho(d))) &
            perr = ERR_OUTSIDE
      enddo
      if (perr == 0_I4P .and. q_ref(p,7) /= q_to(p,7)) perr = ERR_CHARGE
      if (perr == 0_I4P) then
         !$acc loop seq
         do d=1, 3
            lo(d) = min(cr(d),ct(d)) - rad
            hi(d) = max(cr(d),ct(d)) + rad
            if ((lo(d) < 1_I4P .and. .not.lowo(d)) .or. (hi(d) > nn(d) .and. .not.higho(d))) perr = ERR_BOUNDARY
         enddo
      endif
      if (perr == 0_I4P .and. modified) then
         !$acc loop seq
         do d=1, 3
            if ((lo(d) <= rmod .and. .not.lowo(d)) .or. (nn(d)-hi(d) <= rmod .and. .not.higho(d))) perr = ERR_FILTER
         enddo
      endif
      if (perr == 0_I4P) then
         !$acc loop seq
         do d=1, 3
            rr(d) = hi(d) - lo(d) + 1_I4P
            if (rr(d) > MAX_SPAN) perr = ERR_SPAN
         enddo
      endif
      if (perr == 0_I4P) then
         ! 1D weights of both endpoints, gang-private
         !$acc loop seq
         do d=1, 3
            !$acc loop seq
            do m=1, rr(d)
               if (lo(d)+m-1 >= 1 .and. lo(d)+m-1 <= nn(d)) then
                  select case(d)
                  case(1) ; xc(m) = vx_gpu(lo(d)+m-1)
                  case(2) ; xc(m) = vy_gpu(lo(d)+m-1)
                  case(3) ; xc(m) = vz_gpu(lo(d)+m-1)
                  endselect
               else
                  ! beyond an absorbing face: the analytic center of the virtual cell
                  select case(d)
                  case(1) ; xc(m) = e1 + (real(lo(d)+m-1, R8P) - 0.5_R8P)*d1
                  case(2) ; xc(m) = e2 + (real(lo(d)+m-1, R8P) - 0.5_R8P)*d2
                  case(3) ; xc(m) = e3 + (real(lo(d)+m-1, R8P) - 0.5_R8P)*d3
                  endselect
               endif
            enddo
            call shape_weights_dev(shp=shp, filter=filter_esk, sigma=sigma, cutoff_limit=cutoff_limit, &
                                   radius=rad, x=xr(d), ic=cr(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                   w=wref(:,d), perr=perr)
            if (lin) then
               ! wto holds the first-order weight change dt v_d dw_d/dx
               call shape_dweights_dev(shp=shp, filter=filter_esk, sigma=sigma, cutoff_limit=cutoff_limit, &
                                       radius=rad, x=xr(d), ic=cr(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                       w=wref(:,d), dw=wto(:,d), perr=perr)
               !$acc loop seq
               do m=1, rr(d)
                  wto(m,d) = dtl*q_ref(p,3+d)*wto(m,d)
               enddo
            else
               call shape_weights_dev(shp=shp, filter=filter_esk, sigma=sigma, cutoff_limit=cutoff_limit, &
                                      radius=rad, x=xt(d), ic=ct(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                      w=wto(:,d), perr=perr)
            endif
         enddo
      endif
      if (perr /= 0_I4P) then
         ierr = max(ierr, perr)
      else
         charge_density = q_ref(p,7) / (dxyz(1)*dxyz(2)*dxyz(3))
         !$acc loop vector collapse(3) private(a0,a1,da,b0,b1,db,c0,c1,dc,inside,nout,dout,t1,t2,side,val,hx,hy,hz)
         do k=lo(3), hi(3)
         do j=lo(2), hi(2)
         do i=lo(1), hi(1)
            c0 = wref(k-lo(3)+1,3) ; c1 = wto(k-lo(3)+1,3) ; dc = c1-c0
            b0 = wref(j-lo(2)+1,2) ; b1 = wto(j-lo(2)+1,2) ; db = b1-b0
            a0 = wref(i-lo(1)+1,1) ; a1 = wto(i-lo(1)+1,1) ; da = a1-a0
            if (lin) then
               ! first order: wto is the change; the transverse weights at q_ref, no transverse change
               hx = charge_density*a1*(b0*c0)
               hy = charge_density*b1*(a0*c0)
               hz = charge_density*c1*(a0*b0)
            else
               hx = charge_density*da*(b0*c0 + 0.5_R8P*(db*c0+b0*dc) + db*dc/3._R8P)
               hy = charge_density*db*(a0*c0 + 0.5_R8P*(da*c0+a0*dc) + da*dc/3._R8P)
               hz = charge_density*dc*(a0*b0 + 0.5_R8P*(da*b0+a0*db) + da*db/3._R8P)
            endif
            inside = .true.
            if (absorbing) inside = i >= 1 .and. i <= ni .and. j >= 1 .and. j <= nj .and. k >= 1 .and. k <= nk
            if (inside) then
            !$acc atomic update
            !$omp atomic update
            h(1,i,j,k,1) = h(1,i,j,k,1) + hx
            !$acc atomic update
            !$omp atomic update
            h(1,i,j,k,2) = h(1,i,j,k,2) + hy
            !$acc atomic update
            !$omp atomic update
            h(1,i,j,k,3) = h(1,i,j,k,3) + hz
            else
               ! beyond an absorbing face: the normal component of a cell beyond one face only, into its line's slot
               nout = 0 ; dout = 0
               if (i < 1 .or. i > ni) then ; nout = nout + 1 ; dout = 1 ; endif
               if (j < 1 .or. j > nj) then ; nout = nout + 1 ; dout = 2 ; endif
               if (k < 1 .or. k > nk) then ; nout = nout + 1 ; dout = 3 ; endif
               if (nout == 1) then
                  select case(dout)
                  case(1)
                     t1 = j ; t2 = k ; side = merge(1, 2, i < 1)
                     val = hx
                  case(2)
                     t1 = i ; t2 = k ; side = merge(1, 2, j < 1)
                     val = hy
                  case default
                     t1 = i ; t2 = j ; side = merge(1, 2, k < 1)
                     val = hz
                  endselect
                  !$acc atomic update
                  !$omp atomic update
                  hb(1,t1,t2,side,dout,st) = hb(1,t1,t2,side,dout,st) + val
               endif
            endif
         enddo
         enddo
         enddo
      endif
   enddo
   call check_particle_error(ierr)
   endsubroutine esirkepov_displacement

   subroutine deposit_matched_current_box(self, q_ref, q_to, h, p_first, p_last, dt, stage, linear)
   !< Matched current (totorica, esirkepov_Q<N>) of the trajectories q_ref -> q_to, J_d = Q_d P_e1 P_e2 F_d^E, folded into
   !< the virtual block along the periodic axes. CPU twin: deposit_matched_current (the separable factors are explained
   !< there). Used without the tail cleanup: h receives the stage current in place of the stage source, combined over the
   !< stages by combine_stage_source as the sources are (the solve is linear) and written to the real blocks by
   !< store_box_current.
   !<
   !< Absorbing (grounded PEC) faces: the prefix sums run on the whole shape (also beyond the wall); the faces past a wall
   !< and the transverse cells beyond it are dropped (the charge gone to ground), the face 0 of a low wall along d, the flux
   !< through it, is kept in the boundary slot hb_gpu(1,t1,t2,1,d,stage). Q reads the even mirror of the face fluxes
   !< across the wall (box_filter_faces_axis), P the odd mirror of the centers (box_filter_axis): the taps and closures of
   !< the line solve (solve_modified with its boundary slots), equal to it in exact arithmetic.
   !<
   !< Q and P are finite shift-invariant stencils, so they commute with the sum over the particles: each particle deposits
   !< only its Esirkepov current F_d^E (face prefix sum of the weight change along d, times the transverse weights), then
   !< Q_d P_e1 P_e2 are applied once on the grid (box_filter_axis, circular along the periodic axes). The prefix sum stays
   !< per particle, where it is compact (the weight change of one particle sums to zero) and keeps the net current through
   !< a periodic face; a prefix sum on the grid would make J nonlocal and lose that k = 0 mode. The support of each
   !< particle's current is unchanged, (rr+nq) x (rr+2 radius)^2 cells per direction.
   !<
   !< Parallel mapping: one gang per particle. The prefix sums are computed sequentially into a gang-private array, one
   !< column per direction and written once (the zero-flux closure past the last weight change is applied when they are
   !< read: nvfortran 25.11 -fast can lose a second store into a private array). The deposit is one vector lane per face
   !< and transverse cell of the Esirkepov box, atomic (particles overlap). Cells are unwrapped, center emin+(i-1/2)dx,
   !< and folded modulo n along the periodic axes; face f (between cells f and f+1) is stored at cell f.
   !<
   !< linear = .true. (the t0 current): the dt -> 0 limit of the chord, the instantaneous current of the particles at q_ref
   !< with their velocities (CPU twin: deposit_matched_current linear). The weight change along d is dt v_d dw_d/dx
   !< (shape_dweights_dev) and the transverse factors are the weights at q_ref. q_to is not read.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self              !< Conserving current object.
   real(R8P),                              intent(in)    :: q_ref(1:,1:)      !< Trajectory start [np,8].
   real(R8P),                              intent(in)    :: q_to(1:,1:)       !< Trajectory end [np,8].
   real(R8P),                              intent(inout) :: h(1:,1:,1:,1:,1:) !< Current [1,NX,NY,NZ,3].
   integer(I4P),                           intent(in)    :: p_first           !< First particle.
   integer(I4P),                           intent(in)    :: p_last            !< Last particle.
   real(R8P),                              intent(in)    :: dt                !< Time step.
   integer(I4P), optional,                 intent(in)    :: stage             !< Stage slot of the boundary slots.
   logical,      optional,                 intent(in)    :: linear            !< The instantaneous current of q_ref.
   real(R8P), pointer                                    :: hb(:,:,:,:,:,:)
   real(R8P)                                             :: chg, dwa
   logical                                               :: lin
   real(R8P)                                             :: wref(MAX_SPAN,3), wto(MAX_SPAN,3), xc(MAX_SPAN)
   real(R8P)                                             :: g(0:MAX_SPAN,3)
   real(R8P)                                             :: dxyz(3), xr(3), xt(3), emin(3)
   real(R8P)                                             :: cutoff_limit, charge_density, sigma, res, value, w0, dw
   real(R8P)                                             :: e1, e2, e3, d1, d2, d3, s1, s2, s3
   integer(I4P)                                          :: part, d, a, b, m, li, lj, lk, perr, ierr
   integer(I4P)                                          :: rad, radius, qfirst, nq, shp, ni, nj, nk, nli, nlj, nlk
   integer(I4P)                                          :: ci, cj, ck, ii, jj, kk, st, kind, t1, t2, rmask
   integer(I4P)                                          :: pm, wsel, frefl, srefl, wl1, wh1, wl2, wh2, wl3, wh3
   integer(I4P)                                          :: cr(3), ct(3), lo(3), hi(3), rr(3), nn(3), last(3)
   logical                                               :: px, py, pz, per(3), absorbing, keep
   logical                                               :: al1, al2, al3, ah1, ah2, ah3, lowo(3), higho(3)
   real(R8P)                                             :: sgn

   lin = .false. ; if (present(linear)) lin = linear
   rmask = self%reflect_mask
   wsel = self%wall_fold(1) ; frefl = self%wall_fold(2) ; srefl = self%wall_fold(3)
   wl1 = self%wall_fold(4) ; wh1 = self%wall_fold(5) ; wl2 = self%wall_fold(6)
   wh2 = self%wall_fold(7) ; wl3 = self%wall_fold(8) ; wh3 = self%wall_fold(9)
   call zero_h(self=self, h=h)
   absorbing = self%absorbing
   st = 1_I4P ; if (present(stage)) st = stage
   if (absorbing) call self%zero_slots(stage=st)
   al1 = self%is_absorbing(1) ; ah1 = self%is_absorbing(2) ; al2 = self%is_absorbing(3)
   ah2 = self%is_absorbing(4) ; al3 = self%is_absorbing(5) ; ah3 = self%is_absorbing(6)
   hb => self%h_gpu ; if (absorbing) hb => self%hb_gpu
   ! the box of the boxed reduce of h that follows (collective: before the early return of a rank without particles)
   call self%set_particle_box(qa=q_ref, qb=q_to, np=max(0_I4P, p_last))
   if (p_last < p_first) return
   ni = self%ni ; nj = self%nj ; nk = self%nk ; shp = self%shape
   e1 = self%vemin(1) ; e2 = self%vemin(2) ; e3 = self%vemin(3)
   d1 = self%vdx(1)   ; d2 = self%vdx(2)   ; d3 = self%vdx(3)
   s1 = self%shift(1) ; s2 = self%shift(2) ; s3 = self%shift(3)
   px = self%is_periodic(1) ; py = self%is_periodic(2) ; pz = self%is_periodic(3)
   rad = support_radius(self) ; radius = self%radius ; qfirst = self%qfirst ; nq = self%nq
   sigma = self%sigma
   cutoff_limit = self%cutoff_sigma + 64._R8P*epsilon(self%cutoff_sigma)*max(1._R8P, abs(self%cutoff_sigma))
   ierr = 0_I4P ; res = 0._R8P
   !$acc parallel loop gang DEVICEVAR(q_ref,q_to,h,hb) &
   !$acc& firstprivate(ni,nj,nk,rad,radius,shp,sigma,cutoff_limit,e1,e2,e3,d1,d2,d3,s1,s2,s3,px,py,pz,dt) &
   !$acc& firstprivate(al1,al2,al3,ah1,ah2,ah3,absorbing,st,lin,rmask,wsel,frefl,srefl,wl1,wh1,wl2,wh2,wl3,wh3) &
   !$acc& private(nn,per,wref,wto,xc,g,dxyz,xr,xt,emin,cr,ct,lo,hi,rr,last,perr,charge_density,lowo,higho,chg) &
   !$acc& private(a,b,nli,nlj,nlk,pm) reduction(max:ierr,res)
   !$omp OMPLOOP DEVICEPTR(q_ref,q_to,h,hb) &
   !$omp& firstprivate(ni,nj,nk,rad,radius,shp,sigma,cutoff_limit,e1,e2,e3,d1,d2,d3,s1,s2,s3,px,py,pz,dt) &
   !$omp& firstprivate(al1,al2,al3,ah1,ah2,ah3,absorbing,st,lin,rmask,wsel,frefl,srefl,wl1,wh1,wl2,wh2,wl3,wh3) &
   !$omp& private(nn,per,wref,wto,xc,g,dxyz,xr,xt,emin,cr,ct,lo,hi,rr,last,perr,charge_density,lowo,higho,chg) &
   !$omp& private(a,b,nli,nlj,nlk,pm) reduction(max:ierr,res)
   do part=p_first, p_last
      perr = 0_I4P
      nn(1) = ni ; nn(2) = nj ; nn(3) = nk
      per(1) = px ; per(2) = py ; per(3) = pz
      ! the faces the shape may pass (absorbing): low/high of each axis
      lowo(1) = al1 ; lowo(2) = al2 ; lowo(3) = al3 ; higho(1) = ah1 ; higho(2) = ah2 ; higho(3) = ah3
      dxyz(1) = d1 ; dxyz(2) = d2 ; dxyz(3) = d3
      emin(1) = e1 ; emin(2) = e2 ; emin(3) = e3
      xr(1) = q_ref(part,1) - s1 ; xr(2) = q_ref(part,2) - s2 ; xr(3) = q_ref(part,3) - s3
      xt(1) = q_to(part,1)  - s1 ; xt(2) = q_to(part,2)  - s2 ; xt(3) = q_to(part,3)  - s3
      if (lin) then
         xt(1) = xr(1) ; xt(2) = xr(2) ; xt(3) = xr(3)
      endif
      pm = 0_I4P
      if (rmask /= 0_I4P) pm = wall_fold_mask(wsel, q_ref(part,7), q_ref(part,PIC_VAR_WALL), rmask, frefl, srefl)
      !$acc loop seq
      do d=1, 3
         cr(d) = ceiling((xr(d) - emin(d)) / dxyz(d), kind=I4P)
         ct(d) = ceiling((xt(d) - emin(d)) / dxyz(d), kind=I4P)
         if (.not.per(d)) then
            if ((min(cr(d),ct(d)) < 1_I4P .and. .not.lowo(d)) .or. (max(cr(d),ct(d)) > nn(d) .and. .not.higho(d))) &
               perr = ERR_OUTSIDE
         endif
      enddo
      if (perr == 0_I4P .and. q_ref(part,7) /= q_to(part,7)) perr = ERR_CHARGE
      if (perr == 0_I4P) then
         !$acc loop seq
         do d=1, 3
            lo(d) = min(cr(d),ct(d)) - rad
            hi(d) = max(cr(d),ct(d)) + rad
            rr(d) = hi(d) - lo(d) + 1_I4P
            if (rr(d) > MAX_SPAN) perr = ERR_SPAN
            if (.not.per(d)) then
               if ((lo(d) <= radius .and. .not.lowo(d)) .or. (nn(d)-hi(d) <= radius .and. .not.higho(d))) perr = ERR_FILTER
            endif
         enddo
      endif
      if (perr == 0_I4P) then
         !$acc loop seq
         do d=1, 3
            !$acc loop seq
            do m=1, rr(d)
               xc(m) = emin(d) + (real(lo(d)+m-1_I4P, R8P) - 0.5_R8P)*dxyz(d)
            enddo
            call shape_weights_dev(shp=shp, filter=.false., sigma=sigma, cutoff_limit=cutoff_limit, &
                                   radius=rad, x=xr(d), ic=cr(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                   w=wref(:,d), perr=perr)
            if (lin) then
               ! wto holds the first-order weight change dt v_d dw_d/dx
               call shape_dweights_dev(shp=shp, filter=.false., sigma=sigma, cutoff_limit=cutoff_limit, &
                                       radius=rad, x=xr(d), ic=cr(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                       w=wref(:,d), dw=wto(:,d), perr=perr)
               !$acc loop seq
               do m=1, rr(d)
                  wto(m,d) = dt*q_ref(part,3+d)*wto(m,d)
               enddo
            else
               call shape_weights_dev(shp=shp, filter=.false., sigma=sigma, cutoff_limit=cutoff_limit, &
                                      radius=rad, x=xt(d), ic=ct(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                      w=wto(:,d), perr=perr)
            endif
         enddo
      endif
      if (perr /= 0_I4P) then
         ierr = max(ierr, perr)
      else
         charge_density = q_ref(part,7) / (d1*d2*d3)
         ! longitudinal factors: face prefix sum of the weight change (faces lo-1..hi, index m = face-(lo-1))
         !$acc loop seq
         do d=1, 3
            g(0,d) = 0._R8P
            last(d) = 0_I4P
            !$acc loop seq
            do m=1, rr(d)
               if (lin) then
                  chg = wto(m,d)
               else
                  chg = wto(m,d) - wref(m,d)
               endif
               g(m,d) = g(m-1,d) - dxyz(d)*charge_density*chg/dt
               if (chg /= 0._R8P) last(d) = m
            enddo
            res = max(res, abs(g(rr(d),d)))
         enddo
         ! Esirkepov current of direction d on faces 1..last-1 (zero past the last weight change, g(0) = 0) times the
         ! transverse weights t0, dt (axis a) and s0+ds/2, s0/2+ds/3 (axis b), one vector lane per face and cell
         !$acc loop seq
         do d=1, 3
            a = 1_I4P + merge(1_I4P, 0_I4P, d == 1_I4P)
            b = 3_I4P - merge(1_I4P, 0_I4P, d == 3_I4P)
            nli = max(0_I4P, last(d) - 1_I4P) ; nlj = rr(a) ; nlk = rr(b)
            !$acc loop vector collapse(3) private(value,w0,dw,dwa,ci,cj,ck,ii,jj,kk,kind,t1,t2,sgn,keep)
            do lk=1, nlk
            do lj=1, nlj
            do li=1, nli
               w0 = wref(lk,b)
               if (lin) then
                  dw = 0._R8P ; dwa = 0._R8P
               else
                  dw = wto(lk,b) - wref(lk,b) ; dwa = wto(lj,a) - wref(lj,a)
               endif
               value = g(li,d)*(wref(lj,a)*(w0 + 0.5_R8P*dw) + dwa*(0.5_R8P*w0 + dw/3._R8P))
               if (value /= 0._R8P) then
                  ci = lo(d) - 1_I4P + li
                  cj = lo(a) + lj - 1_I4P
                  ck = lo(b) + lk - 1_I4P
                  if (d == 1_I4P) then
                     ii = ci ; jj = cj ; kk = ck
                  elseif (d == 2_I4P) then
                     ii = cj ; jj = ci ; kk = ck
                  else
                     ii = cj ; jj = ck ; kk = ci
                  endif
                  ! reflecting faces: the even fold (centers even, the faces along d odd, the face on the wall dropped)
                  keep = .true.
                  if (pm /= 0_I4P) then
                     sgn = 1._R8P
                     call reflect_fold_dev(ii, 1_I4P, d, pm, wl1, wh1, sgn, keep)
                     call reflect_fold_dev(jj, 2_I4P, d, pm, wl2, wh2, sgn, keep)
                     call reflect_fold_dev(kk, 3_I4P, d, pm, wl3, wh3, sgn, keep)
                     value = sgn*value
                  endif
                  if (px) ii = modulo(ii-1_I4P, ni) + 1_I4P
                  if (py) jj = modulo(jj-1_I4P, nj) + 1_I4P
                  if (pz) kk = modulo(kk-1_I4P, nk) + 1_I4P
                  ! 1 interior; 2 the face 0 of the low wall along d (its slot); 0 dropped (beyond an absorbing face)
                  kind = 1_I4P
                  if (ii < 1_I4P .or. ii > ni .or. jj < 1_I4P .or. jj > nj .or. kk < 1_I4P .or. kk > nk) kind = 0_I4P
                  if (absorbing .and. ci == 0_I4P .and. lowo(d)) then
                     ! the transverse cells (wrapped along a periodic axis) of the slot
                     if (d == 1_I4P) then
                        t1 = jj ; t2 = kk
                     elseif (d == 2_I4P) then
                        t1 = ii ; t2 = kk
                     else
                        t1 = ii ; t2 = jj
                     endif
                     if (t1 >= 1_I4P .and. t1 <= nn(a) .and. t2 >= 1_I4P .and. t2 <= nn(b)) kind = 2_I4P
                  endif
                  if (.not.keep) kind = 0_I4P
                  if (kind == 1_I4P) then
                     !$acc atomic update
                     !$omp atomic update
                     h(1,ii,jj,kk,d) = h(1,ii,jj,kk,d) + value
                  elseif (kind == 2_I4P) then
                     ! slot (t1,t2) of the lines along d: dir 1 (j,k), 2 (i,k), 3 (i,j)
                     !$acc atomic update
                     !$omp atomic update
                     hb(1,t1,t2,1,d,st) = hb(1,t1,t2,1,d,st) + value
                  endif
               endif
            enddo
            enddo
            enddo
         enddo
      endif
   enddo
   call check_particle_error(ierr)
   self%residual_max = max(self%residual_max, res)
   ! Q along d (faces to cells), then P along the two transverse axes, on the grid
   do d=1, 3
      a = 1_I4P + merge(1_I4P, 0_I4P, d == 1_I4P)
      b = 3_I4P - merge(1_I4P, 0_I4P, d == 3_I4P)
      if (absorbing) then
         ! absorbing faces: the full Q with the even mirror of the face fluxes and the wall slot along d (periodic axis:
         ! circular), the full P with the odd mirror of the centers across the transverse walls (CPU twin)
         if (self%is_periodic(d)) then
            call box_filter_axis(self=self, input=h(:,:,:,:,d), output=self%work_a_gpu, axis=d, w=self%qw_gpu, &
                                 woff=1_I4P, first=qfirst, ntaps=nq)
         else
            call box_filter_faces_axis(self=self, input=h(:,:,:,:,d), output=self%work_a_gpu, axis=d, stage=st)
         endif
         call box_filter_axis(self=self, input=self%work_a_gpu, output=self%work_b_gpu, axis=a, w=self%p_gpu, &
                              woff=8_I4P-radius, first=-radius, ntaps=2_I4P*radius+1_I4P)
         call box_filter_axis(self=self, input=self%work_b_gpu, output=h(:,:,:,:,d), axis=b, w=self%p_gpu, &
                              woff=8_I4P-radius, first=-radius, ntaps=2_I4P*radius+1_I4P)
      elseif (self%factorized) then
         call self%factorized_passes(kernel=[2_I4P,1_I4P,1_I4P], axis=[d,a,b], src=0_I4P, last=0_I4P, h=h(:,:,:,:,d))
      else
         call box_filter_axis(self=self, input=h(:,:,:,:,d), output=self%work_a_gpu, axis=d, w=self%qw_gpu, &
                              woff=1_I4P, first=qfirst, ntaps=nq)
         call box_filter_axis(self=self, input=self%work_a_gpu, output=self%work_b_gpu, axis=a, w=self%p_gpu, &
                              woff=8_I4P-radius, first=-radius, ntaps=2_I4P*radius+1_I4P)
         call box_filter_axis(self=self, input=self%work_b_gpu, output=h(:,:,:,:,d), axis=b, w=self%p_gpu, &
                              woff=8_I4P-radius, first=-radius, ntaps=2_I4P*radius+1_I4P)
      endif
   enddo
   endsubroutine deposit_matched_current_box

   subroutine store_box_current(self, q, var_jx, hq)
   !< Real q(J) = virtual stage current of the box solver (deposit_matched_current_box + combine_stage_source), ghosts
   !< included, read directly from hq (issue #112, M3 F1: no virtual current with ghosts, jv_gpu, on this path). A real cell
   !< (b,i,j,k) is the virtual cell off(b,:)+(i,j,k); a virtual ghost takes, axis by axis, the periodic image along a
   !< periodic axis (every component) and, along the others, the odd mirror of the normal component (the even one across
   !< an absorbing face, as impose_odd_current_ghosts on the CPU), the tangential ones being zero there. These are the values of the former copy into jv_gpu + one ghost kernel per axis in the order x, y,
   !< z + scatter_current, bit for bit, the sign of zero included: a mirrored normal component is negated also where its
   !< image is a zero ghost. CPU twin: store_matched_current.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self               !< Conserving current object.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Real field.
   integer(I4P),                           intent(in)    :: var_jx             !< Jx slot in q.
   real(R8P),                              intent(in)    :: hq(1:,1:,1:,1:,1:) !< Virtual current [1,NX,NY,NZ,3].
   integer(I4P), pointer                                 :: off(:,:)
   integer(I4P)                                          :: b, i, j, k, d, ni, nj, nk, bni, bnj, bnk, ngc, nbl, vj
   integer(I4P)                                          :: ci, cj, ck
   logical                                               :: perx, pery, perz, zero, negate
   logical                                               :: al1, al2, al3, ah1, ah2, ah3
   real(R8P)                                             :: val

   ni = self%ni ; nj = self%nj ; nk = self%nk ; ngc = self%ngc ; vj = var_jx
   al1 = self%is_absorbing(1) ; ah1 = self%is_absorbing(2) ; al2 = self%is_absorbing(3)
   ah2 = self%is_absorbing(4) ; al3 = self%is_absorbing(5) ; ah3 = self%is_absorbing(6)
   bni = self%bni ; bnj = self%bnj ; bnk = self%bnk ; nbl = self%bblocks
   perx = self%is_periodic(1) ; pery = self%is_periodic(2) ; perz = self%is_periodic(3)
   off => self%off_gpu
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,hq,off) &
   !$acc firstprivate(vj,ni,nj,nk,perx,pery,perz,al1,al2,al3,ah1,ah2,ah3) private(ci,cj,ck,zero,negate,val)
   !$omp OMPLOOP collapse(5) DEVICEPTR(q,hq,off) firstprivate(vj,ni,nj,nk,perx,pery,perz,al1,al2,al3,ah1,ah2,ah3) &
   !$omp& private(ci,cj,ck,zero,negate,val)
   do d=1, 3
   do k=1-ngc, bnk+ngc
   do j=1-ngc, bnj+ngc
   do i=1-ngc, bni+ngc
   do b=1, nbl
      ci = off(b,1) + i ; cj = off(b,2) + j ; ck = off(b,3) + k
      zero = .false. ; negate = .false.
      if (ci < 1 .or. ci > ni) then
         if (perx) then
            if (ci < 1) then ; ci = ci + ni ; else ; ci = ci - ni ; endif
         elseif (d == 1) then
            ! the normal component: odd mirror (zero flux), even across an absorbing face (the charge leaving)
            if (ci < 1) then
               negate = negate .neqv. (.not.al1) ; ci = 1 - ci
            else
               negate = negate .neqv. (.not.ah1) ; ci = 2*ni + 1 - ci
            endif
         else
            zero = .true.
         endif
      endif
      if (cj < 1 .or. cj > nj) then
         if (pery) then
            if (cj < 1) then ; cj = cj + nj ; else ; cj = cj - nj ; endif
         elseif (d == 2) then
            ! the normal component: odd mirror (zero flux), even across an absorbing face (the charge leaving)
            if (cj < 1) then
               negate = negate .neqv. (.not.al2) ; cj = 1 - cj
            else
               negate = negate .neqv. (.not.ah2) ; cj = 2*nj + 1 - cj
            endif
         else
            zero = .true.
         endif
      endif
      if (ck < 1 .or. ck > nk) then
         if (perz) then
            if (ck < 1) then ; ck = ck + nk ; else ; ck = ck - nk ; endif
         elseif (d == 3) then
            ! the normal component: odd mirror (zero flux), even across an absorbing face (the charge leaving)
            if (ck < 1) then
               negate = negate .neqv. (.not.al3) ; ck = 1 - ck
            else
               negate = negate .neqv. (.not.ah3) ; ck = 2*nk + 1 - ck
            endif
         else
            zero = .true.
         endif
      endif
      val = 0._R8P
      if (.not.zero) val = hq(1,ci,cj,ck,d)
      if (negate) val = -val
      q(b,i,j,k,vj+d-1) = val
   enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine store_box_current

   subroutine combine_stage_source(self, st, s)
   !< H_s <- J_s = (H_s - sum_{r<s} a(s+1,r) J_r) / a(s+1,s) (b at the last stage): the stage current whose weighted sum
   !< with the earlier ones is the stage source, SELAH's `stage_current` of the field stepper (#134 D5; CPU twin: the
   !< stage current of the conserving integrator). Through the scratch hs_gpu, so that no argument aliases another.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self !< Conserving current object.
   type(stepper),                          intent(in)    :: st   !< The field's stepper.
   integer(I4P),                           intent(in)    :: s    !< Current stage.
   type(box)                                             :: bx   !< The stage sources [1, ni, nj, nk, 3].

   bx = box_interior(lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=[1_I4P, self%ni, self%nj, self%nk, 3_I4P], ngc=0_I4P, &
                     components=.true.)
   call st%stage_current(s, bx, self%h_gpu(:,:,:,:,:,s), self%h_gpu, self%hs_gpu)
   call selah_copy(bx, self%hs_gpu, self%h_gpu(:,:,:,:,:,s))
   if (self%absorbing .and. .not.self%box_current) then
      ! the boundary slots are part of the line sources: combined as they are (the box path consumes them in its Q)
      bx = box_interior(lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                        ub=[1_I4P, size(self%hb_gpu,2,I4P), size(self%hb_gpu,3,I4P), 2_I4P, 3_I4P], ngc=0_I4P, &
                        components=.true.)
      call st%stage_current(s, bx, self%hb_gpu(:,:,:,:,:,s), self%hb_gpu, self%hbs_gpu)
      call selah_copy(bx, self%hbs_gpu, self%hb_gpu(:,:,:,:,:,s))
   endif
   endsubroutine combine_stage_source

   subroutine solve_dispatch(self, field_fnl, q, var_jx, hq, dt, stage)
   !< Select the configured current reconstruction. CPU twin: solve_pic_charge_conserving_current_dispatch.
   !< The solve runs on the virtual block (jv_gpu), then J is scattered to the real blocks, ghosts included.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(field_fnl_object),                 intent(in)    :: field_fnl !< Device field helper.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Real target field.
   integer(I4P),                           intent(in)    :: var_jx    !< Jx slot in q (Jy, Jz follow).
   real(R8P),                              intent(in)    :: hq(1:,1:,1:,1:,1:) !< Directional source [1,NX,NY,NZ,3].
   real(R8P),                              intent(in)    :: dt        !< Time step.
   integer(I4P), optional,                 intent(in)    :: stage     !< Stage slot of the boundary slots (absorbing faces).

   select case(self%solver)
   case(CONSERVING_SOLVER_LONDRILLO)
      call self%solve_lines(field_fnl=field_fnl, q=self%jv_gpu, var_jx=1_I4P, hq=hq, dt=dt)
   case(CONSERVING_SOLVER_MODIFIED)
      call self%solve_modified(field_fnl=field_fnl, q=self%jv_gpu, var_jx=1_I4P, hq=hq, dt=dt, stage=stage)
   endselect
   call self%scatter_current(q=q, var_jx=var_jx)
   endsubroutine solve_dispatch

   subroutine solve_lines(self, field_fnl, q, var_jx, hq, dt)
   !< Londrillo line solves along x, y, z: Esirkepov face prefix sum + inverse reconstruction.
   !< CPU twins: solve_pic_charge_conserving_current_londrillo, build_esirkepov_face_line, update_esirkepov_face_residual,
   !< solve_factored_matrix_pivot.
   !<
   !< Parallel mapping: one thread per grid line (b, t1, t2), sequential LU substitution along the line against the cached
   !< factored matrix of its block (all lanes of a block read the same matrix entry: broadcast). The line is staged in a
   !< line-major scratch `line(line + nl*(m-1))`, so at each substitution step adjacent lanes touch adjacent words
   !< (coalesced), instead of the strided q(b,i,j,k,v) layout (stride nb*(ni+2ngc) for x-lines). The CPU flux array is not
   !< stored: the residual pass rebuilds the prefix sum in the same order.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(field_fnl_object),                 intent(in)    :: field_fnl !< Device field helper.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Target field.
   integer(I4P),                           intent(in)    :: var_jx    !< Jx slot in q.
   real(R8P),                              intent(in)    :: hq(1:,1:,1:,1:,1:) !< Directional source [nb,ni,nj,nk,3].
   real(R8P),                              intent(in)    :: dt        !< Time step.
   real(R8P), pointer                                    :: mat(:,:,:), line(:), fv1(:)
   integer(I4P), pointer                                 :: piv(:,:)
   real(R8P)                                             :: res, flux, tmp, hdx, recon, coeff, sgn
   integer(I4P)                                          :: dir, n, n1, n2, nl, nbl, b, t1, t2, lid, m, c, pv
   integer(I4P)                                          :: i, j, k, face, mm, col, hs, var

   call zero_current(self=self, q=q, var_jx=var_jx)
   hs = self%hs ; nbl = self%blocks_number
   line => self%line_gpu ; fv1 => self%fv1_gpu
   do dir=1, 3
      hdx = self%vdx(dir)
      select case(dir)
      case(1) ; n = self%ni ; n1 = self%nj ; n2 = self%nk ; mat => self%mat_x_gpu ; piv => self%piv_x_gpu
      case(2) ; n = self%nj ; n1 = self%ni ; n2 = self%nk ; mat => self%mat_y_gpu ; piv => self%piv_y_gpu
      case(3) ; n = self%nk ; n1 = self%ni ; n2 = self%nj ; mat => self%mat_z_gpu ; piv => self%piv_z_gpu
      endselect
      nl = nbl*n1*n2
      var = var_jx + dir - 1_I4P
      res = 0._R8P
      !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(q,hq,mat,piv,line,fv1) &
      !$acc& firstprivate(dir,n,n1,nl,hs,var,dt,hdx) &
      !$acc& private(lid,flux,tmp,recon,coeff,sgn,m,c,pv,i,j,k,face,mm,col) reduction(max:res)
      !$omp OMPLOOP collapse(3) DEVICEPTR(q,hq,mat,piv,line,fv1) &
      !$omp& firstprivate(dir,n,n1,nl,hs,var,dt,hdx) &
      !$omp& private(lid,flux,tmp,recon,coeff,sgn,m,c,pv,i,j,k,face,mm,col) reduction(max:res)
      do t2=1, n2
      do t1=1, n1
      do b=1, nbl
         lid = b + nbl*((t1-1) + n1*(t2-1))
         ! right-hand side
         flux = 0._R8P
         !$acc loop seq
         do m=1, n
            call line_cell(dir, m, t1, t2, i, j, k)
            flux = flux - hdx*hq(b,i,j,k,dir)/dt
            if (m < n) line(lid+nl*(m-1)) = flux
         enddo
         line(lid+nl*(n-1)) = 0._R8P
         res = max(res, abs(flux))
         ! solve_factored_matrix_pivot
         !$acc loop seq
         do m=1, n-1
            pv = piv(m,b)
            if (pv /= m) then
               tmp = line(lid+nl*(m-1)) ; line(lid+nl*(m-1)) = line(lid+nl*(pv-1)) ; line(lid+nl*(pv-1)) = tmp
            endif
         enddo
         !$acc loop seq
         do m=2, n
            tmp = line(lid+nl*(m-1))
            !$acc loop seq
            do c=1, m-1
               tmp = tmp - mat(m,c,b) * line(lid+nl*(c-1))
            enddo
            line(lid+nl*(m-1)) = tmp
         enddo
         !$acc loop seq
         do m=n, 1, -1
            tmp = line(lid+nl*(m-1))
            !$acc loop seq
            do c=m+1, n
               tmp = tmp - mat(m,c,b) * line(lid+nl*(c-1))
            enddo
            line(lid+nl*(m-1)) = tmp / mat(m,m,b)
         enddo
         ! residual
         flux = 0._R8P
         !$acc loop seq
         do face=0, n
            if (face > 0) then
               call line_cell(dir, face, t1, t2, i, j, k)
               flux = flux - hdx*hq(b,i,j,k,dir)/dt
            endif
            ! odd mirror inlined (CPU twin: odd_mirror_index): a routine-seq version returned wrong values on device
            recon = 0._R8P
            !$acc loop seq
            do mm=1, hs
               coeff = fv1(mm)
               col = face + mm ; sgn = 1._R8P
               if (col < 1_I4P) then
                  col = 1_I4P - col ; sgn = -1._R8P
               elseif (col > n) then
                  col = 2_I4P*n + 1_I4P - col ; sgn = -1._R8P
               endif
               recon = recon + coeff*sgn*line(lid+nl*(col-1))
               col = face + 1_I4P - mm ; sgn = 1._R8P
               if (col < 1_I4P) then
                  col = 1_I4P - col ; sgn = -1._R8P
               elseif (col > n) then
                  col = 2_I4P*n + 1_I4P - col ; sgn = -1._R8P
               endif
               recon = recon + coeff*sgn*line(lid+nl*(col-1))
            enddo
            res = max(res, abs(recon-flux))
         enddo
         ! scatter
         !$acc loop seq
         do m=1, n
            call line_cell(dir, m, t1, t2, i, j, k)
            q(b,i,j,k,var) = line(lid+nl*(m-1))
         enddo
      enddo
      enddo
      enddo
      self%residual_max = max(self%residual_max, res)
   enddo
   call self%impose_virtual_ghosts(q=q, var_jx=var_jx)
   endsubroutine solve_lines

   subroutine solve_modified(self, field_fnl, q, var_jx, hq, dt, stage)
   !< J_d = Q_d P_transverse F_d^E. CPU twins: solve_pic_charge_conserving_current_modified, filter_modified_axis,
   !< modified_current_line, build_esirkepov_face_line.
   !<
   !< Parallel mapping: (1) the two transverse P filters are fully parallel separable convolutions (one thread per cell,
   !< zero extension outside the block interior, taps summed in the CPU order); (2) the face prefix sum F^E is a scan along
   !< each line, one thread per line, written line-major into the scratch; (3) the Q convolution F^E -> J is again one
   !< thread per cell, reading the line-major scratch with line-fastest (coalesced) indexing. Only steps (2) is sequential
   !< and it is O(n) per line.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(field_fnl_object),                 intent(in)    :: field_fnl !< Device field helper.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Target field.
   integer(I4P),                           intent(in)    :: var_jx    !< Jx slot in q.
   real(R8P),                              intent(in)    :: hq(1:,1:,1:,1:,1:) !< Directional source [nb,ni,nj,nk,3].
   real(R8P),                              intent(in)    :: dt        !< Time step.
   integer(I4P), optional,                 intent(in)    :: stage     !< Stage slot of the boundary slots (absorbing faces).
   real(R8P), pointer                                    :: line(:), qw(:), wb(:,:,:,:), hf(:,:,:,:)
   real(R8P)                                             :: res, flux, hdx, sol, slo, shi
   integer(I4P)                                          :: dir, axis_a, axis_b, n, n1, n2, nl, nbl, b, t1, t2, lid
   integer(I4P)                                          :: m, t, f, i, j, k, var, qfirst, nq, last
   logical                                               :: slots, elo, ehi

   call zero_current(self=self, q=q, var_jx=var_jx)
   slots = self%absorbing .and. present(stage)
   hf => self%work_b_gpu ; if (slots) hf => self%hf_b_gpu
   nbl = self%blocks_number ; qfirst = self%qfirst ; nq = self%nq
   line => self%line_gpu ; qw => self%qw_gpu ; wb => self%work_b_gpu
   do dir=1, 3
      hdx = self%vdx(dir)
      select case(dir)
      case(1) ; axis_a = 2 ; axis_b = 3 ; n = self%ni ; n1 = self%nj ; n2 = self%nk
      case(2) ; axis_a = 1 ; axis_b = 3 ; n = self%nj ; n1 = self%ni ; n2 = self%nk
      case(3) ; axis_a = 1 ; axis_b = 2 ; n = self%nk ; n1 = self%ni ; n2 = self%nj
      endselect
      call filter_axis(self=self, input=hq(:,:,:,:,dir), output=self%work_a_gpu, axis=axis_a)
      call filter_axis(self=self, input=self%work_a_gpu, output=self%work_b_gpu, axis=axis_b)
      ! the boundary slots of the lines, filtered by the same transverse P (CPU twin: the slot rows of the line arrays)
      if (slots) call self%filter_slots(dir=dir, stage=stage, axis_a=axis_a, axis_b=axis_b, n1=n1, n2=n2)
      elo = slots .and. self%is_absorbing(2*dir-1) ; ehi = slots .and. self%is_absorbing(2*dir)
      nl  = nbl*n1*n2
      var = var_jx + dir - 1_I4P
      ! face prefix sums, one thread per line. Exact closure: the line sum of the source vanishes analytically (zero-flux
      ! closure, supports kept off the boundary), so the faces past the last nonzero source cell carry zero flux; their
      ! roundoff residual (still reported in residual_max) would otherwise run to the domain boundary as a constant current.
      ! CPU twin: modified_current_line.
      res = 0._R8P
      !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(wb,line,hf) &
      !$acc& firstprivate(dir,n,n1,nl,dt,hdx,slots) private(lid,flux,m,i,j,k,last,slo,shi) reduction(max:res)
      !$omp OMPLOOP collapse(3) DEVICEPTR(wb,line,hf) &
      !$omp& firstprivate(dir,n,n1,nl,dt,hdx,slots) private(lid,flux,m,i,j,k,last,slo,shi) reduction(max:res)
      do t2=1, n2
      do t1=1, n1
      do b=1, nbl
         lid = b + nbl*((t1-1) + n1*(t2-1))
         ! absorbing faces: the flux entering the low face, -dx L/dt, and leaving the high face, dx R/dt (CPU twin:
         ! modified_current_line with the boundary slots)
         slo = 0._R8P ; shi = 0._R8P
         if (slots) then
            slo = hf(1,t1,t2,1) ; shi = hf(1,t1,t2,2)
         endif
         flux = 0._R8P
         if (slo /= 0._R8P) flux = -hdx*slo/dt
         line(lid) = flux
         last = 0
         !$acc loop seq
         do m=1, n
            call line_cell(dir, m, t1, t2, i, j, k)
            flux = flux - hdx*wb(b,i,j,k)/dt
            line(lid+nl*m) = flux
            if (wb(b,i,j,k) /= 0._R8P) last = m
         enddo
         res = max(res, abs(flux - hdx*shi/dt))
         if (last > 0) then
            !$acc loop seq
            do m=last, n
               line(lid+nl*m) = hdx*shi/dt
            enddo
         endif
      enddo
      enddo
      enddo
      self%residual_max = max(self%residual_max, res)
      ! Q convolution, one thread per cell
      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q,line,qw) &
      !$acc& firstprivate(dir,n,n1,nl,var,qfirst,nq,elo,ehi) private(lid,sol,f,i,j,k)
      !$omp OMPLOOP collapse(4) DEVICEPTR(q,line,qw) &
      !$omp& firstprivate(dir,n,n1,nl,var,qfirst,nq,elo,ehi) private(lid,sol,f,i,j,k)
      do m=1, n
      do t2=1, n2
      do t1=1, n1
      do b=1, nbl
         lid = b + nbl*((t1-1) + n1*(t2-1))
         sol = 0._R8P
         !$acc loop seq
         do t=0, nq-1
            f = m + qfirst + t
            ! even mirror of the face fluxes across an absorbing face (f <-> -f, f <-> 2n-f)
            if (f < 0_I4P .and. elo) f = -f
            if (f > n .and. ehi) f = 2_I4P*n - f
            if (f < 0_I4P .or. f > n) cycle
            sol = sol + qw(t+1)*line(lid+nl*f)
         enddo
         call line_cell(dir, m, t1, t2, i, j, k)
         q(b,i,j,k,var) = sol
      enddo
      enddo
      enddo
      enddo
   enddo
   call self%impose_virtual_ghosts(q=q, var_jx=var_jx)
   endsubroutine solve_modified

   subroutine solve_modified_with_cleanup(self, pic_fnl, field_fnl, q, var_jx, q_ref, q_hist, active_stage, st, dt, &
                                          mixed_source, linear)
   !< Per-particle modified current with tail cleanup, then accumulation. CPU twins: solve_modified_current_with_cleanup,
   !< cleanup_modified_particle_current, report_particle_tail_error.
   !<
   !< The particle loop stays on the host, as on the CPU (each particle needs a whole-grid modified solve, so the work per
   !< particle is already a set of grid-parallel kernels). The support box of each particle is obtained with min/max
   !< reductions (no device-to-host array copy). The tail check reports the largest offending ratio instead of the first
   !< offending cell. Everything runs on the virtual block (support boxes in global cells, so a box may straddle real
   !< blocks); the accumulated current is scattered to the real blocks at the end.
   class(prism_fnl_pic_conserving_object), intent(inout)        :: self          !< Conserving current object.
   type(prism_fnl_pic_object),             intent(in)           :: pic_fnl       !< Device PIC helper.
   type(field_fnl_object),                 intent(in)           :: field_fnl     !< Device field helper.
   real(R8P),                              intent(inout)        :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Real target.
   integer(I4P),                           intent(in)           :: var_jx        !< Jx slot in q.
   real(R8P),                              intent(in)           :: q_ref(1:,1:)  !< Trajectory start [np,8].
   real(R8P),                              intent(in)           :: q_hist(1:,1:,1:) !< Stage targets [np,8,>=stages].
   integer(I4P),                           intent(in)           :: active_stage  !< Active stage (0 = t0 virtual step).
   type(stepper),                          intent(in)           :: st            !< The field's stepper.
   real(R8P),                              intent(in)           :: dt            !< Time step.
   real(R8P),                              intent(in), optional :: mixed_source(1:,1:,1:,1:,1:) !< Mixed stage source.
   logical,                                intent(in), optional :: linear        !< t0: each source the dt -> 0 limit.
   real(R8P)                                                    :: j_max(3), j_ref, bad
   type(box)                                                    :: bxs           !< The sources [1, ni, nj, nk, 3].
   integer(I4P)                                                 :: stage_count, particle, t, r, block, dir, np
   integer(I4P)                                                 :: slo(3), shi(3), lo(3,3), hi(3,3)
   integer(I4P)                                                 :: p_min, p_max, q_min, q_max, s
   logical                                                      :: single

   np = self%particle_number
   stage_count = max(1_I4P, active_stage)
   bxs = box_interior(lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=[1_I4P, self%ni, self%nj, self%nk, 3_I4P], ngc=0_I4P, &
                      components=.true.)
   ! the mixed stage source is the whole source: it is the particle's own only with one particle in the whole run
   single = self%particle_number_global == 1_I4P .and. np == 1_I4P .and. present(mixed_source)
   call zero_current(self=self, q=self%jv_gpu, var_jx=1_I4P)
   ! P/Q support offsets (CPU: cleanup_modified_particle_current)
   p_min = huge(1_I4P) ; p_max = -huge(1_I4P)
   do s=-self%radius, self%radius
      if (self%p(s) == 0._R8P) cycle
      p_min = min(p_min,s) ; p_max = max(p_max,s)
   enddo
   q_min = huge(1_I4P) ; q_max = -huge(1_I4P)
   do t=0, self%nq-1
      if (self%qw(t) == 0._R8P) cycle
      q_min = min(q_min,self%qfirst+t) ; q_max = max(q_max,self%qfirst+t)
   enddo

   do particle=1, np
      if (.not. single) then
         do t=1, stage_count
            call self%esirkepov_displacement(field_fnl=field_fnl, q_ref=q_ref, q_to=q_hist(:,:,t), h=self%src_gpu, &
                                             p_first=particle, p_last=particle, linear=linear, dt=dt)
            if (active_stage == 0_I4P) then
               call copy_source(src=self%src_gpu, dst=self%src_stage_gpu(:,:,:,:,:,t))
            else
               ! the particle's stage source: SELAH's stage current of its look-ahead sources (#134 D5), through hs_gpu
               call st%stage_current(t, bxs, self%src_gpu, self%src_stage_gpu, self%hs_gpu)
               call selah_copy(bxs, self%hs_gpu, self%src_stage_gpu(:,:,:,:,:,t))
            endif
         enddo
      endif

      call particle_support(particle=particle, block=block, slo=slo, shi=shi)
      ! the box and the source must come from the same trajectory end points
      if (single) then
         call self%check_source_support(h=mixed_source, slo=slo, shi=shi, particle=particle)
      else
         call self%check_source_support(h=self%src_stage_gpu(:,:,:,:,:,stage_count), slo=slo, shi=shi, particle=particle)
      endif
      do dir=1, 3
         lo(:,dir) = slo - p_max
         hi(:,dir) = shi - p_min
         lo(dir,dir) = slo(dir) - q_max
         hi(dir,dir) = shi(dir) - 1_I4P - q_min
      enddo

      if (single) then
         call self%solve_modified(field_fnl=field_fnl, q=self%jp_gpu, var_jx=1_I4P, hq=mixed_source, dt=dt)
      else
         call self%solve_modified(field_fnl=field_fnl, q=self%jp_gpu, var_jx=1_I4P, &
                                  hq=self%src_stage_gpu(:,:,:,:,:,stage_count), dt=dt)
      endif
      do dir=1, 3
         j_max(dir) = box_max(dir=dir, block=block, lo=lo(:,dir), hi=hi(:,dir))
      enddo
      j_ref = maxval(j_max)
      do dir=1, 3
         bad = clean_tail(dir=dir, block=block, lo=lo(:,dir), hi=hi(:,dir), j_ref=j_ref)
         if (bad > 0._R8P) then
            write(*,'(a)') 'ERROR: non-negligible current outside theoretical particle support'
            write(*,'(a,i0)') 'particle = ',particle
            write(*,'(a,i0)') 'component = ',dir
            write(*,'(a,i0)') 'block = ',block
            write(*,'(a,es24.16e3)') 'J_ref = ',j_ref
            write(*,'(a,es24.16e3)') 'max ratio = ',bad
            write(*,'(a,3(1x,i0))') 'support_lo = ',lo(:,dir)
            write(*,'(a,3(1x,i0))') 'support_hi = ',hi(:,dir)
            call mpih%error_stop(msg=': particle current outside theoretical support exceeds tail threshold')
         endif
      enddo
      call self%impose_virtual_ghosts(q=self%jp_gpu, var_jx=1_I4P)
      call add_particle_current
   enddo
   ! the particle currents of all the ranks
   call self%reduce_virtual(a=self%jv_gpu)
   call self%scatter_current(q=q, var_jx=var_jx)
   contains
      subroutine copy_source(src, dst)
      real(R8P),    intent(in)    :: src(1:,1:,1:,1:,1:)
      real(R8P),    intent(inout) :: dst(1:,1:,1:,1:,1:)
      integer(I4P)                :: b, i, j, k, d, ni, nj, nk, nbl
      ni = self%ni ; nj = self%nj ; nk = self%nk ; nbl = self%blocks_number
      !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(src,dst)
      !$omp OMPLOOP collapse(5) DEVICEPTR(src,dst)
      do d=1, 3
      do k=1, nk
      do j=1, nj
      do i=1, ni
      do b=1, nbl
         dst(b,i,j,k,d) = src(b,i,j,k,d)
      enddo
      enddo
      enddo
      enddo
      enddo
      endsubroutine copy_source

      subroutine particle_support(particle, block, slo, shi)
      !< Virtual-block cell box spanned by the particle shape over its reference and stage positions (min/max reductions).
      integer(I4P), intent(in)  :: particle
      integer(I4P), intent(out) :: block, slo(3), shi(3)
      real(R8P)                 :: e1, e2, e3, d1, d2, d3, s1, s2, s3
      integer(I4P)              :: tt, c1, c2, c3, r1, r2, r3, rx, ni, nj, nk, ierr
      integer(I4P)              :: lo1, lo2, lo3, hi1, hi2, hi3
      ni = self%ni ; nj = self%nj ; nk = self%nk
      e1 = self%vemin(1) ; e2 = self%vemin(2) ; e3 = self%vemin(3)
      ! base-shape cells, same arithmetic as esirkepov_displacement (dual nodes of the odd esirkepov_Q filters)
      s1 = self%shift(1) ; s2 = self%shift(2) ; s3 = self%shift(3)
      d1 = self%vdx(1)   ; d2 = self%vdx(2)   ; d3 = self%vdx(3)
      rx = support_radius(self)
      lo1 = huge(1_I4P) ; lo2 = huge(1_I4P) ; lo3 = huge(1_I4P)
      hi1 = -huge(1_I4P) ; hi2 = -huge(1_I4P) ; hi3 = -huge(1_I4P)
      ierr = 0_I4P
      ! Scalars only: with -fast, nvfortran 25.11 miscompiles a private x(3) overwritten twice in the iteration (first
      ! with q_ref, then with q_hist): the second store is lost and every stage target read as q_ref, so the box missed the
      ! stage targets (NGP/TSC tail errors at the first face crossing). Correct at -O0, on the host and without -acc.
      !$acc parallel loop independent gang vector DEVICEVAR(q_ref,q_hist) &
      !$acc& firstprivate(ni,nj,nk,rx,particle,e1,e2,e3,d1,d2,d3,s1,s2,s3) private(c1,c2,c3,r1,r2,r3) &
      !$acc& reduction(min:lo1,lo2,lo3) reduction(max:hi1,hi2,hi3,ierr)
      !$omp OMPLOOP DEVICEPTR(q_ref,q_hist) &
      !$omp& firstprivate(ni,nj,nk,rx,particle,e1,e2,e3,d1,d2,d3,s1,s2,s3) private(c1,c2,c3,r1,r2,r3) &
      !$omp& reduction(min:lo1,lo2,lo3) reduction(max:hi1,hi2,hi3,ierr)
      do tt=1, stage_count
         r1 = ceiling((q_ref(particle,1) - s1 - e1) / d1, kind=I4P)
         r2 = ceiling((q_ref(particle,2) - s2 - e2) / d2, kind=I4P)
         r3 = ceiling((q_ref(particle,3) - s3 - e3) / d3, kind=I4P)
         c1 = ceiling((q_hist(particle,1,tt) - s1 - e1) / d1, kind=I4P)
         c2 = ceiling((q_hist(particle,2,tt) - s2 - e2) / d2, kind=I4P)
         c3 = ceiling((q_hist(particle,3,tt) - s3 - e3) / d3, kind=I4P)
         if (r1 < 1_I4P .or. r1 > ni .or. r2 < 1_I4P .or. r2 > nj .or. r3 < 1_I4P .or. r3 > nk .or. &
             c1 < 1_I4P .or. c1 > ni .or. c2 < 1_I4P .or. c2 > nj .or. c3 < 1_I4P .or. c3 > nk) then
            ierr = max(ierr, ERR_OUTSIDE)
         else
            lo1 = min(lo1, r1-rx, c1-rx) ; hi1 = max(hi1, r1+rx, c1+rx)
            lo2 = min(lo2, r2-rx, c2-rx) ; hi2 = max(hi2, r2+rx, c2+rx)
            lo3 = min(lo3, r3-rx, c3-rx) ; hi3 = max(hi3, r3+rx, c3+rx)
         endif
      enddo
      if (ierr == ERR_OUTSIDE) call mpih%error_stop(msg=': PIC particle outside the domain in Esirkepov current cleanup')
      block = 1_I4P
      slo = [lo1, lo2, lo3]
      shi = [hi1, hi2, hi3]
      endsubroutine particle_support

      function box_max(dir, block, lo, hi) result(vmax)
      !< max |J_dir| over the expanded support box clipped to the block interior.
      integer(I4P), intent(in) :: dir, block, lo(3), hi(3)
      real(R8P)                :: vmax
      real(R8P), pointer       :: jp(:,:,:,:,:)
      integer(I4P)             :: i, j, k, i0, i1, j0, j1, k0, k1
      jp => self%jp_gpu
      i0 = max(1_I4P,lo(1)) ; i1 = min(self%ni,hi(1))
      j0 = max(1_I4P,lo(2)) ; j1 = min(self%nj,hi(2))
      k0 = max(1_I4P,lo(3)) ; k1 = min(self%nk,hi(3))
      vmax = 0._R8P
      !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(jp) reduction(max:vmax)
      !$omp OMPLOOP collapse(3) DEVICEPTR(jp) reduction(max:vmax)
      do k=k0, k1
      do j=j0, j1
      do i=i0, i1
         vmax = max(vmax, abs(jp(block,i,j,k,dir)))
      enddo
      enddo
      enddo
      endfunction box_max

      function clean_tail(dir, block, lo, hi, j_ref) result(bad)
      !< Zero sub-threshold leakage outside the box; return the largest offending ratio (0 if none).
      integer(I4P), intent(in) :: dir, block, lo(3), hi(3)
      real(R8P),    intent(in) :: j_ref
      real(R8P)                :: bad
      real(R8P), pointer       :: jp(:,:,:,:,:)
      real(R8P)                :: value
      integer(I4P)             :: b, i, j, k, ni, nj, nk, nbl, l1, l2, l3, h1, h2, h3
      logical                  :: inside
      jp => self%jp_gpu
      ni = self%ni ; nj = self%nj ; nk = self%nk ; nbl = self%blocks_number
      l1 = lo(1) ; l2 = lo(2) ; l3 = lo(3) ; h1 = hi(1) ; h2 = hi(2) ; h3 = hi(3)
      bad = 0._R8P
      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(jp) firstprivate(l1,l2,l3,h1,h2,h3,j_ref,block,dir) &
      !$acc& private(value,inside) reduction(max:bad)
      !$omp OMPLOOP collapse(4) DEVICEPTR(jp) firstprivate(l1,l2,l3,h1,h2,h3,j_ref,block,dir) &
      !$omp& private(value,inside) reduction(max:bad)
      do k=1, nk
      do j=1, nj
      do i=1, ni
      do b=1, nbl
         inside = b == block .and. i >= l1 .and. i <= h1 .and. j >= l2 .and. j <= h2 .and. &
                  k >= l3 .and. k <= h3
         if (.not. inside) then
            value = jp(b,i,j,k,dir)
            if (j_ref == 0._R8P) then
               if (value /= 0._R8P) bad = max(bad, huge(1._R8P))
            elseif (abs(value) < TAU_TAIL*j_ref) then
               jp(b,i,j,k,dir) = 0._R8P
            else
               bad = max(bad, abs(value)/j_ref)
            endif
         endif
      enddo
      enddo
      enddo
      enddo
      endfunction clean_tail

      subroutine add_particle_current
      !< jv(J) += jp, full virtual extent (ghosts included, as the CPU accumulation).
      real(R8P), pointer :: jp(:,:,:,:,:), jv(:,:,:,:,:)
      integer(I4P)       :: b, i, j, k, d, ni, nj, nk, nbl, ngc
      jp => self%jp_gpu ; jv => self%jv_gpu
      ni = self%ni ; nj = self%nj ; nk = self%nk ; nbl = self%blocks_number ; ngc = self%ngc
      !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(jv,jp)
      !$omp OMPLOOP collapse(5) DEVICEPTR(jv,jp)
      do d=1, 3
      do k=1-ngc, nk+ngc
      do j=1-ngc, nj+ngc
      do i=1-ngc, ni+ngc
      do b=1, nbl
         jv(b,i,j,k,d) = jv(b,i,j,k,d) + jp(b,i,j,k,d)
      enddo
      enddo
      enddo
      enddo
      enddo
      endsubroutine add_particle_current
   endsubroutine solve_modified_with_cleanup

   subroutine deposit_modified_charge(self, pic_fnl, field_fnl, field, grid, q, nv)
   !< Deposit the unfiltered particle shape, then apply P_c in all directions. CPU twin: deposit_pic_modified_charge.
   !< The neighbour list must be current (caller runs the grid index first, as on the CPU).
   !<
   !< Multi-block: the regular deposit lands in the real blocks (ghost spill folded back with reduce_ghost_local_gpu), the
   !< complete interiors are gathered into the virtual block, filtered there (P reaches 7 cells, beyond ngc), and the result
   !< is scattered back to every real cell: interior and interface ghosts get the filtered values, physical ghosts 0 (as the
   !< single-block CPU, which zeroes the rho ghosts).
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(prism_fnl_pic_object),             intent(inout) :: pic_fnl   !< Device PIC helper.
   type(field_fnl_object),                 intent(in)    :: field_fnl !< Device field helper.
   type(field_object),                     intent(in)    :: field     !< Host field.
   type(grid_object),                      intent(in)    :: grid      !< Grid.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Real field.
   integer(I4P),                           intent(in)    :: nv        !< Charge density slot.
   integer(I4P), pointer                                 :: nl_gpu(:,:), off(:,:)
   real(R8P),    pointer                                 :: wa(:,:,:,:), wb(:,:,:,:)
   integer(I4P)                                          :: n, np, rx, margin, ierr, ni, nj, nk, nbl, ngc, b, i, j, k
   integer(I4P)                                          :: nx, ny, nz, gi, gj, gk, v
   real(R8P),    pointer                                 :: q_shift(:,:), q_pic(:,:)
   real(R8P)                                             :: s1, s2, s3
   logical                                               :: old_filter
   logical                                               :: a1l, a1h, a2l, a2h, a3l, a3h

   ! built particle by particle and folded (deposit_matched_charge_box) with the box current; the deposit below (the tail
   ! cleanup's, equal to roundoff) otherwise
   if (self%box_current) then
      call self%deposit_matched_charge_box(pic_fnl=pic_fnl, q=q, nv=nv)
      return
   endif
   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; nbl = self%bblocks ; ngc = self%ngc
   nx = self%ni ; ny = self%nj ; nz = self%nk
   rx = support_radius(self) ; margin = self%radius ; np = self%particle_number
   off => self%off_gpu
   if (np > 0_I4P) then
      nl_gpu => pic_fnl%neighbour_list_gpu
      ierr = 0_I4P
      a1l = self%is_absorbing(1) ; a1h = self%is_absorbing(2) ; a2l = self%is_absorbing(3)
      a2h = self%is_absorbing(4) ; a3l = self%is_absorbing(5) ; a3h = self%is_absorbing(6)
      !$acc parallel loop independent gang vector DEVICEVAR(nl_gpu,off) &
      !$acc& firstprivate(rx,margin,nx,ny,nz,a1l,a1h,a2l,a2h,a3l,a3h) private(gi,gj,gk) reduction(max:ierr)
      !$omp OMPLOOP DEVICEPTR(nl_gpu,off) firstprivate(rx,margin,nx,ny,nz,a1l,a1h,a2l,a2h,a3l,a3h) private(gi,gj,gk) &
      !$omp& reduction(max:ierr)
      do n=1, np
         if (nl_gpu(n,1) <= 0_I4P) then
            ierr = max(ierr, ERR_OUTSIDE)
         else
            ! global (virtual-block) cell: the filter margin is measured from the domain boundary
            gi = off(nl_gpu(n,1),1) + nl_gpu(n,2)
            gj = off(nl_gpu(n,1),2) + nl_gpu(n,3)
            gk = off(nl_gpu(n,1),3) + nl_gpu(n,4)
            ! the faces without particle closure only (an absorbing face takes the odd image in the filters)
            if ((gi-rx <= margin .and. .not.a1l) .or. (nx-gi-rx <= margin .and. .not.a1h) .or. &
                (gj-rx <= margin .and. .not.a2l) .or. (ny-gj-rx <= margin .and. .not.a2h) .or. &
                (gk-rx <= margin .and. .not.a3l) .or. (nz-gk-rx <= margin .and. .not.a3h)) ierr = max(ierr, ERR_FILTER)
         endif
      enddo
      if (ierr == ERR_OUTSIDE) call mpih%error_stop(msg=': PIC particle outside the domain in '//self%solver_name//' charge')
      if (ierr == ERR_FILTER) call mpih%error_stop(msg=': '//self%solver_name//' P filter support reaches a domain boundary')
   endif
   old_filter = pic_fnl%filter_deposition
   pic_fnl%filter_deposition = .false.
   if (np > 0_I4P .and. any(self%shift /= 0._R8P)) then
      ! odd filters: base shape on the dual nodes, deposited as the particles at x-dx/2; then restore the real lookup
      q_shift => self%q_mixed_gpu ; q_pic => pic_fnl%q_pic_gpu
      s1 = self%shift(1) ; s2 = self%shift(2) ; s3 = self%shift(3)
      !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(q_shift,q_pic) firstprivate(s1,s2,s3)
      !$omp OMPLOOP collapse(2) DEVICEPTR(q_shift,q_pic) firstprivate(s1,s2,s3)
      do v=1, PIC_VARIABLES_NUMBER
      do n=1, np
         select case(v)
         case(1)      ; q_shift(n,v) = q_pic(n,v) - s1
         case(2)      ; q_shift(n,v) = q_pic(n,v) - s2
         case(3)      ; q_shift(n,v) = q_pic(n,v) - s3
         case default ; q_shift(n,v) = q_pic(n,v)
         endselect
      enddo
      enddo
      call pic_fnl%particle_cartesian_grid_index_dev(field_fnl=field_fnl, field=field, grid=grid, q_pic_gpu=q_shift)
      call pic_fnl%particle_weighting_dev(field_fnl=field_fnl, field=field, grid=grid, q_gpu=q, q_pic_gpu=q_shift, nv=nv)
      call pic_fnl%particle_cartesian_grid_index_dev(field_fnl=field_fnl, field=field, grid=grid, q_pic_gpu=pic_fnl%q_pic_gpu)
   else
      call pic_fnl%particle_weighting_dev(field_fnl=field_fnl, field=field, grid=grid, q_gpu=q, q_pic_gpu=pic_fnl%q_pic_gpu, &
                                          nv=nv)
   endif
   pic_fnl%filter_deposition = old_filter
   wa => self%work_a_gpu ; wb => self%work_b_gpu
   ! gather the real interiors and the in-domain ghosts (a ghost deposit is the share of the virtual cell it mirrors: the
   ! ghost fold in global indices), then sum over the ranks; physical ghosts are skipped (zero after the margin check)
   !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(wa)
   !$omp OMPLOOP collapse(3) DEVICEPTR(wa)
   do k=1, nz
   do j=1, ny
   do i=1, nx
      wa(1,i,j,k) = 0._R8P
   enddo
   enddo
   enddo
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q,wa,off) firstprivate(nv,nx,ny,nz) private(gi,gj,gk)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q,wa,off) firstprivate(nv,nx,ny,nz) private(gi,gj,gk)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      gi = off(b,1) + i ; gj = off(b,2) + j ; gk = off(b,3) + k
      if (gi >= 1 .and. gi <= nx .and. gj >= 1 .and. gj <= ny .and. gk >= 1 .and. gk <= nz) then
         if (q(b,i,j,k,nv) /= 0._R8P) then
            !$acc atomic update
            !$omp atomic update
            wa(1,gi,gj,gk) = wa(1,gi,gj,gk) + q(b,i,j,k,nv)
         endif
      endif
   enddo
   enddo
   enddo
   enddo
   call self%reduce_virtual(a=self%work_a_gpu)
   call filter_axis(self=self, input=self%work_a_gpu, output=self%work_b_gpu, axis=1_I4P)
   call filter_axis(self=self, input=self%work_b_gpu, output=self%work_a_gpu, axis=2_I4P)
   call filter_axis(self=self, input=self%work_a_gpu, output=self%work_b_gpu, axis=3_I4P)
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q,wb,off) firstprivate(nv,nx,ny,nz) private(gi,gj,gk)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q,wb,off) firstprivate(nv,nx,ny,nz) private(gi,gj,gk)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      gi = off(b,1) + i ; gj = off(b,2) + j ; gk = off(b,3) + k
      if (gi >= 1 .and. gi <= nx .and. gj >= 1 .and. gj <= ny .and. gk >= 1 .and. gk <= nz) then
         q(b,i,j,k,nv) = wb(1,gi,gj,gk)
      else
         q(b,i,j,k,nv) = 0._R8P
      endif
   enddo
   enddo
   enddo
   enddo
   endsubroutine deposit_modified_charge

   subroutine impose_current_ghosts(self, q, var_jx)
   !< Odd mirror (zero normal face flux) current ghosts on the PHYSICAL faces of the real blocks; interface ghosts are left
   !< to the ghost exchange. CPU twin: impose_odd_current_ghosts (single block: every face is physical). Every ghost write
   !< reads a cell that is interior in the component's own direction, so all three components are imposed in one race-free
   !< kernel.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self   !< Conserving current object.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Real field.
   integer(I4P),                           intent(in)    :: var_jx !< Jx slot in q.
   integer(I4P), pointer                                 :: off(:,:)
   integer(I4P)                                          :: b, i, j, k, ni, nj, nk, ngc, nbl, vx, vy, vz, nx, ny, nz
   logical                                               :: xm, xp, ym, yp, zm, zp
   logical                                               :: px, py, pz
   real(R8P)                                             :: s1l, s1h, s2l, s2h, s3l, s3h

   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; ngc = self%ngc ; nbl = self%bblocks
   nx = self%ni ; ny = self%nj ; nz = self%nk
   vx = var_jx ; vy = var_jx + 1_I4P ; vz = var_jx + 2_I4P
   px = self%is_periodic(1) ; py = self%is_periodic(2) ; pz = self%is_periodic(3)
   ! across an absorbing PEC face the normal current is the even mirror (CPU twin: impose_odd_current_ghosts)
   s1l = merge(1._R8P, -1._R8P, self%is_absorbing(1)) ; s1h = merge(1._R8P, -1._R8P, self%is_absorbing(2))
   s2l = merge(1._R8P, -1._R8P, self%is_absorbing(3)) ; s2h = merge(1._R8P, -1._R8P, self%is_absorbing(4))
   s3l = merge(1._R8P, -1._R8P, self%is_absorbing(5)) ; s3h = merge(1._R8P, -1._R8P, self%is_absorbing(6))
   off => self%off_gpu
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q,off) firstprivate(vx,vy,vz,nx,ny,nz,px,py,pz) &
   !$acc& firstprivate(s1l,s1h,s2l,s2h,s3l,s3h) private(xm,xp,ym,yp,zm,zp)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q,off) firstprivate(vx,vy,vz,nx,ny,nz,px,py,pz,s1l,s1h,s2l,s2h,s3l,s3h) &
   !$omp& private(xm,xp,ym,yp,zm,zp)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      ! physical faces only: periodic faces keep the exchanged images
      xm = off(b,1) == 0_I4P .and. (.not.px) ; xp = off(b,1) + ni == nx .and. (.not.px)
      ym = off(b,2) == 0_I4P .and. (.not.py) ; yp = off(b,2) + nj == ny .and. (.not.py)
      zm = off(b,3) == 0_I4P .and. (.not.pz) ; zp = off(b,3) + nk == nz .and. (.not.pz)
      if (i < 1  .and. xm) q(b,i,j,k,vx) = s1l*q(b,1-i,j,k,vx)
      if (i > ni .and. xp) q(b,i,j,k,vx) = s1h*q(b,2*ni+1-i,j,k,vx)
      if (j < 1  .and. ym) q(b,i,j,k,vy) = s2l*q(b,i,1-j,k,vy)
      if (j > nj .and. yp) q(b,i,j,k,vy) = s2h*q(b,i,2*nj+1-j,k,vy)
      if (k < 1  .and. zm) q(b,i,j,k,vz) = s3l*q(b,i,j,1-k,vz)
      if (k > nk .and. zp) q(b,i,j,k,vz) = s3h*q(b,i,j,2*nk+1-k,vz)
   enddo
   enddo
   enddo
   enddo
   endsubroutine impose_current_ghosts

   subroutine reduce_virtual4(self, a, boxed)
   !< Sum a rank-4 virtual-block device array over the ranks, in place: every rank adds the sources of its own particles,
   !< the sum is the source of all the particles. Staged through the host: an MPI_Allreduce on device buffers is not
   !< portable (the UCC/UCX collectives of HPC-X read device memory as host memory on WSL, SIGSEGV). No-op on one rank.
   !< Collective.
   !<
   !< `boxed` (issue #111): sum only the particle box of the last set_particle_box, packed on the device. The caller
   !< guarantees that outside the box either every rank holds zero (sources: the sum is zero there too) or the values are
   !< never read (gathered fields). A box larger than half the array takes the whole-array path.
   class(prism_fnl_pic_conserving_object), intent(in)           :: self       !< Conserving current object.
   real(R8P),                              intent(inout)        :: a(:,:,:,:) !< Device array [1,NX,NY,NZ].
   logical,                                intent(in), optional :: boxed      !< Sum only the particle box.
   real(R8P), pointer                                           :: buf(:,:,:,:)
   logical                                                      :: boxed_

   if (mpih%procs_number == 1_I4P) return
   boxed_ = .false. ; if (present(boxed)) boxed_ = boxed
   if (boxed_) then
      if (self%vbox_empty) return
      if (2_I8P*product(int(self%vbox_hi - self%vbox_lo + 1_I4P, I8P)) <= size(a, kind=I8P)) then
         call reduce_virtual_box(lo=self%vbox_lo, hi=self%vbox_hi, a=a, pack=self%pack_gpu)
         return
      endif
   endif
   call grow_virtual_host_buffer(n=size(a, kind=I8P))
   buf(1:size(a,1),1:size(a,2),1:size(a,3),1:size(a,4)) => virtual_host_buffer(1:size(a, kind=I8P))
   call dev_memcpy_from_device(dst=buf, src=a)
   call MPI_ALLREDUCE(MPI_IN_PLACE, buf, size(buf), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call dev_memcpy_to_device(dst=a, src=buf)
   endsubroutine reduce_virtual4

   subroutine reduce_virtual5(self, a, boxed)
   !< Rank-5 twin of reduce_virtual4 (a boxed sum runs component by component).
   class(prism_fnl_pic_conserving_object), intent(in)           :: self         !< Conserving current object.
   real(R8P),                              intent(inout)        :: a(:,:,:,:,:) !< Device array [1,NX,NY,NZ,nc].
   logical,                                intent(in), optional :: boxed        !< Sum only the particle box.
   real(R8P), pointer                                           :: buf(:,:,:,:,:)
   integer(I4P)                                                 :: c
   logical                                                      :: boxed_

   if (mpih%procs_number == 1_I4P) return
   boxed_ = .false. ; if (present(boxed)) boxed_ = boxed
   if (boxed_) then
      if (self%vbox_empty) return
      if (2_I8P*product(int(self%vbox_hi - self%vbox_lo + 1_I4P, I8P)) <= size(a, kind=I8P)/size(a, 5, kind=I8P)) then
         do c=1, size(a, 5)
            call reduce_virtual_box(lo=self%vbox_lo, hi=self%vbox_hi, a=a(:,:,:,:,c), pack=self%pack_gpu)
         enddo
         return
      endif
   endif
   call grow_virtual_host_buffer(n=size(a, kind=I8P))
   buf(1:size(a,1),1:size(a,2),1:size(a,3),1:size(a,4),1:size(a,5)) => virtual_host_buffer(1:size(a, kind=I8P))
   call dev_memcpy_from_device(dst=buf, src=a)
   call MPI_ALLREDUCE(MPI_IN_PLACE, buf, size(buf), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call dev_memcpy_to_device(dst=a, src=buf)
   endsubroutine reduce_virtual5

   subroutine set_particle_box(self, qa, qb, np)
   !< Global box of the virtual cells that the sources and the gathers of the particles of every rank can reach (issue
   !< #111), for the boxed reduce_virtual: the cells of qa (and qb, the other end of the trajectories) widened by the
   !< base-shape support, the widest P/Q tap and a margin of three cells (the dual-node shift, the face storage), clamped
   !< to the domain; along a periodic axis a box that would cross the face takes the whole axis. Empty when no rank holds
   !< particles. Collective.
   class(prism_fnl_pic_conserving_object), intent(inout)        :: self      !< Conserving current object.
   real(R8P),                              intent(in)           :: qa(1:,1:) !< Particles [np,8].
   real(R8P),                              intent(in), optional :: qb(1:,1:) !< Other trajectory ends [np,8].
   integer(I4P),                           intent(in)           :: np        !< Particles of this rank.
   integer(I4P)                                                 :: lo1, lo2, lo3, hi1, hi2, hi3, c, part, d
   integer(I4P)                                                 :: ext(6), halo, lo, hi, nn(3)
   real(R8P)                                                    :: e1, e2, e3, d1, d2, d3

   e1 = self%vemin(1) ; e2 = self%vemin(2) ; e3 = self%vemin(3)
   d1 = self%vdx(1)   ; d2 = self%vdx(2)   ; d3 = self%vdx(3)
   lo1 = huge(1_I4P) ; lo2 = huge(1_I4P) ; lo3 = huge(1_I4P)
   hi1 = -huge(1_I4P) ; hi2 = -huge(1_I4P) ; hi3 = -huge(1_I4P)
   if (np > 0_I4P) then
      !$acc parallel loop gang vector DEVICEVAR(qa) firstprivate(e1,e2,e3,d1,d2,d3) private(c) &
      !$acc& reduction(min:lo1,lo2,lo3) reduction(max:hi1,hi2,hi3)
      !$omp OMPLOOP DEVICEPTR(qa) firstprivate(e1,e2,e3,d1,d2,d3) private(c) &
      !$omp& reduction(min:lo1,lo2,lo3) reduction(max:hi1,hi2,hi3)
      do part=1, np
         c = ceiling((qa(part,1) - e1) / d1, kind=I4P) ; lo1 = min(lo1, c) ; hi1 = max(hi1, c)
         c = ceiling((qa(part,2) - e2) / d2, kind=I4P) ; lo2 = min(lo2, c) ; hi2 = max(hi2, c)
         c = ceiling((qa(part,3) - e3) / d3, kind=I4P) ; lo3 = min(lo3, c) ; hi3 = max(hi3, c)
      enddo
      if (present(qb)) then
         !$acc parallel loop gang vector DEVICEVAR(qb) firstprivate(e1,e2,e3,d1,d2,d3) private(c) &
         !$acc& reduction(min:lo1,lo2,lo3) reduction(max:hi1,hi2,hi3)
         !$omp OMPLOOP DEVICEPTR(qb) firstprivate(e1,e2,e3,d1,d2,d3) private(c) &
         !$omp& reduction(min:lo1,lo2,lo3) reduction(max:hi1,hi2,hi3)
         do part=1, np
            c = ceiling((qb(part,1) - e1) / d1, kind=I4P) ; lo1 = min(lo1, c) ; hi1 = max(hi1, c)
            c = ceiling((qb(part,2) - e2) / d2, kind=I4P) ; lo2 = min(lo2, c) ; hi2 = max(hi2, c)
            c = ceiling((qb(part,3) - e3) / d3, kind=I4P) ; lo3 = min(lo3, c) ; hi3 = max(hi3, c)
         enddo
      endif
   endif
   ! one MPI_MIN for both ends: the upper cells negated
   ext = [lo1, lo2, lo3, -hi1, -hi2, -hi3]
   if (mpih%procs_number > 1_I4P) &
      call MPI_ALLREDUCE(MPI_IN_PLACE, ext, 6, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, mpih%error)
   self%vbox_empty = ext(1) > -ext(4)
   if (self%vbox_empty) return
   halo = support_radius(self) + max(self%radius, self%gradius, abs(self%qfirst), abs(self%qfirst + self%nq - 1_I4P)) &
          + 3_I4P
   nn = [self%ni, self%nj, self%nk]
   do d=1, 3
      lo = ext(d) - halo
      hi = -ext(d+3) + halo
      if (self%is_periodic(d) .and. (lo < 1_I4P .or. hi > nn(d))) then
         lo = 1_I4P ; hi = nn(d)
      endif
      self%vbox_lo(d) = max(1_I4P, lo)
      self%vbox_hi(d) = min(nn(d), hi)
   enddo
   endsubroutine set_particle_box

   subroutine reduce_virtual_box(lo, hi, a, pack)
   !< Sum the box lo:hi of a rank-4 virtual-block device array over the ranks, in place: packed on the device, staged
   !< through the host as reduce_virtual4, unpacked. Collective.
   integer(I4P), intent(in)             :: lo(3)      !< Box lower virtual cells.
   integer(I4P), intent(in)             :: hi(3)      !< Box upper virtual cells.
   real(R8P),    intent(inout)          :: a(:,:,:,:) !< Device array [1,NX,NY,NZ].
   real(R8P),    intent(in),    pointer :: pack(:)    !< Device packing buffer, at least half of a (conserving_layout).
   real(R8P),    pointer                :: pk(:)
   integer(I4P)                         :: i, j, k, l1, l2, l3, n1, n2, n3, n

   l1 = lo(1) ; l2 = lo(2) ; l3 = lo(3)
   n1 = hi(1) - lo(1) + 1_I4P ; n2 = hi(2) - lo(2) + 1_I4P ; n3 = hi(3) - lo(3) + 1_I4P
   n = n1*n2*n3
   if (.not.associated(pack)) call mpih%error_stop(msg=': reduce_virtual_box without its packing buffer (conserving_layout)')
   if (n > size(pack)) call mpih%error_stop(msg=': reduce_virtual_box: a box of '//trim(str(n))// &
                                               ' cells exceeds the packing buffer ('//trim(str(size(pack)))//')')
   call grow_virtual_host_buffer(n=int(n, I8P))
   pk => pack
   !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(a,pk) firstprivate(l1,l2,l3,n1,n2)
   !$omp OMPLOOP collapse(3) DEVICEPTR(a,pk) firstprivate(l1,l2,l3,n1,n2)
   do k=1, n3
   do j=1, n2
   do i=1, n1
      pk(i + n1*((j-1) + n2*(k-1))) = a(1,l1+i-1,l2+j-1,l3+k-1)
   enddo
   enddo
   enddo
   call dev_memcpy_from_device(dst=virtual_host_buffer(1:n), src=pk(1:n))
   call MPI_ALLREDUCE(MPI_IN_PLACE, virtual_host_buffer, n, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call dev_memcpy_to_device(dst=pk(1:n), src=virtual_host_buffer(1:n))
   !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(a,pk) firstprivate(l1,l2,l3,n1,n2)
   !$omp OMPLOOP collapse(3) DEVICEPTR(a,pk) firstprivate(l1,l2,l3,n1,n2)
   do k=1, n3
   do j=1, n2
   do i=1, n1
      a(1,l1+i-1,l2+j-1,l3+k-1) = pk(i + n1*((j-1) + n2*(k-1)))
   enddo
   enddo
   enddo
   endsubroutine reduce_virtual_box

   subroutine grow_virtual_host_buffer(n)
   !< Grow the host staging buffer of reduce_virtual to n values at least (it never shrinks).
   integer(I8P), intent(in) :: n !< Values needed.

   if (allocated(virtual_host_buffer)) then
      if (size(virtual_host_buffer, kind=I8P) >= n) return
      deallocate(virtual_host_buffer)
   endif
   allocate(virtual_host_buffer(n))
   endsubroutine grow_virtual_host_buffer

   ! private methods
   subroutine build_virtual_geometry(self, field, grid)
   !< Build the virtual block of the whole domain: sizes, origin, spacing, cell centers and the origin of every local real
   !< block. Requirements (error otherwise): one refinement level (all blocks of all ranks with the same spacing), real
   !< blocks of all ranks tiling the domain exactly once. With one block the virtual block is the block itself. The virtual
   !< cell centers are the real ones of the blocks that hold them (gathered over the ranks): the Esirkepov weights use the
   !< field geometry of the run, identical on every rank.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self  !< Conserving current object.
   type(field_object),                     intent(in)    :: field !< Host field.
   type(grid_object),                      intent(in)    :: grid  !< Grid.
   integer(I4P), allocatable                             :: off(:,:), slot(:,:,:)
   real(R8P),    allocatable                             :: vx(:), vy(:), vz(:)
   integer(I4P)                                          :: b, d, i, nbl, nvirt(3), nblk(3), nbs(3)
   real(R8P)                                             :: dx_min(3), dx_max(3)
   real(R8P), parameter                                  :: UNSET = -huge(1._R8P)

   nbl = field%blocks_number
   nblk = [self%bni, self%bnj, self%bnk]
   self%vemin = grid%domain_emin
   dx_min = huge(1._R8P) ; dx_max = -huge(1._R8P)
   do b=1, nbl
      dx_min = min(dx_min, field%dxyz(:,b)) ; dx_max = max(dx_max, field%dxyz(:,b))
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, dx_min, 3, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, dx_max, 3, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   if (any(dx_min /= dx_max)) &
      call mpih%error_stop(msg=': the FNL conserving PIC current needs a single refinement level (uniform block spacing)')
   self%vdx = dx_min
   do d=1, 3
      nvirt(d) = nint((grid%domain_emax(d) - grid%domain_emin(d)) / self%vdx(d), kind=I4P)
      if (mod(nvirt(d), nblk(d)) /= 0_I4P) &
         call mpih%error_stop(msg=': the FNL conserving PIC current: blocks do not tile the domain')
      nbs(d) = nvirt(d) / nblk(d)
   enddo
   allocate(off(1:max(1_I4P,self%bnb),1:3), slot(0:nbs(1)-1,0:nbs(2)-1,0:nbs(3)-1))
   off = 0_I4P ; slot = 0_I4P
   do b=1, nbl
      do d=1, 3
         off(b,d) = nint((field%emin(d,b) - self%vemin(d)) / self%vdx(d), kind=I4P)
         if (off(b,d) < 0_I4P .or. off(b,d) + nblk(d) > nvirt(d) .or. mod(off(b,d), nblk(d)) /= 0_I4P) &
            call mpih%error_stop(msg=': the FNL conserving PIC current: block origin off the virtual block lattice')
      enddo
      slot(off(b,1)/nblk(1),off(b,2)/nblk(2),off(b,3)/nblk(3)) = slot(off(b,1)/nblk(1),off(b,2)/nblk(2),off(b,3)/nblk(3)) + 1
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, slot, size(slot), MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (any(slot /= 1_I4P)) &
      call mpih%error_stop(msg=': the FNL conserving PIC current: blocks do not tile the domain exactly once')
   ! virtual cell centers: the real ones, so that the Esirkepov weights use the field geometry of this run (blocks sharing a
   ! line of cells hold the same centers: the max over the ranks picks them exactly)
   allocate(vx(1:nvirt(1)), vy(1:nvirt(2)), vz(1:nvirt(3)))
   vx = UNSET ; vy = UNSET ; vz = UNSET
   do b=1, nbl
      do i=1, nblk(1) ; vx(off(b,1)+i) = field%x_cell(i,b) ; enddo
      do i=1, nblk(2) ; vy(off(b,2)+i) = field%y_cell(i,b) ; enddo
      do i=1, nblk(3) ; vz(off(b,3)+i) = field%z_cell(i,b) ; enddo
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, vx, nvirt(1), MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, vy, nvirt(2), MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, vz, nvirt(3), MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   if (any(vx == UNSET) .or. any(vy == UNSET) .or. any(vz == UNSET)) &
      call mpih%error_stop(msg=': the FNL conserving PIC current: virtual cell centers not covered by the blocks')
   self%ni = nvirt(1) ; self%nj = nvirt(2) ; self%nk = nvirt(3)
   self%bblocks = nbl
   ! the block lattice and the host origins of the active set (issue #112 A1): the local blocks changed, so did the list
   self%nbs = nbs
   self%off_host = off
   self%act_stale = .true.
   call dev_assign_to_device(src=off, dst=self%off_gpu)
   call dev_assign_to_device(src=vx,  dst=self%vx_gpu)
   call dev_assign_to_device(src=vy,  dst=self%vy_gpu)
   call dev_assign_to_device(src=vz,  dst=self%vz_gpu)
   endsubroutine build_virtual_geometry

   subroutine scatter_current(self, q, var_jx)
   !< Real q(J) = virtual J at the same global cell, for every real cell including ghosts: interface ghosts receive the
   !< neighbour values, physical ghosts the virtual (single-block) odd/zero ghosts. Other variables are untouched.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self   !< Conserving current object.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Real field.
   integer(I4P),                           intent(in)    :: var_jx !< Jx slot in q.
   real(R8P),    pointer                                 :: jv(:,:,:,:,:)
   integer(I4P), pointer                                 :: off(:,:)
   integer(I4P)                                          :: b, i, j, k, d, ni, nj, nk, ngc, nbl, vj

   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; ngc = self%ngc ; nbl = self%bblocks ; vj = var_jx
   jv => self%jv_gpu ; off => self%off_gpu
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,jv,off) firstprivate(vj)
   !$omp OMPLOOP collapse(5) DEVICEPTR(q,jv,off) firstprivate(vj)
   do d=1, 3
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      q(b,i,j,k,vj+d-1) = jv(1,off(b,1)+i,off(b,2)+j,off(b,3)+k,d)
   enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine scatter_current

   subroutine impose_virtual_ghosts(self, q, var_jx)
   !< Odd mirror current ghosts of the virtual block (all its faces are physical). CPU twin: impose_odd_current_ghosts.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self   !< Conserving current object.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Virtual field.
   integer(I4P),                           intent(in)    :: var_jx !< Jx slot in q.
   integer(I4P)                                          :: b, i, j, k, ni, nj, nk, ngc, nbl, vx, vy, vz
   real(R8P)                                             :: s1l, s1h, s2l, s2h, s3l, s3h

   ni = self%ni ; nj = self%nj ; nk = self%nk ; ngc = self%ngc ; nbl = self%blocks_number
   vx = var_jx ; vy = var_jx + 1_I4P ; vz = var_jx + 2_I4P
   ! across an absorbing PEC face the normal current is the even mirror (CPU twin: impose_odd_current_ghosts)
   s1l = merge(1._R8P, -1._R8P, self%is_absorbing(1)) ; s1h = merge(1._R8P, -1._R8P, self%is_absorbing(2))
   s2l = merge(1._R8P, -1._R8P, self%is_absorbing(3)) ; s2h = merge(1._R8P, -1._R8P, self%is_absorbing(4))
   s3l = merge(1._R8P, -1._R8P, self%is_absorbing(5)) ; s3h = merge(1._R8P, -1._R8P, self%is_absorbing(6))
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q) firstprivate(vx,vy,vz,s1l,s1h,s2l,s2h,s3l,s3h)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q) firstprivate(vx,vy,vz,s1l,s1h,s2l,s2h,s3l,s3h)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      if (i < 1)  q(b,i,j,k,vx) = s1l*q(b,1-i,j,k,vx)
      if (i > ni) q(b,i,j,k,vx) = s1h*q(b,2*ni+1-i,j,k,vx)
      if (j < 1)  q(b,i,j,k,vy) = s2l*q(b,i,1-j,k,vy)
      if (j > nj) q(b,i,j,k,vy) = s2h*q(b,i,2*nj+1-j,k,vy)
      if (k < 1)  q(b,i,j,k,vz) = s3l*q(b,i,j,1-k,vz)
      if (k > nk) q(b,i,j,k,vz) = s3h*q(b,i,j,2*nk+1-k,vz)
   enddo
   enddo
   enddo
   enddo
   endsubroutine impose_virtual_ghosts

   subroutine check_source_support(self, h, slo, shi, particle)
   !< Stop if the directional source of one particle has nonzero cells outside the support box built from its trajectory
   !< end points. Box and source must describe the same trajectory; a mismatch would otherwise surface downstream as a
   !< misleading "current outside theoretical support" tail error. CPU twin: the same check in
   !< solve_modified_current_with_cleanup.
   class(prism_fnl_pic_conserving_object), intent(in) :: self              !< Conserving current object.
   real(R8P),                              intent(in) :: h(1:,1:,1:,1:,1:) !< Particle source [1,NX,NY,NZ,3].
   integer(I4P),                           intent(in) :: slo(3)            !< Support box, lower cell.
   integer(I4P),                           intent(in) :: shi(3)            !< Support box, upper cell.
   integer(I4P),                           intent(in) :: particle          !< Particle index (report only).
   integer(I4P)                                       :: b, i, j, k, d, ni, nj, nk, nbl
   integer(I4P)                                       :: e1, e2, e3, f1, f2, f3

   ni = self%ni ; nj = self%nj ; nk = self%nk ; nbl = self%blocks_number
   e1 = huge(1_I4P) ; e2 = huge(1_I4P) ; e3 = huge(1_I4P)
   f1 = -huge(1_I4P) ; f2 = -huge(1_I4P) ; f3 = -huge(1_I4P)
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(h) reduction(min:e1,e2,e3) reduction(max:f1,f2,f3)
   !$omp OMPLOOP collapse(5) DEVICEPTR(h) reduction(min:e1,e2,e3) reduction(max:f1,f2,f3)
   do d=1, 3
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, nbl
      if (h(b,i,j,k,d) /= 0._R8P) then
         e1 = min(e1,i) ; e2 = min(e2,j) ; e3 = min(e3,k)
         f1 = max(f1,i) ; f2 = max(f2,j) ; f3 = max(f3,k)
      endif
   enddo
   enddo
   enddo
   enddo
   enddo
   if (e1 > f1) return ! empty source
   if (e1 < slo(1) .or. e2 < slo(2) .or. e3 < slo(3) .or. f1 > shi(1) .or. f2 > shi(2) .or. f3 > shi(3)) then
      write(*,'(a)') 'ERROR: particle source outside the support box of its trajectory end points'
      write(*,'(a,i0)') 'particle = ',particle
      write(*,'(a,3(1x,i0))') 'source_lo = ',e1,e2,e3
      write(*,'(a,3(1x,i0))') 'source_hi = ',f1,f2,f3
      write(*,'(a,3(1x,i0))') 'box_lo    = ',slo
      write(*,'(a,3(1x,i0))') 'box_hi    = ',shi
      call mpih%error_stop(msg=': particle source outside its trajectory support box in Esirkepov current cleanup')
   endif
   endsubroutine check_source_support

   ! private kernels
   subroutine zero_slots(self, stage)
   !< Zero the boundary slots of a stage (absorbing faces).
   class(prism_fnl_pic_conserving_object), intent(in) :: self  !< Conserving current object.
   integer(I4P),                           intent(in) :: stage !< Stage slot.
   real(R8P), pointer                                 :: hb(:,:,:,:,:,:)
   integer(I4P)                                       :: a, c, sd, d, na, nb

   if (.not.self%absorbing) return
   hb => self%hb_gpu ; na = size(hb,2) ; nb = size(hb,3)
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(hb) firstprivate(stage)
   !$omp OMPLOOP collapse(4) DEVICEPTR(hb) firstprivate(stage)
   do d=1, 3
   do sd=1, 2
   do c=1, nb
   do a=1, na
      hb(1,a,c,sd,d,stage) = 0._R8P
   enddo
   enddo
   enddo
   enddo
   endsubroutine zero_slots

   subroutine filter_slots(self, dir, stage, axis_a, axis_b, n1, n2, axes)
   !< The transverse P filter (axis_a, then axis_b, odd closure across their absorbing faces) of the boundary slots of the
   !< lines along dir: hb_gpu(:,:,:,:,dir,stage) -> hf_b_gpu (through hf_a_gpu). CPU twin: the slot rows of the line
   !< arrays filtered with the interior in solve_pic_charge_conserving_current_modified.
   class(prism_fnl_pic_conserving_object), intent(in) :: self   !< Conserving current object.
   integer(I4P),                           intent(in) :: dir    !< Line direction.
   integer(I4P),                           intent(in) :: stage  !< Stage slot.
   integer(I4P),                           intent(in) :: axis_a !< First transverse axis (t1).
   integer(I4P),                           intent(in) :: axis_b !< Second transverse axis (t2).
   integer(I4P),                           intent(in) :: n1, n2 !< Transverse sizes.
   integer(I4P), optional,                 intent(in) :: axes   !< Transverse axes filtered: 2 (default) axis_a and
                                                                !< axis_b, 1 axis_a only, 0 none (a copy).
   real(R8P), pointer                                 :: hb(:,:,:,:,:,:), fa(:,:,:,:), fb(:,:,:,:), p(:)
   real(R8P)                                          :: acc, sgn
   integer(I4P)                                       :: t1, t2, sd, s, m, radius, rad_a, rad_b
   logical                                            :: alo, ahi, blo, bhi, pa, pb

   hb => self%hb_gpu ; fa => self%hf_a_gpu ; fb => self%hf_b_gpu ; p => self%p_gpu ; radius = self%radius
   alo = self%is_absorbing(2*axis_a-1) ; ahi = self%is_absorbing(2*axis_a)
   blo = self%is_absorbing(2*axis_b-1) ; bhi = self%is_absorbing(2*axis_b)
   ! circular along a periodic transverse axis (the box path; the line path has no periodic face)
   pa = self%is_periodic(axis_a) ; pb = self%is_periodic(axis_b)
   ! an unfiltered axis is the identity: the kernel restricted to its central tap (p(0) = 1 is not assumed: a copy)
   rad_a = radius ; rad_b = radius
   if (present(axes)) then
      if (axes < 2_I4P) rad_b = -1_I4P
      if (axes < 1_I4P) rad_a = -1_I4P
   endif
   !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(hb,fa,p) &
   !$acc& firstprivate(dir,stage,radius,n1,alo,ahi,pa,rad_a) private(acc,sgn,m)
   !$omp OMPLOOP collapse(3) DEVICEPTR(hb,fa,p) firstprivate(dir,stage,radius,n1,alo,ahi,pa,rad_a) private(acc,sgn,m)
   do sd=1, 2
   do t2=1, n2
   do t1=1, n1
      if (rad_a < 0_I4P) then
         fa(1,t1,t2,sd) = hb(1,t1,t2,sd,dir,stage)
         cycle
      endif
      acc = 0._R8P
      !$acc loop seq
      do s=-radius, radius
         m = t1 + s ; sgn = 1._R8P
         if (pa) m = modulo(m-1, n1) + 1
         if (m < 1 .and. alo) then
            m = 1 - m ; sgn = -1._R8P
         elseif (m > n1 .and. ahi) then
            m = 2*n1 + 1 - m ; sgn = -1._R8P
         endif
         if (m < 1 .or. m > n1) cycle
         acc = acc + sgn*p(s+8)*hb(1,m,t2,sd,dir,stage)
      enddo
      fa(1,t1,t2,sd) = acc
   enddo
   enddo
   enddo
   !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(fa,fb,p) &
   !$acc& firstprivate(radius,n2,blo,bhi,pb,rad_b) private(acc,sgn,m)
   !$omp OMPLOOP collapse(3) DEVICEPTR(fa,fb,p) firstprivate(radius,n2,blo,bhi,pb,rad_b) private(acc,sgn,m)
   do sd=1, 2
   do t2=1, n2
   do t1=1, n1
      if (rad_b < 0_I4P) then
         fb(1,t1,t2,sd) = fa(1,t1,t2,sd)
         cycle
      endif
      acc = 0._R8P
      !$acc loop seq
      do s=-radius, radius
         m = t2 + s ; sgn = 1._R8P
         if (pb) m = modulo(m-1, n2) + 1
         if (m < 1 .and. blo) then
            m = 1 - m ; sgn = -1._R8P
         elseif (m > n2 .and. bhi) then
            m = 2*n2 + 1 - m ; sgn = -1._R8P
         endif
         if (m < 1 .or. m > n2) cycle
         acc = acc + sgn*p(s+8)*fa(1,t1,m,sd)
      enddo
      fb(1,t1,t2,sd) = acc
   enddo
   enddo
   enddo
   endsubroutine filter_slots

   subroutine zero_h(self, h)
   !< h = 0 over the interior directional source.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self              !< Conserving current object.
   real(R8P),                              intent(inout) :: h(1:,1:,1:,1:,1:) !< Directional source [nb,ni,nj,nk,3].
   integer(I4P)                                          :: b, i, j, k, d, ni, nj, nk, nbl

   ni = self%ni ; nj = self%nj ; nk = self%nk ; nbl = self%blocks_number
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(h)
   !$omp OMPLOOP collapse(5) DEVICEPTR(h)
   do d=1, 3
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, nbl
      h(b,i,j,k,d) = 0._R8P
   enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine zero_h

   subroutine zero_current(self, q, var_jx)
   !< q(J) = 0 over the full extent (CPU: q(var_Jx:var_Jz,:,:,:,:) = 0).
   class(prism_fnl_pic_conserving_object), intent(in)    :: self   !< Conserving current object.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)    :: var_jx !< Jx slot in q.
   integer(I4P)                                          :: b, i, j, k, d, ni, nj, nk, ngc, nbl, vj

   ni = self%ni ; nj = self%nj ; nk = self%nk ; ngc = self%ngc ; nbl = self%blocks_number ; vj = var_jx
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q) firstprivate(vj)
   !$omp OMPLOOP collapse(5) DEVICEPTR(q) firstprivate(vj)
   do d=0, 2
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      q(b,i,j,k,vj+d) = 0._R8P
   enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine zero_current

   subroutine filter_axis(self, input, output, axis)
   !< Separable P convolution along one axis, zero extension outside the block interior. CPU twin: filter_modified_axis
   !< (taps summed from -radius to +radius, as on the CPU).
   class(prism_fnl_pic_conserving_object), intent(in)    :: self              !< Conserving current object.
   real(R8P),                              intent(in)    :: input(1:,1:,1:,1:)  !< Input [nb,ni,nj,nk].
   real(R8P),                              intent(inout) :: output(1:,1:,1:,1:) !< Output [nb,ni,nj,nk].
   integer(I4P),                           intent(in)    :: axis              !< Filter axis.
   real(R8P), pointer                                    :: p(:)
   real(R8P)                                             :: acc, sgn
   integer(I4P)                                          :: b, i, j, k, s, ii, jj, kk, ni, nj, nk, nbl, radius
   logical                                               :: olo, ohi

   ni = self%ni ; nj = self%nj ; nk = self%nk ; nbl = self%blocks_number ; radius = self%radius
   p => self%p_gpu
   olo = self%is_absorbing(2*axis-1) ; ohi = self%is_absorbing(2*axis)
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(input,output,p) firstprivate(axis,radius,olo,ohi) &
   !$acc& private(acc,ii,jj,kk,sgn)
   !$omp OMPLOOP collapse(4) DEVICEPTR(input,output,p) firstprivate(axis,radius,olo,ohi) private(acc,ii,jj,kk,sgn)
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, nbl
      acc = 0._R8P
      !$acc loop seq
      do s=-radius, radius
         ii = i ; jj = j ; kk = k
         if (axis == 1) ii = i + s
         if (axis == 2) jj = j + s
         if (axis == 3) kk = k + s
         ! odd mirror of the centers across an absorbing face (CPU twin: filter_modified_axis odd_lo/odd_hi)
         sgn = 1._R8P
         if (olo .or. ohi) call odd_mirror_dev(axis, ni, nj, nk, olo, ohi, ii, jj, kk, sgn)
         if (ii < 1 .or. ii > ni .or. jj < 1 .or. jj > nj .or. kk < 1 .or. kk > nk) cycle
         acc = acc + sgn*p(s+8)*input(b,ii,jj,kk)
      enddo
      output(b,i,j,k) = acc
   enddo
   enddo
   enddo
   enddo
   endsubroutine filter_axis

   subroutine box_filter_axis(self, input, output, axis, w, woff, first, ntaps)
   !< Convolution along one axis of the box current, output_c = sum_{t=0}^{ntaps-1} w(woff+t) input_{c+first+t}: circular
   !< along a periodic axis (the fold of deposit_matched_current_box), the odd mirror of the centers across an absorbing
   !< face, zero extension otherwise (no box reaches the other faces, ERR_FILTER). Q: w = qw, woff = 1, first = qfirst, ntaps = nq (faces to cells, face f stored at
   !< cell f); P: w = p, woff = 8-radius, first = -radius, ntaps = 2 radius+1.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self                !< Conserving current object.
   real(R8P),                              intent(in)    :: input(1:,1:,1:,1:)  !< Input [nb,ni,nj,nk].
   real(R8P),                              intent(inout) :: output(1:,1:,1:,1:) !< Output [nb,ni,nj,nk].
   integer(I4P),                           intent(in)    :: axis                !< Filter axis.
   real(R8P), pointer,                     intent(in)    :: w(:)                !< Taps (device).
   integer(I4P),                           intent(in)    :: woff                !< Index in w of the first tap.
   integer(I4P),                           intent(in)    :: first               !< Offset of the first tap.
   integer(I4P),                           intent(in)    :: ntaps               !< Taps number.
   real(R8P), pointer                                    :: wk(:)
   real(R8P)                                             :: acc, sgn
   integer(I4P)                                          :: b, i, j, k, t, ii, jj, kk, ni, nj, nk, nbl, n
   logical                                               :: per, olo, ohi

   ni = self%ni ; nj = self%nj ; nk = self%nk ; nbl = self%blocks_number
   per = self%is_periodic(axis)
   ! across an absorbing face: the odd mirror of the centers (the P filters of the box current and charge, the P^T passes
   ! of the factorized gather)
   olo = self%is_absorbing(2*axis-1) ; ohi = self%is_absorbing(2*axis)
   select case(axis)
   case(1) ; n = ni
   case(2) ; n = nj
   case default ; n = nk
   endselect
   wk => w
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(input,output,wk) &
   !$acc& firstprivate(axis,woff,first,ntaps,per,n,olo,ohi) private(acc,ii,jj,kk,sgn)
   !$omp OMPLOOP collapse(4) DEVICEPTR(input,output,wk) firstprivate(axis,woff,first,ntaps,per,n,olo,ohi) &
   !$omp& private(acc,ii,jj,kk,sgn)
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, nbl
      acc = 0._R8P
      !$acc loop seq
      do t=0, ntaps-1
         ii = i ; jj = j ; kk = k
         if (axis == 1) ii = i + first + t
         if (axis == 2) jj = j + first + t
         if (axis == 3) kk = k + first + t
         if (per) then
            if (axis == 1) ii = modulo(ii-1, n) + 1
            if (axis == 2) jj = modulo(jj-1, n) + 1
            if (axis == 3) kk = modulo(kk-1, n) + 1
         endif
         sgn = 1._R8P
         if (olo .or. ohi) call odd_mirror_dev(axis, ni, nj, nk, olo, ohi, ii, jj, kk, sgn)
         if (ii < 1 .or. ii > ni .or. jj < 1 .or. jj > nj .or. kk < 1 .or. kk > nk) cycle
         acc = acc + sgn*wk(woff+t)*input(b,ii,jj,kk)
      enddo
      output(b,i,j,k) = acc
   enddo
   enddo
   enddo
   enddo
   endsubroutine box_filter_axis

   subroutine box_filter_faces_axis(self, input, output, axis, stage)
   !< Q of the box current along its own axis (faces to cells) with absorbing faces, output_c = sum_{t=0}^{nq-1}
   !< qw(1+t) flux_{c+qfirst+t}: flux_f = input_f for the faces 1..n (face f stored at cell f), flux_0 = the boundary slot
   !< hb_gpu(1,t1,t2,1,axis,stage) (the flux through the low wall); across an absorbing face the even mirror of the face
   !< fluxes (f <-> -f, f <-> 2n-f), past the other faces zero (no support reaches them, ERR_FILTER). Same taps and order
   !< as the Q convolution of solve_modified. CPU twin: filter_matched_faces_axis.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self                !< Conserving current object.
   real(R8P),                              intent(in)    :: input(1:,1:,1:,1:)  !< Input [1,ni,nj,nk].
   real(R8P),                              intent(inout) :: output(1:,1:,1:,1:) !< Output [1,ni,nj,nk].
   integer(I4P),                           intent(in)    :: axis                !< Filter axis.
   integer(I4P),                           intent(in)    :: stage               !< Stage slot of the boundary slots.
   real(R8P), pointer                                    :: qw(:), hb(:,:,:,:,:,:)
   real(R8P)                                             :: acc, val
   integer(I4P)                                          :: i, j, k, t, f, m, n, t1, t2, ni, nj, nk, qfirst, nq
   logical                                               :: elo, ehi

   ni = self%ni ; nj = self%nj ; nk = self%nk ; qfirst = self%qfirst ; nq = self%nq
   elo = self%is_absorbing(2*axis-1) ; ehi = self%is_absorbing(2*axis)
   select case(axis)
   case(1) ; n = ni
   case(2) ; n = nj
   case default ; n = nk
   endselect
   qw => self%qw_gpu ; hb => self%hb_gpu
   !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(input,output,qw,hb) &
   !$acc& firstprivate(axis,stage,qfirst,nq,n,elo,ehi) private(acc,val,f,m,t1,t2)
   !$omp OMPLOOP collapse(3) DEVICEPTR(input,output,qw,hb) firstprivate(axis,stage,qfirst,nq,n,elo,ehi) &
   !$omp& private(acc,val,f,m,t1,t2)
   do k=1, nk
   do j=1, nj
   do i=1, ni
      select case(axis)
      case(1) ; m = i ; t1 = j ; t2 = k
      case(2) ; m = j ; t1 = i ; t2 = k
      case default ; m = k ; t1 = i ; t2 = j
      endselect
      acc = 0._R8P
      !$acc loop seq
      do t=0, nq-1
         f = m + qfirst + t
         if (f < 0_I4P .and. elo) f = -f
         if (f > n .and. ehi) f = 2_I4P*n - f
         if (f < 0_I4P .or. f > n) cycle
         if (f == 0_I4P) then
            val = hb(1,t1,t2,1,axis,stage)
         elseif (axis == 1) then
            val = input(1,f,j,k)
         elseif (axis == 2) then
            val = input(1,i,f,k)
         else
            val = input(1,i,j,f)
         endif
         acc = acc + qw(1+t)*val
      enddo
      output(1,i,j,k) = acc
   enddo
   enddo
   enddo
   endsubroutine box_filter_faces_axis

   subroutine factorized_passes(self, kernel, axis, src, last, h)
   !< kernel(i) (1 = P, 2 = Q, 3 = the gather P^T) along axis(i), i = 1..size(kernel), as the passes of matched_factors
   !< (issue #112, M3 F2), each a box_filter_axis. Buffers: 0 = h (one component of the box current), 1 = work_a_gpu,
   !< 2 = work_b_gpu. The data start in src and end in last; the passes in between alternate the two work buffers. Equal to
   !< the single convolutions up to roundoff: between two passes the zero extension cuts only near a non-periodic face,
   !< which no particle support reaches (ERR_FILTER).
   class(prism_fnl_pic_conserving_object), intent(inout)           :: self              !< Conserving current object.
   integer(I4P),                           intent(in)              :: kernel(:)         !< Kernels.
   integer(I4P),                           intent(in)              :: axis(:)           !< Their axes.
   integer(I4P),                           intent(in)              :: src               !< Buffer of the input.
   integer(I4P),                           intent(in)              :: last              !< Buffer of the output.
   real(R8P),                              intent(inout), optional :: h(1:,1:,1:,1:)    !< Box current component.
   integer(I4P)                                                    :: i, f, m, n, cur, dst, woff

   n = 0_I4P
   do i=1, size(kernel)
      n = n + self%fnf(kernel(i))
   enddo
   m = 0_I4P ; cur = src
   do i=1, size(kernel)
      do f=1, self%fnf(kernel(i))
         m = m + 1_I4P
         if (m == n .and. cur /= last) then
            dst = last
         elseif (cur == 1_I4P) then
            dst = 2_I4P
         else
            dst = 1_I4P
         endif
         woff = 7_I4P*(f-1_I4P) + 21_I4P*(kernel(i)-1_I4P) + 1_I4P
         select case(10_I4P*cur + dst)
         case(1)
            call box_filter_axis(self=self, input=h, output=self%work_a_gpu, axis=axis(i), w=self%fw_gpu, woff=woff, &
                                 first=self%ffirst(f,kernel(i)), ntaps=self%fntaps(f,kernel(i)))
         case(2)
            call box_filter_axis(self=self, input=h, output=self%work_b_gpu, axis=axis(i), w=self%fw_gpu, woff=woff, &
                                 first=self%ffirst(f,kernel(i)), ntaps=self%fntaps(f,kernel(i)))
         case(10)
            call box_filter_axis(self=self, input=self%work_a_gpu, output=h, axis=axis(i), w=self%fw_gpu, woff=woff, &
                                 first=self%ffirst(f,kernel(i)), ntaps=self%fntaps(f,kernel(i)))
         case(12)
            call box_filter_axis(self=self, input=self%work_a_gpu, output=self%work_b_gpu, axis=axis(i), w=self%fw_gpu, &
                                 woff=woff, first=self%ffirst(f,kernel(i)), ntaps=self%fntaps(f,kernel(i)))
         case(20)
            call box_filter_axis(self=self, input=self%work_b_gpu, output=h, axis=axis(i), w=self%fw_gpu, woff=woff, &
                                 first=self%ffirst(f,kernel(i)), ntaps=self%fntaps(f,kernel(i)))
         case(21)
            call box_filter_axis(self=self, input=self%work_b_gpu, output=self%work_a_gpu, axis=axis(i), w=self%fw_gpu, &
                                 woff=woff, first=self%ffirst(f,kernel(i)), ntaps=self%fntaps(f,kernel(i)))
         case default
            call mpih%error_stop(msg=': factorized_passes: invalid buffers')
         endselect
         cur = dst
      enddo
   enddo
   if (cur /= last) then
      ! the last pass landed in the other work buffer (the input was already in last): copy
      select case(10_I4P*cur + last)
      case(12) ; call copy_work(input=self%work_a_gpu, output=self%work_b_gpu)
      case(21) ; call copy_work(input=self%work_b_gpu, output=self%work_a_gpu)
      case default ; call mpih%error_stop(msg=': factorized_passes: invalid output buffer')
      endselect
   endif
   contains
      subroutine copy_work(input, output)
      !< output = input on the virtual block.
      real(R8P), intent(in)    :: input(1:,1:,1:,1:)  !< Input [nb,ni,nj,nk].
      real(R8P), intent(inout) :: output(1:,1:,1:,1:) !< Output [nb,ni,nj,nk].
      integer(I4P)             :: b, i, j, k, ni, nj, nk, nbl

      ni = self%ni ; nj = self%nj ; nk = self%nk ; nbl = self%blocks_number
      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(input,output)
      !$omp OMPLOOP collapse(4) DEVICEPTR(input,output)
      do k=1, nk
      do j=1, nj
      do i=1, ni
      do b=1, nbl
         output(b,i,j,k) = input(b,i,j,k)
      enddo
      enddo
      enddo
      enddo
      endsubroutine copy_work
   endsubroutine factorized_passes

   subroutine transposed_filter_axis(self, input, output, axis)
   !< Transpose of filter_axis with the coherent gather kernel: output_m = sum_s p(s) input_{m-s}, zero extension (circular
   !< along a periodic axis). CPU twin: transposed_filter_axis of prism_pic_object.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self              !< Conserving current object.
   real(R8P),                              intent(in)    :: input(1:,1:,1:,1:)  !< Input [nb,ni,nj,nk].
   real(R8P),                              intent(inout) :: output(1:,1:,1:,1:) !< Output [nb,ni,nj,nk].
   integer(I4P),                           intent(in)    :: axis              !< Filter axis.
   real(R8P), pointer                                    :: p(:)
   real(R8P)                                             :: acc, sgn
   integer(I4P)                                          :: b, i, j, k, s, ii, jj, kk, ni, nj, nk, nbl, radius
   logical                                               :: per, olo, ohi

   ni = self%ni ; nj = self%nj ; nk = self%nk ; nbl = self%blocks_number ; radius = self%gradius
   per = self%is_periodic(axis)
   olo = self%is_absorbing(2*axis-1) ; ohi = self%is_absorbing(2*axis)
   p => self%gp_gpu
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(input,output,p) firstprivate(axis,radius,per,olo,ohi) &
   !$acc& private(acc,ii,jj,kk,sgn)
   !$omp OMPLOOP collapse(4) DEVICEPTR(input,output,p) firstprivate(axis,radius,per,olo,ohi) private(acc,ii,jj,kk,sgn)
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, nbl
      acc = 0._R8P
      !$acc loop seq
      do s=-radius, radius
         ii = i ; jj = j ; kk = k
         if (axis == 1) ii = i - s
         if (axis == 2) jj = j - s
         if (axis == 3) kk = k - s
         ! circular along a periodic axis
         if (per .and. axis == 1) ii = modulo(ii-1, ni) + 1
         if (per .and. axis == 2) jj = modulo(jj-1, nj) + 1
         if (per .and. axis == 3) kk = modulo(kk-1, nk) + 1
         ! odd mirror across an absorbing face: the transpose of the odd closure of the charge deposit
         sgn = 1._R8P
         if (olo .or. ohi) call odd_mirror_dev(axis, ni, nj, nk, olo, ohi, ii, jj, kk, sgn)
         if (ii < 1 .or. ii > ni .or. jj < 1 .or. jj > nj .or. kk < 1 .or. kk > nk) cycle
         acc = acc + sgn*p(s+8)*input(b,ii,jj,kk)
      enddo
      output(b,i,j,k) = acc
   enddo
   enddo
   enddo
   enddo
   endsubroutine transposed_filter_axis

   ! per-block path (issue #112, M3 F3)
   subroutine prepare_blocks(self, maps, tree, grid)
   !< Build the ghost maps of the filter passes of the per-block path: for every axis and pass width w, the realm's ghost
   !< maps restricted to the face ghosts of that axis within w cells of the block (transverse interior only: a pass is
   !< one-dimensional), and the active list the passes run on. Only the ghosts of the active blocks are kept (issue #112
   !< A1, update_active_blocks; every block before the first active set). Rebuilt after every change of the realm's ghost
   !< maps, of the local blocks or of the active set. Collective: every rank takes the same decision (the maps build, the
   !< geometry and the active lattice are the same on all of them). Each pass set (the current, the charge, the gathered
   !< field) has its own maps, restricted from ghost maps built for its variables alone (issue #112 B1): an exchange
   !< moves 3, 1 or 6 variables, not every variable of q.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self !< Conserving current object.
   type(maps_object),                      intent(in)    :: maps !< The realm's ghost maps.
   type(tree_object),                      intent(in)    :: tree !< The realm's tree (the ghost maps of the pass sets).
   type(grid_object),                      intent(in)    :: grid !< The realm's grid.
   logical, allocatable                                  :: active(:)
   integer(I4P), allocatable                             :: act(:)
   integer(I4P)                                          :: b, k, ni, nj, nk, ngc, nbl

   if (.not.self%blocks) return
   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; ngc = self%ngc ; nbl = self%bblocks
   ! the ghosts the coherent gather reads: the base shape (support radius) of a particle up to one cell outside its block
   ! (faces, edges and corners); every ghost when that is all of them
   if (self%coherent) then
      self%gdepth = support_radius(self) + 1_I4P
      if (self%gdepth >= ngc) self%gdepth = 0_I4P
   endif
   if ((.not.self%act_stale) .and. self%act_build == maps%ghost_maps_build) return
   ! the active local blocks
   allocate(active(1:max(1_I4P,nbl)), act(1:max(1_I4P,nbl)))
   active = .false. ; act = 0_I4P ; self%nact = 0_I4P
   do b=1, nbl
      active(b) = .true.
      if (allocated(self%lat_active)) active(b) = self%lat_active(self%off_host(b,1)/ni, self%off_host(b,2)/nj, &
                                                                  self%off_host(b,3)/nk)
      if (active(b)) then
         self%nact = self%nact + 1_I4P
         act(self%nact) = b
      endif
   enddo
   call dev_assign_to_device(src=act, dst=self%act_gpu)
   if (allocated(self%lat_active)) &
      call mpih%print_message('per-block PIC path: '//trim(str(self%nact,.true.))//' of '//trim(str(nbl,.true.))// &
                              ' local blocks active ('//trim(str(count(self%lat_active),.true.))//' of '//      &
                              trim(str(size(self%lat_active),.true.))//' in the domain, reach '//              &
                              trim(str(self%active_reach(),.true.))//' cells)')
   do k=1, PASS_SETS
      if (k == PASS_SET_GQ .and. .not.self%coherent) cycle
      call self%build_pass_set(maps=maps, tree=tree, grid=grid, set=k, active=active)
   enddo
   self%act_build = maps%ghost_maps_build
   self%act_stale = .false.
   endsubroutine prepare_blocks

   subroutine build_pass_set(self, maps, tree, grid, set, active)
   !< The restricted ghost maps of one pass set (issue #112 B1): ghost maps of the realm's blocks built for the set's
   !< variables alone (PASS_SET_NV, a local maps object freed on return), restricted for every axis and width the set's
   !< passes read to the face ghosts of the active blocks (and, for the gathered field, to the ghosts the gather reads).
   !< Collective.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(maps_object),                      intent(in)    :: maps      !< The realm's ghost maps (seam settings).
   type(tree_object),                      intent(in)    :: tree      !< The realm's tree.
   type(grid_object),                      intent(in)    :: grid      !< The realm's grid.
   integer(I4P),                           intent(in)    :: set       !< Pass set.
   logical,                                intent(in)    :: active(1:) !< Active local blocks.
   type(maps_object)                                     :: sub       !< Ghost maps of the set's variables.
   logical, allocatable                                  :: keep(:,:,:,:)
   logical                                               :: need(MAX_PASS_WIDTH)
   integer(I4P)                                          :: a, b, w, k, f, p, ni, nj, nk, ngc, nbl

   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; ngc = self%ngc ; nbl = self%bblocks
   ! the arrays of maps_object%initialize the ghost maps need, not its block-migration maps (make_comm_local_maps reads
   ! node%myrank_new, which a restart does not restore: the heap was corrupted on the first step after a restart)
   p = mpih%procs_number
   allocate(sub%comm_map_n_send_ghost(0:p-1), sub%comm_map_n_recv_ghost(0:p-1))
   allocate(sub%comm_map_send_ptr_ghost(0:p), sub%comm_map_recv_ptr_ghost(0:p))
   sub%comm_map_n_send_ghost = 0_I4P ; sub%comm_map_n_recv_ghost = 0_I4P
   sub%comm_map_send_ptr_ghost = 0_I4P ; sub%comm_map_recv_ptr_ghost = 0_I4P
   sub%refine_ratio     = maps%refine_ratio
   sub%seam_ghost_fill  = maps%seam_ghost_fill
   sub%seam_restriction = maps%seam_restriction
   sub%seam_density_var = 0_I4P ! no density among the set's variables (and no 2:1 face on this path)
   call sub%make_comm_local_maps_ghost(tree=tree, grid=grid, nv=PASS_SET_NV(set))
   ! the widths the set's passes read: P and Q (current), P (charge), P^T (gathered field)
   need = .false.
   do k=1, 3
      if (set == PASS_SET_J   .and. k == 3_I4P) cycle
      if (set == PASS_SET_RHO .and. k /= 1_I4P) cycle
      if (set == PASS_SET_GQ  .and. k /= 3_I4P) cycle
      do f=1, self%fnf(k)
         need(self%pass_width(kernel=k, f=f)) = .true.
      enddo
   enddo
   do w=1, MAX_PASS_WIDTH
      if (.not.need(w)) cycle
      do a=1, 3
         allocate(keep(1:max(1_I4P,nbl), 1-ngc:ni+ngc, 1-ngc:nj+ngc, 1-ngc:nk+ngc), source=.false.)
         select case(a)
         case(1)
            keep(1:nbl,1-w:0,1:nj,1:nk) = .true. ; keep(1:nbl,ni+1:ni+w,1:nj,1:nk) = .true.
         case(2)
            keep(1:nbl,1:ni,1-w:0,1:nk) = .true. ; keep(1:nbl,1:ni,nj+1:nj+w,1:nk) = .true.
         case default
            keep(1:nbl,1:ni,1:nj,1-w:0) = .true. ; keep(1:nbl,1:ni,1:nj,nk+1:nk+w) = .true.
         endselect
         do b=1, nbl
            if (.not.active(b)) keep(b,:,:,:) = .false.
         enddo
         call self%pmaps(a,w,set)%make_restricted_ghost_maps(parent=sub, ngc=ngc, keep=keep)
         call self%pmaps_fnl(a,w,set)%copy_cpu_gpu(maps=self%pmaps(a,w,set), nijk=[ni, nj, nk], ngc=ngc)
         deallocate(keep)
      enddo
   enddo
   ! the ghosts of gq the gather reads: gdepth deep (faces, edges and corners), every ghost when gdepth = 0
   if (set == PASS_SET_GQ) then
      w = self%gdepth ; if (w == 0_I4P) w = ngc
      allocate(keep(1:max(1_I4P,nbl), 1-ngc:ni+ngc, 1-ngc:nj+ngc, 1-ngc:nk+ngc), source=.false.)
      keep(1:nbl,1-w:ni+w,1-w:nj+w,1-w:nk+w) = .true.
      keep(1:nbl,1:ni,1:nj,1:nk) = .false.
      do b=1, nbl
         if (.not.active(b)) keep(b,:,:,:) = .false.
      enddo
      call self%gmaps%make_restricted_ghost_maps(parent=sub, ngc=ngc, keep=keep)
      call self%gmaps_fnl%copy_cpu_gpu(maps=self%gmaps, nijk=[ni, nj, nk], ngc=ngc)
      deallocate(keep)
   endif
   endsubroutine build_pass_set

   subroutine update_active_blocks(self, pic_fnl, np, with_coils, coil_cells)
   !< The active set of the per-block path (issue #112 A1): the blocks within active_reach cells of a block that holds a
   !< particle, on the block lattice of the virtual block (periodic axes wrapped), over all the ranks. Outside it the
   !< matched current and charge are zero (the deposit spills ngc cells beyond the particle's block, every pass spreads
   !< by its width) and the gather does not read the filtered field (a pass fed by an unfiltered inactive neighbour is
   !< wrong at most its width inside the active set, the passes together at most the reach): the passes and their
   !< exchanges on the active blocks alone give the same values, bit for bit. Called once per step, before the first
   !< gather, with the particle-cell map of the step start; the restricted maps are rebuilt (prepare_blocks) only when the
   !< set changes. Collective.
   !<
   !< Issue #112 A4: with coils (with_coils, the same on every rank) the same reduction also gathers the lattice slots of
   !< the interior coil support cells of every rank (coil_cells, local (b,i,j,k), empty on a rank without any), so that
   !< coil_overlap_possible tells without a collective of its own whether a deposit can reach the support.
   class(prism_fnl_pic_conserving_object), intent(inout)        :: self            !< Conserving current object.
   type(prism_fnl_pic_object),             intent(in)           :: pic_fnl         !< Device PIC helper (the map).
   integer(I4P),                           intent(in)           :: np              !< Particles.
   logical,                                intent(in), optional :: with_coils      !< Coils in the run (every rank).
   integer(I4P),                           intent(in), optional :: coil_cells(:,:) !< Interior support cells [4,n].
   integer(I4P), allocatable                             :: flag(:)
   logical,      allocatable                             :: occ(:,:,:), need(:,:,:), red(:,:,:,:)
   logical                                               :: coils
   integer(I4P)                                          :: c
   integer(I4P), pointer                                 :: bf(:), owner(:,:)
   integer(I4P)                                          :: b, p, nbl, d, r(3), nblk(3), bad

   if (.not.self%blocks) return
   nbl = self%bblocks ; nblk = [self%bni, self%bnj, self%bnk]
   if (.not.associated(self%bflag_gpu)) then
      allocate(flag(1:max(1_I4P,self%bnb))) ; flag = 0_I4P
      call dev_assign_to_device(src=flag, dst=self%bflag_gpu)
      deallocate(flag)
   endif
   bf => self%bflag_gpu ; owner => pic_fnl%neighbour_list_gpu
   !$acc parallel loop independent gang vector DEVICEVAR(bf)
   !$omp OMPLOOP DEVICEPTR(bf)
   do b=1, nbl
      bf(b) = 0_I4P
   enddo
   bad = 0_I4P
   if (np > 0_I4P) then
      ! a race of equal values: every writer stores 1
      !$acc parallel loop independent gang vector DEVICEVAR(bf,owner) reduction(+:bad)
      !$omp OMPLOOP DEVICEPTR(bf,owner) reduction(+:bad)
      do p=1, np
         b = owner(p,1)
         if (b >= 1_I4P .and. b <= nbl) then
            bf(b) = 1_I4P
         else
            bad = bad + 1_I4P
         endif
      enddo
   endif
   if (bad > 0_I4P) call mpih%error_stop(msg=': update_active_blocks: '//trim(str(bad,.true.))//' particles without a '// &
                                             'local block in the particle-cell map')
   allocate(flag(1:max(1_I4P,nbl))) ; flag = 0_I4P
   if (nbl > 0_I4P) call dev_memcpy_from_device(dst=flag(1:nbl), src=self%bflag_gpu(1:nbl))
   allocate(occ(0:self%nbs(1)-1,0:self%nbs(2)-1,0:self%nbs(3)-1)) ; occ = .false.
   do b=1, nbl
      if (flag(b) /= 0_I4P) occ(self%off_host(b,1)/nblk(1),self%off_host(b,2)/nblk(2),self%off_host(b,3)/nblk(3)) = .true.
   enddo
   coils = .false. ; if (present(with_coils)) coils = with_coils
   if (coils) then
      ! one reduction for both lattices (#112 A4)
      allocate(red(0:self%nbs(1)-1,0:self%nbs(2)-1,0:self%nbs(3)-1,1:2)) ; red = .false.
      red(:,:,:,1) = occ
      if (present(coil_cells)) then
         do c=1, size(coil_cells, dim=2)
            b = coil_cells(1,c)
            if (b < 1_I4P .or. b > nbl) cycle
            red(self%off_host(b,1)/nblk(1),self%off_host(b,2)/nblk(2),self%off_host(b,3)/nblk(3),2) = .true.
         enddo
      endif
      call MPI_ALLREDUCE(MPI_IN_PLACE, red, size(red), MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, mpih%error)
      occ = red(:,:,:,1)
      self%lat_coil = red(:,:,:,2)
      deallocate(red)
   else
      call MPI_ALLREDUCE(MPI_IN_PLACE, occ, size(occ), MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, mpih%error)
      if (allocated(self%lat_coil)) deallocate(self%lat_coil)
   endif
   ! the reach in blocks along each axis, then the separable box dilation of the occupied slots
   do d=1, 3
      r(d) = (self%active_reach() + nblk(d) - 1_I4P) / nblk(d)
   enddo
   do d=1, 3
      call dilate_axis(occ, d, r(d), self%is_periodic(d), need)
      call move_alloc(need, occ)
   enddo
   if (allocated(self%lat_active)) then
      if (all(occ .eqv. self%lat_active)) return
   endif
   call move_alloc(occ, self%lat_active)
   self%act_stale = .true.
   self%lat_build = self%lat_build + 1_I4P
   contains
      subroutine dilate_axis(a, axis, rad, periodic, o)
      !< o = a dilated by rad slots along axis (wrapped if periodic, clipped otherwise).
      logical,              intent(in)  :: a(0:,0:,0:)  !< Slots.
      integer(I4P),         intent(in)  :: axis         !< Axis.
      integer(I4P),         intent(in)  :: rad          !< Dilation, slots.
      logical,              intent(in)  :: periodic     !< Wrapped axis.
      logical, allocatable, intent(out) :: o(:,:,:)     !< Dilated slots.
      integer(I4P)                      :: i, j, k, t, n, c(3)

      allocate(o(0:ubound(a,1),0:ubound(a,2),0:ubound(a,3))) ; o = .false.
      n = size(a, dim=axis)
      do k=0, ubound(a,3)
      do j=0, ubound(a,2)
      do i=0, ubound(a,1)
         if (.not.a(i,j,k)) cycle
         do t=-min(rad, n-1_I4P), min(rad, n-1_I4P)
            c = [i, j, k]
            c(axis) = c(axis) + t
            if (periodic) then
               c(axis) = modulo(c(axis), n)
            elseif (c(axis) < 0_I4P .or. c(axis) >= n) then
               cycle
            endif
            o(c(1),c(2),c(3)) = .true.
         enddo
      enddo
      enddo
      enddo
      endsubroutine dilate_axis
   endsubroutine update_active_blocks

   function coil_overlap_possible(self) result(possible)
   !< Whether a deposit of this step can put current or charge on the interior coil support (issue #112 A4): the deposits
   !< are exactly zero outside the active slots (update_active_blocks), so only an active slot holding support cells can.
   !< True when unknown (no active set or no coil lattice). The same on every rank: no collective.
   class(prism_fnl_pic_conserving_object), intent(in) :: self     !< Conserving current object.
   logical                                            :: possible !< An active slot holds coil support cells.

   possible = .true.
   if (.not.self%blocks) return
   if (.not.(allocated(self%lat_active) .and. allocated(self%lat_coil))) return
   if (any(shape(self%lat_active) /= shape(self%lat_coil))) return
   possible = any(self%lat_active .and. self%lat_coil)
   endfunction coil_overlap_possible

   function active_reach(self) result(reach)
   !< Cells beyond the block of a particle that its filtered current and charge, and the gather of its fields, reach (issue
   !< #112 A1): the spill of its deposit into the ghosts (ngc), its motion in a step plus the cell outside its block during
   !< the stages (2), and the passes of the filters along an axis (the larger of P, Q and P^T plus the ghosts the gather
   !< reads).
   class(prism_fnl_pic_conserving_object), intent(in) :: self  !< Conserving current object.
   integer(I4P)                                       :: reach !< Cells.
   integer(I4P)                                       :: k, f, s(3)

   s = 0_I4P
   do k=1, 3
      do f=1, self%fnf(k)
         s(k) = s(k) + self%pass_width(kernel=k, f=f)
      enddo
   enddo
   if (self%coherent) s(3) = s(3) + support_radius(self) + 1_I4P
   reach = self%ngc + 2_I4P + maxval(s)
   endfunction active_reach

   pure function pass_width(self, kernel, f) result(w)
   !< Ghost cells a pass reads on either side of a block: pass f of kernel (1 = P, 2 = Q, 3 = the gather P^T).
   class(prism_fnl_pic_conserving_object), intent(in) :: self   !< Conserving current object.
   integer(I4P),                           intent(in) :: kernel !< Kernel.
   integer(I4P),                           intent(in) :: f      !< Pass.
   integer(I4P)                                       :: w      !< Width.

   w = max(1_I4P, -self%ffirst(f,kernel), self%ffirst(f,kernel) + self%fntaps(f,kernel) - 1_I4P)
   endfunction pass_width

   subroutine block_exchange(self, field_fnl, q, axis, w, set)
   !< Refresh the face ghosts of one axis, w cells deep, of the variables of a pass set (the restricted maps of
   !< prepare_blocks): q holds those variables alone (a contiguous section of the field, 3, 1 or 6 variables).
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(field_fnl_object),                 intent(inout) :: field_fnl !< Device field helper.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< The set's
                                                                                                         !< variables.
   integer(I4P),                           intent(in)    :: axis      !< Axis.
   integer(I4P),                           intent(in)    :: w         !< Width.
   integer(I4P),                           intent(in)    :: set       !< Pass set.

   call field_fnl%update_ghost_local_gpu_maps(maps=self%pmaps_fnl(axis,w,set), q_gpu=q)
   call field_fnl%update_ghost_mpi_gpu_maps(maps=self%pmaps_fnl(axis,w,set),                                   &
                                            comm_map_send_ptr_ghost=self%pmaps(axis,w,set)%comm_map_send_ptr_ghost, &
                                            comm_map_recv_ptr_ghost=self%pmaps(axis,w,set)%comm_map_recv_ptr_ghost, &
                                            q_gpu=q)
   endsubroutine block_exchange

   subroutine block_fold(self, field_fnl, maps, q, v_first, v_last)
   !< Fold the deposits that spilled into the ghosts back onto their owner cells, on this rank and across ranks (periodic
   !< images included). The ghosts are left to the exchanges that follow.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(field_fnl_object),                 intent(inout) :: field_fnl !< Device field helper.
   type(maps_object),                      intent(in)    :: maps      !< The realm's ghost maps (CPU segment pointers).
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)    :: v_first   !< First variable.
   integer(I4P),                           intent(in)    :: v_last    !< Last variable.

   call field_fnl%reduce_ghost_local_gpu(q_gpu=q, v_first=v_first, v_last=v_last)
   if (mpih%procs_number > 1_I4P) &
      call field_fnl%reduce_ghost_mpi_gpu(comm_map_send_ptr_ghost=maps%comm_map_send_ptr_ghost, &
                                          comm_map_recv_ptr_ghost=maps%comm_map_recv_ptr_ghost, &
                                          q_gpu=q, v_first=v_first, v_last=v_last)
   endsubroutine block_fold

   subroutine block_pass(self, q, nc, v1, v2, axis, kernel, f, closure, face0)
   !< Pass f of kernel (1 = P, 2 = Q, 3 = the gather P^T, matched_factors) along axis, in place on the variables v1 (and
   !< v2 if nc = 2, or nc > 2 contiguous ones from v1) of q, block by block: one thread per line of a block, output_m =
   !< sum_t w(t) input_{m+first+t} written back on the interior. The inputs come through a sliding window of the last 8
   !< original values (the taps reach at most 7 cells and at least the output cell itself, last tap >= 0, so every input
   !< is read before its cell is overwritten): no private copy of the line. The interface and periodic ghosts are the
   !< exchanged ones (block_exchange before the pass); across a physical face the line is closed as the virtual path
   !< closes it, from the original values next to the face read before the sweep: closure CLOSE_FACES (Q on face fluxes,
   !< face f stored at cell f, face 0 in ghost 0): even mirror of the faces across an absorbing face (f <-> -f,
   !< f <-> 2n-f; ghost 0 holds the flux through the low wall), zero past the other faces; CLOSE_EVEN (Q on centers): even
   !< mirror of the centers (m <-> 1-m, m <-> 2n+1-m) or zero; CLOSE_ODD (P, P^T): odd mirror of the centers or zero.
   !< face0: the pass maps faces to faces, so the flux through an absorbing low wall (ghost 0) is filtered too.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self    !< Conserving current object.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)    :: nc      !< Variables (1, 2 or nc > 2 contiguous from v1).
   integer(I4P),                           intent(in)    :: v1      !< First variable.
   integer(I4P),                           intent(in)    :: v2      !< Second variable (nc = 2).
   integer(I4P),                           intent(in)    :: axis    !< Axis.
   integer(I4P),                           intent(in)    :: kernel  !< Kernel.
   integer(I4P),                           intent(in)    :: f       !< Pass.
   integer(I4P),                           intent(in)    :: closure !< Closure across a physical face (CLOSE_*).
   logical,                                intent(in)    :: face0   !< Filter the low-wall face 0 too.
   real(R8P), pointer                                    :: fw(:)
   integer(I4P), pointer                                 :: off(:,:), act(:)
   real(R8P)                                             :: win(0:7), lo_s(0:7), hi_s(0:7), acc, sg, val
   integer(I4P)                                          :: b, c, t1, t2, m, t, v, n, n1, n2, ng, ngc, nact, woff, first
   integer(I4P)                                          :: ntaps, ii, jj, kk, clo, mm, jin, jsrc, ib
   logical                                               :: per, alo, ahi, lowp, highp

   ! the active blocks only (issue #112 A1): on the others the pass would leave zeros (current, charge) or values the
   ! gather does not read
   ngc = self%ngc ; nact = self%nact
   if (nact <= 0_I4P) return
   select case(axis)
   case(1) ; n = self%bni ; n1 = self%bnj ; n2 = self%bnk ; ng = self%ni
   case(2) ; n = self%bnj ; n1 = self%bni ; n2 = self%bnk ; ng = self%nj
   case default ; n = self%bnk ; n1 = self%bni ; n2 = self%bnj ; ng = self%nk
   endselect
   per = self%is_periodic(axis) ; alo = self%is_absorbing(2*axis-1) ; ahi = self%is_absorbing(2*axis)
   woff = 7_I4P*(f-1_I4P) + 21_I4P*(kernel-1_I4P) + 1_I4P
   first = self%ffirst(f,kernel) ; ntaps = self%fntaps(f,kernel)
   sg = 1._R8P ; if (closure == CLOSE_ODD) sg = -1._R8P
   fw => self%fw_gpu ; off => self%off_gpu ; act => self%act_gpu
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q,fw,off,act) &
   !$acc& firstprivate(nc,v1,v2,axis,n,n1,n2,ng,ngc,woff,first,ntaps,per,alo,ahi,closure,face0,sg) &
   !$acc& private(win,lo_s,hi_s,acc,val,v,m,t,ii,jj,kk,clo,mm,jin,jsrc,lowp,highp,b)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q,fw,off,act) &
   !$omp& firstprivate(nc,v1,v2,axis,n,n1,n2,ng,ngc,woff,first,ntaps,per,alo,ahi,closure,face0,sg) &
   !$omp& private(win,lo_s,hi_s,acc,val,v,m,t,ii,jj,kk,clo,mm,jin,jsrc,lowp,highp,b)
   do c=1, nc
   do t2=1, n2
   do t1=1, n1
   do ib=1, nact
      b = act(ib)
      ! two variables v1, v2, or nc > 2 contiguous ones from v1
      v = v1 ; if (c == 2 .and. nc == 2) v = v2 ; if (nc > 2) v = v1 + c - 1
      lowp  = (.not.per) .and. off(b,axis) == 0_I4P
      highp = (.not.per) .and. off(b,axis) + n == ng
      ! the original values the closures mirror: lo_s(k) = input at cell k (0: ghost 0, the low-wall flux), hi_s(k) =
      ! input at cell n-k, read before any output is written
      !$acc loop seq
      do mm=0, 7
         lo_s(mm) = 0._R8P ; hi_s(mm) = 0._R8P
         if (lowp .and. mm <= n) then
            call line_cell(axis, mm, t1, t2, ii, jj, kk)
            lo_s(mm) = q(b,ii,jj,kk,v)
         endif
         if (highp .and. mm < n) then
            call line_cell(axis, n-mm, t1, t2, ii, jj, kk)
            hi_s(mm) = q(b,ii,jj,kk,v)
         endif
      enddo
      clo = 1_I4P ; if (face0 .and. lowp .and. alo) clo = 0_I4P
      ! the window holds the inputs clo+first .. m+first+ntaps-1 (by cell modulo 8)
      !$acc loop seq
      do jin=clo+first, n+first+ntaps-1
         ! the input at cell jin: interior or exchanged ghost from q, closed values beyond a physical face
         if (lowp .and. jin < 1_I4P) then
            val = 0._R8P
            if (closure == CLOSE_FACES) then
               ! faces: ghost 0 is the wall flux (absorbing) or zero; beyond it the even mirror f <-> -f
               if (alo) val = lo_s(min(-jin, 7))
            else
               ! centers: m <-> 1-m
               if (alo) val = sg*lo_s(min(1-jin, 7))
            endif
         elseif (highp .and. jin > n) then
            val = 0._R8P
            if (ahi) then
               if (closure == CLOSE_FACES) then
                  ! faces: f <-> 2n-f, i.e. n+k <-> n-k
                  val = hi_s(min(jin-n, 7))
               else
                  ! centers: n+k <-> n+1-k
                  val = sg*hi_s(min(jin-n-1, 7))
               endif
            endif
         else
            jsrc = jin
            call line_cell(axis, jsrc, t1, t2, ii, jj, kk)
            val = q(b,ii,jj,kk,v)
         endif
         win(modulo(jin, 8_I4P)) = val
         m = jin - first - ntaps + 1_I4P
         if (m >= clo) then
            acc = 0._R8P
            !$acc loop seq
            do t=0, ntaps-1
               acc = acc + fw(woff+t)*win(modulo(m+first+t, 8_I4P))
            enddo
            call line_cell(axis, m, t1, t2, ii, jj, kk)
            q(b,ii,jj,kk,v) = acc
         endif
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine block_pass

   subroutine block_filters_current(self, field_fnl, q, var_jx, stage)
   !< Q_d P_e1 P_e2 of the deposited current, on the blocks, as the passes of matched_factors, axis by axis: along each
   !< axis the passes of Q of the component of that axis and of P of the two others share the exchanges (pass f of
   !< both after one refresh of the face ghosts of the axis, as deep as the deeper of the two reads). Separable 1-D
   !< operators along different axes commute, so the order of the axes is free; the flux through an absorbing low wall
   !< enters J_d only when Q along d runs, so it takes on its plane (filter_slots) the transverse P of the axes that run
   !< before d, and the others with the interior.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(field_fnl_object),                 intent(inout) :: field_fnl !< Device field helper.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)    :: var_jx    !< Jx slot in q.
   integer(I4P),                           intent(in)    :: stage     !< Stage slot of the wall fluxes.
   integer(I4P)                                          :: d, a, f, v1, v2, closure, w, n1, n2, ta, tb
   logical                                               :: faces

   do d=1, 3
      if (self%is_absorbing(2*d-1) .and. (.not.self%is_periodic(d))) then
         select case(d)
         case(1) ; ta = 2 ; tb = 3 ; n1 = self%nj ; n2 = self%nk
         case(2) ; ta = 1 ; tb = 3 ; n1 = self%ni ; n2 = self%nk
         case default ; ta = 1 ; tb = 2 ; n1 = self%ni ; n2 = self%nj
         endselect
         ! the transverse axes the sweep below runs before d (ta < tb): along those P reaches the interior of J_d before
         ! Q brings the wall flux in, so the flux takes them here; the later ones it takes with the interior
         call self%filter_slots(dir=d, stage=stage, axis_a=ta, axis_b=tb, n1=n1, n2=n2, axes=count([ta, tb] < d))
         call self%load_wall_fluxes(q=q, var_jx=var_jx, dir=d, stage=stage)
      endif
   enddo
   do a=1, 3
      select case(a)
      case(1) ; v1 = var_jx + 1_I4P ; v2 = var_jx + 2_I4P
      case(2) ; v1 = var_jx         ; v2 = var_jx + 2_I4P
      case default ; v1 = var_jx    ; v2 = var_jx + 1_I4P
      endselect
      faces = .true.
      do f=1, max(self%fnf(1), self%fnf(2))
         w = 0_I4P
         if (f <= self%fnf(2)) w = max(w, self%pass_width(kernel=2_I4P, f=f))
         if (f <= self%fnf(1)) w = max(w, self%pass_width(kernel=1_I4P, f=f))
         call self%block_exchange(field_fnl=field_fnl, q=q(:,:,:,:,var_jx:var_jx+2), axis=a, w=w, set=PASS_SET_J)
         if (f <= self%fnf(2)) then
            closure = CLOSE_EVEN ; if (faces) closure = CLOSE_FACES
            call self%block_pass(q=q, nc=1_I4P, v1=var_jx+a-1_I4P, v2=0_I4P, axis=a, kernel=2_I4P, f=f, &
                                 closure=closure, face0=faces .and. mod(self%fntaps(f,2), 2_I4P) == 1_I4P)
            ! an even number of taps maps the faces to the centers
            if (mod(self%fntaps(f,2), 2_I4P) == 0_I4P) faces = .false.
         endif
         if (f <= self%fnf(1)) &
            call self%block_pass(q=q, nc=2_I4P, v1=v1, v2=v2, axis=a, kernel=1_I4P, f=f, closure=CLOSE_ODD, face0=.false.)
      enddo
   enddo
   endsubroutine block_filters_current

   subroutine load_wall_fluxes(self, q, var_jx, dir, stage)
   !< The flux through the absorbing low wall along dir (the wall slots hb_gpu, summed over the ranks and filtered by the
   !< transverse P in hf_b_gpu, filter_slots) into ghost 0 of the current component dir of the blocks on that wall,
   !< transverse interior cells: Q along dir reads it whenever it runs, before or after the transverse passes.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self   !< Conserving current object.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)    :: var_jx !< Jx slot in q.
   integer(I4P),                           intent(in)    :: dir    !< Direction.
   integer(I4P),                           intent(in)    :: stage  !< Stage slot.
   real(R8P),    pointer                                 :: hb(:,:,:,:)
   integer(I4P), pointer                                 :: off(:,:)
   integer(I4P)                                          :: b, t1, t2, n1, n2, nbl, v, ii, jj, kk, g1, g2

   nbl = self%bblocks ; v = var_jx + dir - 1_I4P
   select case(dir)
   case(1) ; n1 = self%bnj ; n2 = self%bnk
   case(2) ; n1 = self%bni ; n2 = self%bnk
   case default ; n1 = self%bni ; n2 = self%bnj
   endselect
   hb => self%hf_b_gpu ; off => self%off_gpu
   !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(q,hb,off) firstprivate(dir,stage,v) &
   !$acc& private(ii,jj,kk,g1,g2)
   !$omp OMPLOOP collapse(3) DEVICEPTR(q,hb,off) firstprivate(dir,stage,v) private(ii,jj,kk,g1,g2)
   do t2=1, n2
   do t1=1, n1
   do b=1, nbl
      if (off(b,dir) == 0_I4P) then
         ! slot (g1,g2) of the lines along dir: dir 1 (j,k), 2 (i,k), 3 (i,j), global cells
         select case(dir)
         case(1) ; ii = 0  ; jj = t1 ; kk = t2 ; g1 = off(b,2) + t1 ; g2 = off(b,3) + t2
         case(2) ; ii = t1 ; jj = 0  ; kk = t2 ; g1 = off(b,1) + t1 ; g2 = off(b,3) + t2
         case default ; ii = t1 ; jj = t2 ; kk = 0 ; g1 = off(b,1) + t1 ; g2 = off(b,2) + t2
         endselect
         q(b,ii,jj,kk,v) = hb(1,g1,g2,1)
      endif
   enddo
   enddo
   enddo
   endsubroutine load_wall_fluxes

   subroutine zero_block_variables(self, q, v_first, v_last)
   !< q(v_first:v_last) = 0 on the blocks, ghosts included.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self    !< Conserving current object.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)    :: v_first !< First variable.
   integer(I4P),                           intent(in)    :: v_last  !< Last variable.
   integer(I4P)                                          :: b, i, j, k, v, ni, nj, nk, ngc, nbl

   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; ngc = self%ngc ; nbl = self%bblocks
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q)
   !$omp OMPLOOP collapse(5) DEVICEPTR(q)
   do v=v_first, v_last
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      q(b,i,j,k,v) = 0._R8P
   enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine zero_block_variables

   subroutine deposit_matched_current_blocks(self, field_fnl, maps, tree, grid, q, var_jx, q_ref, q_to, owner, p_first, &
                                             p_last, dt, stage, linear)
   !< Matched current (totorica, even esirkepov_Q<N>) of the trajectories q_ref -> q_to on the blocks of this rank (issue
   !< #112, M3 F3): each particle deposits its Esirkepov current F_d^E (the per-particle prefix sum of
   !< deposit_matched_current_box) in q(J) of the block that holds it (owner, the particle-cell map), ghosts included, in
   !< the block's cells (global cell - block origin); the ghosts are folded onto their owners (block_fold, periodic images
   !< included), then Q_d P_e1 P_e2 run as passes on the blocks (block_filters_current). Absorbing faces: the cells beyond
   !< a wall are dropped and the flux through a low wall goes to its slot hb_gpu (whole wall, summed over the ranks), as on
   !< the virtual path. A trajectory box that leaves the block and its ghosts stops the run (ERR_BLOCK: the init check
   !< ngc >= support radius + 2 keeps it inside). q(J) receives the filtered stage current (combine_block_current next).
   !< linear = .true.: the t0 current, the dt -> 0 limit of the chord (deposit_matched_current_box linear); q_to not read.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self              !< Conserving current object.
   type(field_fnl_object),                 intent(inout) :: field_fnl         !< Device field helper.
   type(maps_object),                      intent(in)    :: maps              !< The realm's ghost maps.
   type(tree_object),                      intent(in)    :: tree              !< The realm's tree.
   type(grid_object),                      intent(in)    :: grid              !< The realm's grid.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)    :: var_jx            !< Jx slot in q.
   real(R8P),                              intent(in)    :: q_ref(1:,1:)      !< Trajectory start [np,8].
   real(R8P),                              intent(in)    :: q_to(1:,1:)       !< Trajectory end [np,8].
   integer(I4P),                           intent(in)    :: owner(1:,1:)      !< Particle-cell map [np,4]: block first.
   integer(I4P),                           intent(in)    :: p_first           !< First particle.
   integer(I4P),                           intent(in)    :: p_last            !< Last particle.
   real(R8P),                              intent(in)    :: dt                !< Time step.
   integer(I4P),                           intent(in)    :: stage             !< Stage slot of the wall fluxes.
   logical,      optional,                 intent(in)    :: linear            !< The instantaneous current of q_ref.
   real(R8P), pointer                                    :: hb(:,:,:,:,:,:)
   logical                                               :: lin
   integer(I4P), pointer                                 :: off(:,:)
   real(R8P)                                             :: cutoff_limit, sigma, res
   real(R8P)                                             :: e1, e2, e3, d1, d2, d3, s1, s2, s3
   integer(I4P)                                          :: ierr, vj, rad, radius, shp, ni, nj, nk, ngc, bni, bnj, bnk
   logical                                               :: px, py, pz, absorbing
   logical                                               :: al1, al2, al3, ah1, ah2, ah3

   lin = .false. ; if (present(linear)) lin = linear
   vj = var_jx
   call self%prepare_blocks(maps=maps, tree=tree, grid=grid)
   call self%zero_block_variables(q=q, v_first=vj, v_last=vj+2_I4P)
   absorbing = self%absorbing
   if (absorbing) call self%zero_slots(stage=stage)
   al1 = self%is_absorbing(1) ; ah1 = self%is_absorbing(2) ; al2 = self%is_absorbing(3)
   ah2 = self%is_absorbing(4) ; al3 = self%is_absorbing(5) ; ah3 = self%is_absorbing(6)
   ! without absorbing faces no slot is written: any allocated rank-6 array stands for hb_gpu
   hb => self%jh_gpu ; if (absorbing) hb => self%hb_gpu
   off => self%off_gpu
   ni = self%ni ; nj = self%nj ; nk = self%nk ; shp = self%shape ; ngc = self%ngc
   bni = self%bni ; bnj = self%bnj ; bnk = self%bnk
   e1 = self%vemin(1) ; e2 = self%vemin(2) ; e3 = self%vemin(3)
   d1 = self%vdx(1)   ; d2 = self%vdx(2)   ; d3 = self%vdx(3)
   s1 = self%shift(1) ; s2 = self%shift(2) ; s3 = self%shift(3)
   px = self%is_periodic(1) ; py = self%is_periodic(2) ; pz = self%is_periodic(3)
   rad = support_radius(self) ; radius = self%radius
   sigma = self%sigma
   cutoff_limit = self%cutoff_sigma + 64._R8P*epsilon(self%cutoff_sigma)*max(1._R8P, abs(self%cutoff_sigma))
   ierr = 0_I4P ; res = 0._R8P
   if (p_last >= p_first) &
   call current_blocks_particles(ngc=ngc, qf=q, hb=hb, off=off, q_ref=q_ref, q_to=q_to, owner=owner, p_first=p_first, &
                                 p_last=p_last, dt=dt, stage=stage, ni=ni, nj=nj, nk=nk, bni=bni, bnj=bnj, bnk=bnk, &
                                 vj=vj, rad=rad, radius=radius, shp=shp, sigma=sigma, cutoff_limit=cutoff_limit, &
                                 e1=e1, e2=e2, e3=e3, d1=d1, d2=d2, d3=d3, s1=s1, s2=s2, s3=s3, px=px, py=py, pz=pz, &
                                 al1=al1, al2=al2, al3=al3, ah1=ah1, ah2=ah2, ah3=ah3, absorbing=absorbing, &
                                 rmask=self%reflect_mask, wf=self%wall_fold, lin=lin, ierr=ierr, res=res)
   call check_particle_error(ierr)
   self%residual_max = max(self%residual_max, res)
   ! the wall fluxes of all the ranks (a few planes), the ghosts onto their owners, then the filters
   if (absorbing) call self%reduce_wall_fluxes(stage=stage)
   call self%block_fold(field_fnl=field_fnl, maps=maps, q=q, v_first=vj, v_last=vj+2_I4P)
   call self%block_filters_current(field_fnl=field_fnl, q=q, var_jx=vj, stage=stage)
   endsubroutine deposit_matched_current_blocks
   subroutine current_blocks_particles(ngc, qf, hb, off, q_ref, q_to, owner, p_first, p_last, dt, stage, ni, nj, nk, bni, &
                                       bnj, bnk, vj, rad, radius, shp, sigma, cutoff_limit, e1, e2, e3, d1, d2, d3, s1, s2, &
                                       s3, px, py, pz, al1, al2, al3, ah1, ah2, ah3, absorbing, rmask, wf, lin, ierr, res)
   !< The particle kernel of deposit_matched_current_blocks (q dimensioned on an explicit ngc, as the device deposits are).
   !< lin: the t0 current limit (deposit_matched_current_box linear).
   integer(I4P),          intent(in)    :: ngc                                  !< Ghost cells.
   real(R8P),             intent(inout) :: qf(1:,1:,1:,1:,1:)                    !< Field (ghosts at 1..ngc).
   real(R8P), pointer,    intent(inout) :: hb(:,:,:,:,:,:)                      !< Wall slots.
   integer(I4P), pointer, intent(in)    :: off(:,:)                             !< Block origins.
   real(R8P),             intent(in)    :: q_ref(1:,1:), q_to(1:,1:)            !< Trajectories.
   integer(I4P),          intent(in)    :: owner(1:,1:)                         !< Particle-cell map.
   integer(I4P),          intent(in)    :: p_first, p_last, stage, ni, nj, nk, bni, bnj, bnk, vj, rad, radius, shp
   real(R8P),             intent(in)    :: dt, sigma, cutoff_limit, e1, e2, e3, d1, d2, d3, s1, s2, s3
   logical,               intent(in)    :: px, py, pz, al1, al2, al3, ah1, ah2, ah3, absorbing
   integer(I4P),          intent(in)    :: rmask                                !< Faces whose wall can fold (bit f-1).
   integer(I4P),          intent(in)    :: wf(9)                                !< Fold data (wall_fold).
   logical,               intent(in)    :: lin                                  !< The instantaneous current of q_ref.
   integer(I4P),          intent(inout) :: ierr                                 !< Error code.
   real(R8P),             intent(inout) :: res                                  !< Prefix-sum closure residual.
   real(R8P)                            :: wref(MAX_SPAN,3), wto(MAX_SPAN,3), xc(MAX_SPAN)
   real(R8P)                            :: g(0:MAX_SPAN,3)
   real(R8P)                            :: dxyz(3), xr(3), xt(3), emin(3)
   real(R8P)                            :: charge_density, value, w0, dw, dwa, chg
   integer(I4P)                         :: part, d, a, b, m, li, lj, lk, perr, blk
   integer(I4P)                         :: nli, nlj, nlk, ci, cj, ck, ii, jj, kk, wi, wj, wk, kind, t1, t2
   integer(I4P)                         :: o1, o2, o3, l1, l2, l3, vv, bb
   integer(I4P)                         :: cr(3), ct(3), lo(3), hi(3), rr(3), nn(3), last(3), blo(3), bhi(3)
   logical                              :: per(3), lowo(3), higho(3), keep
   real(R8P)                            :: sgn
   integer(I4P)                         :: pm, wsel, frefl, srefl, wl1, wh1, wl2, wh2, wl3, wh3

   wsel = wf(1) ; frefl = wf(2) ; srefl = wf(3) ; wl1 = wf(4) ; wh1 = wf(5) ; wl2 = wf(6) ; wh2 = wf(7)
   wl3 = wf(8) ; wh3 = wf(9)
   !$acc parallel loop gang vector DEVICEVAR(q_ref,q_to,owner,qf,hb,off) &
   !$acc& private(value,w0,dw,dwa,chg,ci,cj,ck,ii,jj,kk,wi,wj,wk,kind,t1,t2,l1,l2,l3,vv,bb,sgn,keep) &
   !$acc& firstprivate(ni,nj,nk,bni,bnj,bnk,ngc,vj,rad,radius,shp,sigma,cutoff_limit,e1,e2,e3,d1,d2,d3,s1,s2,s3,px,py,pz,dt) &
   !$acc& firstprivate(al1,al2,al3,ah1,ah2,ah3,absorbing,stage,lin,rmask,wsel,frefl,srefl,wl1,wh1,wl2,wh2,wl3,wh3) &
   !$acc& private(nn,per,wref,wto,xc,g,dxyz,xr,xt,emin,cr,ct,lo,hi,rr,last,perr,charge_density,lowo,higho,blk,blo,bhi) &
   !$acc& private(a,b,nli,nlj,nlk,o1,o2,o3,pm) reduction(max:ierr,res)
   !$omp OMPLOOP DEVICEPTR(q_ref,q_to,owner,qf,hb,off) &
   !$omp& firstprivate(ni,nj,nk,bni,bnj,bnk,ngc,vj,rad,radius,shp,sigma,cutoff_limit,e1,e2,e3,d1,d2,d3,s1,s2,s3,px,py,pz,dt) &
   !$omp& firstprivate(al1,al2,al3,ah1,ah2,ah3,absorbing,stage,lin,rmask,wsel,frefl,srefl,wl1,wh1,wl2,wh2,wl3,wh3) &
   !$omp& private(nn,per,wref,wto,xc,g,dxyz,xr,xt,emin,cr,ct,lo,hi,rr,last,perr,charge_density,lowo,higho,blk,blo,bhi) &
   !$omp& private(a,b,nli,nlj,nlk,o1,o2,o3,dwa,chg,sgn,keep,pm) reduction(max:ierr,res)
   do part=p_first, p_last
      perr = 0_I4P
      blk = owner(part,1)
      o1 = 0_I4P ; o2 = 0_I4P ; o3 = 0_I4P
      if (blk < 1_I4P) then
         perr = ERR_BLOCK
      else
         o1 = off(blk,1) ; o2 = off(blk,2) ; o3 = off(blk,3)
      endif
      nn(1) = ni ; nn(2) = nj ; nn(3) = nk
      per(1) = px ; per(2) = py ; per(3) = pz
      lowo(1) = al1 ; lowo(2) = al2 ; lowo(3) = al3 ; higho(1) = ah1 ; higho(2) = ah2 ; higho(3) = ah3
      dxyz(1) = d1 ; dxyz(2) = d2 ; dxyz(3) = d3
      emin(1) = e1 ; emin(2) = e2 ; emin(3) = e3
      xr(1) = q_ref(part,1) - s1 ; xr(2) = q_ref(part,2) - s2 ; xr(3) = q_ref(part,3) - s3
      xt(1) = q_to(part,1)  - s1 ; xt(2) = q_to(part,2)  - s2 ; xt(3) = q_to(part,3)  - s3
      if (lin) then
         xt(1) = xr(1) ; xt(2) = xr(2) ; xt(3) = xr(3)
      endif
      pm = 0_I4P
      if (rmask /= 0_I4P) pm = wall_fold_mask(wsel, q_ref(part,7), q_ref(part,PIC_VAR_WALL), rmask, frefl, srefl)
      !$acc loop seq
      do d=1, 3
         cr(d) = ceiling((xr(d) - emin(d)) / dxyz(d), kind=I4P)
         ct(d) = ceiling((xt(d) - emin(d)) / dxyz(d), kind=I4P)
         if (.not.per(d)) then
            if ((min(cr(d),ct(d)) < 1_I4P .and. .not.lowo(d)) .or. (max(cr(d),ct(d)) > nn(d) .and. .not.higho(d))) &
               perr = ERR_OUTSIDE
         endif
      enddo
      if (perr == 0_I4P .and. q_ref(part,7) /= q_to(part,7)) perr = ERR_CHARGE
      if (perr == 0_I4P) then
         !$acc loop seq
         do d=1, 3
            lo(d) = min(cr(d),ct(d)) - rad
            hi(d) = max(cr(d),ct(d)) + rad
            rr(d) = hi(d) - lo(d) + 1_I4P
            if (rr(d) > MAX_SPAN) perr = ERR_SPAN
            if (.not.per(d)) then
               if ((lo(d) <= radius .and. .not.lowo(d)) .or. (nn(d)-hi(d) <= radius .and. .not.higho(d))) perr = ERR_FILTER
            endif
         enddo
         ! the box (faces lo-1..hi along each axis) must lie in the block and its ghosts; beyond an absorbing face its cells
         ! are dropped (the face 0 of a low wall goes to the wall slot), so only the part in the domain counts there
         if (perr == 0_I4P) then
            !$acc loop seq
            do d=1, 3
               blo(d) = lo(d) - 1_I4P ; bhi(d) = hi(d)
               if (.not.per(d)) then
                  if (lowo(d))  blo(d) = max(blo(d), 1_I4P)
                  if (higho(d)) bhi(d) = min(bhi(d), nn(d))
               endif
            enddo
            if (blo(1)-o1 < 1_I4P-ngc .or. bhi(1)-o1 > bni+ngc .or. &
                blo(2)-o2 < 1_I4P-ngc .or. bhi(2)-o2 > bnj+ngc .or. &
                blo(3)-o3 < 1_I4P-ngc .or. bhi(3)-o3 > bnk+ngc) perr = ERR_BLOCK
         endif
      endif
      if (perr == 0_I4P) then
         !$acc loop seq
         do d=1, 3
            !$acc loop seq
            do m=1, rr(d)
               xc(m) = emin(d) + (real(lo(d)+m-1_I4P, R8P) - 0.5_R8P)*dxyz(d)
            enddo
            call shape_weights_dev(shp=shp, filter=.false., sigma=sigma, cutoff_limit=cutoff_limit, &
                                   radius=rad, x=xr(d), ic=cr(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                   w=wref(:,d), perr=perr)
            if (lin) then
               ! wto holds the first-order weight change dt v_d dw_d/dx
               call shape_dweights_dev(shp=shp, filter=.false., sigma=sigma, cutoff_limit=cutoff_limit, &
                                       radius=rad, x=xr(d), ic=cr(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                       w=wref(:,d), dw=wto(:,d), perr=perr)
               !$acc loop seq
               do m=1, rr(d)
                  wto(m,d) = dt*q_ref(part,3+d)*wto(m,d)
               enddo
            else
               call shape_weights_dev(shp=shp, filter=.false., sigma=sigma, cutoff_limit=cutoff_limit, &
                                      radius=rad, x=xt(d), ic=ct(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                      w=wto(:,d), perr=perr)
            endif
         enddo
      endif
      if (perr /= 0_I4P) then
         ierr = max(ierr, perr)
      else
         charge_density = q_ref(part,7) / (d1*d2*d3)
         ! longitudinal factors: face prefix sum of the weight change (faces lo-1..hi, index m = face-(lo-1))
         !$acc loop seq
         do d=1, 3
            g(0,d) = 0._R8P
            last(d) = 0_I4P
            !$acc loop seq
            do m=1, rr(d)
               if (lin) then
                  chg = wto(m,d)
               else
                  chg = wto(m,d) - wref(m,d)
               endif
               g(m,d) = g(m-1,d) - dxyz(d)*charge_density*chg/dt
               if (chg /= 0._R8P) last(d) = m
            enddo
            res = max(res, abs(g(rr(d),d)))
         enddo
         ! Esirkepov current of direction d on faces 1..last-1 (zero past the last weight change, g(0) = 0) times the
         ! transverse weights, one vector lane per face and cell (deposit_matched_current_box)
         !$acc loop seq
         do d=1, 3
            a = 1_I4P + merge(1_I4P, 0_I4P, d == 1_I4P)
            b = 3_I4P - merge(1_I4P, 0_I4P, d == 3_I4P)
            nli = max(0_I4P, last(d) - 1_I4P) ; nlj = rr(a) ; nlk = rr(b)
            !$acc loop seq
            do lk=1, nlk
            do lj=1, nlj
            do li=1, nli
               w0 = wref(lk,b)
               if (lin) then
                  dw = 0._R8P ; dwa = 0._R8P
               else
                  dw = wto(lk,b) - wref(lk,b) ; dwa = wto(lj,a) - wref(lj,a)
               endif
               value = g(li,d)*(wref(lj,a)*(w0 + 0.5_R8P*dw) + dwa*(0.5_R8P*w0 + dw/3._R8P))
               if (value /= 0._R8P) then
                  ci = lo(d) - 1_I4P + li
                  cj = lo(a) + lj - 1_I4P
                  ck = lo(b) + lk - 1_I4P
                  if (d == 1_I4P) then
                     ii = ci ; jj = cj ; kk = ck
                  elseif (d == 2_I4P) then
                     ii = cj ; jj = ci ; kk = ck
                  else
                     ii = cj ; jj = ck ; kk = ci
                  endif
                  ! reflecting faces: the even fold (centers even, the faces along d odd, the face on the wall dropped)
                  keep = .true.
                  if (pm /= 0_I4P) then
                     sgn = 1._R8P
                     call reflect_fold_dev(ii, 1_I4P, d, pm, wl1, wh1, sgn, keep)
                     call reflect_fold_dev(jj, 2_I4P, d, pm, wl2, wh2, sgn, keep)
                     call reflect_fold_dev(kk, 3_I4P, d, pm, wl3, wh3, sgn, keep)
                     value = sgn*value
                  endif
                  ! the domain test on the cells wrapped along the periodic axes; the block cell from the unwrapped ones
                  ! (beyond a periodic face the deposit lands in the ghosts, folded onto the periodic image)
                  wi = ii ; wj = jj ; wk = kk
                  if (px) wi = modulo(wi-1_I4P, ni) + 1_I4P
                  if (py) wj = modulo(wj-1_I4P, nj) + 1_I4P
                  if (pz) wk = modulo(wk-1_I4P, nk) + 1_I4P
                  ! 1 in the domain; 2 the face 0 of the low wall along d (its slot); 0 dropped (beyond an absorbing face)
                  kind = 1_I4P
                  if (wi < 1_I4P .or. wi > ni .or. wj < 1_I4P .or. wj > nj .or. wk < 1_I4P .or. wk > nk) kind = 0_I4P
                  if (absorbing .and. ci == 0_I4P .and. lowo(d)) then
                     if (d == 1_I4P) then
                        t1 = wj ; t2 = wk
                     elseif (d == 2_I4P) then
                        t1 = wi ; t2 = wk
                     else
                        t1 = wi ; t2 = wj
                     endif
                     if (t1 >= 1_I4P .and. t1 <= nn(a) .and. t2 >= 1_I4P .and. t2 <= nn(b)) kind = 2_I4P
                  endif
                  if (.not.keep) kind = 0_I4P
                  ! the block cell, shifted by ngc (q is 1-based here)
                  bb = owner(part,1)
                  l1 = ii - off(bb,1) + ngc ; l2 = jj - off(bb,2) + ngc ; l3 = kk - off(bb,3) + ngc
                  vv = vj + d - 1_I4P
                  if (kind == 1_I4P) then
                     !$acc atomic update
                     !$omp atomic update
                     qf(bb,l1,l2,l3,vv) = qf(bb,l1,l2,l3,vv) + value
                  elseif (kind == 2_I4P) then
                     !$acc atomic update
                     !$omp atomic update
                     hb(1,t1,t2,1,d,stage) = hb(1,t1,t2,1,d,stage) + value
                  endif
               endif
            enddo
            enddo
            enddo
         enddo
      endif
   enddo
   endsubroutine current_blocks_particles


   subroutine combine_block_current(self, st, s, q, var_jx)
   !< The stage current of the per-block path: q(J) (the filtered current of the trajectories from the step start) <-
   !< J_s = (H_s - sum_{r<s} a(s+1,r) J_r) / a(s+1,s), as combine_stage_source, on the block interiors; J_s is kept in
   !< jh_gpu(s) for the later stages and the end of the step.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self   !< Conserving current object.
   type(stepper),                          intent(in)    :: st     !< The field's stepper.
   integer(I4P),                           intent(in)    :: s      !< Current stage.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)    :: var_jx !< Jx slot in q.
   type(box)                                             :: bx
   real(R8P), pointer                                    :: jh(:,:,:,:,:,:), jhs(:,:,:,:,:)
   integer(I4P)                                          :: b, i, j, k, d, ni, nj, nk, nbl, vj

   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; nbl = self%bblocks ; vj = var_jx
   jh => self%jh_gpu ; jhs => self%jhs_gpu
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,jh) firstprivate(vj,s)
   !$omp OMPLOOP collapse(5) DEVICEPTR(q,jh) firstprivate(vj,s)
   do d=1, 3
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, nbl
      jh(b,i,j,k,d,s) = q(b,i,j,k,vj+d-1)
   enddo
   enddo
   enddo
   enddo
   enddo
   bx = box_interior(lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=[nbl, ni, nj, nk, 3_I4P], ngc=0_I4P, components=.true.)
   call st%stage_current(s, bx, self%jh_gpu(:,:,:,:,:,s), self%jh_gpu, self%jhs_gpu)
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,jh,jhs) firstprivate(vj,s)
   !$omp OMPLOOP collapse(5) DEVICEPTR(q,jh,jhs) firstprivate(vj,s)
   do d=1, 3
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, nbl
      jh(b,i,j,k,d,s) = jhs(b,i,j,k,d)
      q(b,i,j,k,vj+d-1) = jhs(b,i,j,k,d)
   enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine combine_block_current

   subroutine store_block_current(self, field_fnl, maps, q, var_jx, s_hist, exchange)
   !< The ghosts of the current of the per-block path, as store_box_current writes them: interface and periodic ghosts
   !< exchanged, across a physical face the normal component mirrored (odd; even across an absorbing face) and the
   !< tangential ones zero. With s_hist, the interior first takes the stage current J_s_hist (the end of the step).
   class(prism_fnl_pic_conserving_object), intent(inout)        :: self      !< Conserving current object.
   type(field_fnl_object),                 intent(inout)        :: field_fnl !< Device field helper.
   type(maps_object),                      intent(in)           :: maps      !< The realm's ghost maps.
   real(R8P),                              intent(inout)        :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)           :: var_jx    !< Jx slot in q.
   integer(I4P),                           intent(in), optional :: s_hist    !< Stage current to store first.
   logical,                                intent(in), optional :: exchange  !< Exchange the ghosts (default); without, only
                                                                             !< the physical ghosts (an RK stage: its
                                                                             !< readers take J pointwise, the next stage
                                                                             !< exchanges every ghost first).
   real(R8P),    pointer                                        :: jh(:,:,:,:,:,:)
   integer(I4P), pointer                                        :: off(:,:)
   integer(I4P)                                                 :: b, i, j, k, d, ni, nj, nk, ngc, nbl, vj, s, nx, ny, nz
   integer(I4P)                                                 :: ci, cj, ck
   logical                                                      :: xl, xh, yl, yh, zl, zh, zero, negate, out, exchange_
   logical                                                      :: al1, al2, al3, ah1, ah2, ah3, px, py, pz
   real(R8P)                                                    :: val

   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; ngc = self%ngc ; nbl = self%bblocks ; vj = var_jx
   nx = self%ni ; ny = self%nj ; nz = self%nk
   if (present(s_hist)) then
      jh => self%jh_gpu ; s = s_hist
      !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,jh) firstprivate(vj,s)
      !$omp OMPLOOP collapse(5) DEVICEPTR(q,jh) firstprivate(vj,s)
      do d=1, 3
      do k=1, nk
      do j=1, nj
      do i=1, ni
      do b=1, nbl
         q(b,i,j,k,vj+d-1) = jh(b,i,j,k,d,s)
      enddo
      enddo
      enddo
      enddo
      enddo
   endif
   exchange_ = .true. ; if (present(exchange)) exchange_ = exchange
   if (exchange_) then
      call field_fnl%update_ghost_local_gpu(q_gpu=q, seam_guard=.false.)
      call field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=maps%comm_map_send_ptr_ghost, &
                                          comm_map_recv_ptr_ghost=maps%comm_map_recv_ptr_ghost, q_gpu=q, seam_guard=.false.)
   endif
   al1 = self%is_absorbing(1) ; ah1 = self%is_absorbing(2) ; al2 = self%is_absorbing(3)
   ah2 = self%is_absorbing(4) ; al3 = self%is_absorbing(5) ; ah3 = self%is_absorbing(6)
   px = self%is_periodic(1) ; py = self%is_periodic(2) ; pz = self%is_periodic(3)
   off => self%off_gpu
   ! the cells read are inside the block along every physical axis, the cells written outside along one at least
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,off) &
   !$acc& firstprivate(vj,ni,nj,nk,nx,ny,nz,al1,al2,al3,ah1,ah2,ah3,px,py,pz) &
   !$acc& private(ci,cj,ck,zero,negate,out,val,xl,xh,yl,yh,zl,zh)
   !$omp OMPLOOP collapse(5) DEVICEPTR(q,off) firstprivate(vj,ni,nj,nk,nx,ny,nz,al1,al2,al3,ah1,ah2,ah3,px,py,pz) &
   !$omp& private(ci,cj,ck,zero,negate,out,val,xl,xh,yl,yh,zl,zh)
   do d=1, 3
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      xl = (.not.px) .and. off(b,1) == 0 .and. i < 1
      xh = (.not.px) .and. off(b,1) + ni == nx .and. i > ni
      yl = (.not.py) .and. off(b,2) == 0 .and. j < 1
      yh = (.not.py) .and. off(b,2) + nj == ny .and. j > nj
      zl = (.not.pz) .and. off(b,3) == 0 .and. k < 1
      zh = (.not.pz) .and. off(b,3) + nk == nz .and. k > nk
      out = xl .or. xh .or. yl .or. yh .or. zl .or. zh
      if (out) then
         ci = i ; cj = j ; ck = k ; zero = .false. ; negate = .false.
         if (xl .or. xh) then
            if (d == 1) then
               if (xl) then ; negate = negate .neqv. (.not.al1) ; ci = 1 - i
               else         ; negate = negate .neqv. (.not.ah1) ; ci = 2*ni + 1 - i ; endif
            else
               zero = .true.
            endif
         endif
         if (yl .or. yh) then
            if (d == 2) then
               if (yl) then ; negate = negate .neqv. (.not.al2) ; cj = 1 - j
               else         ; negate = negate .neqv. (.not.ah2) ; cj = 2*nj + 1 - j ; endif
            else
               zero = .true.
            endif
         endif
         if (zl .or. zh) then
            if (d == 3) then
               if (zl) then ; negate = negate .neqv. (.not.al3) ; ck = 1 - k
               else         ; negate = negate .neqv. (.not.ah3) ; ck = 2*nk + 1 - k ; endif
            else
               zero = .true.
            endif
         endif
         val = 0._R8P
         if (.not.zero) val = q(b,ci,cj,ck,vj+d-1)
         if (negate) val = -val
         q(b,i,j,k,vj+d-1) = val
      endif
   enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine store_block_current

   subroutine deposit_matched_charge_blocks(self, field_fnl, maps, tree, grid, pic_fnl, q, nv)
   !< Matched charge rho = P S rho^P on the blocks of this rank (issue #112, M3 F3c): each particle deposits its base shape
   !< in q(rho) of the block that holds it (the particle-cell map, current), ghosts included; the ghosts are folded onto
   !< their owners (periodic images included), P runs along every axis as the passes of matched_factors (odd mirror across
   !< an absorbing face, zero across the other physical faces), then the ghosts are written as deposit_matched_charge_box
   !< writes them (exchanged, physical ghosts 0). Absorbing faces: the weights beyond the wall are dropped.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(field_fnl_object),                 intent(inout) :: field_fnl !< Device field helper.
   type(maps_object),                      intent(in)    :: maps      !< The realm's ghost maps.
   type(tree_object),                      intent(in)    :: tree      !< The realm's tree.
   type(grid_object),                      intent(in)    :: grid      !< The realm's grid.
   type(prism_fnl_pic_object),             intent(inout) :: pic_fnl   !< Device PIC helper.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)    :: nv        !< Charge density slot.
   real(R8P),    pointer                                 :: q_pic(:,:)
   integer(I4P), pointer                                 :: owner(:,:), off(:,:)
   real(R8P)                                             :: cutoff_limit, sigma, e1, e2, e3, d1, d2, d3
   integer(I4P)                                          :: ierr, np, a, f, rad, radius, shp, ngc

   np = self%particle_number ; ngc = self%ngc
   call self%prepare_blocks(maps=maps, tree=tree, grid=grid)
   call self%zero_block_variables(q=q, v_first=nv, v_last=nv)
   e1 = self%vemin(1) ; e2 = self%vemin(2) ; e3 = self%vemin(3)
   d1 = self%vdx(1)   ; d2 = self%vdx(2)   ; d3 = self%vdx(3)
   rad = support_radius(self) ; radius = self%radius ; shp = self%shape ; sigma = self%sigma
   cutoff_limit = self%cutoff_sigma + 64._R8P*epsilon(self%cutoff_sigma)*max(1._R8P, abs(self%cutoff_sigma))
   ierr = 0_I4P
   if (np > 0_I4P) then
      q_pic => pic_fnl%q_pic_gpu ; owner => pic_fnl%neighbour_list_gpu ; off => self%off_gpu
      call charge_blocks_particles(ngc=ngc, qf=q, off=off, q_pic=q_pic, owner=owner, np=np, nv=nv,                  &
                                   ni=self%ni, nj=self%nj, nk=self%nk, bni=self%bni, bnj=self%bnj, bnk=self%bnk,   &
                                   rad=rad, radius=radius, shp=shp, sigma=sigma, cutoff_limit=cutoff_limit,          &
                                   e1=e1, e2=e2, e3=e3, d1=d1, d2=d2, d3=d3, per=self%is_periodic,                  &
                                   absorbing=self%is_absorbing, rmask=self%reflect_mask, wf=self%wall_fold, ierr=ierr)
   endif
   call check_particle_error(ierr)
   call self%block_fold(field_fnl=field_fnl, maps=maps, q=q, v_first=nv, v_last=nv)
   do a=1, 3
      do f=1, self%fnf(1)
         call self%block_exchange(field_fnl=field_fnl, q=q(:,:,:,:,nv:nv), axis=a, w=self%pass_width(kernel=1_I4P, f=f), &
                                  set=PASS_SET_RHO)
         call self%block_pass(q=q, nc=1_I4P, v1=nv, v2=0_I4P, axis=a, kernel=1_I4P, f=f, closure=CLOSE_ODD, face0=.false.)
      enddo
   enddo
   call self%store_block_ghosts(field_fnl=field_fnl, maps=maps, q=q, v=nv)
   endsubroutine deposit_matched_charge_blocks

   subroutine charge_blocks_particles(ngc, qf, off, q_pic, owner, np, nv, ni, nj, nk, bni, bnj, bnk, rad, radius, shp, &
                                      sigma, cutoff_limit, e1, e2, e3, d1, d2, d3, per, absorbing, rmask, wf, ierr)
   !< The particle kernel of deposit_matched_charge_blocks (q 1-based here, its ghosts at 1..ngc).
   integer(I4P),          intent(in)    :: ngc                   !< Ghost cells.
   real(R8P),             intent(inout) :: qf(1:,1:,1:,1:,1:)    !< Field.
   integer(I4P), pointer, intent(in)    :: off(:,:)              !< Block origins.
   real(R8P),    pointer, intent(in)    :: q_pic(:,:)            !< Particles.
   integer(I4P), pointer, intent(in)    :: owner(:,:)            !< Particle-cell map.
   integer(I4P),          intent(in)    :: np, nv, ni, nj, nk, bni, bnj, bnk, rad, radius, shp
   real(R8P),             intent(in)    :: sigma, cutoff_limit, e1, e2, e3, d1, d2, d3
   logical,               intent(in)    :: per(3), absorbing(6)
   integer(I4P),          intent(in)    :: rmask                 !< Faces whose wall can fold (bit f-1).
   integer(I4P),          intent(in)    :: wf(9)                 !< Fold data (wall_fold).
   integer(I4P),          intent(inout) :: ierr                  !< Error code.
   real(R8P)                            :: w(MAX_SPAN,3), xc(MAX_SPAN), dxyz(3), x(3), emin(3), charge_density, value
   real(R8P)                            :: sgn
   logical                              :: keep
   integer(I4P)                         :: part, d, m, li, lj, lk, perr, ii, jj, kk, wi, wj, wk, bb, l1, l2, l3
   integer(I4P)                         :: ic(3), lo(3), rr(3), nn(3), o(3), blo(3), bhi(3)
   logical                              :: px, py, pz, lowo(3), higho(3), per_(3), al1, al2, al3, ah1, ah2, ah3
   integer(I4P)                         :: pm, wsel, frefl, srefl, wl1, wh1, wl2, wh2, wl3, wh3

   wsel = wf(1) ; frefl = wf(2) ; srefl = wf(3) ; wl1 = wf(4) ; wh1 = wf(5) ; wl2 = wf(6) ; wh2 = wf(7)
   wl3 = wf(8) ; wh3 = wf(9)
   px = per(1) ; py = per(2) ; pz = per(3)
   al1 = absorbing(1) ; ah1 = absorbing(2) ; al2 = absorbing(3) ; ah2 = absorbing(4)
   al3 = absorbing(5) ; ah3 = absorbing(6)
   !$acc parallel loop gang vector DEVICEVAR(qf,off,q_pic,owner) &
   !$acc& private(value,ii,jj,kk,wi,wj,wk,bb,l1,l2,l3,sgn,keep) &
   !$acc& firstprivate(ngc,np,nv,ni,nj,nk,bni,bnj,bnk,rad,radius,shp,sigma,cutoff_limit,e1,e2,e3,d1,d2,d3,px,py,pz) &
   !$acc& firstprivate(al1,al2,al3,ah1,ah2,ah3,rmask,wsel,frefl,srefl,wl1,wh1,wl2,wh2,wl3,wh3) &
   !$acc& private(w,xc,dxyz,x,emin,ic,lo,rr,nn,o,blo,bhi,lowo,higho,per_,perr,charge_density,pm) &
   !$acc& reduction(max:ierr)
   !$omp OMPLOOP DEVICEPTR(qf,off,q_pic,owner) &
   !$omp& firstprivate(ngc,np,nv,ni,nj,nk,bni,bnj,bnk,rad,radius,shp,sigma,cutoff_limit,e1,e2,e3,d1,d2,d3,px,py,pz) &
   !$omp& firstprivate(al1,al2,al3,ah1,ah2,ah3,rmask,wsel,frefl,srefl,wl1,wh1,wl2,wh2,wl3,wh3) &
   !$omp& private(w,xc,dxyz,x,emin,ic,lo,rr,nn,o,blo,bhi,lowo,higho,per_,perr,charge_density,sgn,keep,pm) &
   !$omp& reduction(max:ierr)
   do part=1, np
      perr = 0_I4P
      nn(1) = ni ; nn(2) = nj ; nn(3) = nk
      per_(1) = px ; per_(2) = py ; per_(3) = pz
      lowo(1) = al1 ; lowo(2) = al2 ; lowo(3) = al3 ; higho(1) = ah1 ; higho(2) = ah2 ; higho(3) = ah3
      dxyz(1) = d1 ; dxyz(2) = d2 ; dxyz(3) = d3
      emin(1) = e1 ; emin(2) = e2 ; emin(3) = e3
      x(1) = q_pic(part,1) ; x(2) = q_pic(part,2) ; x(3) = q_pic(part,3)
      pm = 0_I4P
      if (rmask /= 0_I4P) pm = wall_fold_mask(wsel, q_pic(part,7), q_pic(part,PIC_VAR_WALL), rmask, frefl, srefl)
      o = 0_I4P
      if (owner(part,1) < 1_I4P) then
         perr = ERR_BLOCK
      else
         o(1) = off(owner(part,1),1) ; o(2) = off(owner(part,1),2) ; o(3) = off(owner(part,1),3)
      endif
      !$acc loop seq
      do d=1, 3
         ic(d) = ceiling((x(d) - emin(d)) / dxyz(d), kind=I4P)
         lo(d) = ic(d) - rad
         rr(d) = 2_I4P*rad + 1_I4P
         if (.not.per_(d)) then
            if ((lo(d) <= radius .and. .not.lowo(d)) .or. (nn(d)-(ic(d)+rad) <= radius .and. .not.higho(d))) &
               perr = ERR_FILTER
         endif
         ! the support in the block and its ghosts (beyond an absorbing face its weights are dropped)
         blo(d) = lo(d) ; bhi(d) = lo(d) + rr(d) - 1_I4P
         if (.not.per_(d)) then
            if (lowo(d))  blo(d) = max(blo(d), 1_I4P)
            if (higho(d)) bhi(d) = min(bhi(d), nn(d))
         endif
      enddo
      if (perr == 0_I4P) then
         if (blo(1)-o(1) < 1_I4P-ngc .or. bhi(1)-o(1) > bni+ngc .or. blo(2)-o(2) < 1_I4P-ngc .or. &
             bhi(2)-o(2) > bnj+ngc .or. blo(3)-o(3) < 1_I4P-ngc .or. bhi(3)-o(3) > bnk+ngc) perr = ERR_BLOCK
      endif
      if (perr == 0_I4P) then
         !$acc loop seq
         do d=1, 3
            !$acc loop seq
            do m=1, rr(d)
               xc(m) = emin(d) + (real(lo(d)+m-1_I4P, R8P) - 0.5_R8P)*dxyz(d)
            enddo
            call shape_weights_dev(shp=shp, filter=.false., sigma=sigma, cutoff_limit=cutoff_limit, &
                                   radius=rad, x=x(d), ic=ic(d)-lo(d)+1_I4P, span=rr(d), dx=dxyz(d), xc=xc, &
                                   w=w(:,d), perr=perr)
         enddo
      endif
      if (perr /= 0_I4P) then
         ierr = max(ierr, perr)
      else
         charge_density = q_pic(part,7) / (d1*d2*d3)
         !$acc loop seq
         do lk=1, rr(3)
         do lj=1, rr(2)
         do li=1, rr(1)
            value = charge_density*w(li,1)*w(lj,2)*w(lk,3)
            if (value /= 0._R8P) then
               ii = lo(1) + li - 1_I4P ; jj = lo(2) + lj - 1_I4P ; kk = lo(3) + lk - 1_I4P
               if (pm /= 0_I4P) then ! walls reflecting the particle: the even fold of the centers
                  sgn = 1._R8P ; keep = .true.
                  call reflect_fold_dev(ii, 1_I4P, 0_I4P, pm, wl1, wh1, sgn, keep)
                  call reflect_fold_dev(jj, 2_I4P, 0_I4P, pm, wl2, wh2, sgn, keep)
                  call reflect_fold_dev(kk, 3_I4P, 0_I4P, pm, wl3, wh3, sgn, keep)
               endif
               wi = ii ; wj = jj ; wk = kk
               if (px) wi = modulo(wi-1_I4P, ni) + 1_I4P
               if (py) wj = modulo(wj-1_I4P, nj) + 1_I4P
               if (pz) wk = modulo(wk-1_I4P, nk) + 1_I4P
               if (wi >= 1_I4P .and. wi <= ni .and. wj >= 1_I4P .and. wj <= nj .and. wk >= 1_I4P .and. wk <= nk) then
                  bb = owner(part,1)
                  l1 = ii - off(bb,1) + ngc ; l2 = jj - off(bb,2) + ngc ; l3 = kk - off(bb,3) + ngc
                  !$acc atomic update
                  !$omp atomic update
                  qf(bb,l1,l2,l3,nv) = qf(bb,l1,l2,l3,nv) + value
               endif
            endif
         enddo
         enddo
         enddo
      endif
   enddo
   endsubroutine charge_blocks_particles

   subroutine store_block_ghosts(self, field_fnl, maps, q, v, v_last, shallow)
   !< The ghosts of variables v..v_last (v alone by default) of the per-block path: exchanged at the block interfaces and
   !< periodic faces, 0 beyond a physical face (the zero extension of the virtual path).
   class(prism_fnl_pic_conserving_object), intent(inout) :: self      !< Conserving current object.
   type(field_fnl_object),                 intent(inout) :: field_fnl !< Device field helper.
   type(maps_object),                      intent(in)    :: maps      !< The realm's ghost maps.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P),                           intent(in)    :: v         !< First variable.
   integer(I4P), optional,                 intent(in)    :: v_last    !< Last variable.
   logical,      optional,                 intent(in)    :: shallow   !< Exchange only the ghosts the gather reads.
   integer(I4P), pointer                                 :: off(:,:)
   integer(I4P)                                          :: b, i, j, k, c, vl, ni, nj, nk, ngc, nbl, nx, ny, nz
   logical                                               :: px, py, pz, out, shallow_

   ! shallow: the gathered field gq (6 variables) through gmaps (its ghosts the gather reads, every ghost when gdepth = 0)
   shallow_ = .false. ; if (present(shallow)) shallow_ = shallow
   if (shallow_) then
      call field_fnl%update_ghost_local_gpu_maps(maps=self%gmaps_fnl, q_gpu=q)
      call field_fnl%update_ghost_mpi_gpu_maps(maps=self%gmaps_fnl, comm_map_send_ptr_ghost=self%gmaps%comm_map_send_ptr_ghost, &
                                               comm_map_recv_ptr_ghost=self%gmaps%comm_map_recv_ptr_ghost, q_gpu=q)
   else
      call field_fnl%update_ghost_local_gpu(q_gpu=q, seam_guard=.false.)
      call field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=maps%comm_map_send_ptr_ghost, &
                                          comm_map_recv_ptr_ghost=maps%comm_map_recv_ptr_ghost, q_gpu=q, seam_guard=.false.)
   endif
   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; ngc = self%ngc ; nbl = self%bblocks
   nx = self%ni ; ny = self%nj ; nz = self%nk
   px = self%is_periodic(1) ; py = self%is_periodic(2) ; pz = self%is_periodic(3)
   off => self%off_gpu
   vl = v ; if (present(v_last)) vl = v_last
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,off) firstprivate(v,vl,ni,nj,nk,nx,ny,nz,px,py,pz) &
   !$acc& private(out)
   !$omp OMPLOOP collapse(5) DEVICEPTR(q,off) firstprivate(v,vl,ni,nj,nk,nx,ny,nz,px,py,pz) private(out)
   do c=v, vl
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, nbl
      out = ((.not.px) .and. ((off(b,1) == 0 .and. i < 1) .or. (off(b,1) + ni == nx .and. i > ni))) .or. &
            ((.not.py) .and. ((off(b,2) == 0 .and. j < 1) .or. (off(b,2) + nj == ny .and. j > nj))) .or. &
            ((.not.pz) .and. ((off(b,3) == 0 .and. k < 1) .or. (off(b,3) + nk == nz .and. k > nk)))
      if (out) q(b,i,j,k,c) = 0._R8P
   enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine store_block_ghosts

   subroutine coherent_field_weighting_blocks(self, field_fnl, maps, tree, pic_fnl, field, grid, pic_fields_gpu, q, &
                                              q_pic_gpu, nv, b_ext)
   !< Coherent matched gather on the blocks of this rank (issue #112, M3 F3d): E, B of the block interiors copied into gq,
   !< P^T along every axis as the passes of matched_factors (odd mirror across an absorbing face, zero across the other
   !< physical faces), the ghosts of gq written as coherent_field_weighting writes them (exchanged, physical ghosts 0), then
   !< the base shape at the particles. gq has the shape of q (nv variables) so that its ghosts can be exchanged.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self              !< Conserving current object.
   type(field_fnl_object),                 intent(inout) :: field_fnl         !< Device field helper.
   type(maps_object),                      intent(in)    :: maps              !< The realm's ghost maps.
   type(tree_object),                      intent(in)    :: tree              !< The realm's tree.
   type(prism_fnl_pic_object),             intent(inout) :: pic_fnl           !< Device PIC helper.
   type(field_object),                     intent(in)    :: field             !< Host field.
   type(grid_object),                      intent(in)    :: grid              !< Grid.
   real(R8P),                              intent(inout) :: pic_fields_gpu(:,:) !< Fields at the particles [np,6].
   real(R8P),                              intent(in)    :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   real(R8P),                              intent(in)    :: q_pic_gpu(:,:)    !< Gather particles [np,8].
   integer(I4P),                           intent(in)    :: nv                !< Field variables number.
   real(R8P), optional,                    intent(in)    :: b_ext(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
                                                                              !< Split DC coils field [nb,i,j,k,3], added
                                                                              !< to B (interior cells).
   real(R8P),    pointer                                 :: gq(:,:,:,:,:)
   integer(I4P)                                          :: b, i, j, k, v, a, f, ni, nj, nk, nbl
   logical                                               :: old_filter

   if (.not.self%coherent) call mpih%error_stop(msg=': coherent gather kernels not initialized in conserving_fnl')
   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; nbl = self%bblocks
   call self%prepare_blocks(maps=maps, tree=tree, grid=grid)
   gq => self%gq_gpu
   !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,gq)
   !$omp OMPLOOP collapse(5) DEVICEPTR(q,gq)
   do v=1, 6
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, nbl
      gq(b,i,j,k,v) = q(b,i,j,k,v)
   enddo
   enddo
   enddo
   enddo
   enddo
   if (present(b_ext)) then ! the total field: the split DC coils field plus the evolved one
      !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(gq,b_ext)
      !$omp OMPLOOP collapse(5) DEVICEPTR(gq,b_ext)
      do v=1, 3
      do k=1, nk
      do j=1, nj
      do i=1, ni
      do b=1, nbl
         gq(b,i,j,k,3+v) = gq(b,i,j,k,3+v) + b_ext(b,i,j,k,v)
      enddo
      enddo
      enddo
      enddo
      enddo
   endif
   do a=1, 3
      do f=1, self%fnf(3)
         call self%block_exchange(field_fnl=field_fnl, q=self%gq_gpu, axis=a, w=self%pass_width(kernel=3_I4P, f=f), &
                                  set=PASS_SET_GQ)
         call self%block_pass(q=self%gq_gpu, nc=6_I4P, v1=1_I4P, v2=0_I4P, axis=a, kernel=3_I4P, f=f, closure=CLOSE_ODD, &
                              face0=.false.)
      enddo
   enddo
   call self%store_block_ghosts(field_fnl=field_fnl, maps=maps, q=self%gq_gpu, v=1_I4P, v_last=6_I4P, shallow=.true.)
   if (any(self%mirror_sign /= 0._R8P)) call self%mirror_reflecting_ghosts(q=self%gq_gpu)
   old_filter = pic_fnl%filter_deposition
   pic_fnl%filter_deposition = .false.
   call pic_fnl%field_weighting_dev(field_fnl=field_fnl, field=field, grid=grid, pic_fields_gpu=pic_fields_gpu, &
                                    q_gpu=gq, q_pic_gpu=q_pic_gpu, nv=nv)
   pic_fnl%filter_deposition = old_filter
   endsubroutine coherent_field_weighting_blocks

   subroutine mirror_reflecting_ghosts(self, q)
   !< The ghosts of (D, B) (variables 1..6) of the blocks on a reflecting face: the mirror images of the block interior
   !< with the vector parity (mirror_sign), face by face in the order x, y, z, so that edges and corners take the images of
   !< the images (CPU twin: coherent_field_weighting of prism_pic_object). Needs ngc interior cells per block side.
   class(prism_fnl_pic_conserving_object), intent(in)    :: self !< Conserving current object.
   real(R8P),                              intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field.
   integer(I4P), pointer                                 :: off(:,:)
   real(R8P)                                             :: sg(6)
   integer(I4P)                                          :: f, b, g, i, j, k, v, ni, nj, nk, ngc, nbl, nx, ny, nz, axis
   logical                                               :: high

   ni = self%bni ; nj = self%bnj ; nk = self%bnk ; ngc = self%ngc ; nbl = self%bblocks
   nx = self%ni ; ny = self%nj ; nz = self%nk
   if (ngc > min(ni, nj, nk)) call mpih%error_stop(msg=': reflecting PIC walls need ngc interior cells per block side')
   off => self%off_gpu
   do f=1, 6
      if (all(self%mirror_sign(:,f) == 0._R8P)) cycle ! faces whose ghosts hold the mirror images
      sg = self%mirror_sign(:,f) ; axis = (f+1)/2 ; high = mod(f, 2) == 0
      select case(axis)
      case(1)
         !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,off) firstprivate(sg,high,ni,nx)
         !$omp OMPLOOP collapse(5) DEVICEPTR(q,off) firstprivate(sg,high,ni,nx)
         do v=1, 6
         do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
         do g=1, ngc
         do b=1, nbl
            if ((.not.high) .and. off(b,1) == 0) q(b,1-g,j,k,v) = sg(v)*q(b,g,j,k,v)
            if (high .and. off(b,1) + ni == nx) q(b,ni+g,j,k,v) = sg(v)*q(b,ni+1-g,j,k,v)
         enddo
         enddo
         enddo
         enddo
         enddo
      case(2)
         !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,off) firstprivate(sg,high,nj,ny)
         !$omp OMPLOOP collapse(5) DEVICEPTR(q,off) firstprivate(sg,high,nj,ny)
         do v=1, 6
         do k=1-ngc, nk+ngc
         do i=1-ngc, ni+ngc
         do g=1, ngc
         do b=1, nbl
            if ((.not.high) .and. off(b,2) == 0) q(b,i,1-g,k,v) = sg(v)*q(b,i,g,k,v)
            if (high .and. off(b,2) + nj == ny) q(b,i,nj+g,k,v) = sg(v)*q(b,i,nj+1-g,k,v)
         enddo
         enddo
         enddo
         enddo
         enddo
      case default
         !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q,off) firstprivate(sg,high,nk,nz)
         !$omp OMPLOOP collapse(5) DEVICEPTR(q,off) firstprivate(sg,high,nk,nz)
         do v=1, 6
         do j=1-ngc, nj+ngc
         do i=1-ngc, ni+ngc
         do g=1, ngc
         do b=1, nbl
            if ((.not.high) .and. off(b,3) == 0) q(b,i,j,1-g,v) = sg(v)*q(b,i,j,g,v)
            if (high .and. off(b,3) + nk == nz) q(b,i,j,nk+g,v) = sg(v)*q(b,i,j,nk+1-g,v)
         enddo
         enddo
         enddo
         enddo
         enddo
      endselect
   enddo
   endsubroutine mirror_reflecting_ghosts

   subroutine reduce_wall_fluxes(self, stage)
   !< Sum over the ranks the fluxes through the absorbing low walls of a stage (hb_gpu(:,:,:,1,d,stage)), the only planes
   !< of hb_gpu the per-block path writes: packed on the device, summed through the host, unpacked. Collective; no-op on
   !< one rank.
   !<
   !< Issue #112 A4: with an active set only the wall cells of the active slots on the wall are summed (wall_cells_active):
   !< a flux is written by a particle of an occupied block on the wall, and its spill stays within the active slots, so
   !< elsewhere every rank holds zero and so does the sum. No such cell: no collective at all (the active lattice, hence
   !< the decision, is the same on every rank).
   class(prism_fnl_pic_conserving_object), intent(inout) :: self  !< Conserving current object.
   integer(I4P),                           intent(in)    :: stage !< Stage slot.
   real(R8P), pointer                                    :: hb(:,:,:,:,:,:), wb(:,:,:,:)
   integer(I4P), pointer                                 :: widx(:,:)
   integer(I4P)                                          :: d, t1, t2, n1, n2, base, pass, m, nw

   if (mpih%procs_number == 1_I4P) return
   hb => self%hb_gpu ; wb => self%wb_gpu
   if (allocated(self%lat_active)) then
      call self%wall_cells_active
      nw = self%wall_nw
      if (nw == 0_I4P) return
      widx => self%widx_gpu
      !$acc parallel loop independent gang vector DEVICEVAR(hb,wb,widx) firstprivate(stage)
      !$omp OMPLOOP DEVICEPTR(hb,wb,widx) firstprivate(stage)
      do m=1, nw
         wb(1,m,1,1) = hb(1,widx(2,m),widx(3,m),1,widx(1,m),stage)
      enddo
      ! staged through the host as reduce_virtual4, on the first nw packed cells only: a rank-1 section, because the
      ! compilers report the rank-4 one, wb(:,1:nw,:,:), as not contiguous (nw < size(wb,2)) and FUNDAL warns at each copy
      call grow_virtual_host_buffer(n=int(nw, I8P))
      call dev_memcpy_from_device(dst=virtual_host_buffer(1:nw), src=wb(1,1:nw,1,1))
      call MPI_ALLREDUCE(MPI_IN_PLACE, virtual_host_buffer, nw, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      call dev_memcpy_to_device(dst=wb(1,1:nw,1,1), src=virtual_host_buffer(1:nw))
      !$acc parallel loop independent gang vector DEVICEVAR(hb,wb,widx) firstprivate(stage)
      !$omp OMPLOOP DEVICEPTR(hb,wb,widx) firstprivate(stage)
      do m=1, nw
         hb(1,widx(2,m),widx(3,m),1,widx(1,m),stage) = wb(1,m,1,1)
      enddo
      return
   endif
   do pass=1, 2
      base = 0_I4P
      do d=1, 3
         if (.not.(self%is_absorbing(2*d-1) .and. (.not.self%is_periodic(d)))) cycle
         select case(d)
         case(1) ; n1 = self%nj ; n2 = self%nk
         case(2) ; n1 = self%ni ; n2 = self%nk
         case default ; n1 = self%ni ; n2 = self%nj
         endselect
         if (pass == 1) then
            !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(hb,wb) firstprivate(d,stage,n1,base)
            !$omp OMPLOOP collapse(2) DEVICEPTR(hb,wb) firstprivate(d,stage,n1,base)
            do t2=1, n2
            do t1=1, n1
               wb(1,base+t1+(t2-1)*n1,1,1) = hb(1,t1,t2,1,d,stage)
            enddo
            enddo
         else
            !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(hb,wb) firstprivate(d,stage,n1,base)
            !$omp OMPLOOP collapse(2) DEVICEPTR(hb,wb) firstprivate(d,stage,n1,base)
            do t2=1, n2
            do t1=1, n1
               hb(1,t1,t2,1,d,stage) = wb(1,base+t1+(t2-1)*n1,1,1)
            enddo
            enddo
         endif
         base = base + n1*n2
      enddo
      if (pass == 1) call self%reduce_virtual(a=self%wb_gpu)
   enddo
   endsubroutine reduce_wall_fluxes

   subroutine wall_cells_active(self)
   !< The cells (d, t1, t2) of the absorbing low walls whose lattice slot (index 0 along d) is active (issue #112 A4), in
   !< widx_gpu, rebuilt when the active lattice changes. Host only, the same on every rank.
   class(prism_fnl_pic_conserving_object), intent(inout) :: self !< Conserving current object.
   integer(I4P), allocatable                             :: idx(:,:)
   integer(I4P)                                          :: d, t1, t2, n1, n2, a1, a2, nw, nblk(3), s(3)

   if (self%wall_build == self%lat_build) return
   nblk = [self%bni, self%bnj, self%bnk]
   allocate(idx(1:3,1:max(1,size(self%wb_gpu)))) ; idx = 0_I4P
   nw = 0_I4P
   do d=1, 3
      if (.not.(self%is_absorbing(2*d-1) .and. (.not.self%is_periodic(d)))) cycle
      select case(d)
      case(1) ; a1 = 2 ; a2 = 3 ; n1 = self%nj ; n2 = self%nk
      case(2) ; a1 = 1 ; a2 = 3 ; n1 = self%ni ; n2 = self%nk
      case default ; a1 = 1 ; a2 = 2 ; n1 = self%ni ; n2 = self%nj
      endselect
      do t2=1, n2
      do t1=1, n1
         s(d) = 0_I4P ; s(a1) = (t1 - 1_I4P) / nblk(a1) ; s(a2) = (t2 - 1_I4P) / nblk(a2)
         if (.not.self%lat_active(s(1),s(2),s(3))) cycle
         nw = nw + 1_I4P
         idx(:,nw) = [d, t1, t2]
      enddo
      enddo
   enddo
   if (nw > 0_I4P) call dev_assign_to_device(src=idx(:,1:nw), dst=self%widx_gpu)
   self%wall_nw = nw
   self%wall_build = self%lat_build
   endsubroutine wall_cells_active

   ! device helpers
   pure subroutine reflect_fold_dev(c, axis, face_axis, pm, plo, phi, sgn, keep)
   !< The even fold of an unwrapped (global) deposit index across the walls of axis that fold the particle (bits 2 axis - 2,
   !< 2 axis - 1 of pm, wall_fold_mask), at the global face indices plo, phi (0 and n at the PEC faces, the inner planes of
   !< the PML faces): centers c beyond p go to 2p+1-c; faces along face_axis (face f between cells f and f+1) beyond p go
   !< to 2p-f with sgn negated, the face on the wall dropped (keep false: its folded flux is zero). CPU twin:
   !< fold_matched_cell (prism_cpu_object).
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(inout) :: c         !< Cell (or face) index along axis.
   integer(I4P), intent(in)    :: axis      !< Axis of c.
   integer(I4P), intent(in)    :: face_axis !< Axis of the face-centered component (0: centers only).
   integer(I4P), intent(in)    :: pm        !< Faces folding the particle (bit f-1).
   integer(I4P), intent(in)    :: plo, phi  !< Global face indices of the low and high walls of axis.
   real(R8P),    intent(inout) :: sgn       !< Sign of the folded value.
   logical,      intent(inout) :: keep      !< The value is kept.

   if (axis == face_axis) then
      if (btest(pm, 2_I4P*axis-2_I4P) .and. c <= plo) then
         if (c == plo) then
            keep = .false.
         else
            c = 2_I4P*plo - c ; sgn = -sgn
         endif
      endif
      if (btest(pm, 2_I4P*axis-1_I4P) .and. c >= phi) then
         if (c == phi) then
            keep = .false.
         else
            c = 2_I4P*phi - c ; sgn = -sgn
         endif
      endif
   else
      if (btest(pm, 2_I4P*axis-2_I4P) .and. c <= plo) c = 2_I4P*plo + 1_I4P - c
      if (btest(pm, 2_I4P*axis-1_I4P) .and. c > phi) c = 2_I4P*phi + 1_I4P - c
   endif
   endsubroutine reflect_fold_dev

   pure subroutine odd_mirror_dev(axis, ni, nj, nk, olo, ohi, ii, jj, kk, sgn)
   !< Odd mirror of a center index across an absorbing face along axis: m <-> 1-m (low), m <-> 2n+1-m (high), sgn = -1.
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in)    :: axis, ni, nj, nk
   logical,      intent(in)    :: olo, ohi
   integer(I4P), intent(inout) :: ii, jj, kk
   real(R8P),    intent(inout) :: sgn
   integer(I4P)                :: m, n

   select case(axis)
   case(1) ; m = ii ; n = ni
   case(2) ; m = jj ; n = nj
   case default ; m = kk ; n = nk
   endselect
   if (m < 1 .and. olo) then
      m = 1 - m ; sgn = -sgn
   elseif (m > n .and. ohi) then
      m = 2*n + 1 - m ; sgn = -sgn
   endif
   select case(axis)
   case(1) ; ii = m
   case(2) ; jj = m
   case default ; kk = m
   endselect
   endsubroutine odd_mirror_dev

   pure subroutine line_cell(dir, m, t1, t2, i, j, k)
   !< Cell (i,j,k) of the m-th element of the line (t1,t2) along dir.
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in)  :: dir, m, t1, t2
   integer(I4P), intent(out) :: i, j, k

   select case(dir)
   case(1) ; i = m  ; j = t1 ; k = t2
   case(2) ; i = t1 ; j = m  ; k = t2
   case default ; i = t1 ; j = t2 ; k = m
   endselect
   endsubroutine line_cell

   pure subroutine shape_weights_dev(shp, filter, sigma, cutoff_limit, radius, x, ic, span, dx, xc, w, perr)
   !< 1D Esirkepov weights of one endpoint on the trajectory box. CPU twins: compute_esirkepov_gaussian_shape_1d,
   !< closed_shape_1d (unfiltered B-splines, closed weights of bspline_closed_weights), esirkepov_shape_weight_1d.
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in)    :: shp          !< Shape.
   logical,      intent(in)    :: filter       !< Binomial filter on the Esirkepov shape.
   real(R8P),    intent(in)    :: sigma        !< Gaussian width.
   real(R8P),    intent(in)    :: cutoff_limit !< Gaussian cutoff.
   integer(I4P), intent(in)    :: radius       !< Support radius.
   real(R8P),    intent(in)    :: x            !< Particle coordinate.
   integer(I4P), intent(in)    :: ic           !< Particle cell, local box index.
   integer(I4P), intent(in)    :: span         !< Box cells.
   real(R8P),    intent(in)    :: dx           !< Cell size.
   real(R8P),    intent(in)    :: xc(MAX_SPAN) !< Cell centers of the box.
   real(R8P),    intent(out)   :: w(MAX_SPAN)  !< Weights on the box.
   integer(I4P), intent(inout) :: perr         !< Error code.
   real(R8P)                   :: weight_sum, shift, pu_error, xs(7), ws(7)
   integer(I4P)                :: m, smin, smax, ns

   do m=1, MAX_SPAN
      w(m) = 0._R8P
   enddo
   if (shp == SHAPE_GAUSSIAN) then
      shift = dx / sigma
      do m=ic-radius, ic+radius
         w(m) = effective_gaussian_weight_dev(r=(x-xc(m))/sigma, shift=shift, cutoff_limit=cutoff_limit, filter=filter)
      enddo
      weight_sum = 0._R8P
      do m=1, span
         weight_sum = weight_sum + w(m)
      enddo
      if (weight_sum <= tiny(1._R8P)) then
         perr = max(perr, ERR_GAUSS)
      else
         do m=1, span
            w(m) = w(m) / weight_sum
         enddo
      endif
   elseif (.not. filter) then
      ! Unfiltered B-spline (SHAPE_* = order): closed weights on the deposition stencil, the same ones as the rho deposit.
      ! The stencil lies inside the box (box radius >= stencil half-width).
      call set_bspline_stencil_dev(order=shp, x_p=x, x_c=xc(ic), i_p=ic, i_min=smin, i_max=smax)
      ns = smax - smin + 1_I4P
      do m=1, ns
         xs(m) = xc(smin+m-1)
      enddo
      call bspline_closed_weights_dev(order=shp, x_p=x, x_cell=xs, n=ns, dx=dx, w=ws, pu_error=pu_error)
      do m=1, ns
         w(smin+m-1) = ws(m)
      enddo
      ! NGP is discontinuous: a raw weight of 0 on the owning cell (ceiling/x_cell tie) is closed to 1, not an error
      if (shp > SHAPE_NGP .and. pu_error > TAU_PU) perr = max(perr, ERR_PU)
   else
      do m=1, span
         w(m) = esirkepov_shape_weight_dev(shp=shp, filter=filter, x=x, xc=xc(m), dx=dx)
      enddo
   endif
   endsubroutine shape_weights_dev

   pure subroutine shape_dweights_dev(shp, filter, sigma, cutoff_limit, radius, x, ic, span, dx, xc, w, dw, perr)
   !< Derivative with respect to x of the 1D weights w of shape_weights_dev (same box, same stencil): the t0 current, the
   !< dt -> 0 limit of the Esirkepov chord. Gaussian: d/dx of g_i / sum g. Unfiltered B-spline of order m >= 1: the
   !< cardinal identity B_m'(r) = B_(m-1)(r+1/2) - B_(m-1)(r-1/2), closed to sum to 0 by its largest entry. Other shapes:
   !< ERR_LINEAR. CPU twins: bspline_closed_derivative_weights, matched_shape_1d (dw), compute_esirkepov_gaussian_shape_1d.
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in)    :: shp          !< Shape.
   logical,      intent(in)    :: filter       !< Binomial filter on the Esirkepov shape.
   real(R8P),    intent(in)    :: sigma        !< Gaussian width.
   real(R8P),    intent(in)    :: cutoff_limit !< Gaussian cutoff.
   integer(I4P), intent(in)    :: radius       !< Support radius.
   real(R8P),    intent(in)    :: x            !< Particle coordinate.
   integer(I4P), intent(in)    :: ic           !< Particle cell, local box index.
   integer(I4P), intent(in)    :: span         !< Box cells.
   real(R8P),    intent(in)    :: dx           !< Cell size.
   real(R8P),    intent(in)    :: xc(MAX_SPAN) !< Cell centers of the box.
   real(R8P),    intent(in)    :: w(MAX_SPAN)  !< Weights on the box (shape_weights_dev).
   real(R8P),    intent(out)   :: dw(MAX_SPAN) !< Derivative of the weights [1/length].
   integer(I4P), intent(inout) :: perr         !< Error code.
   real(R8P)                   :: shift, raw_sum, dsum, r, sum_other
   integer(I4P)                :: m, smin, smax, largest

   do m=1, MAX_SPAN
      dw(m) = 0._R8P
   enddo
   if (shp == SHAPE_GAUSSIAN) then
      shift = dx / sigma
      raw_sum = 0._R8P ; dsum = 0._R8P
      do m=ic-radius, ic+radius
         r = (x-xc(m))/sigma
         raw_sum = raw_sum + effective_gaussian_weight_dev(r=r, shift=shift, cutoff_limit=cutoff_limit, filter=filter)
         if (filter) then
            dw(m) = (-0.25_R8P*(r + shift)*gaussian_weight_dev(r=r + shift, cutoff_limit=cutoff_limit) &
                     -0.50_R8P* r         *gaussian_weight_dev(r=r,         cutoff_limit=cutoff_limit) &
                     -0.25_R8P*(r - shift)*gaussian_weight_dev(r=r - shift, cutoff_limit=cutoff_limit))/sigma
         else
            dw(m) = -r*gaussian_weight_dev(r=r, cutoff_limit=cutoff_limit)/sigma
         endif
         dsum = dsum + dw(m)
      enddo
      if (raw_sum <= tiny(1._R8P)) then
         perr = max(perr, ERR_GAUSS)
      else
         do m=1, span
            dw(m) = (dw(m) - w(m)*dsum) / raw_sum
         enddo
      endif
   elseif ((.not. filter) .and. shp >= 1_I4P) then
      call set_bspline_stencil_dev(order=shp, x_p=x, x_c=xc(ic), i_p=ic, i_min=smin, i_max=smax)
      do m=smin, smax
         r = (x-xc(m))/dx
         dw(m) = (bspline_weight_dev(order=shp-1_I4P, r=r+0.5_R8P) - bspline_weight_dev(order=shp-1_I4P, r=r-0.5_R8P))/dx
      enddo
      largest = smin
      do m=smin+1, smax
         if (abs(dw(m)) > abs(dw(largest))) largest = m
      enddo
      sum_other = 0._R8P
      do m=smin, smax
         if (m /= largest) sum_other = sum_other + dw(m)
      enddo
      dw(largest) = -sum_other
   else
      perr = max(perr, ERR_LINEAR)
   endif
   endsubroutine shape_dweights_dev

   pure function esirkepov_shape_weight_dev(shp, filter, x, xc, dx) result(w)
   !< Optionally binomial-filtered 1D particle shape. CPU twin: esirkepov_shape_weight_1d.
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in) :: shp
   logical,      intent(in) :: filter
   real(R8P),    intent(in) :: x, xc, dx
   real(R8P)                :: w
   real(R8P), parameter     :: tol = 64._R8P*epsilon(1._R8P)
   real(R8P)                :: r, wm, wc, wp

   if (shp == SHAPE_NGP) then
      r = (x-xc)/dx
      w = 0._R8P
      if (filter) then
         if (r > -0.5_R8P+tol .and. r <= 0.5_R8P+tol) then
            w = 0.5_R8P
         elseif ((r > 0.5_R8P-tol .and. r <= 1.5_R8P+tol) .or. (r > -1.5_R8P-tol .and. r <= -0.5_R8P+tol)) then
            w = 0.25_R8P
         endif
      else
         if (r > -0.5_R8P .and. r <= 0.5_R8P) w = 1._R8P
      endif
      return
   endif
   wc = particle_shape_weight_dev(shp=shp, x=x, xc=xc, dx=dx)
   w = wc
   if (filter) then
      wm = particle_shape_weight_dev(shp=shp, x=x, xc=xc-dx, dx=dx)
      wp = particle_shape_weight_dev(shp=shp, x=x, xc=xc+dx, dx=dx)
      w = 0.25_R8P*wm + 0.5_R8P*wc + 0.25_R8P*wp
   endif
   endfunction esirkepov_shape_weight_dev

   pure function particle_shape_weight_dev(shp, x, xc, dx) result(w)
   !< 1D particle shape (polynomial forms of the CPU). CPU twin: particle_shape_weight_1d (Gaussian not reached here).
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in) :: shp
   real(R8P),    intent(in) :: x, xc, dx
   real(R8P)                :: w
   real(R8P)                :: ar

   w = 0._R8P
   ar = abs((x - xc) / dx)
   select case(shp)
   case(SHAPE_NGP)
      if (ar <= 0.5_R8P) w = 1._R8P
   case(SHAPE_CIC)
      if (ar <= 1._R8P) w = 1._R8P - ar
   case(SHAPE_TSC)
      if (ar <= 0.5_R8P) then
         w = 0.75_R8P - ar**2
      elseif (ar <= 1.5_R8P) then
         w = 0.5_R8P * (1.5_R8P - ar)**2
      endif
   case(SHAPE_CUBIC)
      if (ar <= 1._R8P) then
         w = 2._R8P/3._R8P - ar**2 + 0.5_R8P*ar**3
      elseif (ar <= 2._R8P) then
         w = (2._R8P - ar)**3 / 6._R8P
      endif
   case(SHAPE_QUARTIC)
      if (ar <= 0.5_R8P) then
         w = 0.25_R8P*ar**4 - 5._R8P/8._R8P*ar**2 + 115._R8P/192._R8P
      elseif (ar <= 1.5_R8P) then
         w = -ar**4/6._R8P + 5._R8P*ar**3/6._R8P - 5._R8P*ar**2/4._R8P + 5._R8P*ar/24._R8P + 55._R8P/96._R8P
      elseif (ar <= 2.5_R8P) then
         w = (2.5_R8P - ar)**4 / 24._R8P
      endif
   case(SHAPE_QUINTIC)
      if (ar <= 1._R8P) then
         w = -ar**5/12._R8P + ar**4/4._R8P - ar**2/2._R8P + 11._R8P/20._R8P
      elseif (ar <= 2._R8P) then
         w = ar**5/24._R8P - 3._R8P*ar**4/8._R8P + 5._R8P*ar**3/4._R8P - 7._R8P*ar**2/4._R8P + &
             5._R8P*ar/8._R8P + 17._R8P/40._R8P
      elseif (ar <= 3._R8P) then
         w = (3._R8P - ar)**5 / 120._R8P
      endif
   case(SHAPE_SEXTIC)
      w = bspline_weight_dev(order=6_I4P, r=(x - xc)/dx)
   endselect
   endfunction particle_shape_weight_dev


   pure function effective_gaussian_weight_dev(r, shift, cutoff_limit, filter) result(weight)
   !< Optionally binomial-filtered 1D Gaussian weight. Same expressions as prism_pic_object%effective_gaussian_weight.
   !$acc routine seq
   !$omp declare target
   real(R8P), intent(in) :: r, shift, cutoff_limit
   logical,   intent(in) :: filter
   real(R8P)             :: weight

   if (filter) then
      weight = 0.25_R8P*gaussian_weight_dev(r=r + shift, cutoff_limit=cutoff_limit) &
             + 0.50_R8P*gaussian_weight_dev(r=r,         cutoff_limit=cutoff_limit) &
             + 0.25_R8P*gaussian_weight_dev(r=r - shift, cutoff_limit=cutoff_limit)
   else
      weight = gaussian_weight_dev(r=r, cutoff_limit=cutoff_limit)
   endif
   endfunction effective_gaussian_weight_dev

   pure function gaussian_weight_dev(r, cutoff_limit) result(weight)
   !< Unnormalized 1D Gaussian with compact cutoff.
   !$acc routine seq
   !$omp declare target
   real(R8P), intent(in) :: r, cutoff_limit
   real(R8P)             :: weight

   weight = 0._R8P
   if (abs(r) <= cutoff_limit) weight = exp(-0.5_R8P*r*r)
   endfunction gaussian_weight_dev

   ! host helpers
   function support_radius(self) result(rx)
   !< Integer support radius of the particle shape. CPU twin: particle_weighting_radius.
   class(prism_fnl_pic_conserving_object), intent(in) :: self !< Conserving current object.
   integer(I4P)                                       :: rx   !< Support radius.

   select case(self%shape)
   case(SHAPE_NGP)                  ; rx = 0_I4P
   case(SHAPE_CIC, SHAPE_TSC)       ; rx = 1_I4P
   case(SHAPE_CUBIC, SHAPE_QUARTIC) ; rx = 2_I4P
   case(SHAPE_QUINTIC, SHAPE_SEXTIC); rx = 3_I4P
   case(SHAPE_GAUSSIAN)             ; rx = self%gaussian_support_cells
   case default                     ; rx = 0_I4P
   endselect
   endfunction support_radius

   subroutine check_particle_error(ierr)
   !< Translate a device particle error code into the CPU error message.
   integer(I4P), intent(in) :: ierr !< Error code.

   select case(ierr)
   case(ERR_OUTSIDE)  ; call mpih%error_stop(msg=': PIC particle outside the domain in Esirkepov current')
   case(ERR_CHARGE)   ; call mpih%error_stop(msg=': esirkepov particle charge changed during an RK stage')
   case(ERR_BOUNDARY) ; call mpih%error_stop(msg=': esirkepov particle shape touches a domain boundary; charge flux BC is '// &
                                                 'unsupported')
   case(ERR_FILTER)   ; call mpih%error_stop(msg=': esirkepov_Q<N> P filter support reaches a domain boundary')
   case(ERR_SPAN)     ; call mpih%error_stop(msg=': esirkepov trajectory support exceeds the FNL limit MAX_SPAN='// &
                                                 trim(str(MAX_SPAN,.true.))//' cells')
   case(ERR_GAUSS)    ; call mpih%error_stop(msg=': empty Gaussian deposition support in Esirkepov current')
   case(ERR_PU)       ; call mpih%error_stop(msg=': esirkepov B-spline weights do not sum to one on the deposition stencil')
   case(ERR_LINEAR)   ; call mpih%error_stop(msg=': the t0 current limit needs a Gaussian or an unfiltered B-spline of '// &
                                                 'order >= 1')
   case(ERR_BLOCK)    ; call mpih%error_stop(msg=': matched current on the blocks: a trajectory box leaves its block and '// &
                                                 'its ghosts (ngc too small for the particle shape?)')
   endselect
   endsubroutine check_particle_error

   subroutine modified_kernels(esirkepov_q, p, qw, radius, qfirst, nq)
   !< P = A Q (base-shape nodes to centers) and Q (face prefix sums to centers) of esirkepov_Q<N>. CPU twin: modified_kernels
   !< (offsets and the half-cell shift of the odd filters documented there).
   integer(I4P), intent(in)  :: esirkepov_q
   real(R8P),    intent(out) :: p(-7:7), qw(0:9)
   integer(I4P), intent(out) :: radius, qfirst, nq

   p = 0._R8P ; qw = 0._R8P
   select case(esirkepov_q)
   case(5_I4P)
      p(-5:4) = real([1,2,3,49,1985,1985,49,3,2,1],R8P)/4080._R8P
      qw(0:4) = real([1,10,46,10,1],R8P)/68._R8P
      radius = 6_I4P ; qfirst = -3_I4P ; nq = 5_I4P
   case(6_I4P)
      p(-5:5) = real([1,1,1,118,1378,2522,1378,118,1,1,1],R8P)/5520._R8P
      qw(0:5) = real([1,9,36,36,9,1],R8P)/92._R8P
      radius = 5_I4P ; qfirst = -3_I4P ; nq = 6_I4P
   case(8_I4P)
      p(-6:6) = real([1,1,1,152,1167,3327,4622,3327,1167,152,1,1,1],R8P)/13920._R8P
      qw(0:7) = real([1,9,36,70,70,36,9,1],R8P)/232._R8P
      radius = 6_I4P ; qfirst = -4_I4P ; nq = 8_I4P
   case(10_I4P)
      p(-7:7) = real([1,1,1,166,1111,3487,6567,8052,6567,3487,1111,166,1,1,1],R8P)/30720._R8P
      qw(0:9) = real([1,9,36,84,126,126,84,36,9,1],R8P)/512._R8P
      radius = 7_I4P ; qfirst = -5_I4P ; nq = 10_I4P
   case default
      radius = 0_I4P ; qfirst = 0_I4P ; nq = 0_I4P
      call mpih%error_stop(msg=': unsupported esirkepov_Q filter '//trim(str(esirkepov_q, .true.)))
   endselect
   endsubroutine modified_kernels

   subroutine odd_mirror_index(idx, n, col, sgn)
   !< Odd mirror of a line index. CPU twin: odd_mirror_index.
   integer(I4P), intent(in)  :: idx, n
   integer(I4P), intent(out) :: col
   real(R8P),    intent(out) :: sgn

   if (idx < 1_I4P) then
      col = 1_I4P - idx
      sgn = -1._R8P
   elseif (idx > n) then
      col = 2_I4P*n + 1_I4P - idx
      sgn = -1._R8P
   else
      col = idx
      sgn = 1._R8P
   endif
   if (col < 1_I4P .or. col > n) call mpih%error_stop(msg=': centered derivative line solve needs more interior cells')
   endsubroutine odd_mirror_index

   subroutine build_centered_reconstruction_matrix(hs, n, a)
   !< Face-reconstruction matrix R such that FD_D1 J = (R_{i+1/2}-R_{i-1/2})/dx. CPU twin of the same name.
   integer(I4P), intent(in)    :: hs, n
   real(R8P),    intent(inout) :: a(0:,1:)
   integer(I4P)                :: face, m, col
   real(R8P)                   :: coeff, sgn

   a(0:n,1:n) = 0._R8P
   do face=0, n
      do m=1, hs
         coeff = FV_FACE(m,hs)
         call odd_mirror_index(idx=face+m, n=n, col=col, sgn=sgn)
         a(face,col) = a(face,col) + coeff * sgn
         call odd_mirror_index(idx=face+1-m, n=n, col=col, sgn=sgn)
         a(face,col) = a(face,col) + coeff * sgn
      enddo
   enddo
   endsubroutine build_centered_reconstruction_matrix

   subroutine factorize_matrix_pivot(a, pivot, n)
   !< LU with partial pivoting, in place. CPU twin of the same name.
   real(R8P),    intent(inout) :: a(1:,1:)
   integer(I4P), intent(out)   :: pivot(1:)
   integer(I4P), intent(in)    :: n
   integer(I4P)                :: i, j, k, p
   real(R8P)                   :: pivot_abs, factor, tmp

   do k=1, n-1
      p = k
      pivot_abs = abs(a(k,k))
      do i=k+1, n
         if (abs(a(i,k)) > pivot_abs) then
            p = i
            pivot_abs = abs(a(i,k))
         endif
      enddo
      if (pivot_abs <= 100._R8P*tiny(1._R8P)) call mpih%error_stop(msg=': singular PIC current derivative line solve')
      pivot(k) = p
      if (p /= k) then
         do j=1, n
            tmp = a(k,j) ; a(k,j) = a(p,j) ; a(p,j) = tmp
         enddo
      endif
      do i=k+1, n
         factor = a(i,k) / a(k,k)
         a(i,k) = factor
         do j=k+1, n
            a(i,j) = a(i,j) - factor * a(k,j)
         enddo
      enddo
   enddo
   if (abs(a(n,n)) <= 100._R8P*tiny(1._R8P)) call mpih%error_stop(msg=': singular PIC current derivative line solve')
   pivot(n) = n
   endsubroutine factorize_matrix_pivot
endmodule adam_prism_fnl_pic_conserving_object
