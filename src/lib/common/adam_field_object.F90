!< ADAM, field class definition.
module adam_field_object
!< ADAM, field class definition.

!< A structured block is composed of hexahedron finite volumes with quadrilateral faces using the
!< following internal numeration for nodes and faces:
!<```
!< /|\Z
!<  |                            F(4)         _ F(6)
!<  |                            /|\          /!
!<  |                        7    |          /    8
!<  |                         *------------------*
!<  |                        /|   |        /    /|
!<  |                       / |   |       /    / |
!<  |                      /  |   |      /    /  |
!<  |                     /   |   |     /    /   |
!<  |                    /    |   |    +    /    |
!<  |                   /     |   |        /     |
!<  |                  /      |   +       /      |
!<  |                 /      3|          /       |4
!<  |                /        * --------/--------*
!<  |      F(1)<----/----+   /         /        /
!<  |              *------------------*    +-------->F(2)
!<  |             5|       /          |6      /
!<  |              |      /           |      /
!<  |              |     /        +   |     /
!<  |              |    /         |   |    /
!<  |              |   /      +   |   |   /
!<  |              |  /      /    |   |  /
!<  |              | /      /     |   | /
!<  |              |/      /      |   |/
!<  |              *------------------*
!<  |             1      /        |    2
!<  |                   /        \|/
!<  |   _ Y           |/_       F(3)
!<  |   /|         F(5)
!<  |  /
!<  | /
!<  |/                                                    X
!<  O----------------------------------------------------->
!<```
!< Each hexadron cells is faces-connected to its neighboring, thus the cells build a structured block with implicit
!< connectivity, e.g. in 2D space a FriVolous block could be as the following:
!<```
!<                 _ J
!<                 /|                          _____
!<               5+ ...*----*----*----*----*...     |
!<               /    /    /    /    /    /         |
!<              /    /    /    /    /    /          |
!<            4+ ...*----*----*----*----*...        |
!<            /    /    /    /    /    /            |
!<           /    /    /    /    /    /             |
!<         3+ ...*----*----*----*----*...           |  Structured block of 4x4 Finite Volumes
!<         /    /    / FV /    /    /               |
!<        /    /    /    /    /    /                |
!<      2+ ...*----*----*----*----*...              |
!<      /    /    /    /    /    /                  |
!<     /    /    /    /    /    /                   |
!<   1+ ...*----*----*----*----*...                 |
!<   /     .    .    .    .    .                    |
!<  /      .    .    .    .    .               _____
!< O-------+----+----+----+----+-------------> I
!<         1    2    3    4    5
!<```

! ADAM classes, libraries, parameters
use :: adam_refinement_plan_object, only : refinement_plan_object
use :: adam_parameters
! ADAM singleton objects
use :: adam_grid_object, only : grid_object
use :: adam_tree_object, only : tree_object
use :: adam_maps_object, only : maps_object
use :: adam_ini_library, only : ini_check, ini_get
use :: adam_mpih_global, only : mpih
use :: adam_seam_interpolation_library, only : SEAM_FILL_COMPATIBLE, SEAM_FILL_QUINTIC, SEAM_SUB_COINCIDENT, SEAM_DENSITY_GUARD, &
                                               SEAM_FILL_WENO6, seam_interpolate_weno6, seam_mp_bound, &
                                               seam_bracket_nodes, seam_bracket_range, &
                                               SEAM_FILL_QUINTIC_MP, seam_interpolate_quintic_mp, &
                                               seam_meta_unpack, seam_interpolate_quintic, &
                                               seam_interpolate_tricubic, seam_interpolate_compatible, &
                                               SEAM_RESTRICT_MEAN, SEAM_RESTRICT_WENO6, SEAM_RESTRICT_IDENTITY, &
                                               SEAM_W_LAGRANGE6, seam_restriction_meta_unpack, seam_restriction_weno6
! third party modules
use :: finer, only : file_ini
use :: penf
! sdk modules
use :: mpi
! intrinsic modules
use, intrinsic :: iso_fortran_env, only : stderr=>error_unit

implicit none
private
public :: field_object
public :: interp_seam_ghost
public :: seam_guard_t, seam_guard_prepare, seam_guard_value
public :: restrict_seam_high_order

character(len=5), parameter :: INI_SECTION_NAME="field" !< INI (config) file section name containing configs.

type :: field_object
   !< Field class definition.
   ! field data dimensions
   integer(I4P) :: nv=0_I4P               !< Number of field variables.
   integer(I4P) :: nv_pic=0_I4P           !< Number of PIC (Particle In Cell) variables.
   integer(I4P) :: block_weight=0_I4P     !< Block weight, `cells_number * variables_number`.
   integer(I4P) :: block_weight_pic=0_I4P !< Block weight, `particles_number * pic_variables_number`.
   integer(I4P) :: nb=0_I4P               !< Number of all blocks that can be stored.
   integer(I4P) :: blocks_number=0_I4P    !< Number of blocks actually stored.
   integer(I4P) :: np=0_I4P               !< Number of all particles that can be stored for each block.
   ! mesh related data, unrelated to field equations
   integer(I8P), allocatable :: code(:)             !< Morton codes [nb].
   integer(I4P), allocatable :: coordinates(:,:)    !< Coordinates IJKL for each block [4,nb].
   integer(I4P), allocatable :: particles_number(:) !< Number of partcles actually stored in each block [nb].
   real(R8P),    allocatable :: emin(:,:)           !< Coordinates of minimum abscissa of each block [3,nb].
   real(R8P),    allocatable :: emax(:,:)           !< Coordinates of maximum abscissa of each block [3,nb].
   real(R8P),    allocatable :: dxyz(:,:)           !< Space steps of each block [3,nb].
   real(R8P),    allocatable :: x_node(:,:)         !< X node coordinates [0-ngc:ni+ngc,nb].
   real(R8P),    allocatable :: y_node(:,:)         !< Y node coordinates [0-ngc:nj+ngc,nb].
   real(R8P),    allocatable :: z_node(:,:)         !< Z node coordinates [0-ngc:nk+ngc,nb].
   real(R8P),    allocatable :: x_cell(:,:)         !< X cell coordinates [1-ngc:ni+ngc,nb].
   real(R8P),    allocatable :: y_cell(:,:)         !< Y cell coordinates [1-ngc:nj+ngc,nb].
   real(R8P),    allocatable :: z_cell(:,:)         !< Z cell coordinates [1-ngc:nk+ngc,nb].
   ! MPI data, unrelated to field equations
   integer(I4P), allocatable :: req_send_recv(:)          !< MPI request send/receive flags.
   integer(I4P), allocatable :: blocks_numbers(:)         !< Number of blocks actually stored in all processes.
   integer(I4P), allocatable :: refinements_needed(:)     !< Refinements needed of my blocks.
   integer(I4P), allocatable :: refinements_needed_all(:) !< Refinements needed of all blocks.
   integer(I4P), allocatable :: disp_count(:)             !< Displacement of blocks that are received from process.
   integer(I4P)              :: inner_blocks_number=0_I4P !< Number of inner blocks where I need fecs.
   ! field equations data
   real(R8P), allocatable :: q_work(:,:,:,:,:) !< Field cell centered variables, working buffer memory.
   real(R8P), allocatable :: residuals(:)      !< Field residuals, normalized.
   ! grid data replica for easy handling
   integer(I4P), pointer :: ngc=>null() !< Number of ghost cells.
   integer(I4P), pointer :: ni=>null()  !< Number of cells in i direction.
   integer(I4P), pointer :: nj=>null()  !< Number of cells in j direction.
   integer(I4P), pointer :: nk=>null()  !< Number of cells in k direction.
   contains
      ! public methods
      procedure, pass(self) :: adapt                         !< Adapt field accordingly to refine/derefine necessity.
      procedure, pass(self) :: blocks_reorder                !< Reorder blocks indexes in field.
      procedure, pass(self) :: compute_metrics               !< Compute metrics of each block.
      procedure, pass(self) :: compute_normL2_residuals      !< Compute L2 norm of residuals.
      procedure, pass(self) :: description                   !< Return pretty-printed object description.
      procedure, pass(self) :: do_caxis_intersect            !< Return true if a block is intersected by coordinate-axis.
      procedure, pass(self) :: do_cplane_intersect           !< Return true if a block is intersected by coordinate-plane.
      procedure, pass(self) :: do_ray_intersect              !< Return true if a block is intersected by ray.
      procedure, pass(self) :: initialize                    !< Initialize the field.
      procedure, pass(self) :: load_blocks                   !< Load blocks data, used for restarting.
      procedure, pass(self) :: load_from_ini_file            !< Load object data from INI file.
      procedure, pass(self) :: mark_all_blocks               !< Mark all blocks to be refined, derefined, ecc.
      procedure, pass(self) :: mark_sphere                   !< Mark blocks to be refined/derefined by sphere distance.
      procedure, pass(self) :: get_refinements_needed        !< Return gathered refinement flags and displacements.
      procedure, pass(self) :: mpi_gather_refinements_needed !< Gather blocks refinement needed status between MPI processes.
      procedure, pass(self) :: mpi_redistribute              !< Redistribute blocks to processes.
      procedure, pass(self) :: save_blocks                   !< Save blocks data, used for restarting.
      procedure, pass(self) :: check_reduce_ghost_maps       !< Check that every ghost is folded by one map row at most.
      procedure, pass(self) :: reduce_ghost_local            !< Fold deposited ghosts back onto their owner cells locally.
      procedure, pass(self) :: reduce_ghost_mpi              !< Fold deposited ghosts back onto their owner cells of other ranks.
      procedure, pass(self) :: update_ghost_local            !< Update ghosts locally.
      procedure, pass(self) :: update_ghost_mpi              !< Update ghosts MPI.
      ! private methods
      procedure, pass(self), private :: derefine1D         !< Derefine blocks, 1D.
      procedure, pass(self), private :: derefine2D         !< Derefine blocks, 2D.
      procedure, pass(self), private :: derefine3D         !< Derefine blocks, 3D.
      procedure, pass(self), private :: refine1D           !< Refine blocks, 1D.
      procedure, pass(self), private :: refine2D           !< Refine blocks, 2D.
      procedure, pass(self), private :: refine3D           !< Refine blocks, 3D.
      procedure, pass(self), private :: refine_conservative !< Refine blocks, conservative limited prolongation.
      procedure, pass(self), private :: refine_conservative_state !< Refine blocks, conservative, limited per state.
      procedure, pass(self), private :: update_coordinates !< Update coordinates using the updated data in maps.
endtype field_object


type :: seam_guard_t
   !< The ghost's part of the seam fill guard of issue #101 (`seam_guard_prepare`), shared by its variables.
   real(R8P)    :: rho=0._R8P           !< Interpolated density, clamped to its MP bound.
   real(R8P)    :: fp_rho(1:4,1:4,1:4)  !< Density on the tricubic footprint (the nodes in g_lo..g_hi; 0 elsewhere).
   integer(I4P) :: sub(1:3)=0_I4P       !< Octant sub-position per direction.
   integer(I4P) :: p4(1:3)=0_I4P        !< Tricubic anchor position per direction.
   integer(I4P) :: g_lo(1:3)=0_I4P      !< First footprint node read per direction.
   integer(I4P) :: g_hi(1:3)=0_I4P      !< Last footprint node read per direction.
   integer(I4P) :: b_lo(1:3)=0_I4P      !< First bracketing node per direction (seam_bracket_nodes).
   integer(I4P) :: b_hi(1:3)=0_I4P      !< Last bracketing node per direction.
   logical      :: inject=.false.       !< The ghost takes the anchor's state in every variable.
endtype seam_guard_t

contains
   ! public methods
   subroutine adapt(self, grid, plan, q, prolongation)
   !< Adapt field accordingly to refine/derefine necessity.
   !<
   !< `prolongation` selects how a refined block's children are filled: `AMR_PROLONGATION_LINEAR` (default, tensor
   !< linear interpolation, not conservative), `AMR_PROLONGATION_CONSERVATIVE` (limited linear slopes whose children
   !< average to the parent, issue #74 D-M5-2) or `AMR_PROLONGATION_CONSERVATIVE_STATE` (the linear interpolation with
   !< its mean removed and one range limit for the whole state, issue #88). Derefinement is the mean of the children in
   !< every case.
   class(field_object),           intent(inout)        :: self         !< The field.
   type(grid_object),             intent(in)           :: grid         !< Grid (sibling realm component, threaded in).
   type(refinement_plan_object),  intent(in)           :: plan         !< Refinement plan produced by tree%adapt.
   real(R8P),                     intent(inout)        :: q(1:,          &
                                                            1-grid%ngc:, &
                                                            1-grid%ngc:, &
                                                            1-grid%ngc:, &
                                                            1:)          !< Field cell centered variables.
   integer(I4P),                  intent(in), optional :: prolongation !< Prolongation kind, AMR_PROLONGATION_*.
   integer(I4P)                                        :: prolongation_ !< Prolongation kind, local variable.

   prolongation_ = AMR_PROLONGATION_LINEAR ; if (present(prolongation)) prolongation_ = prolongation
   select case(prolongation_)
   case(AMR_PROLONGATION_LINEAR)
   case(AMR_PROLONGATION_CONSERVATIVE, AMR_PROLONGATION_CONSERVATIVE_STATE)
      if (prolongation_ == AMR_PROLONGATION_CONSERVATIVE) then
         call self%refine_conservative(grid=grid, ratio=plan%ratio, block_to_refine=plan%block_to_refine, &
                                       block_refined=plan%block_refined, q=q)
      else
         call self%refine_conservative_state(grid=grid, ratio=plan%ratio, block_to_refine=plan%block_to_refine, &
                                             block_refined=plan%block_refined, q=q)
      endif
      select case(plan%ratio)
      case(2_I4P)
         call self%derefine1D(grid=grid, ratio=plan%ratio, block_to_derefine=plan%block_to_derefine, &
                              block_derefined=plan%block_derefined, q=q)
      case(4_I4P)
         call self%derefine2D(grid=grid, ratio=plan%ratio, block_to_derefine=plan%block_to_derefine, &
                              block_derefined=plan%block_derefined, q=q)
      case(8_I4P)
         call self%derefine3D(grid=grid, ratio=plan%ratio, block_to_derefine=plan%block_to_derefine, &
                              block_derefined=plan%block_derefined, q=q)
      endselect
      return
   case default
      call mpih%error_stop(msg='field_object%adapt: unknown prolongation kind '//trim(str(prolongation_, .true.)))
   endselect
   select case(plan%ratio)
   case(2_I4P)
      call self%refine1D(grid=grid,   ratio=plan%ratio, block_to_refine=plan%block_to_refine,     & 
                           block_refined=plan%block_refined,     q=q)
      call self%derefine1D(grid=grid, ratio=plan%ratio, block_to_derefine=plan%block_to_derefine, &
                           block_derefined=plan%block_derefined, q=q)
   case(4_I4P)
      call self%refine2D(grid=grid,   ratio=plan%ratio, block_to_refine=plan%block_to_refine,     &
                           block_refined=plan%block_refined,     q=q)
      call self%derefine2D(grid=grid, ratio=plan%ratio, block_to_derefine=plan%block_to_derefine, &
                           block_derefined=plan%block_derefined, q=q)
   case(8_I4P)
      call self%refine3D(grid=grid,   ratio=plan%ratio, block_to_refine=plan%block_to_refine,     &
                           block_refined=plan%block_refined,     q=q)
      call self%derefine3D(grid=grid, ratio=plan%ratio, block_to_derefine=plan%block_to_derefine, &
                           block_derefined=plan%block_derefined, q=q)
   endselect
   endsubroutine adapt

   subroutine blocks_reorder(self, grid, maps, q)
   !< Reorder blocks indexes in field.
   class(field_object), intent(inout) :: self                 !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   type(maps_object),             intent(in)              :: maps !< Maps (sibling realm component, threaded in).
   real(R8P),           intent(inout) :: q(1:,              &
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1:)                !< Field cell centered variables.
   integer(I4P), allocatable          :: coordinates_new(:,:) !< Temporary coordinates array.
   integer(I8P), allocatable          :: code_new(:)          !< Temporary Morton codes.
   integer(I4P)                       :: b                    !< Counter.

   allocate(coordinates_new(4,self%blocks_number))
   allocate(code_new(self%blocks_number))
   do b=1, self%blocks_number
      self%q_work(:,:,:,:,b) = q(:,:,:,:,maps%inner_outer_block_map(b))
      coordinates_new(:,b) = self%coordinates(:,maps%inner_outer_block_map(b))
      code_new(b) = self%code(maps%inner_outer_block_map(b))
   enddo
   do b=1, self%blocks_number
      q(:,:,:,:,b) = self%q_work(:,:,:,:,b)
      self%coordinates(:,b) = coordinates_new(:,b)
      self%code(b) = code_new(b)
   enddo
   self%inner_blocks_number = maps%inner_blocks_number
   call self%compute_metrics(grid=grid)
   if (allocated(coordinates_new)) deallocate(coordinates_new)
   if (allocated(code_new)) deallocate(code_new)
   endsubroutine blocks_reorder

   subroutine compute_metrics(self, grid)
   !< Compute metrics of each block.
   class(field_object), intent(inout) :: self  !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P)                       :: b     !< Counter.

   do b=1, self%blocks_number
      call grid%compute_metrics(coordinates=self%coordinates(:,b),                                         &
                                     emin=self%emin(:,b), emax=self%emax(:,b),                                  &
                                     dx=self%dxyz(1,b), dy=self%dxyz(2,b), dz=self%dxyz(3,b),                   &
                                     x_node=self%x_node(:,b), y_node=self%y_node(:,b), z_node=self%z_node(:,b), &
                                     x_cell=self%x_cell(:,b), y_cell=self%y_cell(:,b), z_cell=self%z_cell(:,b))
   enddo
   endsubroutine compute_metrics

   subroutine compute_normL2_residuals(self, grid, dq, norm)
   !< Compute L2 norm of residuals.
   class(field_object), intent(in)    :: self       !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   real(R8P),           intent(in)    :: dq(1:,               &
                                            1-grid%ngc:, &
                                            1-grid%ngc:, &
                                            1-grid%ngc:, &
                                            1:)     !< Residuals.
   real(R8P),           intent(inout) :: norm(1:)   !< Residuals norm.
   integer(I4P)                       :: b, i, j, k !< Counter.

   norm   = 0._R8P
   do b=1, self%blocks_number
      do k=1, grid%nk
         do j=1, grid%nj
            do i=1, grid%ni
               norm(:) = norm(:) + dq(:, i, j, k, b)**2
            enddo
         enddo
      enddo
   enddo
   endsubroutine compute_normL2_residuals

   pure function description(self) result(desc)
   !< Return a pretty-formatted object description.
   class(field_object), intent(in) :: self             !< The field.
   character(len=:), allocatable   :: desc             !< Description.
   character(len=1), parameter     :: NL=new_line('a') !< New line character.
   integer(I4P)                    :: b                !< Counter.

   desc =       mpih%myrankstr//'field main data'                                                      //NL
   desc = desc//mpih%myrankstr//'  field variables number (nv):     '//trim(str(self%nv              ))//NL
   desc = desc//mpih%myrankstr//'  PIC   variables number (nv_pic): '//trim(str(self%nv_pic          ))//NL
   desc = desc//mpih%myrankstr//'  all blocks number (nb):          '//trim(str(self%nb              ))//NL
   desc = desc//mpih%myrankstr//'  blocks number:                   '//trim(str(self%blocks_number   ))//NL
   desc = desc//mpih%myrankstr//'  block weight:                    '//trim(str(self%block_weight    ))//NL
   desc = desc//mpih%myrankstr//'  block weigh pic                  '//trim(str(self%block_weight_pic))
   do b=1, self%blocks_number
   desc = desc//NL//mpih%myrankstr//'  coordinates b='//trim(strz(b,9)) //'             '//trim(str(self%coordinates(:,b)))
   desc = desc//NL//mpih%myrankstr//'  dxyz        b='//trim(strz(b,9)) //'             '//trim(str(self%dxyz       (:,b)))
   enddo
   endfunction description

   function do_caxis_intersect(self, b, caxis_origin, caxis_direction, caxis_block_indexes) result(do_intersect)
   !< Return true if a block is intersected by coordinate-axis.
   class(field_object), intent(inout)         :: self                   !< The field.
   integer(I4P),        intent(in)            :: b                      !< Block index.
   real(R8P),           intent(in)            :: caxis_origin(3)        !< Coordinate-axis origin.
   real(R8P),           intent(in)            :: caxis_direction(3)     !< Coordinate-axis direction.
   integer(I4P),        intent(out), optional :: caxis_block_indexes(3) !< Block-local indexes of caxis intersection.
   logical                                    :: do_intersect           !< Test result.

   do_intersect = .false.
   if     (nint(caxis_direction(1))==1) then
      if ((caxis_origin(2) >= self%emin(2,b)).and.(caxis_origin(2) <= self%emax(2,b)).and. &
          (caxis_origin(3) >= self%emin(3,b)).and.(caxis_origin(3) <= self%emax(3,b))) then
         do_intersect = .true.
         if (present(caxis_block_indexes)) then
            caxis_block_indexes(2) = ceiling((caxis_origin(2) - self%emin(2,b)) / self%dxyz(2,b), I4P)
            caxis_block_indexes(3) = ceiling((caxis_origin(3) - self%emin(3,b)) / self%dxyz(3,b), I4P)
         endif
      endif
   elseif (nint(caxis_direction(2))==1) then
      if ((caxis_origin(1) >= self%emin(1,b)).and.(caxis_origin(1) <= self%emax(1,b)).and. &
          (caxis_origin(3) >= self%emin(3,b)).and.(caxis_origin(3) <= self%emax(3,b))) then
         do_intersect = .true.
         if (present(caxis_block_indexes)) then
            caxis_block_indexes(1) = ceiling((caxis_origin(1) - self%emin(1,b)) / self%dxyz(1,b), I4P)
            caxis_block_indexes(3) = ceiling((caxis_origin(3) - self%emin(3,b)) / self%dxyz(3,b), I4P)
         endif
      endif
   elseif (nint(caxis_direction(3))==1) then
      if ((caxis_origin(2) >= self%emin(2,b)).and.(caxis_origin(2) <= self%emax(2,b)).and. &
          (caxis_origin(1) >= self%emin(1,b)).and.(caxis_origin(1) <= self%emax(1,b))) then
         do_intersect = .true.
         if (present(caxis_block_indexes)) then
            caxis_block_indexes(2) = ceiling((caxis_origin(2) - self%emin(2,b)) / self%dxyz(2,b), I4P)
            caxis_block_indexes(1) = ceiling((caxis_origin(1) - self%emin(1,b)) / self%dxyz(1,b), I4P)
         endif
      endif
   endif
   endfunction do_caxis_intersect

   function do_cplane_intersect(self, grid, b, cplane_origin, cplane_normal, cplane_block_indexes) result(do_intersect)
   !< Return true if a block is intersected by coordinate-plane.
   class(field_object), intent(inout)         :: self                    !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),        intent(in)            :: b                       !< Block index.
   real(R8P),           intent(in)            :: cplane_origin(3)        !< Coordinate-plane origin.
   real(R8P),           intent(in)            :: cplane_normal(3)        !< Coordinate-plane normal.
   integer(I4P),        intent(out), optional :: cplane_block_indexes(3) !< Block-local indexes of cplane intersection.
   logical                                    :: do_intersect            !< Test result.

   do_intersect = grid%do_cplane_intersect(emin=self%emin(:,b),         &
                                                emax=self%emax(:,b),         &
                                                dxyz=self%dxyz(:,b),         &
                                                cplane_origin=cplane_origin, &
                                                cplane_normal=cplane_normal, &
                                                cplane_block_indexes=cplane_block_indexes)
   endfunction do_cplane_intersect

   function do_ray_intersect(self, b, ray_origin, ray_direction) result(do_intersect)
   !< Return true if a block is intersected by ray from ray_origin and oriented as ray_direction vector.
   class(field_object), intent(inout) :: self             !< The field.
   integer(I4P),        intent(in)    :: b                !< Block index.
   real(R8P),           intent(in)    :: ray_origin(3)    !< Ray origin.
   real(R8P),           intent(in)    :: ray_direction(3) !< Ray direction.
   logical                            :: do_intersect     !< Test result.
   logical                            :: must_return      !< Flag to check when to return from procedure.
   real(R8P)                          :: tmin, tmax       !< Minimum maximum ray intersections with box slabs.

   do_intersect = .false.
   must_return = .false.
   tmin = 0._R8P
   tmax = MaxR8P
   call check_slab(bmin=self%emin(1,b), bmax=self%emax(1,b), o=ray_origin(1), d=ray_direction(1), &
                   must_return=must_return, tmin=tmin, tmax=tmax)
   if (must_return) return
   call check_slab(bmin=self%emin(2,b), bmax=self%emax(2,b), o=ray_origin(2), d=ray_direction(2), &
                   must_return=must_return, tmin=tmin, tmax=tmax)
   if (must_return) return
   call check_slab(bmin=self%emin(3,b), bmax=self%emax(3,b), o=ray_origin(3), d=ray_direction(3), &
                   must_return=must_return, tmin=tmin, tmax=tmax)
   if (must_return) return
   ! ray intersects all 3 slabs
   do_intersect = .true.
   contains
      subroutine check_slab(bmin, bmax, o, d, must_return, tmin, tmax)
      !< Perform ray intersection check in a direction-split fashion over slabs.
      real(R8P), intent(in)    :: bmin        !< Box minimum bound in the current direction.
      real(R8P), intent(in)    :: bmax        !< Box maximum bound in the current direction.
      real(R8P), intent(in)    :: o           !< Ray origin in the current direction.
      real(R8P), intent(in)    :: d           !< Ray slope in the current direction.
      logical,   intent(inout) :: must_return !< Flag to check when to return from procedure.
      real(R8P), intent(inout) :: tmin, tmax  !< Minimum maximum ray intersections with box slabs.
      real(R8P)                :: ood, t1, t2 !< Intersection coefficients.
      real(R8P)                :: tmp         !< Temporary buffer.

      if ((d) < 1.E-16_R8P) then
         ! ray is parallel to slab, no hit if origin not within slab
         if ((o < bmin).or.(o > bmax)) then
            must_return = .true.
            return
         endif
      else
         ! compute intersection t value of ray with near and far plane of slab
         ood = 1._R8P / d
         t1 = (bmin - o) * ood
         t2 = (bmax - o) * ood
         ! make t1 be intersection with near plane, t2 with far plane
         if (t1 > t2) then
            tmp = t1
            t1 = t2
            t2 = tmp
         endif
         ! compute the intersection of slab intersection intervals
         if (t1 > tmin) tmin = t1
         if (t2 > tmax) tmax = t2
         ! exit with no collision as soon as slab intersection becomes empty
         if (tmin > tmax) then
            must_return = .true.
            return
         endif
      endif
      endsubroutine check_slab
   endfunction do_ray_intersect

   subroutine initialize(self, grid, maps, tree, nb, file_parameters, nv, verbose, add_adam)
   !< Initialize field.
   !<
   !< `add_adam` mirrors `tree_object%initialize`'s optional dummy of the
   !< same name (same default `.true.`). When true, the tree gains an
   !< ADAM ancestor node (Morton code -1) attributed to MPI rank 0.
   !< The field reflects this by setting `blocks_number = 1` ON RANK 0
   !< ONLY (the one that owns the ADAM block); other ranks keep
   !< `blocks_number = 0`. This matches the `blocks_numbers(0) = 1`
   !< below at line 511 and the `code(1) = -1` ADAM-block convention.
   !< When `add_adam = .false.`, the tree starts empty and the field
   !< follows suit (`blocks_number = 0` on every rank).
   !< The two `add_adam` defaults must agree to keep tree/field state
   !< consistent at end-of-initialize; callers that pass `add_adam` to
   !< one MUST pass the same value to the other.
   class(field_object),    intent(inout)        :: self            !< The field.
   type(grid_object),            intent(in), target   :: grid !< Grid (sibling realm component, threaded in).
   type(maps_object),             intent(in)              :: maps !< Maps (sibling realm component, threaded in).
   type(tree_object),             intent(in)              :: tree !< Tree (sibling realm component, threaded in).
   type(file_ini),         intent(inout)        :: file_parameters !< INI file handler.
   integer(I4P),           intent(in)           :: nb              !< Number of all blocks that can be stored.
   integer(I4P),           intent(in), optional :: nv              !< Number of field variables.
   logical,                intent(in), optional :: verbose         !< Trigger verbose output.
   logical,                intent(in), optional :: add_adam
                                                                   !< Add ADAM ancestor block (mirrors tree initialize's add_adam,
                                                                   !< same default .true.).
   logical                                      :: verbose_        !< Trigger verbose output, local variable.
   logical                                      :: add_adam_       !< Add ADAM ancestor block, local var.

   add_adam_ = .true. ; if (present(add_adam)) add_adam_ = add_adam
   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (verbose_) call mpih%print_message('field_object%initialize start')
   if (allocated(self%req_send_recv)) deallocate(self%req_send_recv)
   allocate(self%req_send_recv(0:mpih%procs_number*2-1))
   self%nb = nb
   if (add_adam_ .and. mpih%myrank == 0_I4P) then
      self%blocks_number = 1   ! ADAM ancestor owned by rank 0 only (consistent with blocks_numbers(0) = 1 below)
   else
      self%blocks_number = 0
   endif
   call self%load_from_ini_file(file_parameters, nv)
   self%block_weight = (grid%ngc+grid%ni+grid%ngc)* &
                       (grid%ngc+grid%nj+grid%ngc)* &
                       (grid%ngc+grid%nk+grid%ngc)*self%nv
   self%block_weight_pic = 0_I4P
   if (self%nb>0) then
      call allocate_variable(var=self%code, ulb=[1,self%nb],&
                             msg=mpih%myrankstr//'field_object%initialize(code) ', verbose=verbose_)
      self%code    = -2_I8P
      self%code(1) = -1_I8P ! first block is assumed to be ADAM
      call allocate_variable(var=self%coordinates, ulb=reshape([1,4, 1,self%nb],[2,2]), &
                             msg=mpih%myrankstr//'field_object%initialize(coordinates) ', verbose=verbose_)
      self%coordinates = 0_I4P
      call allocate_variable(var=self%particles_number, ulb=[1,self%nb],&
                             msg=mpih%myrankstr//'field_object%initialize(particles_number) ', verbose=verbose_)
      self%particles_number = 0_I4P
      call allocate_variable(var=self%emin, ulb=reshape([1,3, 1,self%nb],[2,2]), &
                             msg=mpih%myrankstr//'field_object%initialize(emin) ', verbose=verbose_)
      call allocate_variable(var=self%emax, ulb=reshape([1,3, 1,self%nb],[2,2]), &
                             msg=mpih%myrankstr//'field_object%initialize(emax) ', verbose=verbose_)
      self%emin = 0._R8P
      self%emax = 0._R8P
      self%emin(:,1) = grid%domain_emin
      self%emax(:,1) = grid%domain_emax
      call allocate_variable(var=self%dxyz, ulb=reshape([1,3, 1,self%nb],[2,2]), &
                             msg=mpih%myrankstr//'field_object%initialize(dxyz) ', verbose=verbose_)
      self%dxyz = 0._R8P
      call allocate_variable(var=self%x_cell,                                         &
                             ulb=reshape([1-grid%ngc,grid%ni+grid%ngc, &
                                          1,self%nb],[2,2]),                          &
                             msg=mpih%myrankstr//'field_object%initialize(x_cell) ', verbose=verbose_)
      self%x_cell = 0._R8P
      call allocate_variable(var=self%y_cell,                                         &
                             ulb=reshape([1-grid%ngc,grid%nj+grid%ngc, &
                                          1,self%nb],[2,2]),                          &
                             msg=mpih%myrankstr//'field_object%initialize(y_cell) ', verbose=verbose_)
      self%y_cell = 0._R8P
      call allocate_variable(var=self%z_cell,                                         &
                             ulb=reshape([1-grid%ngc,grid%nk+grid%ngc, &
                                          1,self%nb],[2,2]),                          &
                             msg=mpih%myrankstr//'field_object%initialize(z_cell) ', verbose=verbose_)
      self%z_cell = 0._R8P
      call allocate_variable(var=self%x_node,                                         &
                             ulb=reshape([0-grid%ngc,grid%ni+grid%ngc, &
                                          1,self%nb],[2,2]),                          &
                             msg=mpih%myrankstr//'field_object%initialize(x_node) ', verbose=verbose_)
      self%x_node = 0._R8P
      call allocate_variable(var=self%y_node,                                         &
                             ulb=reshape([0-grid%ngc,grid%nj+grid%ngc, &
                                          1,self%nb],[2,2]),                          &
                             msg=mpih%myrankstr//'field_object%initialize(y_node) ', verbose=verbose_)
      self%y_node = 0._R8P
      call allocate_variable(var=self%z_node,                                         &
                             ulb=reshape([0-grid%ngc,grid%nk+grid%ngc, &
                                          1,self%nb],[2,2]),                          &
                             msg=mpih%myrankstr//'field_object%initialize(z_node) ', verbose=verbose_)
      self%z_node = 0._R8P
      call allocate_variable(var=self%q_work,                                         &
                             ulb=reshape([1,self%nv,                                  &
                                          1-grid%ngc,grid%ni+grid%ngc, &
                                          1-grid%ngc,grid%nj+grid%ngc, &
                                          1-grid%ngc,grid%nk+grid%ngc, &
                                          1,self%nb],[2,5]),                          &
                             msg=mpih%myrankstr//'field_object%initialize(q_work) ', verbose=verbose_)
      self%q_work    = 0._R8P
      call allocate_variable(var=self%residuals, &
                             ulb=[1,self%nv],    &
                             msg=mpih%myrankstr//'field_object%initialize(residuals) ', verbose=verbose_)
      self%residuals = 0._R8P
   endif
   call allocate_variable(var=self%blocks_numbers, ulb=[0,mpih%procs_number-1], &
                          msg=mpih%myrankstr//'field_object%initialize(blocks_numbers) ', verbose=verbose_)
   self%blocks_numbers = 0
   self%blocks_numbers(0) = 1 ! assign adam to proc 0
   self%ngc => grid%ngc
   self%ni  => grid%ni
   self%nj  => grid%nj
   self%nk  => grid%nk
   call self%update_coordinates(maps=maps, tree=tree)
   call self%compute_metrics(grid=grid)
   if (verbose_) print '(A)', self%description()
   if (verbose_) call mpih%print_message('field_object%initialize finish')
   endsubroutine initialize

   subroutine load_blocks(self, grid, basename, q)
   !< Load blocks data, used for restarting.
   !<
   !< Note: blocks memory must be already initialized with enough memory (proper nv,ni,nj,nk,ngc and nb>=blocks number).
   class(field_object), intent(inout) :: self                            !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   character(*),        intent(in)    :: basename                        !< Output base name.
   real(R8P),           intent(inout) :: q(1:,              &
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1:)                           !< Field cell centered variables.
   character(:), allocatable          :: filename                        !< Output file name.
   integer(I4P)                       :: file_unit                       !< Output file unit.
   logical                            :: file_exist                      !< Flag to check file's existance.
   integer(I4P)                       :: blocks_number                   !< Blocks number.
   integer(I4P)                       :: nv, ni, nj, nk, ngc, nv_pic, np !< Dimensions.
   integer(I4P)                       :: b                               !< Counter.

   filename = trim(adjustl(basename))//'-proc'//trim(strz(mpih%myrank,6))//'.fbd'
   inquire(file=filename, exist=file_exist)
   if (file_exist) then
      call mpih%print_message('field_object%load_blocks from file '//filename)
      open(newunit=file_unit, file=filename, form='UNFORMATTED', access='STREAM')
      read(unit=file_unit) nv, ni, nj, nk, ngc, nv_pic, np
      if (nv==self%nv.and.ni==grid%ni.and.nj==grid%nj.and.nk==grid%nk.and.ngc==grid%ngc) then
         read(unit=file_unit) blocks_number
         call mpih%print_message('field blocks number '//trim(str(blocks_number)))
         if (blocks_number <= self%nb) then
            self%blocks_number = blocks_number
            do b=1, self%blocks_number
               read(unit=file_unit) self%code(b)
               read(unit=file_unit) self%coordinates(1:4,b)
               read(unit=file_unit) q(1:self%nv,                                  &
                                      1-grid%ngc:grid%ni+grid%ngc, &
                                      1-grid%ngc:grid%nj+grid%ngc, &
                                      1-grid%ngc:grid%nk+grid%ngc,b)
            enddo
            call self%compute_metrics(grid=grid)
         else
            call mpih%abort(error_code=-102, msg='ERROR: blocks number to read "'//trim(str(blocks_number))//&
                                                      '" is greater than blocks allocated "'//trim(str(self%nb))//'"!')
         endif
      else
         call mpih%abort(error_code=-103,                                                            &
                              msg='ERROR: blocks dimensions to read "'//trim(str([nv, ni, nj, nk, ngc]))//&
                                  '" are different than blocks allocated "'//trim(str([self%nv,           &
                                                                                       grid%ni,      &
                                                                                       grid%nj,      &
                                                                                       grid%nk,      &
                                                                                       grid%ngc]))//'"!')
      endif
      close(file_unit)
      call mpih%print_message('field_object%load_blocks from file '//filename//' completed')
   else
      call mpih%abort(error_code=-104, msg='WARNING: file "'//filename//'" does not exist!')
   endif
   endsubroutine load_blocks

   subroutine load_from_ini_file(self, file_parameters, nv)
   !< Load object data from INI file.
   class(field_object), intent(inout)        :: self            !< The field.
   type(file_ini),      intent(inout)        :: file_parameters !< INI file handler.
   integer(I4P),        intent(in), optional :: nv              !< Number of field variables.
   integer(I4P)                              :: error           !< Error status.
   integer(I4P)                              :: buff_I4P        !< I4P buffer.


   if (present(nv)) then
      self%nv = nv
   else
      call ini_get(file_parameters, INI_SECTION_NAME, 'nv', buff_I4P)
      self%nv = buff_I4P
      call ini_check()
   endif
   endsubroutine load_from_ini_file

   subroutine mark_sphere(self, grid, center, radius, threshold)
   !< Mark blocks to be refined/derefined by sphere distance.
   class(field_object),       intent(inout)        :: self            !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   real(R8P),                 intent(in)           :: center(3)       !< Sphere center coordinates [x,y,z].
   real(R8P),                 intent(in)           :: radius          !< Sphere radius.
   real(R8P),                 intent(in), optional :: threshold       !< Threshold for sphere proximity.
   real(R8P)                                       :: threshold_      !< Threshold for sphere proximity, local var.
   real(R8P)                                       :: block_center(3) !< block center coordinates.
   real(R8P)                                       :: block_diagonal  !< block diagonal.
   real(R8P)                                       :: distance(0:8)   !< Distances between block and sphere.
   real(R8P)                                       :: max_cell_delta  !< Max cell delta.
   integer(I8P)                                    :: b               !< Counter.

   threshold_ = 2.2_R8P ; if (present(threshold)) threshold_ = threshold
   if (allocated(self%refinements_needed)) deallocate(self%refinements_needed)
   allocate(self%refinements_needed(self%blocks_number))
   do b=1, self%blocks_number
      block_center = (self%emax(:,b) + self%emin(:,b)) / 2._R8P
      block_diagonal = sqrt((self%emax(1,b) - self%emin(1,b))**2 + &
                            (self%emax(2,b) - self%emin(2,b))**2 + &
                            (self%emax(3,b) - self%emin(3,b))**2)

      associate (emin=>self%emin(:,b), emax=>self%emax(:,b), ni=>grid%ni, nj=>grid%nj, nk=>grid%nk)
         distance(0) = sphere_distance(point=block_center)
         distance(1) = sphere_distance(point=[emin(1), emin(2), emin(3)])
         distance(2) = sphere_distance(point=[emax(1), emin(2), emin(3)])
         distance(3) = sphere_distance(point=[emin(1), emax(2), emin(3)])
         distance(4) = sphere_distance(point=[emax(1), emax(2), emin(3)])
         distance(5) = sphere_distance(point=[emin(1), emin(2), emax(3)])
         distance(6) = sphere_distance(point=[emax(1), emin(2), emax(3)])
         distance(7) = sphere_distance(point=[emin(1), emax(2), emax(3)])
         distance(8) = sphere_distance(point=[emax(1), emax(2), emax(3)])
         if (maxval(distance(0:8),dim=1)*minval(distance(0:8),dim=1) < 0._R8P) then
            distance(0) = 0._R8P
         endif

         max_cell_delta = max_cell_delta_dist(distance=distance(0))

         if (block_diagonal/min(ni,nj,nk) > max_cell_delta) then
            self%refinements_needed(b) = TO_BE_REFINED
         elseif (block_diagonal/min(ni,nj,nk) * threshold_ < max_cell_delta) then
            self%refinements_needed(b) = TO_BE_DEREFINED
         else
            self%refinements_needed(b) = TO_NOT_TOUCH
         endif
      endassociate
   enddo
   contains
      pure function sphere_distance(point)
      !< Return the distance from a point to the sphere surface, with sign.
      real(R8P), intent(in) :: point(3)        !< Point coordinates.
      real(R8P)             :: sphere_distance !< Distance from sphere surface.

      sphere_distance = sqrt((center(1) - point(1))**2 + &
                             (center(2) - point(2))**2 + &
                             (center(3) - point(3))**2) - radius
      endfunction sphere_distance

      function max_cell_delta_dist(distance) result(delta)
      !< Return the maximum cell delta given a comparison distance.
      real(R8P), intent(in) :: distance !< Comparison distance.
      real(R8P)             :: delta    !< Maximum cell delta admissible.

      if (abs(distance) < epsilon(0._R8P)) then
         delta = 0.001_R8P
      else
         delta = huge(0._R8P)
      endif
      endfunction max_cell_delta_dist
   endsubroutine mark_sphere

   subroutine mark_all_blocks(self, mark)
   !< Mark all blocks to be refined, derefined, ecc.
   class(field_object), intent(inout) :: self !< The tree.
   integer(I4P),        intent(in)    :: mark !< Mark to be imposed [TO_BE_REFINED,...].
   integer(I8P)                       :: b    !< Counter.

   if (allocated(self%refinements_needed)) deallocate(self%refinements_needed)
   allocate(self%refinements_needed(self%blocks_number))
   do b=1, self%blocks_number
      self%refinements_needed(b) = mark
   enddo
   endsubroutine mark_all_blocks

   subroutine mpi_gather_refinements_needed(self)
   !< Gather blocks refinement needed status between MPI processes.
   class(field_object), intent(inout) :: self          !< The field.
   integer(I4P), allocatable          :: recv_count(:) !< Number of blocks that are received from process.
   integer(I8P)                       :: p             !< Counter.

   ! computing received blocks
   allocate(recv_count(0:mpih%procs_number - 1))
   call MPI_ALLGATHER(self%blocks_number, 1_I4P, MPI_INTEGER, recv_count, 1_I4P, MPI_INTEGER, MPI_COMM_WORLD, mpih%error)

   ! computing displacement counts
   if (allocated(self%disp_count)) deallocate(self%disp_count)
   allocate(self%disp_count(0:mpih%procs_number - 1))
   self%disp_count = 0_I4P
   do p=1, mpih%procs_number - 1
      self%disp_count(p) = self%disp_count(p-1) + recv_count(p-1)
   enddo

   if (allocated(self%refinements_needed_all)) deallocate(self%refinements_needed_all)
   allocate(self%refinements_needed_all(sum(recv_count, dim=1)))
   call MPI_ALLGATHERV(self%refinements_needed, self%blocks_number, MPI_INTEGER, &
                       self%refinements_needed_all, recv_count, self%disp_count, MPI_INTEGER, MPI_COMM_WORLD, mpih%error)
   endsubroutine mpi_gather_refinements_needed

   subroutine get_refinements_needed(self, flags, disp)
   !< Return gathered refinement flags and process displacements.
   !< Provides an accessor so callers do not reach into field internals.
   !< Call mpi_gather_refinements_needed before invoking this procedure.
   class(field_object),       intent(in)  :: self     !< The field.
   integer(I4P), allocatable, intent(out) :: flags(:) !< Refinements needed of all blocks.
   integer(I4P), allocatable, intent(out) :: disp(:)  !< Displacement of received blocks per process.

   flags = self%refinements_needed_all
   disp  = self%disp_count
   endsubroutine get_refinements_needed

   subroutine mpi_redistribute(self, grid, maps, tree, q)
   !< Redistribute blocks to processes.
   !< @TODO: Morton codes are not yet redistributed, must be fixed.
   class(field_object), intent(inout) :: self                   !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   type(maps_object),             intent(in)              :: maps !< Maps (sibling realm component, threaded in).
   type(tree_object),             intent(in)              :: tree !< Tree (sibling realm component, threaded in).
   real(R8P),           intent(inout) :: q(1:,              &
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1:)                  !< Field cell centered variables.
   real(R8P),    allocatable          :: send_buffer(:)         !< Send buffer of field cell centered variables.
   real(R8P),    allocatable          :: recv_buffer(:)         !< Recv buffer of field cell centered variables.
   integer(I8P)                       :: send_size, send_offset !< Total size of send buffer.
   integer(I8P)                       :: recv_size, recv_offset !< Total size of recv buffer.
   integer(I4P)                       :: n_keep                 !< Number of keept blocks.
   integer(I4P)                       :: b, bi, p               !< Counter.
   integer(I4P)                       :: ptr_start, ptr_end     !< Counter.
   integer(I4P)                       :: n_recv, n_send         !< Counter.
   integer(I4P), allocatable          :: req_recv(:)            !< MPI request receive flags.
   integer(I4P)                       :: bwt                    !< Block weight total.

   allocate(req_recv(0:mpih%procs_number-1))
   req_recv = MPI_REQUEST_NULL
   associate(bw=>self%block_weight, bw_pic=>self%block_weight_pic)
   bwt = bw + bw_pic
   send_size = 0_I8P ; if (allocated(maps%comm_map_send)) send_size = size(maps%comm_map_send, dim=1) * bwt
   recv_size = 0_I8P ; if (allocated(maps%comm_map_recv)) recv_size = size(maps%comm_map_recv, dim=1) * bwt
   n_keep    = 0_I8P ; if (allocated(maps%local_map    )) n_keep    = size(maps%local_map    , dim=1)
   if (send_size > 0_I8P) allocate(send_buffer(send_size))
   if (recv_size > 0_I8P) allocate(recv_buffer(recv_size))

   if (send_size > 0_I8P) then
      send_offset = 1
      do b=1, size(maps%comm_map_send, dim=1)
         bi = maps%comm_map_send(b)
         send_buffer(send_offset:send_offset+bw-1) = reshape(q(:,:,:,:,bi),[bw])
         send_offset = send_offset + bw
      enddo
   endif

   do p=0, mpih%procs_number - 1_I4P
      ptr_start = maps%comm_map_recv_ptr(p)   * bwt + 1
      ptr_end   = maps%comm_map_recv_ptr(p+1) * bwt
      n_recv    = ptr_end - ptr_start + 1
      if (n_recv > 0) then
         call MPI_IRECV(recv_buffer(ptr_start), n_recv, MPI_REAL8, p, 100, MPI_COMM_WORLD, req_recv(p), mpih%error)
      endif
   enddo

   do p=0, mpih%procs_number - 1_I4P
      ptr_start = maps%comm_map_send_ptr(p)   * bwt + 1
      ptr_end   = maps%comm_map_send_ptr(p+1) * bwt
      n_send    = ptr_end - ptr_start + 1
      if (n_send > 0) then
         call MPI_SEND(send_buffer(ptr_start), n_send, MPI_REAL8, p, 100, MPI_COMM_WORLD, mpih%error)
      endif
   enddo

   call MPI_WAITALL(mpih%procs_number, req_recv, MPI_STATUSES_IGNORE, mpih%error)

   if (recv_size > 0_I8P) then
      recv_offset = 1
      do b=1, size(maps%comm_map_recv, dim=1)
          bi = maps%comm_map_recv(b)
          self%q_work(:,:,:,:,bi) = reshape(recv_buffer(recv_offset:recv_offset + bw -1),&
                                            [self%nv,                                    &
                                             grid%ngc+grid%ni+grid%ngc,   &
                                             grid%ngc+grid%nj+grid%ngc,   &
                                             grid%ngc+grid%nk+grid%ngc])
          recv_offset = recv_offset + bw
      enddo
   endif
   do b=1, n_keep
      self%q_work(:,:,:,:,maps%local_map(b,1)) = q(:,:,:,:,maps%local_map(b,2))
   enddo
   self%blocks_number = n_keep  + recv_size / bwt
   q(:,:,:,:,1:self%blocks_number) = self%q_work(:,:,:,:,1:self%blocks_number)
   call self%update_coordinates(maps=maps, tree=tree)
   call maps%get_block_layout(tree=tree, code=self%code(1:self%blocks_number))
   call self%compute_metrics(grid=grid)
   endassociate
   call MPI_ALLGATHER(self%blocks_number, 1, MPI_INTEGER,  &
                      self%blocks_numbers, 1, MPI_INTEGER, &
                      MPI_COMM_WORLD, mpih%error)
   endsubroutine mpi_redistribute

   subroutine save_blocks(self, grid, basename, q)
   !< Save blocks data, used for restarting.
   !<
   !< Every rank writes its file, with zero blocks if it owns none (issue #42): `load_blocks` reads one file per rank,
   !< so a rank that skipped the save aborted the restart, and a file left by an earlier save of that rank (when it
   !< still owned blocks) would have been read as current. `status='replace'` truncates a longer old file.
   class(field_object), intent(in) :: self      !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   character(*),        intent(in) :: basename  !< Output base name.
   real(R8P),           intent(in) :: q(1:,              &
                                        1-grid%ngc:,&
                                        1-grid%ngc:,&
                                        1-grid%ngc:,&
                                        1:)     !< Field cell centered variables.
   integer(I4P)                    :: file_unit !< Output file unit.
   integer(I4P)                    :: b         !< Counter.

   open(newunit=file_unit,                                                             &
        file=trim(adjustl(basename))//'-proc'//trim(strz(mpih%myrank,6))//'.fbd', &
        form='UNFORMATTED',                                                            &
        access='STREAM',                                                               &
        status='REPLACE')
   write(unit=file_unit) self%nv, grid%ni, grid%nj, grid%nk, grid%ngc, self%nv_pic, self%np
   write(unit=file_unit) self%blocks_number
   do b=1, self%blocks_number
      write(unit=file_unit) self%code(b)
      write(unit=file_unit) self%coordinates(1:4,b)
      write(unit=file_unit) q(1:self%nv,                                  &
                              1-grid%ngc:grid%ni+grid%ngc, &
                              1-grid%ngc:grid%nj+grid%ngc, &
                              1-grid%ngc:grid%nk+grid%ngc,b)
   enddo
   close(file_unit)
   endsubroutine save_blocks

   subroutine update_ghost_local(self, grid, maps, q, seam_guard)
   !< Update (local) ghost cells.
   class(field_object), intent(in)    :: self              !< The base backend.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   type(maps_object),             intent(in)              :: maps !< Maps (sibling realm component, threaded in).
   real(R8P),           intent(inout) :: q(1:,              &
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1:)             !< Field component to be updated.
   logical, intent(in), optional      :: seam_guard        !< Apply the seam fill guard of maps%seam_density_var
                                                           !< (default): .false. for a field that is not the state.
   integer(I4P)                       :: density_var       !< The guard's density index for this field (0: off).
   type(seam_guard_t)                 :: guard             !< The ghost's part of the seam fill guard.
   real(R8P)                          :: value_            !< A seam ghost value.
   integer(I4P)                       :: ic, jc, kc, mf, v !< Counter.
   integer(I4P)                       :: b_recv            !< Index of receiving block.
   integer(I4P)                       :: b_send            !< Index of sending block.
   integer(I4P)                       :: i_recv            !< I recv index.
   integer(I4P)                       :: j_recv            !< J recv index.
   integer(I4P)                       :: k_recv            !< K recv index.
   integer(I4P)                       :: i_send            !< I send index.
   integer(I4P)                       :: j_send            !< J send index.
   integer(I4P)                       :: k_send            !< K send index.
   integer(I4P)                       :: one_or_eight      !< Flag triggering 8 cells mean.
   integer(I4P)                       :: r(1:3)            !< Refinement ratio per axis (1 on an unrefined axis, #46).
   real(R8P)                          :: mean_factor       !< 1 / (r(1) r(2) r(3)), exact (a power of two).

   density_var = maps%seam_density_var
   if (present(seam_guard)) then
      if (.not.seam_guard) density_var = 0_I4P
   endif
   if (.not.allocated(maps%local_map_ghost_cell)) return
   r = maps%refine_ratio
   mean_factor = 1._R8P / real(product(r), R8P)
   associate(local_map_ghost_cell=>maps%local_map_ghost_cell)
   do mf=1, size(local_map_ghost_cell, dim=1)
      b_send       = local_map_ghost_cell(mf,1)
      b_recv       = local_map_ghost_cell(mf,2)
      i_send       = local_map_ghost_cell(mf,3)
      j_send       = local_map_ghost_cell(mf,4)
      k_send       = local_map_ghost_cell(mf,5)
      i_recv       = local_map_ghost_cell(mf,6)
      j_recv       = local_map_ghost_cell(mf,7)
      k_recv       = local_map_ghost_cell(mf,8)
      one_or_eight = local_map_ghost_cell(mf,9)
      ! the seam fill guard (#101): the ghost's part once, before its variables (it reads only real donor cells)
      if (one_or_eight==4 .and. density_var > 0_I4P) &
         call seam_guard_prepare(regime=maps%seam_ghost_fill, meta=int(local_map_ghost_cell(mf,10), I4P), ngc=grid%ngc, &
                                 q=q, i_send=i_send, j_send=j_send, k_send=k_send, b_send=b_send,                       &
                                 density_var=density_var, guard=guard)
      do v=1, size(q, dim=1)
         if (one_or_eight==1) then
            q(v,i_recv,j_recv,k_recv,b_recv) = q(v,i_send,j_send,k_send,b_send)
         elseif (one_or_eight==4) then
            ! coarse->fine seam interpolation (issue #21 N2); metadata in column 10
            value_ = 0._R8P ! the guarded density row takes the prepared value: its interpolant is not needed
            if (v /= density_var) &
               value_ = interp_seam_value(regime=maps%seam_ghost_fill, meta=int(local_map_ghost_cell(mf,10), I4P), &
                                          ngc=grid%ngc, q=q, v=v, i_send=i_send, j_send=j_send, k_send=k_send,     &
                                          b_send=b_send)
            if (density_var > 0_I4P) value_ = seam_guard_value(guard=guard, ngc=grid%ngc, q=q, v=v, i_send=i_send, &
                                                                j_send=j_send, k_send=k_send, b_send=b_send,       &
                                                                density_var=density_var, value_in=value_)
            q(v,i_recv,j_recv,k_recv,b_recv) = value_
         elseif (maps%seam_restriction /= SEAM_RESTRICT_MEAN .and. local_map_ghost_cell(mf,10) /= 0) then
            ! fine->coarse restriction, 6-point Lagrange or WENO (issue #68 C1, C3); codes and regime in column 10
            q(v,i_recv,j_recv,k_recv,b_recv) = restrict_seam_high_order(meta=int(local_map_ghost_cell(mf,10), I4P), &
                                                                        ngc=grid%ngc, q=q, v=v, i_send=i_send,      &
                                                                        j_send=j_send, k_send=k_send, b_send=b_send)
         else
            ! fine->coarse restriction: the mean of the r(1) r(2) r(3) finer cells
            q(v,i_recv,j_recv,k_recv,b_recv) = 0._R8P
            do kc=0,r(3)-1 ; do jc=0,r(2)-1 ; do ic=0,r(1)-1
               q(v,i_recv,j_recv,k_recv,b_recv) = q(v,i_recv,   j_recv,   k_recv,   b_recv) + &
                                                  q(v,i_send+ic,j_send+jc,k_send+kc,b_send)
            enddo ; enddo ; enddo
            q(v,i_recv,j_recv,k_recv,b_recv) = q(v,i_recv,j_recv,k_recv,b_recv) * mean_factor
         endif
      enddo
   enddo
   endassociate
   endsubroutine update_ghost_local

   subroutine reduce_ghost_local(self, grid, maps, q, v_first, v_last)
   !< Fold (local) ghost cells back onto the cells they mirror: the transpose of update_ghost_local.
   !<
   !< Meant for quantities deposited by sources owned by one block (e.g. PIC charge/current), whose stencil spills into the
   !< ghost cells of the owner block: those contributions belong to the interior cells of the neighbour block that the
   !< ghosts mirror. For every same-level map row the ghost value is added to its donor cell, then the ghost is refilled
   !< with the (now complete) donor value, so that the result equals a single-block deposit of the same sources. Ghosts
   !< without a map row (physical boundaries) are left untouched. Only variables v_first:v_last are processed.
   !< Rows of 2:1 seams (coarse<->fine) have no transpose implemented yet: their presence is an error.
   class(field_object), intent(in)    :: self              !< The field.
   type(grid_object),   intent(in)    :: grid              !< Grid (sibling realm component, threaded in).
   type(maps_object),   intent(in)    :: maps              !< Maps (sibling realm component, threaded in).
   real(R8P),           intent(inout) :: q(1:,              &
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1:)             !< Field component to be reduced.
   integer(I4P),        intent(in)    :: v_first           !< First variable to reduce.
   integer(I4P),        intent(in)    :: v_last            !< Last variable to reduce.
   integer(I4P)                       :: mf, v             !< Counter.
   integer(I4P)                       :: b_recv, b_send    !< Receiving (ghost) and sending (donor) blocks.
   integer(I4P)                       :: i_recv, j_recv, k_recv !< Ghost cell.
   integer(I4P)                       :: i_send, j_send, k_send !< Donor cell.

   if (.not.allocated(maps%local_map_ghost_cell)) return
   associate(local_map_ghost_cell=>maps%local_map_ghost_cell)
   if (any(local_map_ghost_cell(:,9) /= 1_I8P)) &
      call mpih%error_stop(msg=': reduce_ghost_local does not support 2:1 (AMR) ghost rows')
   do v=v_first, v_last
      do mf=1, size(local_map_ghost_cell, dim=1)
         b_send = local_map_ghost_cell(mf,1) ; b_recv = local_map_ghost_cell(mf,2)
         i_send = local_map_ghost_cell(mf,3) ; j_send = local_map_ghost_cell(mf,4) ; k_send = local_map_ghost_cell(mf,5)
         i_recv = local_map_ghost_cell(mf,6) ; j_recv = local_map_ghost_cell(mf,7) ; k_recv = local_map_ghost_cell(mf,8)
         q(v,i_send,j_send,k_send,b_send) = q(v,i_send,j_send,k_send,b_send) + q(v,i_recv,j_recv,k_recv,b_recv)
      enddo
   enddo
   ! refill only after every fold is complete: a donor may receive from several ghosts (edges, corners)
   do v=v_first, v_last
      do mf=1, size(local_map_ghost_cell, dim=1)
         b_send = local_map_ghost_cell(mf,1) ; b_recv = local_map_ghost_cell(mf,2)
         i_send = local_map_ghost_cell(mf,3) ; j_send = local_map_ghost_cell(mf,4) ; k_send = local_map_ghost_cell(mf,5)
         i_recv = local_map_ghost_cell(mf,6) ; j_recv = local_map_ghost_cell(mf,7) ; k_recv = local_map_ghost_cell(mf,8)
         q(v,i_recv,j_recv,k_recv,b_recv) = q(v,i_send,j_send,k_send,b_send)
      enddo
   enddo
   endassociate
   endsubroutine reduce_ghost_local

   subroutine reduce_ghost_mpi(self, grid, maps, q, v_first, v_last)
   !< Fold the ghost cells filled by other ranks back onto their donor cells: the transpose of update_ghost_mpi.
   !<
   !< MPI twin of reduce_ghost_local, for deposited quantities (e.g. PIC charge/current). The forward maps and buffers are
   !< reused with the roles swapped: every received ghost is packed into its receive-buffer slot, the receive segments
   !< travel back to the ranks that sent them, and each send-map row adds its slot to the donor cell. Superseded slots of
   !< the deduplicated receive map stay zero. The ghosts are NOT refilled: the caller completes the reduction with
   !< update_ghost_local + update_ghost_mpi once every fold (local and MPI) is done. Collective: every rank must call it.
   !< Only same-level rows are supported (2:1 seams have no transpose yet); see check_reduce_ghost_maps for the disjointness
   !< of the local and MPI maps that makes the two folds add each ghost exactly once.
   class(field_object), intent(inout) :: self              !< The field.
   type(grid_object),   intent(in)    :: grid              !< Grid (sibling realm component, threaded in).
   type(maps_object),   intent(inout) :: maps              !< Maps (sibling realm component, threaded in).
   real(R8P),           intent(inout) :: q(1:,              &
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1-grid%ngc:,&
                                           1:)             !< Field component to be reduced.
   integer(I4P),        intent(in)    :: v_first           !< First variable to reduce.
   integer(I4P),        intent(in)    :: v_last            !< Last variable to reduce.
   integer(I4P)                       :: p, sf, rf         !< Counters.
   integer(I4P)                       :: ptr_start, ptr_end, n_slots !< Buffer segment.
   integer(I4P)                       :: b, i, j, k, v, c  !< Map row entries.

   if (mpih%procs_number == 1_I4P) return
   associate(procs_number=>mpih%procs_number, error=>mpih%error, req_send_recv=>self%req_send_recv, &
             recv_buffer_ghost=>maps%recv_buffer_ghost, send_buffer_ghost=>maps%send_buffer_ghost)
   if (allocated(maps%comm_map_send_ghost_cell)) then
      if (any(maps%comm_map_send_ghost_cell(:,7) /= 1_I8P)) &
         call mpih%error_stop(msg=': reduce_ghost_mpi does not support 2:1 (AMR) ghost rows')
   endif
   req_send_recv = MPI_REQUEST_NULL
   if (allocated(maps%recv_buffer_ghost)) recv_buffer_ghost = 0._R8P
   if (allocated(maps%comm_map_recv_ghost_cell)) then
      do rf=1, size(maps%comm_map_recv_ghost_cell, dim=1)
         v = int(maps%comm_map_recv_ghost_cell(rf,6), I4P)
         if (v < v_first .or. v > v_last) cycle
         c = int(maps%comm_map_recv_ghost_cell(rf,1), I4P) ; b = int(maps%comm_map_recv_ghost_cell(rf,2), I4P)
         i = int(maps%comm_map_recv_ghost_cell(rf,3), I4P) ; j = int(maps%comm_map_recv_ghost_cell(rf,4), I4P)
         k = int(maps%comm_map_recv_ghost_cell(rf,5), I4P)
         recv_buffer_ghost(c) = q(v,i,j,k,b)
      enddo
   endif
   ! the receive segments go back to their senders, which collect them in their send segments
   do p=0, procs_number - 1_I4P
      ptr_start = maps%comm_map_send_ptr_ghost(p) + 1 ; ptr_end = maps%comm_map_send_ptr_ghost(p+1)
      n_slots = ptr_end - ptr_start + 1
      if (n_slots > 0) call MPI_IRECV(send_buffer_ghost(ptr_start), n_slots, MPI_REAL8, p, 101, MPI_COMM_WORLD, &
                                      req_send_recv(p), error)
   enddo
   do p=0, procs_number - 1_I4P
      ptr_start = maps%comm_map_recv_ptr_ghost(p) + 1 ; ptr_end = maps%comm_map_recv_ptr_ghost(p+1)
      n_slots = ptr_end - ptr_start + 1
      if (n_slots > 0) call MPI_ISEND(recv_buffer_ghost(ptr_start), n_slots, MPI_REAL8, p, 101, MPI_COMM_WORLD, &
                                      req_send_recv(p+procs_number), error)
   enddo
   call MPI_WAITALL(procs_number * 2, req_send_recv, MPI_STATUSES_IGNORE, error)
   ! a donor may receive from several slots (edges, corners): sequential accumulation
   if (allocated(maps%comm_map_send_ghost_cell)) then
      do sf=1, size(maps%comm_map_send_ghost_cell, dim=1)
         v = int(maps%comm_map_send_ghost_cell(sf,5), I4P)
         if (v < v_first .or. v > v_last) cycle
         b = int(maps%comm_map_send_ghost_cell(sf,1), I4P) ; i = int(maps%comm_map_send_ghost_cell(sf,2), I4P)
         j = int(maps%comm_map_send_ghost_cell(sf,3), I4P) ; k = int(maps%comm_map_send_ghost_cell(sf,4), I4P)
         c = int(maps%comm_map_send_ghost_cell(sf,6), I4P)
         q(v,i,j,k,b) = q(v,i,j,k,b) + send_buffer_ghost(c)
      enddo
   endif
   endassociate
   endsubroutine reduce_ghost_mpi

   subroutine check_reduce_ghost_maps(self, grid, maps)
   !< Check that the transposed ghost updates (reduce_ghost_local + reduce_ghost_mpi) fold every ghost cell once at most:
   !< a ghost listed by two map rows (two local rows, two MPI rows, or one of each) would be added twice. The forward update
   !< tolerates such duplicates (last writer wins), the transpose does not. Only same-level maps are meaningful here.
   class(field_object), intent(in) :: self          !< The field.
   type(grid_object),   intent(in) :: grid          !< Grid (sibling realm component, threaded in).
   type(maps_object),   intent(in) :: maps          !< Maps (sibling realm component, threaded in).
   integer(I4P), allocatable       :: hits(:,:,:,:) !< Number of rows per ghost cell.
   integer(I4P)                    :: mf, rf, v_ref !< Counters.
   integer(I4P)                    :: duplicated    !< Ghost cells listed more than once.

   allocate(hits(1-grid%ngc:grid%ni+grid%ngc, 1-grid%ngc:grid%nj+grid%ngc, 1-grid%ngc:grid%nk+grid%ngc, &
                 1:max(1_I4P,self%blocks_number)))
   hits = 0_I4P
   if (allocated(maps%local_map_ghost_cell)) then
      do mf=1, size(maps%local_map_ghost_cell, dim=1)
         associate(row=>maps%local_map_ghost_cell(mf,:))
         hits(row(6),row(7),row(8),row(2)) = hits(row(6),row(7),row(8),row(2)) + 1_I4P
         endassociate
      enddo
   endif
   if (allocated(maps%comm_map_recv_ghost_cell)) then
      if (size(maps%comm_map_recv_ghost_cell, dim=1) > 0) then
         v_ref = int(minval(maps%comm_map_recv_ghost_cell(:,6)), I4P) ! rows exist for every variable: count one
         do rf=1, size(maps%comm_map_recv_ghost_cell, dim=1)
            associate(row=>maps%comm_map_recv_ghost_cell(rf,:))
            if (row(6) == v_ref) hits(row(3),row(4),row(5),row(2)) = hits(row(3),row(4),row(5),row(2)) + 1_I4P
            endassociate
         enddo
      endif
   endif
   duplicated = count(hits > 1_I4P)
   if (duplicated > 0_I4P) call mpih%error_stop(msg=': '//trim(str(duplicated, .true.))//' ghost cells are filled by more '// &
                                                    'than one map row: their deposits would be folded twice')
   endsubroutine check_reduce_ghost_maps

   pure function interp_seam_ghost(regime, meta, ngc, q, v, i_send, j_send, k_send, b_send, density_var) result(value_)
   !< The coarse->fine seam ghost value of one (variable, fine ghost) pair: the interpolant of `interp_seam_value`, with
   !< the guard of issue #101 when `density_var > 0` (`seam_guard_prepare`, `seam_guard_value`). This per-row form
   !< recomputes the ghost's part of the guard; the loops that fill every variable of a ghost call the two parts
   !< themselves and prepare once per ghost (the same arithmetic: the result is bitwise the same).
   integer(I4P), intent(in) :: regime          !< Active fill regime (SEAM_FILL_*).
   integer(I4P), intent(in) :: meta            !< Packed interpolation metadata (see seam_meta_pack).
   integer(I4P), intent(in) :: ngc             !< Ghost cells number (bounds of q).
   real(R8P),    intent(in) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Field variables.
   integer(I4P), intent(in) :: v               !< Variable index.
   integer(I4P), intent(in) :: i_send          !< Anchor donor cell, i.
   integer(I4P), intent(in) :: j_send          !< Anchor donor cell, j.
   integer(I4P), intent(in) :: k_send          !< Anchor donor cell, k.
   integer(I4P), intent(in) :: b_send          !< Donor block index.
   integer(I4P), intent(in) :: density_var     !< Density index for the guard, 0 for none (`maps%seam_density_var`).
   real(R8P)                :: value_          !< Fine-ghost value.
   type(seam_guard_t)       :: guard           !< The ghost's part of the guard.

   value_ = interp_seam_value(regime=regime, meta=meta, ngc=ngc, q=q, v=v, i_send=i_send, j_send=j_send, &
                              k_send=k_send, b_send=b_send)
   if (density_var > 0_I4P) then
      call seam_guard_prepare(regime=regime, meta=meta, ngc=ngc, q=q, i_send=i_send, j_send=j_send, k_send=k_send, &
                              b_send=b_send, density_var=density_var, guard=guard)
      value_ = seam_guard_value(guard=guard, ngc=ngc, q=q, v=v, i_send=i_send, j_send=j_send, k_send=k_send, &
                                b_send=b_send, density_var=density_var, value_in=value_)
   endif
   endfunction interp_seam_ghost

   pure subroutine seam_guard_prepare(regime, meta, ngc, q, i_send, j_send, k_send, b_send, density_var, guard)
   !< The ghost's part of the seam fill guard of issue #101 (on when `density_var > 0`: the density, followed by the
   !< three momenta, the conservative layout rho, rho u, rho v, rho w), the same for every variable of the ghost: its
   !< interpolated density clamped to the monotonicity-preserving bound of the coarse cells' densities around it
   !< (`seam_mp_bound`, Suresh-Huynh), the density footprint (for the velocities) and the injection decision (the
   !< clamped density below `SEAM_DENSITY_GUARD`, 0.1, times the anchor's). `seam_guard_value` applies it to a variable.
   !< At the corners of a refined region the tricubic overshoots of density and momentum made the ghosts' velocity, and
   !< the corner cells', run away (clamping density and momentum apart left the ratio free); on smooth data the clamps
   !< move a value by its O(h^3) excess at most. It reads only the donor's real cells (the tricubic footprint), never a
   !< ghost being filled, so it may be computed once per ghost, before its variables, or again for each.
   integer(I4P),       intent(in)  :: regime          !< Active fill regime (SEAM_FILL_*).
   integer(I4P),       intent(in)  :: meta            !< Packed interpolation metadata (see seam_meta_pack).
   integer(I4P),       intent(in)  :: ngc             !< Ghost cells number (bounds of q).
   real(R8P),          intent(in)  :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Field variables.
   integer(I4P),       intent(in)  :: i_send          !< Anchor donor cell, i.
   integer(I4P),       intent(in)  :: j_send          !< Anchor donor cell, j.
   integer(I4P),       intent(in)  :: k_send          !< Anchor donor cell, k.
   integer(I4P),       intent(in)  :: b_send          !< Donor block index.
   integer(I4P),       intent(in)  :: density_var     !< Density index (> 0).
   type(seam_guard_t), intent(out) :: guard           !< The ghost's part of the guard.
   integer(I4P)                    :: p3(1:3)         !< Compatible anchor position per direction (unused).
   integer(I4P)                    :: p6(1:3)         !< Quintic anchor position per direction (unused).
   real(R8P)                       :: lo, hi          !< MP bound.
   integer(I4P)                    :: n2(1:3)         !< Bracketing nodes (unused here).
   logical                         :: edge(1:3)       !< Edge flags (unused here).
   integer(I4P)                    :: ii, jj, kk      !< Footprint counters.

   call seam_meta_unpack(meta=meta, sub=guard%sub, p4=guard%p4, p3=p3, p6=p6)
   ! the footprint nodes seam_mp_bound reads: all 4 along a refined direction, the anchor along an unrefined one
   guard%g_lo = merge(guard%p4, 1_I4P, guard%sub == SEAM_SUB_COINCIDENT)
   guard%g_hi = merge(guard%p4, 4_I4P, guard%sub == SEAM_SUB_COINCIDENT)
   guard%fp_rho = 0._R8P
   guard%rho = interp_seam_value(regime=regime, meta=meta, ngc=ngc, q=q, v=density_var, i_send=i_send, j_send=j_send, &
                                 k_send=k_send, b_send=b_send)
   do kk=guard%g_lo(3), guard%g_hi(3)
      do jj=guard%g_lo(2), guard%g_hi(2)
         do ii=guard%g_lo(1), guard%g_hi(1)
            guard%fp_rho(ii,jj,kk) = q(density_var, i_send+ii-guard%p4(1), j_send+jj-guard%p4(2), &
                                       k_send+kk-guard%p4(3), b_send)
         enddo
      enddo
   enddo
   call seam_bracket_nodes(sub=guard%sub, anchor_pos=guard%p4, n2=n2, edge=edge, b_lo=guard%b_lo, b_hi=guard%b_hi)
   ! the bracketing cells' range lies inside the MP bound: a density inside it is never clamped (the full bound skipped)
   call seam_bracket_range(footprint=guard%fp_rho, anchor_pos=guard%p4, b_lo=guard%b_lo, b_hi=guard%b_hi, lo=lo, hi=hi)
   if (.not.(guard%rho >= lo .and. guard%rho <= hi)) then
      call seam_mp_bound(footprint=guard%fp_rho, sub=guard%sub, anchor_pos=guard%p4, lo=lo, hi=hi)
      ! explicit comparisons, not min/max: a NaN is kept alike by every compiler (gfortran and nvfortran differ)
      if (guard%rho < lo) guard%rho = lo
      if (guard%rho > hi) guard%rho = hi
   endif
   guard%inject = .not.(guard%rho > SEAM_DENSITY_GUARD * q(density_var, i_send, j_send, k_send, b_send))
   endsubroutine seam_guard_prepare

   pure function seam_guard_value(guard, ngc, q, v, i_send, j_send, k_send, b_send, density_var, value_in) result(value_)
   !< The seam fill guard of issue #101 applied to variable `v` of a ghost (`value_in`, its interpolant), from the
   !< ghost's part `guard` (`seam_guard_prepare`): the anchor's value if the ghost injects; the clamped density for the
   !< density; for a momentum, the clamped density times the velocity value_in/rho clamped to the MP bound of the coarse
   !< cells' velocities; any other variable unchanged.
   type(seam_guard_t), intent(in) :: guard           !< The ghost's part of the guard.
   integer(I4P),       intent(in) :: ngc             !< Ghost cells number (bounds of q).
   real(R8P),          intent(in) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Field variables.
   integer(I4P),       intent(in) :: v               !< Variable index.
   integer(I4P),       intent(in) :: i_send          !< Anchor donor cell, i.
   integer(I4P),       intent(in) :: j_send          !< Anchor donor cell, j.
   integer(I4P),       intent(in) :: k_send          !< Anchor donor cell, k.
   integer(I4P),       intent(in) :: b_send          !< Donor block index.
   integer(I4P),       intent(in) :: density_var     !< Density index (> 0).
   real(R8P),          intent(in) :: value_in        !< The interpolant of variable v.
   real(R8P)                      :: value_          !< Fine-ghost value.
   real(R8P)                      :: fp_u(1:4,1:4,1:4) !< Tricubic footprint of the velocity component of v.
   real(R8P)                      :: lo, hi          !< MP bound.
   real(R8P)                      :: u               !< Velocity component of v (clamped).
   integer(I4P)                   :: ii, jj, kk      !< Footprint counters.

   value_ = value_in
   if (guard%inject) then
      value_ = q(v, i_send, j_send, k_send, b_send)
   elseif (v == density_var) then
      value_ = guard%rho
   elseif (v > density_var .and. v <= density_var + 3_I4P) then
      u = value_in / guard%rho
      ! the bracketing cells' velocity range lies inside the MP bound: a velocity inside it is never clamped
      fp_u = 0._R8P
      do kk=guard%b_lo(3), guard%b_hi(3)
         do jj=guard%b_lo(2), guard%b_hi(2)
            do ii=guard%b_lo(1), guard%b_hi(1)
               fp_u(ii,jj,kk) = q(v, i_send+ii-guard%p4(1), j_send+jj-guard%p4(2), k_send+kk-guard%p4(3), b_send) / &
                                guard%fp_rho(ii,jj,kk)
            enddo
         enddo
      enddo
      call seam_bracket_range(footprint=fp_u, anchor_pos=guard%p4, b_lo=guard%b_lo, b_hi=guard%b_hi, lo=lo, hi=hi)
      if (u >= lo .and. u <= hi) then
         value_ = guard%rho * u
         return
      endif
      do kk=guard%g_lo(3), guard%g_hi(3)
         do jj=guard%g_lo(2), guard%g_hi(2)
            do ii=guard%g_lo(1), guard%g_hi(1)
               fp_u(ii,jj,kk) = q(v, i_send+ii-guard%p4(1), j_send+jj-guard%p4(2), k_send+kk-guard%p4(3), b_send) / &
                                guard%fp_rho(ii,jj,kk)
            enddo
         enddo
      enddo
      call seam_mp_bound(footprint=fp_u, sub=guard%sub, anchor_pos=guard%p4, lo=lo, hi=hi)
      if (u < lo) u = lo
      if (u > hi) u = hi
      value_ = guard%rho * u
   endif
   endfunction seam_guard_value

   pure function interp_seam_value(regime, meta, ngc, q, v, i_send, j_send, k_send, b_send) result(value_)
   !< Evaluate the coarse->fine seam ghost interpolant for one (variable, fine
   !< ghost) pair (issue #21 N2): gather the donor footprint around the anchor
   !< `(i_send,j_send,k_send)` of block `b_send` and compose the 1D weights of
   !< the active regime. The anchor and the shift-clamped positions in `meta`
   !< guarantee the footprint reads REAL donor cells only (G3).
   integer(I4P), intent(in) :: regime          !< Active fill regime (SEAM_FILL_*).
   integer(I4P), intent(in) :: meta            !< Packed interpolation metadata (see seam_meta_pack).
   integer(I4P), intent(in) :: ngc             !< Ghost cells number (bounds of q).
   real(R8P),    intent(in) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Field variables.
   integer(I4P), intent(in) :: v               !< Variable index.
   integer(I4P), intent(in) :: i_send          !< Anchor donor cell, i.
   integer(I4P), intent(in) :: j_send          !< Anchor donor cell, j.
   integer(I4P), intent(in) :: k_send          !< Anchor donor cell, k.
   integer(I4P), intent(in) :: b_send          !< Donor block index.
   real(R8P)                :: value_          !< Interpolated fine-ghost value.
   real(R8P)                :: fp4(1:4,1:4,1:4) !< Tricubic donor footprint.
   real(R8P)                :: fp3(1:3,1:3,1:3) !< Compatible donor footprint.
   real(R8P)                :: fp6(1:6,1:6,1:6) !< Quintic donor footprint.
   integer(I4P)             :: sub(1:3)        !< Octant sub-position per direction.
   integer(I4P)             :: p4(1:3)         !< Tricubic anchor position per direction.
   integer(I4P)             :: p3(1:3)         !< Compatible anchor position per direction.
   integer(I4P)             :: p6(1:3)         !< Quintic anchor position per direction.
   integer(I4P)             :: lo(1:3), hi(1:3) !< Quintic footprint nodes gathered per direction.
   integer(I4P)             :: ii, jj, kk      !< Footprint counters.

   call seam_meta_unpack(meta=meta, sub=sub, p4=p4, p3=p3, p6=p6)
   if (regime == SEAM_FILL_QUINTIC .or. regime == SEAM_FILL_WENO6 .or. regime == SEAM_FILL_QUINTIC_MP) then
      ! issue #68 D1, D2: an unrefined direction gathers the anchor only (the evaluators read nothing else along it)
      lo = 1_I4P
      hi = 6_I4P
      where (sub == SEAM_SUB_COINCIDENT)
         lo = p6
         hi = p6
      endwhere
      fp6 = 0._R8P
      do kk=lo(3), hi(3)
         do jj=lo(2), hi(2)
            do ii=lo(1), hi(1)
               fp6(ii,jj,kk) = q(v, i_send+ii-p6(1), j_send+jj-p6(2), k_send+kk-p6(3), b_send)
            enddo
         enddo
      enddo
      if (regime == SEAM_FILL_WENO6) then
         value_ = seam_interpolate_weno6(footprint=fp6, sub=sub, anchor_pos=p6)
      elseif (regime == SEAM_FILL_QUINTIC_MP) then
         value_ = seam_interpolate_quintic_mp(footprint=fp6, sub=sub, anchor_pos=p6)
      else
         value_ = seam_interpolate_quintic(footprint=fp6, sub=sub, anchor_pos=p6)
      endif
   elseif (regime == SEAM_FILL_COMPATIBLE) then
      do kk=1, 3
         do jj=1, 3
            do ii=1, 3
               fp3(ii,jj,kk) = q(v, i_send+ii-p3(1), j_send+jj-p3(2), k_send+kk-p3(3), b_send)
            enddo
         enddo
      enddo
      value_ = seam_interpolate_compatible(footprint=fp3, sub=sub, anchor_pos=p3)
   else
      do kk=1, 4
         do jj=1, 4
            do ii=1, 4
               fp4(ii,jj,kk) = q(v, i_send+ii-p4(1), j_send+jj-p4(2), k_send+kk-p4(3), b_send)
            enddo
         enddo
      enddo
      value_ = seam_interpolate_tricubic(footprint=fp4, sub=sub, anchor_pos=p4)
   endif
   endfunction interp_seam_value

   pure function restrict_seam_high_order(meta, ngc, q, v, i_send, j_send, k_send, b_send) result(value_)
   !< Evaluate the high-order restriction of one (variable, coarse ghost) pair to the coarse centre, which sits midway
   !< between the fine cells `first` and `first + 1` of each refined direction (`(i_send,j_send,k_send)` is the first
   !< fine cell of block `b_send`); the footprint `first - code .. first - code + 5` is kept inside the donor block by
   !< the codes of `meta` (`seam_restriction_code`), which also carries the regime (`seam_restriction_meta_pack`):
   !< - 6-point Lagrange (issue #68 C1): the tensor product of the 1D weights `SEAM_W_LAGRANGE6`, summed direction by
   !<   direction (x innermost), the same order as the FNL twin;
   !< - WENO (issue #68 C3): `seam_restriction_weno6` on the gathered footprint.
   !< An unrefined direction (code `SEAM_RESTRICT_IDENTITY`) reads the cell itself only.
   integer(I4P), intent(in) :: meta            !< Packed restriction codes and regime (seam_restriction_meta_pack).
   integer(I4P), intent(in) :: ngc             !< Ghost cells number (bounds of q).
   real(R8P),    intent(in) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Field variables.
   integer(I4P), intent(in) :: v               !< Variable index.
   integer(I4P), intent(in) :: i_send          !< First fine cell of the restricted pair, i.
   integer(I4P), intent(in) :: j_send          !< First fine cell of the restricted pair, j.
   integer(I4P), intent(in) :: k_send          !< First fine cell of the restricted pair, k.
   integer(I4P), intent(in) :: b_send          !< Donor block index.
   real(R8P)                :: value_          !< Restricted coarse-ghost value.
   integer(I4P)             :: code(1:3)       !< Restriction code per direction.
   integer(I4P)             :: regime          !< Restriction regime.
   integer(I4P)             :: n(1:3)          !< Footprint nodes per direction (6, or 1 unrefined).
   integer(I4P)             :: s(1:3)          !< First footprint cell per direction.
   real(R8P)                :: sum_x, sum_y    !< Partial sums.
   real(R8P)                :: u(1:6,1:6,1:6)  !< Gathered footprint (WENO).
   integer(I4P)             :: ii, jj, kk      !< Footprint counters.

   call seam_restriction_meta_unpack(meta=meta, code=code, regime=regime)
   n = 6_I4P
   where (code == SEAM_RESTRICT_IDENTITY) n = 1_I4P
   s = [i_send, j_send, k_send]
   where (code /= SEAM_RESTRICT_IDENTITY) s = s - code
   if (regime == SEAM_RESTRICT_WENO6) then
      u = 0._R8P
      do kk=1, n(3)
         do jj=1, n(2)
            do ii=1, n(1)
               u(ii,jj,kk) = q(v, s(1)+ii-1, s(2)+jj-1, s(3)+kk-1, b_send)
            enddo
         enddo
      enddo
      value_ = seam_restriction_weno6(code=code, u=u)
      return
   endif
   value_ = 0._R8P
   do kk=1, n(3)
      sum_y = 0._R8P
      do jj=1, n(2)
         sum_x = 0._R8P
         do ii=1, n(1)
            sum_x = sum_x + SEAM_W_LAGRANGE6(ii,code(1)) * q(v, s(1)+ii-1, s(2)+jj-1, s(3)+kk-1, b_send)
         enddo
         sum_y = sum_y + SEAM_W_LAGRANGE6(jj,code(2)) * sum_x
      enddo
      value_ = value_ + SEAM_W_LAGRANGE6(kk,code(3)) * sum_y
   enddo
   endfunction restrict_seam_high_order

   subroutine update_ghost_mpi(self, grid, maps, q, step, seam_guard)
   !< Update ghost cells within other processes.
   class(field_object), intent(inout)        :: self                               !< The base backend.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   type(maps_object),             intent(inout)              :: maps !< Maps (sibling realm component, threaded in).
   real(R8P),           intent(inout)        :: q(1:,              &
                                                  1-grid%ngc:,&
                                                  1-grid%ngc:,&
                                                  1-grid%ngc:,&
                                                  1:)                              !< Field component to be updated.
   integer(I4P),        intent(in), optional :: step                               !< Step to be perfordmed in asyncronous comp.
   logical,             intent(in), optional :: seam_guard                         !< Apply the seam fill guard (default):
                                                                                   !< .false. for a field that is not the state.
   integer(I4P)                              :: density_var                        !< The guard's density index (0: off).
   integer(I4P)                              :: vc                                 !< Variables present in q (<= state nv).
   type(seam_guard_t)                        :: guard                              !< The ghost's part of the guard.
   integer(I4P)                              :: guard_key(1:5)                     !< Donor cell and meta of a row.
   integer(I4P)                              :: guard_last(1:5)                    !< Those of the prepared guard.
   real(R8P)                                 :: value_                             !< A seam ghost value.
   logical                                   :: do_step(3)                         !< Steps performed in async comp.
   integer(I4P)                              :: p                                  !< Counter.
   integer(I4P)                              :: ptr_start, ptr_end                 !< Counter.
   integer(I4P)                              :: n_recv, n_send                     !< Counter.
   integer(I4P)                              :: ic, jc, kc, sf                     !< Counter.
   integer(I4P)                              :: b_send,i_send,j_send,k_send,v_send !< Send indexes.
   integer(I4P)                              :: c_recv                             !< Counter.
   integer(I4P)                              :: one_or_eight                       !< Flag triggering 8 cells mean.
   integer(I4P)                              :: r(1:3)                             !< Refinement ratio per axis (#46).
   real(R8P)                                 :: mean_factor                        !< 1 / (r(1) r(2) r(3)), exact.
   integer(I4P)                              :: rf                                 !< Counter.
   integer(I4P)                              :: b_recv,i_recv,j_recv,k_recv,v_recv !< Receive indexes.
   integer(I4P)                              :: c_send                             !< Counter.

   density_var = maps%seam_density_var
   vc = size(q, dim=1)
   if (present(seam_guard)) then
      if (.not.seam_guard) density_var = 0_I4P
   endif
   associate(procs_number=>mpih%procs_number,                       &
             error=>mpih%error,                                     &
             req_send_recv=>self%req_send_recv,                     &
             comm_map_send_ptr_ghost=>maps%comm_map_send_ptr_ghost, &
             comm_map_recv_ptr_ghost=>maps%comm_map_recv_ptr_ghost, &
             recv_buffer_ghost=>maps%recv_buffer_ghost,             &
             send_buffer_ghost=>maps%send_buffer_ghost,             &
             ngc=>grid%ngc)
   do_step = .true.
   if (present(step)) then
      do_step = .false.
      do_step(step) = .true.
   endif

   if (do_step(1)) then
      req_send_recv = MPI_REQUEST_NULL
      if (allocated(maps%comm_map_send_ghost_cell)) then
         r = maps%refine_ratio
         mean_factor = 1._R8P / real(product(r), R8P)
         guard_last = -huge(1_I4P) ! no guard prepared yet
         do sf=1, size(maps%comm_map_send_ghost_cell, dim=1)
            b_send       = maps%comm_map_send_ghost_cell(sf,1)
            i_send       = maps%comm_map_send_ghost_cell(sf,2)
            j_send       = maps%comm_map_send_ghost_cell(sf,3)
            k_send       = maps%comm_map_send_ghost_cell(sf,4)
            v_send       = maps%comm_map_send_ghost_cell(sf,5)
            if (v_send > vc) cycle
            c_recv       = maps%comm_map_send_ghost_cell(sf,6)
            one_or_eight = maps%comm_map_send_ghost_cell(sf,7)
            if (one_or_eight==1) then
               send_buffer_ghost(c_recv) = q(v_send,i_send,j_send,k_send,b_send)
            elseif (one_or_eight==4) then
               ! coarse->fine seam interpolation, pack-side (issue #21 N2, G5); metadata in column 8
               value_ = 0._R8P ! the guarded density row takes the prepared value: its interpolant is not needed
               if (v_send /= density_var) &
                  value_ = interp_seam_value(regime=maps%seam_ghost_fill,                                         &
                                             meta=int(maps%comm_map_send_ghost_cell(sf,8), I4P), ngc=ngc, q=q,     &
                                             v=v_send, i_send=i_send, j_send=j_send, k_send=k_send, b_send=b_send)
               if (density_var > 0_I4P) then
                  ! the seam fill guard (#101): the ghost's part is reused while the rows (one per variable) keep the
                  ! same donor cell and metadata
                  guard_key = [b_send, i_send, j_send, k_send, int(maps%comm_map_send_ghost_cell(sf,8), I4P)]
                  if (.not.all(guard_key == guard_last)) then
                     call seam_guard_prepare(regime=maps%seam_ghost_fill, meta=guard_key(5), ngc=ngc, q=q,         &
                                             i_send=i_send, j_send=j_send, k_send=k_send, b_send=b_send,           &
                                             density_var=density_var, guard=guard)
                     guard_last = guard_key
                  endif
                  value_ = seam_guard_value(guard=guard, ngc=ngc, q=q, v=v_send, i_send=i_send, j_send=j_send,     &
                                            k_send=k_send, b_send=b_send, density_var=density_var, value_in=value_)
               endif
               send_buffer_ghost(c_recv) = value_
            elseif (maps%seam_restriction /= SEAM_RESTRICT_MEAN .and. maps%comm_map_send_ghost_cell(sf,8) /= 0) then
               ! fine->coarse restriction, 6-point Lagrange or WENO, pack-side (issue #68 C1, C3); meta in column 8
               send_buffer_ghost(c_recv) = restrict_seam_high_order(meta=int(maps%comm_map_send_ghost_cell(sf,8), I4P), &
                                                                    ngc=ngc, q=q, v=v_send, i_send=i_send,              &
                                                                    j_send=j_send, k_send=k_send, b_send=b_send)
            else
               send_buffer_ghost(c_recv) = 0._R8P
               do kc=0,r(3)-1 ; do jc=0,r(2)-1 ; do ic=0,r(1)-1 ! the mean of the r(1) r(2) r(3) finer cells
                  send_buffer_ghost(c_recv) = send_buffer_ghost(c_recv) + q(v_send,i_send+ic,j_send+jc,k_send+kc,b_send)
               enddo ; enddo ; enddo
               send_buffer_ghost(c_recv) = send_buffer_ghost(c_recv) * mean_factor
            endif
         enddo
      endif
   endif

   if (do_step(2)) then
      ! One barrier before the posts (issue #161): every rank enters the transfer together. The ghost messages (hundreds
      ! of kB per neighbour) go by rendezvous, which advances only while both ranks are inside MPI; without the barrier
      ! (b8641a59, #156 L1) a rank waits in MPI_WAITALL for peers still computing: on the FLUME CPU channel (3a, 64
      ! ranks on one node) a typical 110-step run spent 44-52 s per rank waiting in the exchange instead of 8-15 s, and
      ! the step was 9-20 % slower, with the ranks' own work unchanged. The FNL exchange (update_ghost_mpi_gpu) keeps
      ! none: GPU-direct, its cost was measured without them. The barrier makes the exchange collective: every caller
      ! calls it on every rank, in the same order.
      call MPI_Barrier(MPI_COMM_WORLD, error)
      ! receive
      do p=0, procs_number - 1_I4P
         ptr_start = comm_map_recv_ptr_ghost(p) + 1
         ptr_end   = comm_map_recv_ptr_ghost(p+1)
         n_recv    = ptr_end - ptr_start + 1
         if (n_recv > 0) then
            call MPI_IRECV(recv_buffer_ghost(ptr_start), n_recv, MPI_REAL8, p, 100, MPI_COMM_WORLD, req_send_recv(p), error)
         endif
      enddo
      ! send
      do p=0, procs_number - 1_I4P
         ptr_start = comm_map_send_ptr_ghost(p) + 1
         ptr_end   = comm_map_send_ptr_ghost(p+1)
         n_send    = ptr_end - ptr_start + 1
         if (n_send > 0) then
            call MPI_ISEND(send_buffer_ghost(ptr_start), n_send, MPI_REAL8, p, 100, MPI_COMM_WORLD, &
                           req_send_recv(p+procs_number), error)
         endif
      enddo
   endif

   if (do_step(3)) then
      ! No barrier after the wait (issue #156 L1): once MPI_WAITALL returns, this rank's receives are filled and its send
      ! buffer is free; the next exchange reuses tag 100, and MPI's non-overtaking rule (same source, tag and
      ! communicator) matches each message to the receive of its own exchange. A rank with no message posts nothing and
      ! waits on null requests.
      call MPI_WAITALL(procs_number * 2, req_send_recv, MPI_STATUSES_IGNORE, error)
      if (allocated(maps%comm_map_recv_ghost_cell)) then
         do rf=1, size(maps%comm_map_recv_ghost_cell, dim=1)
            c_send = maps%comm_map_recv_ghost_cell(rf,1)
            b_recv = maps%comm_map_recv_ghost_cell(rf,2)
            i_recv = maps%comm_map_recv_ghost_cell(rf,3)
            j_recv = maps%comm_map_recv_ghost_cell(rf,4)
            k_recv = maps%comm_map_recv_ghost_cell(rf,5)
            v_recv = maps%comm_map_recv_ghost_cell(rf,6)
            if (v_recv > vc) cycle
            q(v_recv,i_recv,j_recv,k_recv,b_recv) = recv_buffer_ghost(c_send)
         enddo
      endif
   endif
   endassociate
   endsubroutine update_ghost_mpi

   ! private methods
   subroutine derefine1D(self, grid, ratio, block_to_derefine, block_derefined, q)
   !< Derefine blocks.
   !<
   !< Note: blocks number is not updated: mpi redistribute does it. This is dangerous...
   class(field_object),       intent(inout) :: self                 !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),              intent(in)    :: ratio                !< Refinement ratio.
   integer(I8P), allocatable, intent(in)    :: block_to_derefine(:) !< List of blocks to be derefined.
   integer(I8P), allocatable, intent(in)    :: block_derefined(:,:) !< List of derefined blocks with Morton code.
   real(R8P),                 intent(inout) :: q(1:,              &
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1:)                !< Field cell centered variables.
   integer(I4P)                             :: b, ib                !< Counter.
   integer(I4P)                             :: ic(ratio)            !< Counter.
   integer(I4P)                             :: iii                  !< Counter.
   integer(I4P)                             :: i, j, k              !< Counter.

   associate(ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, q_work=>self%q_work)
   if (allocated(block_derefined)) then
      do b=1, size(block_derefined, dim=2)
         ib = block_derefined(2,b)
         do i=1, ratio
            ic(i) = block_to_derefine((b-1)*ratio+i)
         enddo
         do k=1, nk
            do j=1, nj
               do i=1, ni/2
                  iii = (i-1)*2+1
                  q_work(:,i,     j,k,ib) = (q(:,iii,j,k,ic(1)) + q(:,iii+1,j,k,ic(1))) / 2._R8P
                  q_work(:,i+ni/2,j,k,ib) = (q(:,iii,j,k,ic(2)) + q(:,iii+1,j,k,ic(2))) / 2._R8P
               enddo
            enddo
         enddo
         q(:,1:ni,1:nj,1:nk,ib) = q_work(:,1:ni,1:nj,1:nk,ib)
         self%code(ib) = block_derefined(1,b)
      enddo
   endif
   endassociate
   endsubroutine derefine1D

   subroutine derefine2D(self, grid, ratio, block_to_derefine, block_derefined, q)
   !< Derefine blocks.
   !<
   !< Note: blocks number is not updated: mpi redistribute does it. This is dangerous...
   class(field_object),       intent(inout) :: self                 !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),              intent(in)    :: ratio                !< Refinement ratio.
   integer(I8P), allocatable, intent(in)    :: block_to_derefine(:) !< List of blocks to be derefined.
   integer(I8P), allocatable, intent(in)    :: block_derefined(:,:) !< List of derefined blocks with Morton code.
   real(R8P),                 intent(inout) :: q(1:,              &
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1:)                !< Field cell centered variables.
   integer(I4P)                             :: b, ib                !< Counter.
   integer(I4P)                             :: ic(ratio)            !< Counter.
   integer(I4P)                             :: iii, jjj             !< Counter.
   integer(I4P)                             :: i, j, k              !< Counter.

   associate(ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, q_work=>self%q_work)
   if (allocated(block_derefined)) then
      do b=1, size(block_derefined, dim=2)
         ib = block_derefined(2,b)
         do i=1, ratio
            ic(i) = block_to_derefine((b-1)*ratio+i)
         enddo
         do k=1, nk
            do j=1, nj/2
               do i=1, ni/2
                  jjj = (j-1)*2+1
                  iii = (i-1)*2+1
                  q_work(:,i,     j,     k,ib) = (q(:,iii,jjj,  k,ic(1)) + q(:,iii+1,jjj,  k,ic(1)) + &
                                                  q(:,iii,jjj+1,k,ic(1)) + q(:,iii+1,jjj+1,k,ic(1))) / 4._R8P
                  q_work(:,i+ni/2,j,     k,ib) = (q(:,iii,jjj,  k,ic(2)) + q(:,iii+1,jjj,  k,ic(2)) + &
                                                  q(:,iii,jjj+1,k,ic(2)) + q(:,iii+1,jjj+1,k,ic(2))) / 4._R8P
                  q_work(:,i,     j+nj/2,k,ib) = (q(:,iii,jjj,  k,ic(3)) + q(:,iii+1,jjj,  k,ic(3)) + &
                                                  q(:,iii,jjj+1,k,ic(3)) + q(:,iii+1,jjj+1,k,ic(3))) / 4._R8P
                  q_work(:,i+ni/2,j+nj/2,k,ib) = (q(:,iii,jjj,  k,ic(4)) + q(:,iii+1,jjj,  k,ic(4)) + &
                                                  q(:,iii,jjj+1,k,ic(4)) + q(:,iii+1,jjj+1,k,ic(4))) / 4._R8P
               enddo
            enddo
         enddo
         q(:,1:ni,1:nj,1:nk,ib) = q_work(:,1:ni,1:nj,1:nk,ib)
         self%code(ib) = block_derefined(1,b)
      enddo
   endif
   endassociate
   endsubroutine derefine2D

   subroutine derefine3D(self, grid, ratio, block_to_derefine, block_derefined, q)
   !< Derefine blocks.
   !<
   !< Note: blocks number is not updated: mpi redistribute does it. This is dangerous...
   class(field_object),       intent(inout) :: self                 !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),              intent(in)    :: ratio                !< Refinement ratio.
   integer(I8P), allocatable, intent(in)    :: block_to_derefine(:) !< List of blocks to be derefined.
   integer(I8P), allocatable, intent(in)    :: block_derefined(:,:) !< List of derefined blocks with Morton code.
   real(R8P),                 intent(inout) :: q(1:,              &
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1:)                !< Field cell centered variables.
   integer(I4P)                             :: b, ib                !< Counter.
   integer(I4P)                             :: ic(ratio)            !< Counter.
   integer(I4P)                             :: iii, jjj, kkk        !< Counter.
   integer(I4P)                             :: i, j, k              !< Counter.

   associate(ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, q_work=>self%q_work)
   if (allocated(block_derefined)) then
      do b=1, size(block_derefined, dim=2)
         ib = block_derefined(2,b)
         do i=1, ratio
            ic(i) = block_to_derefine((b-1)*ratio+i)
         enddo
         do k=1, nk/2
            do j=1, nj/2
               do i=1, ni/2
                  kkk = (k - 1) * 2 + 1
                  jjj = (j - 1) * 2 + 1
                  iii = (i - 1) * 2 + 1
                  q_work(:,i,     j,     k     ,ib) = (q(:,iii,jjj,  kkk  ,ic(1)) + q(:,iii+1,jjj,  kkk  ,ic(1)) + &
                                                       q(:,iii,jjj+1,kkk  ,ic(1)) + q(:,iii+1,jjj+1,kkk  ,ic(1)) + &
                                                       q(:,iii,jjj,  kkk+1,ic(1)) + q(:,iii+1,jjj,  kkk+1,ic(1)) + &
                                                       q(:,iii,jjj+1,kkk+1,ic(1)) + q(:,iii+1,jjj+1,kkk+1,ic(1))) / 8._R8P
                  q_work(:,i+ni/2,j,     k     ,ib) = (q(:,iii,jjj,  kkk  ,ic(2)) + q(:,iii+1,jjj,  kkk  ,ic(2)) + &
                                                       q(:,iii,jjj+1,kkk  ,ic(2)) + q(:,iii+1,jjj+1,kkk  ,ic(2)) + &
                                                       q(:,iii,jjj,  kkk+1,ic(2)) + q(:,iii+1,jjj,  kkk+1,ic(2)) + &
                                                       q(:,iii,jjj+1,kkk+1,ic(2)) + q(:,iii+1,jjj+1,kkk+1,ic(2))) / 8._R8P
                  q_work(:,i,     j+nj/2,k     ,ib) = (q(:,iii,jjj,  kkk  ,ic(3)) + q(:,iii+1,jjj,  kkk  ,ic(3)) + &
                                                       q(:,iii,jjj+1,kkk  ,ic(3)) + q(:,iii+1,jjj+1,kkk  ,ic(3)) + &
                                                       q(:,iii,jjj,  kkk+1,ic(3)) + q(:,iii+1,jjj,  kkk+1,ic(3)) + &
                                                       q(:,iii,jjj+1,kkk+1,ic(3)) + q(:,iii+1,jjj+1,kkk+1,ic(3))) / 8._R8P
                  q_work(:,i+ni/2,j+nj/2,k     ,ib) = (q(:,iii,jjj,  kkk  ,ic(4)) + q(:,iii+1,jjj,  kkk  ,ic(4)) + &
                                                       q(:,iii,jjj+1,kkk  ,ic(4)) + q(:,iii+1,jjj+1,kkk  ,ic(4)) + &
                                                       q(:,iii,jjj,  kkk+1,ic(4)) + q(:,iii+1,jjj,  kkk+1,ic(4)) + &
                                                       q(:,iii,jjj+1,kkk+1,ic(4)) + q(:,iii+1,jjj+1,kkk+1,ic(4))) / 8._R8P
                  q_work(:,i,     j,     k+nk/2,ib) = (q(:,iii,jjj,  kkk  ,ic(5)) + q(:,iii+1,jjj,  kkk  ,ic(5)) + &
                                                       q(:,iii,jjj+1,kkk  ,ic(5)) + q(:,iii+1,jjj+1,kkk  ,ic(5)) + &
                                                       q(:,iii,jjj,  kkk+1,ic(5)) + q(:,iii+1,jjj,  kkk+1,ic(5)) + &
                                                       q(:,iii,jjj+1,kkk+1,ic(5)) + q(:,iii+1,jjj+1,kkk+1,ic(5))) / 8._R8P
                  q_work(:,i+ni/2,j,     k+nk/2,ib) = (q(:,iii,jjj,  kkk  ,ic(6)) + q(:,iii+1,jjj,  kkk  ,ic(6)) + &
                                                       q(:,iii,jjj+1,kkk  ,ic(6)) + q(:,iii+1,jjj+1,kkk  ,ic(6)) + &
                                                       q(:,iii,jjj,  kkk+1,ic(6)) + q(:,iii+1,jjj,  kkk+1,ic(6)) + &
                                                       q(:,iii,jjj+1,kkk+1,ic(6)) + q(:,iii+1,jjj+1,kkk+1,ic(6))) / 8._R8P
                  q_work(:,i,     j+nj/2,k+nk/2,ib) = (q(:,iii,jjj,  kkk  ,ic(7)) + q(:,iii+1,jjj,  kkk  ,ic(7)) + &
                                                       q(:,iii,jjj+1,kkk  ,ic(7)) + q(:,iii+1,jjj+1,kkk  ,ic(7)) + &
                                                       q(:,iii,jjj,  kkk+1,ic(7)) + q(:,iii+1,jjj,  kkk+1,ic(7)) + &
                                                       q(:,iii,jjj+1,kkk+1,ic(7)) + q(:,iii+1,jjj+1,kkk+1,ic(7))) / 8._R8P
                  q_work(:,i+ni/2,j+nj/2,k+nk/2,ib) = (q(:,iii,jjj,  kkk  ,ic(8)) + q(:,iii+1,jjj,  kkk  ,ic(8)) + &
                                                       q(:,iii,jjj+1,kkk  ,ic(8)) + q(:,iii+1,jjj+1,kkk  ,ic(8)) + &
                                                       q(:,iii,jjj,  kkk+1,ic(8)) + q(:,iii+1,jjj,  kkk+1,ic(8)) + &
                                                       q(:,iii,jjj+1,kkk+1,ic(8)) + q(:,iii+1,jjj+1,kkk+1,ic(8))) / 8._R8P
               enddo
            enddo
         enddo
         q(:,1:ni,1:nj,1:nk,ib) = q_work(:,1:ni,1:nj,1:nk,ib)
         self%code(ib) = block_derefined(1,b)
      enddo
   endif
   endassociate
   endsubroutine derefine3D

   subroutine refine1D(self, grid, ratio, block_to_refine, block_refined, q)
   !< Refine blocks.
   !<
   !< Note: blocks number is not updated: mpi redistribute does it. This is dangerous...
   class(field_object),       intent(inout) :: self                 !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),              intent(in)    :: ratio                !< Refinement ratio.
   integer(I8P), allocatable, intent(in)    :: block_to_refine(:,:) !< List of blocks to be refined.
   integer(I8P), allocatable, intent(in)    :: block_refined(:,:)   !< List of refined blocks with Morton code.
   real(R8P),                 intent(inout) :: q(1:,              &
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1:)                !< Field cell centered variables.
   integer(I4P)                             :: b, i, j, k           !< Spatial counter.
   integer(I4P)                             :: ib, ic, ic_local     !< Counter.
   integer(I4P)                             :: i_fine               !< Counter.
   integer(I4P)                             :: i_delta              !< Counter.
   integer(I4P)                             :: ic1, ic2             !< Counter.

   associate(ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, q_work=>self%q_work)
   if (allocated(block_to_refine)) then
      do b=1, size(block_to_refine, dim=2)
         if (mpih%myrank /= block_to_refine(2,b)) cycle
         ib = block_to_refine(1,b)

         q_work(:,:,:,:,ib) = q(:,:,:,:,ib)

         do ic_local=1, ratio
            ic = block_refined(2,(b-1)*ratio+ic_local)
            ic1 = mod(ic_local - 1, 2)
            do k=1,nk
               do j=1,nj
                  do i=1+ni/2*ic1,ni/2+ni/2*ic1
                     i_fine = mod(i - 1, ni/2) * 2 + 1
                     q(:,i_fine:i_fine+1,j,k,ic) = 0._R8P
                     do i_delta=0,1
                     ! q(:,i_fine,  j,k,ic) = q(:,i_fine,  j,k,ic) + 0.5_R8P * q_work(:,i+i_delta-1,j,k,ib)
                     ! q(:,i_fine+1,j,k,ic) = q(:,i_fine+1,j,k,ic) + 0.5_R8P * q_work(:,i+i_delta,  j,k,ib)
                     q(:,i_fine,  j,k,ic) = q(:,i_fine  ,j,k,ic) + (0.25_R8P + i_delta * 0.5_R8P) * q_work(:,i+i_delta-1,j,k,ib)
                     q(:,i_fine+1,j,k,ic) = q(:,i_fine+1,j,k,ic) + (0.75_R8P - i_delta * 0.5_R8P) * q_work(:,i+i_delta  ,j,k,ib)
                     enddo
                  enddo
               enddo
            enddo
         enddo

         ic1 = block_refined(2,(b-1)*ratio+1)
         ic2 = block_refined(2,(b-1)*ratio+2)
         self%code(ic1) = block_refined(1,(b-1)*ratio+1)
         self%code(ic2) = block_refined(1,(b-1)*ratio+2)
      enddo
   endif
   endassociate
   endsubroutine refine1D

   subroutine refine2D(self, grid, ratio, block_to_refine, block_refined, q)
   !< Refine blocks.
   !<
   !< Note: blocks number is not updated: mpi redistribute does it. This is dangerous...
   class(field_object),       intent(inout) :: self                 !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),              intent(in)    :: ratio                !< Refinement ratio.
   integer(I8P), allocatable, intent(in)    :: block_to_refine(:,:) !< List of blocks to be refined.
   integer(I8P), allocatable, intent(in)    :: block_refined(:,:)   !< List of refined blocks with Morton code.
   real(R8P),                 intent(inout) :: q(1:,              &
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1:)                !< Field cell centered variables.
   integer(I4P)                             :: b, i, j, k           !< Spatial counter.
   integer(I4P)                             :: ib, ic, ic_local     !< Counter.
   integer(I4P)                             :: i_fine, j_fine       !< Counter.
   integer(I4P)                             :: i_delta, j_delta     !< Counter.
   integer(I4P)                             :: ic1, ic2, ic3, ic4   !< Counter.

   associate(ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, q_work=>self%q_work)
   if (allocated(block_to_refine)) then
      do b=1, size(block_to_refine, dim=2)
         if (mpih%myrank /= block_to_refine(2,b)) cycle
         ib = block_to_refine(1,b)

         q_work(:,:,:,:,ib) = q(:,:,:,:,ib)

         do ic_local=1, ratio
            ic = block_refined(2,(b-1)*ratio+ic_local)
            ic1 = mod( ic_local - 1   , 2)
            ic2 = mod((ic_local - 1)/2, 2)
            do k=1,nk
               do j=1+nj/2*ic2,nj/2+nj/2*ic2
                  do i=1+ni/2*ic1,ni/2+ni/2*ic1
                     j_fine = mod(j - 1, nj/2) * 2 + 1
                     i_fine = mod(i - 1, ni/2) * 2 + 1
                     q(:,i_fine:i_fine+1,j_fine:j_fine+1,k,ic) = 0._R8P
                     do j_delta=0,1
                     do i_delta=0,1
                     q(:,i_fine,  j_fine,  k,ic) = q(:,i_fine,j_fine,k,ic) +   &
                                                   (0.25_R8P + i_delta * 0.5_R8P) * &
                                                   (0.25_R8P + j_delta * 0.5_R8P) * &
                                                   q_work(:,i+i_delta-1, j+j_delta-1,k,ib)
                     q(:,i_fine+1,j_fine,  k,ic) = q(:,i_fine+1,j_fine,k,ic) + &
                                                   (0.75_R8P - i_delta * 0.5_R8P) * &
                                                   (0.25_R8P + j_delta * 0.5_R8P) * &
                                                   q_work(:,i+i_delta,   j+j_delta-1,k,ib)
                     q(:,i_fine,  j_fine+1,k,ic) = q(:,i_fine,j_fine+1,k,ic) + &
                                                   (0.25_R8P + i_delta * 0.5_R8P) * &
                                                   (0.75_R8P - j_delta * 0.5_R8P) * &
                                                   q_work(:,i+i_delta-1, j+j_delta  ,k,ib)
                     q(:,i_fine+1,j_fine+1,k,ic) = q(:,i_fine+1,j_fine+1,k,ic) + &
                                                   (0.75_R8P - i_delta * 0.5_R8P) * &
                                                   (0.75_R8P - j_delta * 0.5_R8P) * &
                                                   q_work(:,i+i_delta,   j+j_delta  ,k,ib)
                     enddo
                     enddo
                  enddo
               enddo
            enddo
         enddo

         ic1 = block_refined(2,(b-1)*ratio+1)
         ic2 = block_refined(2,(b-1)*ratio+2)
         ic3 = block_refined(2,(b-1)*ratio+3)
         ic4 = block_refined(2,(b-1)*ratio+4)
         self%code(ic1) = block_refined(1,(b-1)*ratio+1)
         self%code(ic2) = block_refined(1,(b-1)*ratio+2)
         self%code(ic3) = block_refined(1,(b-1)*ratio+3)
         self%code(ic4) = block_refined(1,(b-1)*ratio+4)
      enddo
   endif
   endassociate
   endsubroutine refine2D

   subroutine refine3D(self, grid, ratio, block_to_refine, block_refined, q)
   !< Refine blocks.
   !<
   !< Note: blocks number is not updated: mpi redistribute does it. This is dangerous...
   class(field_object),       intent(inout) :: self                      !< The field.
   type(grid_object),            intent(in)           :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),              intent(in)    :: ratio                     !< Refinement ratio.
   integer(I8P), allocatable, intent(in)    :: block_to_refine(:,:)      !< List of blocks to be refined.
   integer(I8P), allocatable, intent(in)    :: block_refined(:,:)        !< List of refined blocks with Morton code.
   real(R8P),                 intent(inout) :: q(1:,              &
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1-grid%ngc:,&
                                                 1:)                     !< Field cell centered variables.
   integer(I4P)                             :: b, i, j, k                !< Spatial counter.
   integer(I4P)                             :: ib, ic, ic_local          !< Counter.
   integer(I4P)                             :: i_fine, j_fine, k_fine    !< Counter.
   integer(I4P)                             :: i_delta, j_delta, k_delta !< Counter.
   integer(I4P)                             :: ic1, ic2, ic3, ic4        !< Counter.
   integer(I4P)                             :: ic5, ic6, ic7, ic8        !< Counter.

   associate(ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, q_work=>self%q_work)
   if (allocated(block_to_refine)) then
      do b=1, size(block_to_refine, dim=2)
         if (mpih%myrank /= block_to_refine(2,b)) cycle
         ib = block_to_refine(1,b)

         q_work(:,:,:,:,ib) = q(:,:,:,:,ib)

         do ic_local=1, ratio
            ic = block_refined(2,(b-1)*ratio+ic_local)
            ic1 = mod( ic_local - 1   , 2)
            ic2 = mod((ic_local - 1)/2, 2)
            ic3 = mod((ic_local - 1)/4, 2)
            do k=1+nk/2*ic3,nk/2+nk/2*ic3
               do j=1+nj/2*ic2,nj/2+nj/2*ic2
                  do i=1+ni/2*ic1,ni/2+ni/2*ic1
                     k_fine = mod(k - 1, nk/2) * 2 + 1
                     j_fine = mod(j - 1, nj/2) * 2 + 1
                     i_fine = mod(i - 1, ni/2) * 2 + 1
                     q(:,i_fine:i_fine+1,j_fine:j_fine+1,k_fine:k_fine+1,ic) = 0._R8P
                     do k_delta=0,1
                     do j_delta=0,1
                     do i_delta=0,1
                     q(:,i_fine,  j_fine,  k_fine,  ic) = q(:,i_fine,j_fine,k_fine,ic) +   &
                                                          (0.25_R8P + i_delta * 0.5_R8P) * &
                                                          (0.25_R8P + j_delta * 0.5_R8P) * &
                                                          (0.25_R8P + k_delta * 0.5_R8P) * &
                                                          q_work(:,i+i_delta-1, j+j_delta-1, k+k_delta-1,ib)
                     q(:,i_fine+1,j_fine,  k_fine,  ic) = q(:,i_fine+1,j_fine,k_fine,ic) + &
                                                          (0.75_R8P - i_delta * 0.5_R8P) * &
                                                          (0.25_R8P + j_delta * 0.5_R8P) * &
                                                          (0.25_R8P + k_delta * 0.5_R8P) * &
                                                          q_work(:,i+i_delta,   j+j_delta-1, k+k_delta-1,ib)
                     q(:,i_fine,  j_fine+1,k_fine,  ic) = q(:,i_fine,j_fine+1,k_fine,ic) + &
                                                          (0.25_R8P + i_delta * 0.5_R8P) * &
                                                          (0.75_R8P - j_delta * 0.5_R8P) * &
                                                          (0.25_R8P + k_delta * 0.5_R8P) * &
                                                          q_work(:,i+i_delta-1, j+j_delta  , k+k_delta-1,ib)
                     q(:,i_fine+1,j_fine+1,k_fine,  ic) = q(:,i_fine+1,j_fine+1,k_fine,ic) + &
                                                          (0.75_R8P - i_delta * 0.5_R8P) *   &
                                                          (0.75_R8P - j_delta * 0.5_R8P) *   &
                                                          (0.25_R8P + k_delta * 0.5_R8P) *   &
                                                          q_work(:,i+i_delta,   j+j_delta  , k+k_delta-1,ib)
                     q(:,i_fine,  j_fine,  k_fine+1,ic) = q(:,i_fine,j_fine,k_fine+1,ic) + &
                                                          (0.25_R8P + i_delta * 0.5_R8P) * &
                                                          (0.25_R8P + j_delta * 0.5_R8P) * &
                                                          (0.75_R8P - k_delta * 0.5_R8P) * &
                                                          q_work(:,i+i_delta-1, j+j_delta-1, k+k_delta  ,ib)
                     q(:,i_fine+1,j_fine,  k_fine+1,ic) = q(:,i_fine+1,j_fine,k_fine+1,ic) + &
                                                          (0.75_R8P - i_delta * 0.5_R8P) *   &
                                                          (0.25_R8P + j_delta * 0.5_R8P) *   &
                                                          (0.75_R8P - k_delta * 0.5_R8P) *   &
                                                          q_work(:,i+i_delta,   j+j_delta-1, k+k_delta  ,ib)
                     q(:,i_fine,  j_fine+1,k_fine+1,ic) = q(:,i_fine,j_fine+1,k_fine+1,ic) + &
                                                          (0.25_R8P + i_delta * 0.5_R8P) *   &
                                                          (0.75_R8P - j_delta * 0.5_R8P) *   &
                                                          (0.75_R8P - k_delta * 0.5_R8P) *   &
                                                          q_work(:,i+i_delta-1, j+j_delta  , k+k_delta  ,ib)
                     q(:,i_fine+1,j_fine+1,k_fine+1,ic) = q(:,i_fine+1,j_fine+1,k_fine+1,ic) + &
                                                          (0.75_R8P - i_delta * 0.5_R8P) *     &
                                                          (0.75_R8P - j_delta * 0.5_R8P) *     &
                                                          (0.75_R8P - k_delta * 0.5_R8P) *     &
                                                          q_work(:,i+i_delta,   j+j_delta  , k+k_delta  ,ib)
                     enddo
                     enddo
                     enddo
                  enddo
               enddo
            enddo
         enddo

         ic1 = block_refined(2,(b-1)*ratio+1)
         ic2 = block_refined(2,(b-1)*ratio+2)
         ic3 = block_refined(2,(b-1)*ratio+3)
         ic4 = block_refined(2,(b-1)*ratio+4)
         ic5 = block_refined(2,(b-1)*ratio+5)
         ic6 = block_refined(2,(b-1)*ratio+6)
         ic7 = block_refined(2,(b-1)*ratio+7)
         ic8 = block_refined(2,(b-1)*ratio+8)
         self%code(ic1) = block_refined(1,(b-1)*ratio+1)
         self%code(ic2) = block_refined(1,(b-1)*ratio+2)
         self%code(ic3) = block_refined(1,(b-1)*ratio+3)
         self%code(ic4) = block_refined(1,(b-1)*ratio+4)
         self%code(ic5) = block_refined(1,(b-1)*ratio+5)
         self%code(ic6) = block_refined(1,(b-1)*ratio+6)
         self%code(ic7) = block_refined(1,(b-1)*ratio+7)
         self%code(ic8) = block_refined(1,(b-1)*ratio+8)
      enddo
   endif
   endassociate
   endsubroutine refine3D

   subroutine refine_conservative(self, grid, ratio, block_to_refine, block_refined, q)
   !< Refine blocks by a conservative limited linear prolongation (issue #74, D-M5-2).
   !<
   !< Each parent cell is split along the refined axes (ratio 2: i; 4: i, j; 8: i, j, k) into children set, variable by
   !< variable, to `q + phi * sum_d sigma_d * s_d / 4`: `s_d` is the monotonized-central (MC) slope of the parent along
   !< axis d, in parent-cell units, from its two face neighbours (the first ghost layer included), and `sigma_d = -1, +1`
   !< the side of the child. The offsets cancel over the children, so their mean is the parent: the mean restriction of
   !< `derefine*D` undoes this prolongation, and the discrete integral sum(q dV) is unchanged, to round-off. `phi` in
   !< [0, 1] scales the slopes so that no child leaves the range of the parent and its face neighbours (Barth and
   !< Jespersen 1989): the MC limit alone bounds each axis, not the sum over the axes, which a corner child takes. A
   !< variable that is positive on the parent and its neighbours stays positive. Linear data are reproduced exactly: the
   !< MC slope of linear data is its centred difference, and a corner child moves by at most 3/4 of the largest
   !< neighbour difference, so `phi = 1`. Like the linear prolongation, it reads the parent's first ghost layer, which
   !< the caller must have refreshed.
   !<
   !< Note: blocks number is not updated: mpi redistribute does it.
   class(field_object),       intent(inout) :: self                 !< The field.
   type(grid_object),         intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   integer(I4P),              intent(in)    :: ratio                !< Refinement ratio, 2, 4 or 8.
   integer(I8P), allocatable, intent(in)    :: block_to_refine(:,:) !< List of blocks to be refined.
   integer(I8P), allocatable, intent(in)    :: block_refined(:,:)   !< List of refined blocks with Morton code.
   real(R8P),                 intent(inout) :: q(1:,          &
                                                 1-grid%ngc:, &
                                                 1-grid%ngc:, &
                                                 1-grid%ngc:, &
                                                 1:)            !< Field cell centered variables.
   integer(I4P), parameter                  :: E(3,3) = reshape([1,0,0, 0,1,0, 0,0,1], [3,3]) !< Unit steps per axis.
   real(R8P)                                :: slope(size(q, dim=1),3) !< Limited slopes per axis, parent-cell units.
   real(R8P)                                :: q_min(size(q, dim=1))   !< Minimum over the parent and its neighbours.
   real(R8P)                                :: q_max(size(q, dim=1))   !< Maximum over the parent and its neighbours.
   real(R8P)                                :: span(size(q, dim=1))    !< Largest child offset before scaling.
   real(R8P)                                :: phi(size(q, dim=1))     !< Slope scaling, in [0, 1].
   integer(I4P)                             :: nd                   !< Number of refined axes.
   integer(I4P)                             :: n(3)                 !< Cells per axis.
   integer(I4P)                             :: o(3)                 !< Child octant per axis, 0 or 1.
   integer(I4P)                             :: lo(3), hi(3)         !< Parent cells covered by a child.
   integer(I4P)                             :: s_hi(3)              !< Highest sub-cell per axis, 1 refined, 0 not.
   integer(I4P)                             :: c(3), cm(3), cp(3)   !< Parent cell and its face neighbours.
   integer(I4P)                             :: f(3)                 !< First child cell of the parent cell.
   integer(I4P)                             :: b, ib, ic, ic_local  !< Counters.
   integer(I4P)                             :: i, j, k, d           !< Counters.
   integer(I4P)                             :: si, sj, sk           !< Sub-cell counters.

   nd = 1_I4P ; if (ratio == 4_I4P) nd = 2_I4P ; if (ratio == 8_I4P) nd = 3_I4P
   n = [grid%ni, grid%nj, grid%nk]
   s_hi = 0_I4P ; s_hi(1:nd) = 1_I4P
   associate(q_work=>self%q_work)
   if (allocated(block_to_refine)) then
      do b=1, size(block_to_refine, dim=2)
         if (mpih%myrank /= block_to_refine(2,b)) cycle
         ib = block_to_refine(1,b)

         q_work(:,:,:,:,ib) = q(:,:,:,:,ib)

         do ic_local=1, ratio
            ic = block_refined(2,(b-1)*ratio+ic_local)
            self%code(ic) = block_refined(1,(b-1)*ratio+ic_local)
            o = 0_I4P
            lo = 1_I4P ; hi = n
            do d=1, nd
               o(d) = mod((ic_local - 1) / 2**(d - 1), 2)
               lo(d) = 1 + n(d) / 2 * o(d)
               hi(d) = n(d) / 2 + n(d) / 2 * o(d)
            enddo
            do k=lo(3), hi(3)
               do j=lo(2), hi(2)
                  do i=lo(1), hi(1)
                     c = [i, j, k]
                     q_min = q_work(:,i,j,k,ib)
                     q_max = q_min
                     slope = 0._R8P
                     do d=1, nd
                        cm = c - E(:,d)
                        cp = c + E(:,d)
                        slope(:,d) = mc_slope(dm=q_work(:,i,j,k,ib) - q_work(:,cm(1),cm(2),cm(3),ib), &
                                              dp=q_work(:,cp(1),cp(2),cp(3),ib) - q_work(:,i,j,k,ib))
                        q_min = min(q_min, q_work(:,cm(1),cm(2),cm(3),ib), q_work(:,cp(1),cp(2),cp(3),ib))
                        q_max = max(q_max, q_work(:,cm(1),cm(2),cm(3),ib), q_work(:,cp(1),cp(2),cp(3),ib))
                     enddo
                     span = 0.25_R8P * sum(abs(slope), dim=2)
                     phi = 1._R8P
                     where (span > 0._R8P) phi = min(1._R8P, (q_max - q_work(:,i,j,k,ib)) / span, &
                                                             (q_work(:,i,j,k,ib) - q_min) / span)
                     do d=1, nd
                        slope(:,d) = phi * slope(:,d)
                     enddo
                     f = c
                     do d=1, nd
                        f(d) = mod(c(d) - 1, n(d) / 2) * 2 + 1
                     enddo
                     do sk=0, s_hi(3)
                        do sj=0, s_hi(2)
                           do si=0, s_hi(1)
                              q(:,f(1)+si,f(2)+sj,f(3)+sk,ic) = q_work(:,i,j,k,ib) + 0.25_R8P *  &
                                                                ((2*si - 1) * slope(:,1) + &
                                                                 (2*sj - 1) * slope(:,2) + &
                                                                 (2*sk - 1) * slope(:,3))
                           enddo
                        enddo
                     enddo
                  enddo
               enddo
            enddo
         enddo
      enddo
   endif
   endassociate
   endsubroutine refine_conservative

   subroutine refine_conservative_state(self, grid, ratio, block_to_refine, block_refined, q)
   !< Refine blocks by a conservative linear prolongation limited for the whole state (issue #88).
   !<
   !< Each parent cell is split along the refined axes (ratio 2: i; 4: i, j; 8: i, j, k) into children set to
   !< `q + theta * (L_c - <L>)`. `L_c - q` is the tensor-linear interpolation at the child's centre of the differences
   !< from the parent (weights 3/4 and 1/4 per refined axis, from the parent and its neighbours on the child's side), and
   !< `<L>` the mean of `L_c` over the children: the offsets cancel, so the children's mean is the parent, the mean
   !< restriction of `derefine*D` undoes this prolongation, and the discrete integral sum(q dV) is unchanged, to round-off.
   !< `theta` in [0, 1], one for all the variables of the parent cell, keeps every child within the range of the parent
   !< and its 3^d neighbours, variable by variable, so a variable positive there stays positive. Linear data are
   !< reproduced exactly (`L_c` is exact and `<L> = q`, so `theta = 1`).
   !<
   !< Why one scaling for the whole state: `L_c` mixes the coarse states with positive weights, the same for every
   !< variable, and one `theta` scales the result. `refine_conservative` limits each variable by its own slope: after a
   !< regrid of an under-resolved collapsing star its coldest cells keep cooling, a supersonic infall develops and the
   !< collapse drains one to e < 0 (issue #88); with this form they recover and the run ends. The price is accuracy on
   !< smooth flow: an extremum of any one variable in the neighbourhood (a vortex core) scales the offsets of every
   !< variable down, so the tracked vortex of the FLUME verification (AV, av2) misses its bound; hence an option, not
   !< the default. The mean over the children is summed pairwise along the axes, so a mirror-symmetric field gives
   !< mirror-symmetric children.
   !< Like the linear prolongation, it reads the parent's first ghost layer (edges and corners included), which the
   !< caller must have refreshed.
   !<
   !< Note: blocks number is not updated: mpi redistribute does it.
   class(field_object),       intent(inout) :: self                 !< The field.
   type(grid_object),         intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   integer(I4P),              intent(in)    :: ratio                !< Refinement ratio, 2, 4 or 8.
   integer(I8P), allocatable, intent(in)    :: block_to_refine(:,:) !< List of blocks to be refined.
   integer(I8P), allocatable, intent(in)    :: block_refined(:,:)   !< List of refined blocks with Morton code.
   real(R8P),                 intent(inout) :: q(1:,          &
                                                 1-grid%ngc:, &
                                                 1-grid%ngc:, &
                                                 1-grid%ngc:, &
                                                 1:)            !< Field cell centered variables.
   real(R8P), parameter                     :: W(0:1) = [0.75_R8P, 0.25_R8P] !< Linear weights, own and next cell.
   real(R8P)                                :: offset(size(q, dim=1),8) !< Child offsets from the parent.
   real(R8P)                                :: mean(size(q, dim=1))     !< Mean of the linear offsets.
   real(R8P)                                :: q_min(size(q, dim=1))    !< Minimum over the parent and its neighbours.
   real(R8P)                                :: q_max(size(q, dim=1))    !< Maximum over the parent and its neighbours.
   real(R8P)                                :: theta                    !< Range scaling of the offsets, in [0, 1].
   real(R8P)                                :: wt                       !< Weight of a coarse cell.
   integer(I4P)                             :: nd                   !< Number of refined axes.
   integer(I4P)                             :: nc                   !< Children per parent cell.
   integer(I4P)                             :: n(3)                 !< Cells per axis.
   integer(I4P)                             :: lo(3), hi(3)         !< Parent cells covered by a child.
   integer(I4P)                             :: s_hi(3)              !< Highest sub-cell per axis, 1 refined, 0 not.
   integer(I4P)                             :: c(3), cc(3), sg(3)   !< Parent cell, a coarse cell, child side per axis.
   integer(I4P)                             :: f(3)                 !< First child cell of the parent cell.
   integer(I4P)                             :: b, ib, ic, ic_local  !< Counters.
   integer(I4P)                             :: i, j, k, d, ch, v    !< Counters.
   integer(I4P)                             :: si, sj, sk           !< Sub-cell counters.
   integer(I4P)                             :: a1, a2, a3           !< Coarse cell counters, 0 own, 1 next.
   integer(I4P)                             :: ii, jj, kk           !< Neighbourhood counters.

   nd = 1_I4P ; if (ratio == 4_I4P) nd = 2_I4P ; if (ratio == 8_I4P) nd = 3_I4P
   nc = 2_I4P**nd
   n = [grid%ni, grid%nj, grid%nk]
   s_hi = 0_I4P ; s_hi(1:nd) = 1_I4P
   associate(q_work=>self%q_work)
   if (allocated(block_to_refine)) then
      do b=1, size(block_to_refine, dim=2)
         if (mpih%myrank /= block_to_refine(2,b)) cycle
         ib = block_to_refine(1,b)

         q_work(:,:,:,:,ib) = q(:,:,:,:,ib)

         do ic_local=1, ratio
            ic = block_refined(2,(b-1)*ratio+ic_local)
            self%code(ic) = block_refined(1,(b-1)*ratio+ic_local)
            lo = 1_I4P ; hi = n
            do d=1, nd
               lo(d) = 1 + n(d) / 2 * mod((ic_local - 1) / 2**(d - 1), 2)
               hi(d) = lo(d) - 1 + n(d) / 2
            enddo
            do k=lo(3), hi(3)
               do j=lo(2), hi(2)
                  do i=lo(1), hi(1)
                     c = [i, j, k]
                     ! linear offsets of the children
                     ch = 0_I4P
                     do sk=0, s_hi(3)
                        do sj=0, s_hi(2)
                           do si=0, s_hi(1)
                              ch = ch + 1_I4P
                              sg = [2*si - 1, 2*sj - 1, 2*sk - 1] * s_hi
                              offset(:,ch) = 0._R8P
                              do a3=0, s_hi(3)
                                 do a2=0, s_hi(2)
                                    do a1=0, s_hi(1)
                                       if (a1 + a2 + a3 == 0) cycle
                                       wt = 1._R8P
                                       if (s_hi(1) == 1_I4P) wt = wt * W(a1)
                                       if (s_hi(2) == 1_I4P) wt = wt * W(a2)
                                       if (s_hi(3) == 1_I4P) wt = wt * W(a3)
                                       cc = c + [a1, a2, a3] * sg
                                       offset(:,ch) = offset(:,ch) + wt * (q_work(:,cc(1),cc(2),cc(3),ib) - &
                                                                           q_work(:,i,j,k,ib))
                                    enddo
                                 enddo
                              enddo
                           enddo
                        enddo
                     enddo
                     ! their mean, summed pairwise along the axes, removed
                     select case(nd)
                     case(1)
                        mean = 0.5_R8P * (offset(:,1) + offset(:,2))
                     case(2)
                        mean = 0.25_R8P * ((offset(:,1) + offset(:,2)) + (offset(:,3) + offset(:,4)))
                     case(3)
                        mean = 0.125_R8P * (((offset(:,1) + offset(:,2)) + (offset(:,3) + offset(:,4))) + &
                                            ((offset(:,5) + offset(:,6)) + (offset(:,7) + offset(:,8))))
                     endselect
                     do ch=1, nc
                        offset(:,ch) = offset(:,ch) - mean
                     enddo
                     ! one scaling for all the variables: every child in the range of the 3^d neighbourhood
                     q_min = q_work(:,i,j,k,ib)
                     q_max = q_min
                     do kk=k-s_hi(3), k+s_hi(3)
                        do jj=j-s_hi(2), j+s_hi(2)
                           do ii=i-s_hi(1), i+s_hi(1)
                              q_min = min(q_min, q_work(:,ii,jj,kk,ib))
                              q_max = max(q_max, q_work(:,ii,jj,kk,ib))
                           enddo
                        enddo
                     enddo
                     theta = 1._R8P
                     do ch=1, nc
                        do v=1, size(q, dim=1)
                           if (offset(v,ch) > 0._R8P) then
                              theta = min(theta, (q_max(v) - q_work(v,i,j,k,ib)) / offset(v,ch))
                           elseif (offset(v,ch) < 0._R8P) then
                              theta = min(theta, (q_min(v) - q_work(v,i,j,k,ib)) / offset(v,ch))
                           endif
                        enddo
                     enddo
                     theta = max(theta, 0._R8P)
                     f = c
                     do d=1, nd
                        f(d) = mod(c(d) - 1, n(d) / 2) * 2 + 1
                     enddo
                     ch = 0_I4P
                     do sk=0, s_hi(3)
                        do sj=0, s_hi(2)
                           do si=0, s_hi(1)
                              ch = ch + 1_I4P
                              q(:,f(1)+si,f(2)+sj,f(3)+sk,ic) = q_work(:,i,j,k,ib) + theta * offset(:,ch)
                           enddo
                        enddo
                     enddo
                  enddo
               enddo
            enddo
         enddo
      enddo
   endif
   endassociate
   endsubroutine refine_conservative_state

   subroutine update_coordinates(self, maps, tree)
   !< Update coordinates using the updated data in maps (that in turn is updated by tree).
   class(field_object), intent(inout) :: self !< The field.
   type(maps_object),             intent(in)              :: maps !< Maps (sibling realm component, threaded in).
   type(tree_object),             intent(in)              :: tree !< Tree (sibling realm component, threaded in).

   if (self%blocks_number>0) call maps%get_block_layout(tree=tree, coordinates=self%coordinates(:, 1:self%blocks_number))
   endsubroutine update_coordinates

   ! non TBP
   elemental function mc_slope(dm, dp) result(slope)
   !< Monotonized-central limited slope (van Leer 1977) from the backward and forward differences.
   !<
   !< Zero at an extremum (the differences disagree in sign), else the smallest of the centred difference and twice
   !< each one-sided difference, with their common sign.
   real(R8P), intent(in) :: dm    !< Backward difference, q(i) - q(i-1).
   real(R8P), intent(in) :: dp    !< Forward difference, q(i+1) - q(i).
   real(R8P)             :: slope !< Limited slope.

   if (dm * dp <= 0._R8P) then
      slope = 0._R8P
   else
      slope = sign(min(0.5_R8P * abs(dm + dp), 2._R8P * abs(dm), 2._R8P * abs(dp)), dm)
   endif
   endfunction mc_slope
endmodule adam_field_object
