!< ADAM, ADAM class definition.
module adam_adam_object
!< ADAM, ADAM class definition.

! ADAM classes, libraries, parameters
use :: adam_field_object,               only : field_object
use :: adam_grid_object,                only : grid_object
use :: adam_maps_object,                only : maps_object
use :: adam_seam_interpolation_library, only : SEAM_FILL_INJECTION, SEAM_FILL_COMPATIBLE, SEAM_FILL_TRICUBIC, &
                                               SEAM_FILL_QUINTIC, SEAM_FILL_WENO6, SEAM_FILL_QUINTIC_MP, &
                                               SEAM_RESTRICT_MEAN, SEAM_RESTRICT_LAGRANGE6, SEAM_RESTRICT_WENO6
use :: adam_refinement_plan_object,     only : refinement_plan_object
use :: adam_tree_node_object
use :: adam_tree_bucket_object
use :: adam_tree_object,                only : tree_object, tree_iterator_object
use :: adam_parameters
! ADAM singleton objects
use :: adam_ini_library, only : ini_check, ini_env_override, ini_get
use :: adam_mpih_global, only : mpih
! third party modules
use :: finer, only : file_ini
use :: motion
use :: penf
use :: stringifor
use :: vtk_fortran
use :: hdf5
use :: mpi

implicit none
private
public :: adam_object

type :: adam_object
   !< ADAM class definition.
   ! Owned sub-objects.
   ! Value components (no pointers): kernels never see this type, so the
   ! pointer-to-derived-type chain-resolution bug class is irrelevant here.
   type(grid_object)  :: grid  !< Structured-block grid.
   type(tree_object)  :: tree  !< Morton-order octree/quadtree.
   type(field_object) :: field !< Field variable storage.
   type(maps_object)  :: maps  !< Communication/local maps for ghost cells.
   contains
      ! public methods
      procedure, pass(self) :: adapt                         !< Adapt tree/field accordingly to refine/derefine necessity.
      procedure, pass(self) :: amr_update                    !< Update AMR status.
      procedure, pass(self) :: amr_update_apply              !< Adapt to the gathered marks, redistribute, maps (#110).
      procedure, pass(self) :: blocks_reorder                !< Reorder blocks (for asyncrhonous MPI)
      procedure, pass(self) :: check_blocks_number           !< Check if blocks number is groving too much.
      procedure, pass(self) :: compute_blocks_number         !< Compute maximum blocks number allocatable on memory available.
      procedure, pass(self) :: description                   !< Return pretty-printed object description.
      procedure, pass(self) :: initialize                    !< Initialize ADAM.
      procedure, pass(self) :: interpolate_at_point          !< Interpolate a scalar variable at a given point.
      procedure, pass(self) :: load_restart_files            !< Load restart files.
      procedure, pass(self) :: make_comm_local_maps_ghost_bc !< Make communication/local maps of ghost cells.
      procedure, pass(self) :: mpi_gather_refinement_needed  !< Gather refinement needed.
      procedure, pass(self) :: mpi_redistribute              !< Redistribute nodes/blocks to processes, load balancing.
      procedure, pass(self) :: rebalance                     !< Balance a grid that will not be derefined again (issue #123).
      procedure, pass(self) :: prune                         !< Prune nodes/blocks.
      procedure, pass(self) :: refine_uniform                !< Refine all blocks uniformly.
      procedure, pass(self) :: save_restart_files            !< Save restart files.
      procedure, pass(self) :: save_slice                    !< Save slice.
      procedure, pass(self) :: save_vtk                      !< Save ADAM in VTK  format.
endtype adam_object

contains
   ! public methods
   subroutine adapt(self, q, prolongation)
   !< Adapt tree/field accordingly to refine/derefine necessity.
   class(adam_object), intent(inout)        :: self         !< ADAM.
   real(R8P),          intent(inout)        :: q(1:,         &
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1:)          !< Field cell centered variables.
   integer(I4P),       intent(in), optional :: prolongation !< Prolongation kind, AMR_PROLONGATION_* (default linear).
   type(refinement_plan_object)             :: plan         !< Refinement plan produced by tree, consumed by field.

   call self%tree%adapt(grid=self%grid, plan=plan)

   call self%check_blocks_number

   call self%field%adapt(grid=self%grid, plan=plan, q=q, prolongation=prolongation)
   endsubroutine adapt

   subroutine amr_update(self, q, is_marked_by_field, is_marked_by_tree, do_mpi_redistribute, do_blocks_reorder, is_grid_changed, &
                         prolongation, split_siblings)
   !< Update AMR status.
   !<
   !< Note: AMR update can be safely called only *after* update_ghost has been called for *q* variables, otherwise
   !< refine is not well done.
   !< Note: only if the AMR is UNIFORM and GLOBALLY made by tree, i.e. using mark_all_nodes, the mpi_redistribute can be avoided,
   !< otherwise mpi_gather_refinement_nedeed is not safe (having wrong nodes number counters).
   !< Note: `prolongation` selects how refined blocks are filled (`field_object%adapt`): AMR_PROLONGATION_LINEAR
   !< (default), AMR_PROLONGATION_CONSERVATIVE (issue #74) or AMR_PROLONGATION_CONSERVATIVE_STATE (issue #88).
   !< Note: `split_siblings` is passed to the redistribution (`tree%mpi_redistribute`): a complete sibling set may be split across
   !< ranks, safe only where those siblings will not be derefined (default .false., the sets kept whole).
   class(adam_object), intent(inout)         :: self                 !< ADAM.
   real(R8P),          intent(inout)         :: q(1:,              &
                                                  1-self%grid%ngc:,&
                                                  1-self%grid%ngc:,&
                                                  1-self%grid%ngc:,&
                                                  1:)                !< Field cell centered variables.
   logical,            intent(in),  optional :: is_marked_by_field   !< Flag to check if marker is field.
   logical,            intent(in),  optional :: is_marked_by_tree    !< Flag to check if marker is tree.
   logical,            intent(in),  optional :: do_mpi_redistribute  !< Flag to activate MPI redistribute.
   logical,            intent(in),  optional :: do_blocks_reorder    !< Flag to activate blocks reorder.
   logical,            intent(out), optional :: is_grid_changed      !< Flag to check if grid is changed.
   integer(I4P),       intent(in),  optional :: prolongation         !< Prolongation kind, AMR_PROLONGATION_*.
   logical,            intent(in),  optional :: split_siblings       !< Allow a sibling set across ranks in the redistribution.
   logical                                   :: do_mpi_redistribute_ !< Flag to activate MPI redistribute, local var.
   logical                                   :: do_blocks_reorder_   !< Flag to activate blocks reorder, local var.
   call mpih%print_message('adam_object%amr_update start')
   do_mpi_redistribute_ = .true. ; if (present(do_mpi_redistribute )) do_mpi_redistribute_ = do_mpi_redistribute
   do_blocks_reorder_ = .false. ; if (present(do_blocks_reorder)) do_blocks_reorder_ = do_blocks_reorder

   call self%mpi_gather_refinement_needed(is_marked_by_field=is_marked_by_field, is_marked_by_tree=is_marked_by_tree)

   call self%amr_update_apply(q=q, do_mpi_redistribute=do_mpi_redistribute_, do_blocks_reorder=do_blocks_reorder_, &
                              is_grid_changed=is_grid_changed, prolongation=prolongation, split_siblings=split_siblings)
   call mpih%print_message('adam_object%amr_update finish')
   endsubroutine amr_update

   subroutine amr_update_apply(self, q, do_mpi_redistribute, do_blocks_reorder, is_grid_changed, prolongation, split_siblings)
   !< The second half of `amr_update`: adapt the tree and the field to the marks already on the replicated tree
   !< (`mpi_gather_refinement_needed`), redistribute, rebuild the maps. Split out so that a multi-realm forest can
   !< balance the marks of the realms across their seams between the two halves (issue #110).
   class(adam_object), intent(inout)         :: self                !< ADAM.
   real(R8P),          intent(inout)         :: q(1:,              &
                                                  1-self%grid%ngc:,&
                                                  1-self%grid%ngc:,&
                                                  1-self%grid%ngc:,&
                                                  1:)               !< Field cell centered variables.
   logical,            intent(in)            :: do_mpi_redistribute !< Redistribute the blocks over the ranks.
   logical,            intent(in)            :: do_blocks_reorder   !< Reorder the blocks.
   logical,            intent(out), optional :: is_grid_changed     !< The grid changed.
   integer(I4P),       intent(in),  optional :: prolongation        !< Prolongation kind, AMR_PROLONGATION_*.
   logical,            intent(in),  optional :: split_siblings      !< Allow a sibling set across ranks (`tree%mpi_redistribute`).

   call self%adapt(q=q, prolongation=prolongation)

   if (present(is_grid_changed)) is_grid_changed = (size(self%tree%node_to_refine,   dim=1)>0_I4P).or.&
                                                   (size(self%tree%node_to_derefine, dim=1)>0_I4P)

   if (do_mpi_redistribute) call self%mpi_redistribute(q=q, split_siblings=split_siblings)

   if (do_blocks_reorder) call self%blocks_reorder(q=q)

   call self%make_comm_local_maps_ghost_bc
   endsubroutine amr_update_apply

   subroutine blocks_reorder(self, q)
   !< Reorder blocks (for asyncrhonous MPI)
   class(adam_object), intent(inout) :: self !< ADAM.
   real(R8P),          intent(inout) :: q(1:,              &
                                          1-self%grid%ngc:,&
                                          1-self%grid%ngc:,&
                                          1-self%grid%ngc:,&
                                          1:)!< Field cell centered variables.

   call self%maps%blocks_reorder(tree=self%tree)
   call self%field%blocks_reorder(grid=self%grid, maps=self%maps, q=q)
   endsubroutine blocks_reorder

   subroutine check_blocks_number(self)
   !< Check that every rank can store its blocks after the tree adaptation, before the field adapts.
   !<
   !< A refined parent's children take block indices on the parent's rank (`tree%refine`: `last_block_index + 1`, ...),
   !< before any redistribution, and `field%adapt` writes them at those indices in arrays of `nb` blocks per rank. The
   !< bound is therefore per rank: the largest block index among this rank's own nodes must not exceed `nb`. (Before
   !< issue #74 the check took the largest index over every node of the replicated tree, other ranks' included, against
   !< `procs_number * nb`: one rank refining many of its blocks could overflow its arrays undetected.) The decision is
   !< reduced over the ranks, so all of them stop together.
   class(adam_object), intent(inout) :: self             !< ADAM.
   type(tree_node_object), pointer   :: node_ptr         !< Pointer to current node.
   type(tree_iterator_object)        :: iter             !< Tree traversal cursor (re-entrant).
   integer(I8P)                      :: max_nb           !< Largest block index among this rank's nodes.
   integer(I8P)                      :: max_nb_all       !< Largest over the ranks.
   integer(I4P)                      :: ierr             !< MPI error status.
   character(len=1), parameter       :: NL=new_line('a') !< New line character.

   max_nb = 0
   iter%b = 1_I4P ; iter%p => null()
   do while(self%tree%loop(iter, node_ptr=node_ptr))
      if (node_ptr%myrank == mpih%myrank) max_nb = max(max_nb, node_ptr%block_index)
   enddo
   call MPI_ALLREDUCE(max_nb, max_nb_all, 1, MPI_INTEGER8, MPI_MAX, MPI_COMM_WORLD, ierr)
   if (max_nb_all > self%field%nb) then
      call mpih%abort(error_code=-101, msg='ERROR: after the AMR update a rank needs more blocks than it can store'//NL//&
                                           'blocks per rank available [Nb]: '//trim(str(self%field%nb))//NL//       &
                                           'blocks needed on the fullest rank: '//trim(str(max_nb_all))//NL//       &
                                           '(new blocks are placed on their parent''s rank before the redistribution)')
   endif
   call mpih%print_message('largest blocks number per rank after AMR update: '//str(max_nb_all)//'/'//str(self%field%nb))
   endsubroutine check_blocks_number

   subroutine compute_blocks_number(self, memory_avail, fields_number, nb, nodes_number, memory_fraction)
   !< Compute maximum blocks number allocatable on memory available.
   !<
   !< `nb = memory_fraction * memory_avail / (fields_number * block_bytes)`. The fraction (default 0.85) leaves headroom
   !< for what `fields_number` does not count: runtime context, maps, buffers. An app whose allocations that are not
   !< block-sized are large (particles, say) estimates them and passes the memory left after them as `memory_avail`.
   class(adam_object), intent(in)           :: self            !< ADAM.
   real(R8P),          intent(in)           :: memory_avail    !< Memory available for single MPI process (GBytes).
   integer(I4P),       intent(in)           :: fields_number   !< Fields number.
   integer(I4P),       intent(out)          :: nb              !< Maximum blocks number for single MPI process.
   integer(I8P),       intent(out)          :: nodes_number    !< Maximum blocks number for all MPI processes (nodes).
   real(R8P),          intent(in), optional :: memory_fraction !< Fraction of memory_avail given to blocks (default 0.85).
   real(R8P)                                :: size_of_block   !< Size (bytes) of (one) block.
   real(R8P)                                :: save_factor     !< Factor to avoid memory completely full.

   size_of_block = (storage_size(1._R8P)/8._R8P) * self%grid%block_weight
   save_factor = 0.85_R8P ; if (present(memory_fraction)) save_factor = memory_fraction
   nb = nint(save_factor * memory_avail*1e9 / (fields_number * size_of_block))
   nodes_number  = nb * mpih%procs_number
   endsubroutine compute_blocks_number

   pure function description(self) result(desc)
   !< Return a pretty-formatted object description.
   class(adam_object), intent(in) :: self             !< Adam.
   character(len=:), allocatable  :: desc             !< Description.
   character(len=1), parameter    :: NL=new_line('a') !< New line character.

   desc = self%grid%description()//NL//self%tree%description()//NL//self%field%description()
   endfunction description

   subroutine load_restart_files(self, basename, t, time, q)
   !< Load restart files.
   class(adam_object), intent(inout) :: self      !< ADAM.
   character(*),       intent(in)    :: basename  !< Base name of output files.
   integer(I4P),       intent(out)   :: t         !< Time iteration.
   real(R8P),          intent(out)   :: time      !< Time.
   real(R8P),          intent(inout) :: q(1:,              &
                                          1-self%grid%ngc:,&
                                          1-self%grid%ngc:,&
                                          1-self%grid%ngc:,&
                                          1:)              !< Field cell centered variables.
   integer(I4P)                      :: file_unit !< Output file unit.

   open(newunit=file_unit, file=trim(adjustl(basename))//'.time', form='UNFORMATTED', access='STREAM')
   read(unit=file_unit) t, time
   close(file_unit)
   call self%tree%load_nodes(grid=self%grid, file_name=trim(adjustl(basename))//'.tnd')
   call self%field%load_blocks(grid=self%grid, basename=basename, q=q)
   endsubroutine load_restart_files

   subroutine initialize(self, file_parameters, memory_avail, add_adam, nv, fields_number, verbose, L0)
   !< Initialize ADAM.
   !<
   !< `fields_number` is the number of block-sized fields the calling app allocates per block (conservative
   !< variables, residuals, RK stages, fluxes, ...) in the memory space being budgeted: it sizes the per-process
   !< blocks budget, `nb = 0.85 * memory / (fields_number * block_bytes)`. Absent, it defaults to 170, which gives
   !< exactly the budget of the historical `0.4 / 80` pair (0.85/170 = 0.4/80). The optional `[amr].(memory_fraction)`
   !< key, in (0, 1], replaces the 0.85 (issue #112).
   class(adam_object),     intent(inout)        :: self            !< ADAM.
   type(file_ini),         intent(inout)        :: file_parameters !< INI file handler.
   real(R8P),              intent(in), value    :: memory_avail    !< Memory available for single MPI process.
   logical,                intent(in), optional :: add_adam        !< Add ADAM node, the ancestor of all nodes.
   integer(I4P),           intent(in), optional :: nv              !< Number of field variables.
   integer(I4P),           intent(in), optional :: fields_number   !< Block-sized fields allocated per block.
   logical,                intent(in), optional :: verbose         !< Trigger verbose output.
   real(R8P),              intent(in), optional :: L0              !< Adimensionalization parameter.
   logical                                      :: verbose_        !< Trigger verbose output, local variable.
   integer(I4P)                                 :: fields_number_  !< Block-sized fields allocated per block, local variable.
   integer(I8P)                                 :: nodes_number    !< Nodes number to be stored in the tree.
   integer(I4P)                                 :: nb              !< Number of all blocks that can be stored in field.
   real(R8P)                                    :: memory_fraction !< Fraction of memory_avail given to blocks.
   character(99)                                :: buff            !< Character buffer.
   integer(I4P)                                 :: error           !< Error status.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   fields_number_ = 170_I4P ; if (present(fields_number)) fields_number_ = fields_number
   if (verbose_) call mpih%print_message('adam_object%initialize start')
   if (fields_number_ <= 0_I4P) &
      call mpih%error_stop(msg=': fields_number must be positive, got '//trim(str(fields_number_)))
   if (present(L0)) then
      call self%grid%initialize(file_parameters=file_parameters,verbose=verbose_, L0=L0) ! remember to call self%grid%set_bc_type
   else
      call self%grid%initialize(file_parameters=file_parameters,verbose=verbose_) ! remember to call self%grid%set_bc_type
   endif
   call ini_get(file_parameters, 'amr', 'memory_fraction', memory_fraction, default=0.85_R8P)
   call ini_check()
   call ini_env_override('ADAM_MEMORY_FRACTION', memory_fraction) ! the regression harnesses cap the pool (#80 P5)
   if (.not.(memory_fraction > 0._R8P .and. memory_fraction <= 1._R8P)) &
      call mpih%error_stop(msg=': [amr].(memory_fraction) must be in (0, 1], got '//trim(str(memory_fraction)))
   call self%compute_blocks_number(memory_avail=memory_avail,      &
                                   fields_number=fields_number_,   &
                                   nb=nb,                          &
                                   nodes_number=nodes_number,      &
                                   memory_fraction=memory_fraction)
   call mpih%print_message('blocks budget: '//trim(str(nb, .true.))//' blocks per process ('// &
                           trim(str(memory_fraction))//' x '//trim(str(memory_avail))//' GB, '// &
                           trim(str(fields_number_, .true.))//' fields per block)')
   call self%tree%initialize(grid=self%grid,                 &
                             file_parameters=file_parameters,&
                             nodes_number=nodes_number,      &
                             add_adam=add_adam,              &
                             verbose=verbose_)
   call self%maps%initialize(tree=self%tree, verbose=verbose_)
   ! Coarse->fine seam ghost-fill regime (issue #21 N2, plan amendment v2 G6):
   ! optional `[amr] seam_ghost_fill` key, read here (the only spot that has
   ! both the INI handler and the maps object) BEFORE any ghost-map build.
   ! Absent key defaults to tricubic (the grilled default candidate); an
   ! unknown value is a hard error, never a silent fallback.
   call file_parameters%get(section_name='amr', option_name='seam_ghost_fill', val=buff, error=error)
   if (error > 0) then
      self%maps%seam_ghost_fill = SEAM_FILL_TRICUBIC
   else
      select case(trim(adjustl(buff)))
      case('injection')
         self%maps%seam_ghost_fill = SEAM_FILL_INJECTION
      case('restriction-compatible')
         self%maps%seam_ghost_fill = SEAM_FILL_COMPATIBLE
      case('tricubic')
         self%maps%seam_ghost_fill = SEAM_FILL_TRICUBIC
      case('quintic')
         self%maps%seam_ghost_fill = SEAM_FILL_QUINTIC
      case('weno6')
         self%maps%seam_ghost_fill = SEAM_FILL_WENO6
      case('quintic-mp')
         self%maps%seam_ghost_fill = SEAM_FILL_QUINTIC_MP
      case default
         call mpih%error_stop(msg=': unknown [amr].(seam_ghost_fill) value "'//trim(adjustl(buff))// &
                                  '" — expected injection|restriction-compatible|tricubic|quintic|weno6|quintic-mp')
      endselect
   endif
   if (verbose_) call mpih%print_message('seam ghost fill regime: '//trim(str(self%maps%seam_ghost_fill))// &
                                         ' (0=injection, 1=restriction-compatible, 2=tricubic, 3=quintic, 4=weno6, 5=quintic-mp)')
   ! Fine->coarse seam ghost restriction (issue #68 C1): optional `[amr] seam_restriction` key, read here for the same
   ! reason, before any ghost-map build. Absent key: the mean (today's behaviour, bitwise); unknown value: hard error.
   call file_parameters%get(section_name='amr', option_name='seam_restriction', val=buff, error=error)
   if (error > 0) then
      self%maps%seam_restriction = SEAM_RESTRICT_MEAN
   else
      select case(trim(adjustl(buff)))
      case('mean')
         self%maps%seam_restriction = SEAM_RESTRICT_MEAN
      case('lagrange6')
         self%maps%seam_restriction = SEAM_RESTRICT_LAGRANGE6
      case('weno6')
         self%maps%seam_restriction = SEAM_RESTRICT_WENO6
      case default
         call mpih%error_stop(msg=': unknown [amr].(seam_restriction) value "'//trim(adjustl(buff))// &
                                  '" — expected mean|lagrange6|weno6')
      endselect
   endif
   if (verbose_) call mpih%print_message('seam restriction regime: '//trim(str(self%maps%seam_restriction))// &
                                         ' (0=mean, 1=lagrange6, 2=weno6)')
   call self%field%initialize(grid=self%grid, maps=self%maps, tree=self%tree, &
                              file_parameters=file_parameters,&
                              nb=nb,                          &
                              nv=nv,                          &
                              verbose=verbose_,               &
                              add_adam=add_adam)
   ! `add_adam` is plumbed identically into tree and field so their
   ! initial state stays consistent (tree gains an ADAM ancestor node
   ! iff field's blocks_number is 1).
   if (verbose_) call mpih%print_message('adam_object%initialize finish')
   if (verbose_) call mpih%print_message('blocks number (maximum) for single MPI [nb]: '//trim(str(self%field%nb)))
   if (verbose_) call mpih%print_message('blocks number for all MPI [nodes_number]: '//trim(str(self%tree%nodes_number)))
   endsubroutine initialize

   subroutine interpolate_at_point(self, itype, point, q, qp, is_mine, p, qc, ijk, xyz, code, v)
   !< Interpolate a scalar variable at a given point.
   class(adam_object), intent(inout)         :: self      !< ADAM.
   character(*),       intent(in)            :: itype     !< Type of interpolation.
   real(R8P),          intent(in)            :: point(3)  !< Interpolation point xyz coordinates.
   real(R8P),          intent(in)            :: q(1:,              &
                                                  1-self%grid%ngc:,&
                                                  1-self%grid%ngc:,&
                                                  1-self%grid%ngc:,&
                                                  1:)     !< Q variables to be interpolated.
   real(R8P),          intent(out)           :: qp(1:)    !< Q variables interpolated at given point.
   logical,            intent(out)           :: is_mine   !< Flag to check if point interpolation belongs to myrank.
   integer(I4P),       intent(in),  optional :: p         !< Power parameter.
   real(R8P),          intent(out), optional :: qc(1:,1:) !< Closest cells q-variable values.
   integer(I4P),       intent(out), optional :: ijk(3,8)  !< Closest cells indexes.
   real(R8P),          intent(out), optional :: xyz(3,8)  !< Closest cells center-coordinates.
   integer(I8P),       intent(out), optional :: code      !< Closest block Morton code.
   integer(I4P),       intent(out), optional :: v         !< Closest vertex index.
   integer(I8P)                              :: code_     !< Closest block Morton code, local var.
   type(tree_node_object), pointer           :: node      !< Pointer to node.
   integer(I4P)                              :: ijk_(3,8) !< Closest cells indexes, local var.
   real(R8P)                                 :: xyz_(3,8) !< Closest cells center-coordinates, local var.
   integer(I4P)                              :: i, j, k   !< Counter.

   code_ = self%tree%get_closest_block(grid=self%grid, point=point)
   node => self%tree%node(code=code_)
   if (node%myrank == mpih%myrank) then
      is_mine = .true.
      call self%tree%get_closest_cells(grid=self%grid, point=point, code=code_, ijk=ijk_, xyz=xyz_)
      select case(trim(itype))
      case('inverse_distance')
         call inverse_distance_interpolation
      case('trilinear')
         call trilinear_interpolation
      endselect
      if (present(qc)) then
         do j=1,8
           do i=1,size(q, dim=1)
              qc(i,j) = q(i,ijk_(1,j),ijk_(2,j),ijk_(3,j),node%block_index)
           enddo
         enddo
      endif
      if (present(ijk))  ijk  = ijk_
      if (present(xyz))  xyz  = xyz_
      if (present(code)) code = code_
   else
      is_mine = .false.
   endif
   contains
      subroutine inverse_distance_interpolation
      !< Compute inverse distance interpolation.
      real(R8P)    :: w       !< Interpolation weights of closest cells.
      real(R8P)    :: ws      !< Sum of interpolation weights of closest cells.
      integer(I4P) :: p_      !< Power parameter, local var.

      p_ = 3 ; if (present(p)) p_ = p
      qp = 0._R8P
      ws = 0._R8P
      do j=1, 8
         w = 0._R8P
         do i=1, 3
            w = w + (xyz_(i,j) - point(i)) ** 2 ! square distance from point
         enddo
         if (w ** p_ < tiny(1._R8P)) then
            ! the point is (to round-off) the cell centre: its value, not 1/0 (Inf/Inf = NaN)
            do k=1,size(q, dim=1)
               qp(k) = q(k,ijk_(1,j),ijk_(2,j),ijk_(3,j),node%block_index)
            enddo
            return
         endif
         w = 1._R8P / w ** p_
         ws = ws + w
         do k=1,size(q, dim=1)
            qp(k) = qp(k) + w * q(k,ijk_(1,j),ijk_(2,j),ijk_(3,j),node%block_index)
         enddo
      enddo
      qp = qp / ws
      endsubroutine inverse_distance_interpolation

      subroutine trilinear_interpolation
      !< Compute trilinear interpolation.
      real(R8P)    :: q1, q2, q3 !< Linear distances.
      real(R8P)    :: p1, p2, p3 !< Linear distances complements.
      real(R8P)    :: qx( 4)     !< X linear interpolations.
      real(R8P)    :: qxy(2)     !< XY linear interpolations.

      q1 = (point(1)-xyz_(1,1))/(xyz_(1,8)-xyz_(1,1))
      q2 = (point(2)-xyz_(2,1))/(xyz_(2,8)-xyz_(2,1))
      q3 = (point(3)-xyz_(3,1))/(xyz_(3,8)-xyz_(3,1))
      p1 = 1._R8P - q1
      p2 = 1._R8P - q2
      p3 = 1._R8P - q3

      do i=1, size(q, dim=1)
         qx( 1) = p1*q(i,ijk_(1,1),ijk_(2,1),ijk_(3,1),node%block_index) + q1*q(i,ijk_(1,2),ijk_(2,2),ijk_(3,2),node%block_index)
         qx( 2) = p1*q(i,ijk_(1,3),ijk_(2,3),ijk_(3,3),node%block_index) + q1*q(i,ijk_(1,4),ijk_(2,4),ijk_(3,4),node%block_index)
         qx( 3) = p1*q(i,ijk_(1,5),ijk_(2,5),ijk_(3,5),node%block_index) + q1*q(i,ijk_(1,6),ijk_(2,6),ijk_(3,6),node%block_index)
         qx( 4) = p1*q(i,ijk_(1,7),ijk_(2,7),ijk_(3,7),node%block_index) + q1*q(i,ijk_(1,8),ijk_(2,8),ijk_(3,8),node%block_index)
         qxy(1) = p2*qx(1) + q2*qx(2)
         qxy(2) = p2*qx(3) + q2*qx(4)

         qp(i) = p3*qxy(1) + q3*qxy(2)
      enddo
      endsubroutine trilinear_interpolation
   endsubroutine interpolate_at_point

   subroutine make_comm_local_maps_ghost_bc(self)
   !< Make communication/local maps of ghost cells and boundary conditions.
   class(adam_object), intent(inout) :: self !< ADAM.

   call mpih%print_message('adam_object%make_comm_local_maps_ghost_bc start')
   call self%maps%make_comm_local_maps_ghost(tree=self%tree, grid=self%grid, nv=self%field%nv)
   call self%maps%make_local_maps_bc(tree=self%tree, grid=self%grid)
   call mpih%print_message('adam_object%make_comm_local_maps_ghost_bc finish')
   endsubroutine make_comm_local_maps_ghost_bc

   subroutine mpi_gather_refinement_needed(self, is_marked_by_field, is_marked_by_tree)
   !< Gather refinement needed.
   class(adam_object), intent(inout)         :: self                !< ADAM.
   logical,            intent(in),  optional :: is_marked_by_field  !< Flag to check if marker is field.
   logical,            intent(in),  optional :: is_marked_by_tree   !< Flag to check if marker is tree.
   logical                                   :: is_marked_by_field_ !< Flag to check if marker is field, local var.
   logical                                   :: is_marked_by_tree_  !< Flag to check if marker is tree, local var.

   integer(I4P), allocatable :: flags(:) !< Refinements needed of all blocks.
   integer(I4P), allocatable :: disp(:)  !< Displacement of received blocks per process.

   is_marked_by_field_ = .false. ; if (present(is_marked_by_field)) is_marked_by_field_ = is_marked_by_field
   is_marked_by_tree_  = .false. ; if (present(is_marked_by_tree )) is_marked_by_tree_  = is_marked_by_tree

   if (is_marked_by_field_) then
      call self%field%mpi_gather_refinements_needed
      call self%field%get_refinements_needed(flags=flags, disp=disp)
      call self%tree%import_refinements_needed(refinements_needed_all=flags, disp_count=disp)
   endif

   if (is_marked_by_tree_) then
      call self%maps%mpi_gather_nodes_data(tree=self%tree, node_member='refinement_needed')
   endif
   endsubroutine mpi_gather_refinement_needed

   subroutine mpi_redistribute(self, q, split_siblings)
   !< Redistribute nodes/blocks to processes, load balancing.
   class(adam_object), intent(inout)        :: self           !< ADAM.
   real(R8P),          intent(inout)        :: q(1:,              &
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1:)          !< Field cell centered variables.
   logical,            intent(in), optional :: split_siblings !< Allow a sibling set across ranks (`tree%mpi_redistribute`).

   call self%tree%mpi_redistribute(split_siblings=split_siblings)
   call self%maps%make_comm_local_maps(tree=self%tree)
   call self%field%mpi_redistribute(grid=self%grid, maps=self%maps, tree=self%tree, q=q)

   endsubroutine mpi_redistribute

   subroutine rebalance(self, q)
   !< Balance the blocks over the ranks by count, complete sibling sets split where the even cut falls in them, and rebuild the
   !< maps (issue #123). Only for a grid that will not be derefined again (the static grids, `[amr] frequency = 0`, after the
   !< initial AMR): `tree%derefine` needs every sibling set on one rank and stops if it finds one split. The per-block data of the
   !< application (face data, probes, device copies) must be rebuilt after it, as after any AMR update.
   class(adam_object), intent(inout) :: self             !< ADAM.
   real(R8P),          intent(inout) :: q(1:,              &
                                          1-self%grid%ngc:,&
                                          1-self%grid%ngc:,&
                                          1-self%grid%ngc:,&
                                          1:)            !< Field cell centered variables.
   integer(I4P)                      :: nb_min, nb_max   !< Fewest and most blocks on a rank.
   integer(I4P)                      :: ierr             !< MPI error status.

   call self%mpi_redistribute(q=q, split_siblings=.true.)
   call self%make_comm_local_maps_ghost_bc
   call MPI_ALLREDUCE(self%field%blocks_number, nb_min, 1, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr)
   call MPI_ALLREDUCE(self%field%blocks_number, nb_max, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
   call mpih%print_message('blocks balanced over the ranks (static grid): '//trim(str(nb_min, .true.))//' to '// &
                           trim(str(nb_max, .true.))//' blocks per rank')
   endsubroutine rebalance

   subroutine prune(self, q, ijkl_prune, do_blocks_reorder)
   !< Prune nodes/blocks.
   class(adam_object), intent(inout)        :: self               !< Adam.
   real(R8P),          intent(inout)        :: q(1:,              &
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1:)              !< Field cell centered variables.
   integer(I4P),       intent(inout)        :: ijkl_prune(4)      !< Maximum coordinates after which the prune operates.
   logical,            intent(in), optional :: do_blocks_reorder  !< Flag to activate blocks reorder.
   logical                                  :: do_blocks_reorder_ !< Flag to activate blocks reorder, local var.

   do_blocks_reorder_ = .true.  ; if (present(do_blocks_reorder)) do_blocks_reorder_ = do_blocks_reorder
   call self%tree%prune(ijkl_prune=ijkl_prune)
   call self%mpi_redistribute(q=q)
   if (do_blocks_reorder_) call self%blocks_reorder(q=q)
   call self%make_comm_local_maps_ghost_bc
   endsubroutine prune

   subroutine refine_uniform(self, refinement_levels, q, do_mpi_redistribute, do_blocks_reorder)
   !< Refine all blocks uniformly.
   !<
   !< The children of a level are born on the rank of their parent, before the redistribution. With the sibling sets kept whole
   !< at every level, a few sets of the coarse levels feed few ranks: the 512 blocks of 3 levels on 16 ranks peak at 64 blocks on
   !< a rank (8 sets of 8 on 8 ranks at level 2, each refined in place), twice the 32 of the final layout, and the blocks budget
   !< must hold the peak (issue #112, M2). The intermediate levels are therefore redistributed with the sibling sets split: their
   !< nodes are parents after the next level, never leaves of a set to derefine, so the constraint of `tree%mpi_redistribute`
   !< does not apply to them. The last level keeps the default (sets whole); the final layout depends only on the tree, so it is
   !< the one of before.
   class(adam_object), intent(inout)        :: self                 !< Adam.
   integer(I4P),       intent(in)           :: refinement_levels    !< Number of refinement to be performed.
   real(R8P),          intent(inout)        :: q(1:,              &
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1:)                !< Field cell centered variables.
   logical,            intent(in), optional :: do_mpi_redistribute  !< Flag to activate MPI redistribute.
   logical,            intent(in), optional :: do_blocks_reorder    !< Flag to activate blocks reorder.
   integer(I4P)                             :: l                    !< Counter.

   call mpih%print_message('uniformly refine mesh with '//trim(str(refinement_levels))//' levels')
   do l=1, refinement_levels
      call self%tree%mark_all_nodes(mark=TO_BE_REFINED)
      call self%amr_update(q=q, do_mpi_redistribute=do_mpi_redistribute, do_blocks_reorder=do_blocks_reorder, &
                           split_siblings=(l < refinement_levels))
   enddo
   endsubroutine refine_uniform

   subroutine save_restart_files(self, basename, t, time, q)
   !< Save restart files.
   class(adam_object), intent(in) :: self      !< ADAM.
   character(*),       intent(in) :: basename  !< Base name of output files.
   integer(I4P),       intent(in) :: t         !< Time iteration.
   real(R8P),          intent(in) :: time      !< Time.
   real(R8P),          intent(in) :: q(1:,              &
                                       1-self%grid%ngc:,&
                                       1-self%grid%ngc:,&
                                       1-self%grid%ngc:,&
                                       1:)     !< Field cell centered variables.
   integer(I4P)                   :: file_unit !< Output file unit.

   if (mpih%myrank==0) then
      open(newunit=file_unit, file=trim(adjustl(basename))//'.time', form='UNFORMATTED', access='STREAM')
      write(unit=file_unit) t, time
      close(file_unit)
      call self%tree%save_nodes(file_name=trim(adjustl(basename))//'.tnd')
   endif
   call self%field%save_blocks(grid=self%grid, basename=basename, q=q)
   endsubroutine save_restart_files

   subroutine save_slice(self, itype, points, basename, q, q_name, phi, t, time, length_scale, q_scale)
   !< Save slice. `length_scale` multiplies the written points and distance function, `q_scale` the written interpolated
   !< variables (output units of an application, e.g. FLUME `[reference] output_units`); the interpolation is unchanged.
   !<
   !< The file is a 16-byte header (`nijkv`, 4 default integers) followed by one record `[point(3), qp(nv), phi?]` per
   !< slice point, in point order. Each rank packs the records of the points it owns and writes them with ONE collective
   !< `MPI_FILE_WRITE_ALL` through a file view selecting their record slots (issue #124: one independent write per field
   !< and point cost ~400 s for 0.6 MB on NFS). Collective by construction: every rank opens, truncates and writes,
   !< ranks owning no point with a zero count.
   class(adam_object), intent(inout)        :: self                  !< ADAM.
   character(*),       intent(in)           :: itype                 !< Type of interpolation.
   real(R8P),          intent(in)           :: points(1:,1:,1:,1:)   !< Interpolation points coordinates [1:3,1:ni,1:nj,1:nk].
   character(*),       intent(in)           :: basename              !< Base name of output files.
   real(R8P),          intent(in)           :: q(1:,              &
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1:)                 !< Q variables to be saved.
   character(*),       intent(in), optional :: q_name(:)             !< Variables names.
   real(R8P),          intent(in), optional :: phi(1:,              &
                                                   1-self%grid%ngc:,&
                                                   1-self%grid%ngc:,&
                                                   1-self%grid%ngc:) !< Distance function.
   integer(I4P),       intent(in), optional :: t                     !< Time iteration.
   real(R8P),          intent(in), optional :: time                  !< Time.
   real(R8P),          intent(in), optional :: length_scale          !< Scale of the written points and distance function.
   real(R8P),          intent(in), optional :: q_scale(1:)           !< Scale of the written variables [nv].
   character(:), allocatable                :: q_name_(:)            !< Variables names, local var.
   character(:), allocatable                :: q_aux_name_(:)        !< Q auxiliary variables names, l. var.
   real(R8P)                                :: qp(1:size(q,dim=1))   !< Q variables interpolated at given point.
   real(R8P)                                :: point(3)              !< Written point coordinates.
   real(R8P)                                :: phi_p                 !< Written distance function.
   real(R8P),    allocatable                :: records(:,:)          !< Owned records [nijkv(4),records_number], packed.
   integer(I4P), allocatable                :: record_index(:)       !< Owned records 0-based slots [records_number].
   real(R8P),    allocatable                :: records_(:,:)         !< Owned records, grown.
   integer(I4P), allocatable                :: record_index_(:)      !< Owned records slots, grown.
   integer(I4P)                             :: records_number        !< Number of owned records.
   logical                                  :: is_mine               !< Flag to check if point interpolation belongs to myrank.
   integer(I4P)                             :: nijkv(4)              !< Points grid dimensions.
   integer(I4P)                             :: i, j, k, v, p         !< Counter.
   integer(I4P)                             :: MPI_IO_FILE_unit      !< Unit file.
   integer(I4P)                             :: record_type           !< MPI type of one record, nijkv(4) MPI_REAL8.
   integer(I4P)                             :: file_type             !< MPI file type selecting the owned record slots.
   integer(MPI_OFFSET_KIND)                 :: offset_head           !< MPI header offset (bytes).
   integer(I4P)                             :: ijkc(3,8)             !< IJK indexes of cells containing interpolation point.
   integer(I8P)                             :: code                  !< Morton code of block containing interpolation point.
   integer(I4P)                             :: ijk                   !< IJK counter (linearized).
   type(tree_node_object), pointer          :: node                  !< Pointer to node.

   if (present(q_name)) then
      allocate(character(len(q_name(1))):: q_name_(size(q, dim=1)))
      q_name_ = q_name
   else
      allocate(character(4):: q_name_(size(q, dim=1)))
      do v=1, size(q, dim=1)
         q_name_(v) = 'q-'//trim(strz(v,2))
      enddo
   endif
   p = 0 ; if (present(phi)) p = 1
   nijkv(1) = size(points, dim=2)
   nijkv(2) = size(points, dim=3)
   nijkv(3) = size(points, dim=4)
   nijkv(4) = 3 + size(q, dim=1) + p

   ! pack the owned records, in point order (the slots must be increasing for the file view)
   allocate(records(nijkv(4), max(1, nijkv(1)*nijkv(2)*nijkv(3) / mpih%procs_number)))
   allocate(record_index(size(records, dim=2)))
   records_number = 0
   ijk = 0
   do k=lbound(points, dim=4), ubound(points, dim=4)
      do j=lbound(points, dim=3), ubound(points, dim=3)
         do i=lbound(points, dim=2), ubound(points, dim=2)
            call self%interpolate_at_point(itype=itype, point=points(:,i,j,k), q=q, qp=qp, is_mine=is_mine, ijk=ijkc, code=code)
            if (is_mine) then
               if (records_number == size(record_index)) then
                  ! double the capacity, inline: grown by move_alloc inside a contained procedure (host-associated
                  ! allocatables) the nvfortran 26.9 build kept writing the freed buffer, a heap corruption at the next
                  ! allocation or a fault in the next copy, on the ranks owning more than their share of the points
                  ! (#170 part 2: FLUME FNL, 3-D AMR, 4 ranks); gfortran was right
                  allocate(records_(size(records, dim=1), 2 * size(records, dim=2)))
                  records_(:,1:records_number) = records(:,1:records_number)
                  call move_alloc(from=records_, to=records)
                  allocate(record_index_(2 * size(record_index)))
                  record_index_(1:records_number) = record_index(1:records_number)
                  call move_alloc(from=record_index_, to=record_index)
               endif
               records_number = records_number + 1
               record_index(records_number) = ijk
               point = points(:,i,j,k)
               if (present(length_scale)) point = point * length_scale
               if (present(q_scale)) qp = qp * q_scale
               records(1:3,records_number) = point
               records(4:3+size(q, dim=1),records_number) = qp
               if (present(phi)) then
                  node => self%tree%node(code=code)
                  phi_p = phi(node%block_index,ijkc(1,1),ijkc(2,1),ijkc(3,1))
                  if (present(length_scale)) phi_p = phi_p * length_scale
                  records(nijkv(4),records_number) = phi_p
               endif
            endif
            ijk = ijk + 1
         enddo
      enddo
   enddo

   call MPI_FILE_OPEN(MPI_COMM_WORLD, trim(adjustl(basename))//'.mat', &
                      MPI_MODE_CREATE+MPI_MODE_WRONLY, MPI_INFO_NULL, MPI_IO_FILE_unit, mpih%error)
   offset_head = 0
   ! truncate (collective): MPI_MODE_CREATE keeps an existing file, whose tail would outlive a shorter rewrite
   call MPI_FILE_SET_SIZE(MPI_IO_FILE_unit, offset_head, mpih%error)
   if (mpih%myrank==0) then
      ! default view (byte etype, displacement 0): the offset is in bytes
      call MPI_FILE_WRITE_AT(MPI_IO_FILE_unit, offset_head, nijkv, 4, MPI_INT, MPI_STATUS_IGNORE, mpih%error)
   endif
   offset_head = offset_head + 4 * 4
   ! the view starts after the header; its file type selects the owned record slots (a rank owning no point keeps a
   ! plain MPI_REAL8 file type and writes a zero count, the collective call is still made)
   if (records_number > 0) then
      call MPI_TYPE_CONTIGUOUS(nijkv(4), MPI_REAL8, record_type, mpih%error)
      call MPI_TYPE_CREATE_INDEXED_BLOCK(records_number, 1, record_index(1:records_number), record_type, file_type, &
                                         mpih%error)
      call MPI_TYPE_COMMIT(file_type, mpih%error)
      call MPI_TYPE_FREE(record_type, mpih%error)
   else
      file_type = MPI_REAL8
   endif
   call MPI_FILE_SET_VIEW(MPI_IO_FILE_unit, offset_head, MPI_REAL8, file_type, 'native', MPI_INFO_NULL, mpih%error)
   call MPI_FILE_WRITE_ALL(MPI_IO_FILE_unit, records, records_number * nijkv(4), MPI_REAL8, MPI_STATUS_IGNORE, mpih%error)
   call MPI_FILE_CLOSE(MPI_IO_FILE_unit, mpih%error)
   if (records_number > 0) call MPI_TYPE_FREE(file_type, mpih%error)
   endsubroutine save_slice

   subroutine save_vtk(self, basename, q, q_aux, q_name, q_aux_name, directory, with_ghost, with_cell_morton, t, time)
   !< Save ADAM in VTK files.
   class(adam_object), intent(inout)        :: self                                          !< ADAM.
   character(*),       intent(in)           :: basename                                      !< Base name of output files.
   real(R8P),          intent(in)           :: q(1:,              &
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1-self%grid%ngc:,&
                                                 1:)                                         !< Q variables to be saved.
   real(R8P),          intent(in), optional :: q_aux(1:,              &
                                                     1-self%grid%ngc:,&
                                                     1-self%grid%ngc:,&
                                                     1-self%grid%ngc:,&
                                                     1:)                                     !< Q auxiliary variables to be saved.
   character(*),       intent(in), optional :: directory                                     !< Output directory name.
   character(*),       intent(in), optional :: q_name(:)                                     !< Variables names.
   character(*),       intent(in), optional :: q_aux_name(:)                                 !< Q auxiliary variables names.
   logical,            intent(in), optional :: with_ghost                                    !< Flag to save ghost cells.
   logical,            intent(in), optional :: with_cell_morton                              !< Flag to save Morton code in cells.
   integer(I4P),       intent(in), optional :: t                                             !< Time iteration.
   real(R8P),          intent(in), optional :: time                                          !< Time.
   character(:), allocatable                :: directory_                                    !< Output directory name, local var.
   character(:), allocatable                :: q_name_(:)                                    !< Variables names, local var.
   character(:), allocatable                :: q_aux_name_(:)                                !< Q auxiliary variables names, l. var.
   logical                                  :: with_ghost_                                   !< Flag to save ghost cells, local var.
   logical                                  :: with_cell_morton_                             !< Flag to save Morton code in cells.
   type(vtk_file)                           :: vtk                                           !< VTK file handler.
   type(vtm_file)                           :: vtm                                           !< VTM file handler.
   type(tree_node_object), pointer          :: node                                          !< Pointer to node.
   type(tree_iterator_object)                      :: iter                 !< Tree traversal cursor (re-entrant).
   integer(I4P)                             :: b, l, v                                       !< Counter.
   integer(I4P)                             :: i                                             !< Counter.
   integer(I4P)                             :: max_level                                     !< Maximum level.
   integer(I4P)                             :: ngc                                           !< Ghost cells saved.
   integer(I4P)                             :: error                                         !< Error traping flag.
   real(R8P)                                :: x(0-self%grid%ngc:self%grid%ni+self%grid%ngc) !< X coordinates.
   real(R8P)                                :: y(0-self%grid%ngc:self%grid%nj+self%grid%ngc) !< Y coordinates.
   real(R8P)                                :: z(0-self%grid%ngc:self%grid%nk+self%grid%ngc) !< Z coordinates.

   if (present(q_name)) then
      allocate(character(len(q_name(1))):: q_name_(size(q, dim=1)))
      q_name_ = q_name
   else
      allocate(character(4):: q_name_(size(q, dim=1)))
      do v=1, size(q, dim=1)
         q_name_(v) = 'q-'//trim(strz(v,2))
      enddo
   endif
   if (present(q_aux_name).and.present(q_aux)) then
      allocate(character(len(q_aux_name(1))):: q_aux_name_(size(q_aux, dim=1)))
      q_aux_name_ = q_aux_name
   endif
   directory_ = '' ; if (present(directory)) directory_ = trim(directory)
   with_ghost_ = .false. ; if (present(with_ghost)) with_ghost_ = with_ghost
   with_cell_morton_ = .false. ; if (present(with_cell_morton)) with_cell_morton_ = with_cell_morton
   if (with_ghost_) then
      ngc = self%grid%ngc
   else
      ngc = 0_I4P
   endif
   associate(ni=>self%grid%ni, nj=>self%grid%nj, nk=>self%grid%nk)
      max_level = 0_I4P
      vtr_loop : do b=1, self%field%blocks_number
         call self%grid%compute_metrics(coordinates=self%field%coordinates(:,b), x_node=x, y_node=y, z_node=z)
         max_level = max(max_level, self%field%coordinates(4,b))
         error = vtk%initialize(format='raw', filename=directory_//trim(basename)//                          &
                                                       '-morton-'//trim(str(self%field%code(b),.true.))//    &
                                                       '-block-'//trim(str(b,.true.))//                      &
                                                       '-proc-'//trim(str(mpih%myrank,.true.))//'.vtr', &
                                mesh_topology='RectilinearGrid',                                             &
                                nx1=0-ngc, nx2=ni+ngc, ny1=0-ngc, ny2=nj+ngc, nz1=0-ngc, nz2=nk+ngc)
                            error = vtk%xml_writer%write_fielddata(action='open')
                            error = vtk%xml_writer%write_fielddata(data_name='Morton', x=self%field%code(b))
                            error = vtk%xml_writer%write_fielddata(data_name='myrank', x=mpih%myrank)
         if (present(t))    error = vtk%xml_writer%write_fielddata(data_name='t', x=t)
         if (present(time)) error = vtk%xml_writer%write_fielddata(data_name='time', x=time)
                            error = vtk%xml_writer%write_fielddata(action='close')
         error = vtk%xml_writer%write_piece(nx1=0-ngc, nx2=ni+ngc, ny1=0-ngc, ny2=nj+ngc, nz1=0-ngc, nz2=nk+ngc)
         error = vtk%xml_writer%write_geo(x=x(0-ngc:ni+ngc), y=y(0-ngc:nj+ngc), z=z(0-ngc:nk+ngc))
         error = vtk%xml_writer%write_dataarray(location='cell', action='open')
         do v=1, size(q, dim=1)
            error = vtk%xml_writer%write_dataarray(data_name=trim(q_name_(v)), &
                                                   x=[q(v,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,b)])
         enddo
         if (present(q_aux)) then
            do v=1, size(q_aux, dim=1)
               error = vtk%xml_writer%write_dataarray(data_name=trim(q_aux_name_(v)), &
                                                      x=[q_aux(v,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,b)])
            enddo
         endif
         if (with_cell_morton_) then
            error = vtk%xml_writer%write_dataarray(data_name='morton', &
                                                   x=reshape([(self%field%code(b),i=1,(ni+2*ngc)*(nj+2*ngc)*(nk+2*ngc))], &
                                                             [ni+2*ngc,nj+2*ngc,nk+2*ngc]))
         endif
         error = vtk%xml_writer%write_dataarray(location='cell', action='close')
         error = vtk%xml_writer%write_piece()
         error = vtk%finalize()
      enddo vtr_loop

      ! save VTM file (only master process does)
      if (mpih%myrank == 0_I4P) then
         error = vtm%initialize(filename=directory_//trim(basename)//'.vtm', scratch_units_number=max_level)
         vtm_group_loop : do l=1, max_level
            error = vtm%write_block(scratch=l, action='open', name='level-'//trim(str(l,.true.)))
         enddo vtm_group_loop
         iter%b = 1_I4P ; iter%p => null()
         vtm_filenames_loop : do while(self%tree%loop(iter, node_ptr=node))
            b = node%block_index
            l = self%tree%level(code=node%code)
            error = vtm%write_block(scratch=l, action='write', filename=trim(basename)//                                   &
                                                                        '-morton-'//trim(str(self%field%code(b),.true.))// &
                                                                        '-block-'//trim(str(b,.true.))//                   &
                                                                        '-proc-'//trim(str(mpih%myrank,.true.))//'.vtr')
         enddo vtm_filenames_loop
         error = vtm%finalize()
      endif
   endassociate
   endsubroutine save_vtk
endmodule adam_adam_object
