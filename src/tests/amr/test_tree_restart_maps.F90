!< Unit test of the maps built on a tree loaded from a restart file (issue #171).
program test_tree_restart_maps
!< Unit test of the maps built on a tree loaded from a restart file (issue #171).
!<
!< **Why this test exists.** `tree_object%load_nodes` rebuilds the tree of a restart through `add_node`, which sets each
!< node's rank and block index but not the target ones (`myrank_new`, `block_index_new`): they kept the node defaults,
!< -1 and 0. A `maps_object%initialize` on that tree classified every local node as "to send" and wrote
!< `comm_map_n_send(-1)` and `comm_map_send_ctr(-1)`, out of bounds with no message (a PRISM restart leg segfaulted in
!< #112 B1). Since #171 `load_nodes` sets the target fields to the loaded ones, and `make_comm_local_maps` stops on a
!< node of its rank that has no target rank.
!<
!< **What it pins.** A realm refined uniformly to level 2 (octree, 64 blocks in 8 sibling sets, so every rank of a 1, 2 or
!< 4 rank run owns blocks) saves its tree nodes, loads them back into the same tree, and then:
!< - every node of the loaded tree has `myrank_new == myrank` and `block_index_new == block_index` (asserted; at the
!<   base of #171 every node had -1 and 0, and the maps are not built then, to keep the failure clean);
!< - fresh maps built on the loaded tree send and receive nothing (`comm_map_n_send`, `comm_map_n_recv` all 0) and keep
!<   every block of the rank in place (`local_map(:,1) == local_map(:,2)`, as many rows as blocks of the rank).
!<
!< Usage: `mpirun -np N exe/test_tree_restart_maps` (N = 1, 2, 4; the debug mode checks the bounds).

use :: adam_common_library,   only : realm_object
use :: adam_maps_object,      only : maps_object
use :: adam_mpih_global,      only : mpih
use :: adam_tree_object,      only : tree_iterator_object
use :: adam_tree_node_object, only : tree_node_object
use :: mpi
use :: penf,                  only : I4P, I8P, R8P, str

implicit none

type(realm_object), allocatable :: realm    !< Realm under test.
type(maps_object)               :: maps     !< Maps built on the loaded tree.
type(tree_iterator_object)      :: iter     !< Tree traversal cursor.
type(tree_node_object), pointer :: node_ptr !< Current node.
real(R8P), allocatable          :: q(:,:,:,:,:) !< Field (1, i, j, k, b).
character(*), parameter         :: FILENAME='test_tree_restart_maps.ini' !< Input file name.
character(:), allocatable       :: tnd      !< Tree nodes file name.
integer(I4P)                    :: ngc, ni, nj, nk !< Grid dimensions.
integer(I4P)                    :: bad_rank, bad_index, nodes, mine !< Counters.
integer(I4P)                    :: ierr     !< MPI error status.
logical                         :: ok, ok_all !< Pass flags.

call mpih%initialize(do_mpi_init=.true., do_device_init=.false.)
if (mpih%myrank == 0) call write_input(filename=FILENAME, ratio=8_I4P, nk=8_I4P)
call MPI_BARRIER(MPI_COMM_WORLD, ierr)
allocate(realm)
call realm%initialize(filename=FILENAME, memory_avail=1._R8P, nv=1_I4P)
ngc = realm%adam%grid%ngc ; ni = realm%adam%grid%ni ; nj = realm%adam%grid%nj ; nk = realm%adam%grid%nk
allocate(q(1:1,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:realm%adam%field%nb))
q = 0._R8P
call realm%adam%refine_uniform(refinement_levels=realm%adam%tree%iu_ref_levels, q=q, do_mpi_redistribute=.true., &
                               do_blocks_reorder=.false.)
tnd = 'test_tree_restart_maps-np'//trim(str(mpih%procs_number, .true.))//'.tnd'
call realm%adam%tree%save_nodes(file_name=tnd)
call MPI_BARRIER(MPI_COMM_WORLD, ierr)
call realm%adam%tree%load_nodes(grid=realm%adam%grid, file_name=tnd)

! the loaded tree has no pending migration
bad_rank = 0 ; bad_index = 0 ; nodes = 0 ; mine = 0
iter%b = 1_I4P ; iter%p => null()
do while(realm%adam%tree%loop(iter, node_ptr=node_ptr))
   nodes = nodes + 1
   if (node_ptr%myrank == mpih%myrank) mine = mine + 1
   if (node_ptr%myrank_new /= node_ptr%myrank) bad_rank = bad_rank + 1
   if (node_ptr%block_index_new /= node_ptr%block_index) bad_index = bad_index + 1
enddo
ok = bad_rank == 0 .and. bad_index == 0
print '(A)', '  rank '//trim(str(mpih%myrank, .true.))//': '//trim(str(nodes, .true.))//' nodes, '// &
             trim(str(mine, .true.))//' mine; target rank /= rank on '//trim(str(bad_rank, .true.))// &
             ', target block /= block on '//trim(str(bad_index, .true.))//merge('  ok  ', '  FAIL', ok)
call all_ok(ok)
if (ok_all) then
   ! fresh maps on the loaded tree: nothing moves
   call maps%initialize(tree=realm%adam%tree)
   ok = all(maps%comm_map_n_send == 0_I4P) .and. all(maps%comm_map_n_recv == 0_I4P) .and. &
        maps%my_nodes_number == mine
   if (ok .and. mine > 0) then
      ok = allocated(maps%local_map)
      if (ok) ok = size(maps%local_map, dim=1) == mine .and. all(maps%local_map(:,1) == maps%local_map(:,2))
   endif
   print '(A)', '  rank '//trim(str(mpih%myrank, .true.))//': maps on the loaded tree send '// &
                trim(str(sum(maps%comm_map_n_send), .true.))//', receive '//trim(str(sum(maps%comm_map_n_recv), .true.))// &
                ', keep '//trim(str(maps%my_nodes_number, .true.))//merge('  ok  ', '  FAIL', ok)
   call all_ok(ok)
endif
if (mpih%myrank == 0) then
   if (ok_all) then
      print '(A)', 'test_tree_restart_maps: PASSED'
   else
      print '(A)', 'test_tree_restart_maps: FAILED'
   endif
endif
call mpih%finalize
if (.not.ok_all) error stop 1

contains
   subroutine all_ok(ok)
   !< Reduce a rank's pass flag over the ranks into `ok_all`.
   logical, intent(in) :: ok !< This rank's flag.
   call MPI_ALLREDUCE(ok, ok_all, 1, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, ierr)
   endsubroutine all_ok

   subroutine write_input(filename, ratio, nk)
   !< Write the input of one configuration: the sections realm_object%initialize reads, domain [0,1]^3.
   character(*), intent(in) :: filename !< Input file name.
   integer(I4P), intent(in) :: ratio    !< Tree ratio.
   integer(I4P), intent(in) :: nk       !< Cells per block along z.
   integer(I4P)             :: u        !< File unit.

   open(newunit=u, file=filename, action='write', status='replace')
   write(u, '(A)') '[IO]'
   write(u, '(A)') 'output_basename        = test_tree_restart_maps'
   write(u, '(A)') 'it_save                = 999999'
   write(u, '(A)') 'restart                = .false.'
   write(u, '(A)') 'restart_basename       = test_tree_restart_maps-restart'
   write(u, '(A)') 'restart_save           = 999999'
   write(u, '(A)') 'residuals_save         = 999999'
   write(u, '(A)') 'save_memory_status     = .false.'
   write(u, '(A)') 'save_residual_fields   = .false.'
   write(u, '(A)') 'save_curl_fields       = .false.'
   write(u, '(A)') 'save_divergence_fields = .false.'
   write(u, '(A)') 'save_gradient_fields   = .false.'
   write(u, '(A)') 'save_laplacian_fields  = .false.'
   write(u, '(A)') '[grid]'
   write(u, '(A)') 'ni     = 8'
   write(u, '(A)') 'nj     = 8'
   write(u, '(A)') 'nk     = '//trim(str(nk, .true.))
   write(u, '(A)') 'ngc    = 3'
   write(u, '(A)') 'emin_x = 0.0'
   write(u, '(A)') 'emin_y = 0.0'
   write(u, '(A)') 'emin_z = 0.0'
   write(u, '(A)') 'emax_x = 1.0'
   write(u, '(A)') 'emax_y = 1.0'
   write(u, '(A)') 'emax_z = 1.0'
   write(u, '(A)') 'null_x = .false.'
   write(u, '(A)') 'null_y = .false.'
   if (nk == 1_I4P) then
      write(u, '(A)') 'null_z = .true.'
   else
      write(u, '(A)') 'null_z = .false.'
   endif
   write(u, '(A)') '[amr]'
   write(u, '(A)') 'max_level      = 2'
   write(u, '(A)') 'ratio          = '//trim(str(ratio, .true.))
   write(u, '(A)') 'iu_ref_levels  = 2'
   write(u, '(A)') 'i_prune        = 0'
   write(u, '(A)') 'j_prune        = 0'
   write(u, '(A)') 'k_prune        = 0'
   write(u, '(A)') 'l_prune        = -1'
   write(u, '(A)') 'frequency      = 0'
   write(u, '(A)') 'iters          = 1'
   write(u, '(A)') 'markers_number = 0'
   write(u, '(A)') '[field]'
   write(u, '(A)') 'nv = 1'
   write(u, '(A)') '[runge_kutta]'
   write(u, '(A)') 'scheme = runge-kutta-ssp-33'
   write(u, '(A)') '[weno]'
   write(u, '(A)') 'scheme              = weno-u-5'
   write(u, '(A)') 'ror_number          = 0'
   write(u, '(A)') 'ror_threshold       = 0.9'
   write(u, '(A)') 'ror_vars_number     = 0'
   write(u, '(A)') 'enable_ror_stats    = .false.'
   write(u, '(A)') 'ib_reduction_extent = 0'
   write(u, '(A)') 'ib_reduced_order    = 2'
   write(u, '(A)') '[fdv]'
   write(u, '(A)') 'fdv_scheme = fd'
   write(u, '(A)') 'fdv_order  = 2'
   write(u, '(A)') '[solids]'
   write(u, '(A)') 'number    = 0'
   write(u, '(A)') 'n_eikonal = 0'
   write(u, '(A)') '[slices]'
   write(u, '(A)') 'slices_number = 0'
   close(u)
   endsubroutine write_input
endprogram test_tree_restart_maps
