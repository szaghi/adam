!< ADAM test (#136 S2, D3): a refused setup stops every rank with ELISHA's code; an expected failure.
program test_elliptic_adapter_xfail
!< ADAM test (#136 S2, D3): a refused setup stops every rank with ELISHA's code; an expected failure.
!<
!< The spectral path on a grid whose leaves sit at two levels: the adapter must stop with
!< `[test].(poisson_solver) = fft: ELISHA_ERR_MESH_LEVELS: ...` (the client's key, its value, the code), never return.
!< scripts/run_tests.sh counts a nonzero exit as the expected outcome (`*_xfail*`).
use :: adam_common_library,   only : realm_object
use :: adam_elliptic_object,  only : elliptic_object, ELISHA_PATH_SPECTRAL
use :: adam_mpih_global,      only : mpih
use :: adam_parameters,       only : BC_PERIODIC, TO_BE_REFINED
use :: adam_tree_node_object, only : tree_node_object
use :: mpi
use :: penf,                  only : I4P, R8P

implicit none
type(realm_object)              :: realm        !< Realm.
type(elliptic_object)           :: ell          !< The adapter.
type(tree_node_object), pointer :: node         !< A tree node.
real(R8P), allocatable          :: q(:,:,:,:,:) !< Field (zero).
integer(I4P)                    :: b, d, ierr, u !< Counters, MPI status, unit.

call mpih%initialize(do_mpi_init=.true., do_device_init=.false.)
if (mpih%myrank == 0) then
   open(newunit=u, file='test_elliptic_adapter_xfail.ini', action='write', status='replace')
   write(u, '(A)') '[IO]', 'output_basename = test_elliptic_adapter_xfail', 'it_save = 999999', 'restart = .false.', &
                   'restart_basename = test_elliptic_adapter_xfail-restart', 'restart_save = 999999',               &
                   'residuals_save = 999999', 'save_memory_status = .false.', 'save_residual_fields = .false.',     &
                   'save_curl_fields = .false.', 'save_divergence_fields = .false.', 'save_gradient_fields = .false.', &
                   'save_laplacian_fields = .false.',                                                                &
                   '[grid]', 'ni = 8', 'nj = 8', 'nk = 8', 'ngc = 3', 'emin_x = 0.0', 'emin_y = 0.0', 'emin_z = 0.0', &
                   'emax_x = 1.0', 'emax_y = 1.0', 'emax_z = 1.0', 'null_x = .false.', 'null_y = .false.',           &
                   'null_z = .false.',                                                                               &
                   '[amr]', 'max_level = 2', 'ratio = 8', 'iu_ref_levels = 0', 'i_prune = 0', 'j_prune = 0',          &
                   'k_prune = 0', 'l_prune = -1', 'frequency = 999999', 'iters = 1', 'markers_number = 0',           &
                   '[field]', 'nv = 1', '[runge_kutta]', 'scheme = runge-kutta-ssp-33',                              &
                   '[weno]', 'scheme = weno-u-5', 'ror_number = 0', 'ror_threshold = 0.9', 'ror_vars_number = 0',     &
                   'enable_ror_stats = .false.', 'ib_reduction_extent = 0', 'ib_reduced_order = 2',                  &
                   '[fdv]', 'fdv_scheme = fd', 'fdv_order = 2', '[solids]', 'number = 0', 'n_eikonal = 0',            &
                   '[slices]', 'slices_number = 0'
   close(u)
endif
call MPI_BARRIER(MPI_COMM_WORLD, ierr)
call realm%initialize(filename='test_elliptic_adapter_xfail.ini', memory_avail=8._R8P, nv=1_I4P)
call realm%adam%grid%set_bc_type(bc_type=[(BC_PERIODIC, d=1, 6)])
allocate(q(1:1,-2:11,-2:11,-2:11,1:realm%adam%field%nb)) ; q = 0._R8P
call realm%adam%refine_uniform(refinement_levels=1_I4P, q=q, do_mpi_redistribute=.true., do_blocks_reorder=.false.)
do b=1, realm%adam%field%blocks_number
   if (all(realm%adam%field%emax(:,b) < 0.6_R8P)) then
      node => realm%adam%tree%node(code=realm%adam%field%code(b))
      node%refinement_needed = TO_BE_REFINED
   endif
enddo
call realm%adam%amr_update(q=q, is_marked_by_tree=.true., do_mpi_redistribute=.true., do_blocks_reorder=.false.)
call ell%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=.false., path=ELISHA_PATH_SPECTRAL, &
               option_name='[test].(poisson_solver)')
if (mpih%myrank == 0) print '(A)', 'test_elliptic_adapter_xfail: the adapter accepted the spectral path on AMR'
call mpih%finalize
endprogram test_elliptic_adapter_xfail
