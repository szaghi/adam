!< ADAM test (#136): the elliptic adapter (ELISHA) on analytic and consistency oracles, and its fixed options (D9, D11).
program test_elliptic_adapter
!< ADAM test (#136): the elliptic adapter (ELISHA) on analytic and consistency oracles, and its fixed options (D9, D11).
!<
!< ELISHA verifies its solvers itself (its suite and CI, the physics verification of #136 EV); this test checks ADAM's
!< side of the wiring: the mesh the adapter builds from the grid and the field, the packing of `q(iv,...)`, the paths,
!< the boundary kinds and values, the regrid rebuild, the backends and the fixed options. Its oracles are not FLAIL
!< (deleted, #136 S6):
!< - the discrete residual of the compact Laplacian on a uniform periodic grid (round-off: the spectral solve is exact);
!< - the continuum potential of the periodic source, uniform and on AMR (second order: a wiring error is O(1));
!< - the spectral and the hierarchical paths on the same problem (uniform grids: periodic, every face kind with
!<   homogeneous values, isolated), equal to the hierarchical tolerance;
!< - a regrid: the adapter set up again on the refined grid equals a fresh adapter, bit for bit.
!< D9: the adapter equals ELISHA set up with the options it pins (the symmetric V-cycle since #136 S9, CSR level
!< operators, the device assembly on the OpenACC backend since S10 and the host one elsewhere), bit for bit, and
!< differs from FLAIL's V-cycle on AMR: if ELISHA's names or the meaning of an option change, this test fails before a
!< golden does. D11: a solve capped at one FCG iteration warns and returns phi.
!< D3 (a refused setup stops with ELISHA's code) is test_elliptic_adapter_xfail. The FNL build runs the same checks on
!< the device backends (cuFFT, OpenACC).
use :: adam_common_library,     only : realm_object
use :: adam_elliptic_object,    only : elliptic_object, ELISHA_BC_DIRICHLET, ELISHA_BC_DIRICHLET_GHOST, ELISHA_BC_NEUMANN, &
                                       ELISHA_BC_PERIODIC, ELISHA_PATH_AUTO, ELISHA_PATH_HIERARCHICAL, ELISHA_PATH_SPECTRAL
use :: adam_mpih_global,        only : mpih
use :: adam_parameters,         only : BC_PERIODIC, TO_BE_REFINED
use :: adam_tree_node_object,   only : tree_node_object
use :: elisha,                  only : elisha_diagnostics_object, elisha_solver_object, ELISHA_ASSEMBLY_DEVICE,           &
                                       ELISHA_ASSEMBLY_HOST, ELISHA_OK,                                                  &
                                       ELISHA_OPERATOR_CSR, ELISHA_VCYCLE_ADAM, ELISHA_VCYCLE_SYMMETRIC
#ifdef _FNL
use :: adam_fnl_device,         only : bind_device
#endif
use :: mpi
use :: penf,                    only : I4P, R8P, str

implicit none
real(R8P),    parameter :: PI=acos(-1._R8P)              !< Pi.
real(R8P),    parameter :: FACTOR=4._R8P * PI            !< Source factor, 4 pi G with G = 1.
real(R8P),    parameter :: RHO0=1.5_R8P                  !< Mean density.
real(R8P),    parameter :: A1=1._R8P                     !< Amplitude of the first mode.
real(R8P),    parameter :: A2=0.5_R8P                    !< Amplitude of the second mode.
real(R8P),    parameter :: L(3)=[1._R8P, 2._R8P, 3._R8P] !< Domain lengths.
real(R8P),    parameter :: SENTINEL=-1.e30_R8P           !< Unfilled phi.
real(R8P),    parameter :: A_SPHERE=0.5_R8P              !< Radius of the isolated stars.
integer(I4P), parameter :: SUB=8_I4P                     !< Samples per direction of a cell average (uniform sphere).
integer(I4P), parameter :: PROFILE_POLYTROPE=1_I4P       !< The n = 1 polytrope.
integer(I4P), parameter :: PROFILE_UNIFORM=2_I4P         !< The uniform sphere.
integer(I4P), parameter :: P_=ELISHA_BC_PERIODIC         !< Periodic.
integer(I4P), parameter :: D_=ELISHA_BC_DIRICHLET        !< Dirichlet at the face.
integer(I4P), parameter :: N_=ELISHA_BC_NEUMANN          !< Neumann at the face.
integer(I4P), parameter :: G_=ELISHA_BC_DIRICHLET_GHOST  !< Dirichlet at the ghost centre.
integer(I4P), parameter :: BC_A(2,3)=reshape([P_, P_, D_, N_, N_, D_], [2, 3]) !< Mixed periodicity, mixed axes.
integer(I4P), parameter :: BC_B(2,3)=reshape([D_, D_, D_, D_, G_, G_], [2, 3]) !< Every axis bounded.
real(R8P),    parameter :: THETA(3)=[0.3_R8P, 0.7_R8P, 1.1_R8P] !< Phases of the manufactured potential.
real(R8P),    parameter :: TOL_RESIDUAL=1.e-10_R8P       !< Discrete residual, relative to max |f|.
real(R8P),    parameter :: TOL_CONTINUUM=2.e-2_R8P       !< |phi - phi_exact| / max |phi_exact| at level 2, second order (9e-3
                                                         !< measured, uniform and AMR; 3.5e-2 at level 1).
real(R8P),    parameter :: TOL_PATHS=1.e-8_R8P           !< |phi_hierarchical - phi_spectral| / max |phi_spectral|.
logical                 :: test_passed                   !< Overall result.
integer(I4P)            :: ierr                          !< MPI status.

call mpih%initialize(do_mpi_init=.true., do_device_init=.false.)
#ifdef _FNL
call bind_device()
#endif
test_passed = .true.
call check_periodic(label='uniform 3-D, periodic', amr=.false.)
call check_periodic(label='AMR 3-D, periodic    ', amr=.true.)
call check_paths(label='uniform 3-D, P/P D/N N/D, homogeneous', bc=BC_A)
call check_paths(label='uniform 3-D, D/D D/D G/G, homogeneous', bc=BC_B)
call check_paths(label='uniform cube, isolated (James step)  ')
call check_regrid
call check_d9_d11
if (mpih%myrank == 0) then
   if (test_passed) then
      print '(A)', 'test_elliptic_adapter: PASSED'
   else
      print '(A)', 'test_elliptic_adapter: FAILED'
   endif
endif
call mpih%finalize
if (.not.test_passed) error stop 1

contains
   subroutine setup_backend(ell)
   !< The build's backend: the FNL build takes ELISHA's device solvers.
   type(elliptic_object), intent(inout) :: ell !< The adapter.

#ifdef _FNL
   call ell%use_device_backend
#endif
   endsubroutine setup_backend

   subroutine report(label, value, bound, below)
   !< One measure against its bound, every rank's maximum.
   character(*), intent(in) :: label !< Label.
   real(R8P),    intent(in) :: value !< This rank's value.
   real(R8P),    intent(in) :: bound !< Bound.
   logical,      intent(in) :: below !< Pass when below the bound (else: above).
   real(R8P)                :: v     !< Every rank's maximum.
   logical                  :: ok    !< Pass flag.

   v = value
   call MPI_ALLREDUCE(MPI_IN_PLACE, v, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
   ok = merge(v < bound, v > bound, below)
   if (mpih%myrank == 0) print '(A)', '   '//label//' '//trim(str(v, .true.))//merge(' < ', ' > ', below)// &
                                      trim(str(bound, .true.))//merge('  PASS', '  FAIL', ok)
   test_passed = test_passed .and. ok
   endsubroutine report

   subroutine check_periodic(label, amr)
   !< Periodic boundaries: the continuum potential (uniform and AMR, auto path) and, uniform, the discrete residual of
   !< the compact Laplacian (the spectral solve is exact).
   character(*), intent(in) :: label !< Label.
   logical,      intent(in) :: amr   !< Refine the central box.
   type(realm_object)       :: realm !< Realm.
   type(elliptic_object)    :: ell   !< The adapter.
   real(R8P), allocatable   :: q(:,:,:,:,:), phi(:,:,:,:) !< Source, potential.
   real(R8P)                :: err, pmax, res, fmax, mean(2), dx(3), lap, f !< Measures.
   integer(I4P)             :: b, i, j, k, d, ngc, o(3) !< Counters.
   logical                  :: active(3) !< Active directions.

   call build(realm, 8_I4P, 8_I4P, 2_I4P, sphere=amr, q=q) ! uniform or with the central box refined once more
   ngc = realm%adam%grid%ngc
   allocate(phi(1-ngc:realm%adam%grid%ni+ngc,1-ngc:realm%adam%grid%nj+ngc,1-ngc:realm%adam%grid%nk+ngc, &
                realm%adam%field%nb))
   phi = SENTINEL
   active = .not.realm%adam%grid%null_xyz
   call setup_backend(ell)
   call ell%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=.false., path=ELISHA_PATH_AUTO)
   call ell%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=phi)
   err = 0._R8P ; pmax = 0._R8P
   do b=1, realm%adam%field%blocks_number
      do k=1, realm%adam%grid%nk ; do j=1, realm%adam%grid%nj ; do i=1, realm%adam%grid%ni
         f = phi_exact([realm%adam%field%x_cell(i,b), realm%adam%field%y_cell(j,b), realm%adam%field%z_cell(k,b)], active)
         err = max(err, abs(phi(i,j,k,b) - f)) ; pmax = max(pmax, abs(f))
      enddo ; enddo ; enddo
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, pmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
   call report(label//', '//trim(merge('hierarchical', 'spectral    ', ell%is_multigrid()))// &
               ': |phi - phi_continuum| / max |phi_continuum|', err/pmax, TOL_CONTINUUM, .true.)
   if (.not.amr) then
      mean = 0._R8P
      do b=1, realm%adam%field%blocks_number
         mean = mean + [sum(q(1,1:realm%adam%grid%ni,1:realm%adam%grid%nj,1:realm%adam%grid%nk,b)), &
                        real(realm%adam%grid%ni*realm%adam%grid%nj*realm%adam%grid%nk, R8P)]
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, mean, 2, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, ierr)
      res = 0._R8P ; fmax = 0._R8P
      do b=1, realm%adam%field%blocks_number
         dx = realm%adam%field%dxyz(:,b)
         do k=1, realm%adam%grid%nk ; do j=1, realm%adam%grid%nj ; do i=1, realm%adam%grid%ni
            lap = 0._R8P
            do d=1, 3
               if (.not.active(d)) cycle
               o = 0 ; o(d) = 1
               lap = lap + (phi(i+o(1),j+o(2),k+o(3),b) - 2._R8P * phi(i,j,k,b) + phi(i-o(1),j-o(2),k-o(3),b)) / dx(d)**2
            enddo
            f = FACTOR * (q(1,i,j,k,b) - mean(1) / mean(2))
            res = max(res, abs(lap - f)) ; fmax = max(fmax, abs(f))
         enddo ; enddo ; enddo
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, fmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
      call report(label//', spectral    : discrete residual |L_h phi - f| / max |f|           ', res/fmax, &
                  TOL_RESIDUAL, .true.)
   endif
   call ell%destroy
   endsubroutine check_periodic

   subroutine check_paths(label, bc)
   !< The spectral and the hierarchical paths on the same uniform problem: `bc` with homogeneous values (the
   !< hierarchical path with zero boundary values), or isolated boundaries (without `bc`: the spectral free-space solve
   !< against the hierarchical James step).
   character(*), intent(in)           :: label   !< Label.
   integer(I4P), intent(in), optional :: bc(2,3) !< Kinds per face.
   type(realm_object)                 :: realm   !< Realm.
   type(elliptic_object)              :: es, eh  !< The two adapters.
   real(R8P), allocatable             :: q(:,:,:,:,:), ps(:,:,:,:), ph(:,:,:,:), ghost(:) !< Fields, boundary values.
   integer(I4P), allocatable          :: kinds(:), dir(:) !< Boundary faces.
   real(R8P),    allocatable          :: x(:,:)  !< Boundary face positions.
   real(R8P)                          :: err, pmax !< Measures.
   logical                            :: isolated !< Free-space boundaries.

   isolated = .not.present(bc)
   if (isolated) then
      call build_star(realm, level=1_I4P, refine=.false., boundary=.false., prof=PROFILE_POLYTROPE, q=q)
   else
      call build(realm, 8_I4P, 8_I4P, 1_I4P, sphere=.false., q=q, periodic=.false., corner=.true.)
      call set_grid_bc(realm, bc)
   endif
   allocate(ps(lbound(q,2):ubound(q,2),lbound(q,3):ubound(q,3),lbound(q,4):ubound(q,4),ubound(q,5)))
   allocate(ph, mold=ps) ; ps = SENTINEL ; ph = SENTINEL
   call setup_backend(es) ; call setup_backend(eh)
   call es%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=isolated, path=ELISHA_PATH_SPECTRAL, bc=bc)
   call eh%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=isolated, path=ELISHA_PATH_HIERARCHICAL, bc=bc, &
                 tolerance=1.e-12_R8P, max_iterations=200_I4P)
   call es%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=ps)
   if (isolated) then
      call eh%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=ph)
   else
      call eh%boundary_faces(kinds=kinds, dir=dir, x=x)
      allocate(ghost(max(size(kinds),1))) ; ghost = 0._R8P
      call eh%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=ph, ghost=ghost)
   endif
   err = 0._R8P ; pmax = 0._R8P
   if (realm%adam%field%blocks_number > 0) then ! interior cells (the hierarchical ghost fill leaves the corners)
      associate(ni=>realm%adam%grid%ni, nj=>realm%adam%grid%nj, nk=>realm%adam%grid%nk, nb=>realm%adam%field%blocks_number)
      err = maxval(abs(ph(1:ni,1:nj,1:nk,1:nb) - ps(1:ni,1:nj,1:nk,1:nb)))
      pmax = maxval(abs(ps(1:ni,1:nj,1:nk,1:nb)))
      endassociate
   endif
   call MPI_ALLREDUCE(MPI_IN_PLACE, pmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
   call report(label//': |phi_hierarchical - phi_spectral| / max |phi_spectral|', err/pmax, TOL_PATHS, .true.)
   call es%destroy ; call eh%destroy
   endsubroutine check_paths

   subroutine check_regrid
   !< A regrid: the adapter set up again on the refined grid equals a fresh adapter on it, bit for bit.
   type(realm_object)              :: realm  !< Realm.
   type(elliptic_object)           :: e1, e2 !< The reused and the fresh adapter.
   real(R8P), allocatable          :: q(:,:,:,:,:), p1(:,:,:,:), p2(:,:,:,:) !< Fields.
   type(tree_node_object), pointer :: node   !< A tree node.
   integer(I4P)                    :: b      !< Counter.

   call build(realm, 8_I4P, 8_I4P, 2_I4P, sphere=.true., q=q)
   allocate(p1(lbound(q,2):ubound(q,2),lbound(q,3):ubound(q,3),lbound(q,4):ubound(q,4),ubound(q,5)))
   allocate(p2, mold=p1) ; p1 = SENTINEL ; p2 = SENTINEL
   call setup_backend(e1)
   call e1%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=.false., path=ELISHA_PATH_AUTO)
   call e1%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=p1)
   do b=1, realm%adam%field%blocks_number
      if (all(realm%adam%field%emin(:,b) < 0.2_R8P * L .or. realm%adam%grid%null_xyz)) then
         node => realm%adam%tree%node(code=realm%adam%field%code(b))
         node%refinement_needed = TO_BE_REFINED
      endif
   enddo
   call realm%adam%amr_update(q=q, is_marked_by_tree=.true., do_mpi_redistribute=.true., do_blocks_reorder=.false.)
   call fill_source(realm, q)
   p1 = SENTINEL
   call e1%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=.false., path=ELISHA_PATH_AUTO)
   call e1%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=p1)
   call setup_backend(e2)
   call e2%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=.false., path=ELISHA_PATH_AUTO)
   call e2%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=p2)
   call report('regrid: |phi_reused - phi_fresh| (every cell and ghost), must be 0         ', &
               merge(maxval(abs(p1 - p2)), 0._R8P, size(p1) > 0), tiny(1._R8P), .true.)
   call e1%destroy ; call e2%destroy
   endsubroutine check_regrid

   subroutine check_d9_d11
   !< D9: the adapter equals ELISHA with the pinned options (symmetric V-cycle, CSR, the backend's assembly) bit for bit, and
   !< differs from FLAIL's V-cycle on AMR. D11: a solve capped at one FCG iteration warns and returns phi.
   type(realm_object)            :: realm  !< Realm.
   type(elliptic_object)         :: ell    !< The adapter.
   type(elisha_solver_object)    :: own    !< ELISHA's solver set up here with explicit options.
   real(R8P), allocatable        :: q(:,:,:,:,:), phi_e(:,:,:,:), phi_o(:,:,:,:), buf(:) !< Fields, packed source.
   real(R8P)                     :: diff   !< Max |phi_adapter - phi_own|.
   integer(I4P)                  :: stat, b, i, j, k, c, v !< Status, counters, V-cycle.
   logical                       :: ok     !< Pass flag.
   type(elisha_diagnostics_object) :: diag !< Diagnostics.

   call build(realm, 8_I4P, 8_I4P, 2_I4P, sphere=.true., q=q)
   allocate(phi_e(lbound(q,2):ubound(q,2),lbound(q,3):ubound(q,3),lbound(q,4):ubound(q,4),ubound(q,5)))
   allocate(phi_o, mold=phi_e) ; phi_e = SENTINEL ; phi_o = SENTINEL
   call setup_backend(ell)
   call ell%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=.false., path=ELISHA_PATH_AUTO)
   call ell%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=phi_e)
   allocate(buf(max(realm%adam%field%blocks_number*product(ell%mesh%nijk),1)))
   c = 0
   do b=1, realm%adam%field%blocks_number
      do k=1, ell%mesh%nijk(3) ; do j=1, ell%mesh%nijk(2) ; do i=1, ell%mesh%nijk(1)
         c = c + 1 ; buf(c) = q(1,i,j,k,b)
      enddo ; enddo ; enddo
   enddo
   do v=1, 2 ! 1: the options the adapter pins, bit for bit; 2: FLAIL's V-cycle, which must differ
      if (allocated(ell%hierarchical_mold)) then ! the device backend: the same molds as the adapter's
         call own%setup(mesh=ell%mesh, comm=ell%comm, stat=stat, spectral_mold=ell%spectral_mold,               &
                        hierarchical_mold=ell%hierarchical_mold, level_operator=ELISHA_OPERATOR_CSR,             &
                        vcycle=merge(ELISHA_VCYCLE_SYMMETRIC, ELISHA_VCYCLE_ADAM, v == 1),                       &
                        assembly=ELISHA_ASSEMBLY_DEVICE) ! #136 S10: the device assembly on the OpenACC backend
      else
         call own%setup(mesh=ell%mesh, comm=ell%comm, stat=stat, level_operator=ELISHA_OPERATOR_CSR,           &
                        vcycle=merge(ELISHA_VCYCLE_SYMMETRIC, ELISHA_VCYCLE_ADAM, v == 1), assembly=ELISHA_ASSEMBLY_HOST)
      endif
      ok = stat == ELISHA_OK
      phi_o = SENTINEL
      call own%solve_packed(mesh=ell%mesh, buf=buf, factor=FACTOR, phi=phi_o, stat=stat)
      ok = ok .and. stat == ELISHA_OK
      diff = 0._R8P
      if (size(phi_e) > 0) diff = maxval(abs(phi_e - phi_o))
      call MPI_ALLREDUCE(MPI_IN_PLACE, diff, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE, ok, 1, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, ierr)
      if (v == 1) then
         ok = ok .and. diff == 0._R8P
         if (mpih%myrank == 0) print '(A)', '   D9, AMR 3-D: the adapter vs ELISHA with the pinned options (symmetric, '// &
            'CSR, '//trim(merge('device', 'host  ', allocated(ell%hierarchical_mold)))//' assembly): |diff| '//          &
            trim(str(diff, .true.))//' (must be 0)'//merge('  PASS', '  FAIL', ok)
      else
         ok = ok .and. diff > 0._R8P
         if (mpih%myrank == 0) print '(A)', '   D9, AMR 3-D: the adapter vs FLAIL''s V-cycle (ELISHA_VCYCLE_ADAM): '// &
            '|diff| '//trim(str(diff, .true.))//' (must be > 0)'//merge('  PASS', '  FAIL', ok)
      endif
      test_passed = test_passed .and. ok
      call own%destroy
   enddo
   call ell%destroy
   ! D11: one FCG iteration at most: ELISHA_ERR_NOT_CONVERGED, a warning, phi delivered
   phi_e = SENTINEL
   call setup_backend(ell)
   call ell%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=.false., path=ELISHA_PATH_AUTO, &
                  max_iterations=1_I4P)
   call ell%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=phi_e)
   diag = ell%diagnostics()
   ok = (.not.diag%converged) .and. ell%iterations() == 1_I4P
   if (realm%adam%field%blocks_number > 0) ok = ok .and. all(phi_e(1:realm%adam%grid%ni,1:realm%adam%grid%nj,          &
                                                            1:realm%adam%grid%nk,1:realm%adam%field%blocks_number) > SENTINEL)
   call MPI_ALLREDUCE(MPI_IN_PLACE, ok, 1, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, ierr)
   if (mpih%myrank == 0) print '(A)', '   D11, AMR 3-D, max_iterations 1: warned, not converged, phi delivered'// &
      merge('  PASS', '  FAIL', ok)
   test_passed = test_passed .and. ok
   call ell%destroy
   endsubroutine check_d9_d11

   subroutine fill_source(realm, q)
   !< The source on the realm's current blocks.
   type(realm_object), intent(in)    :: realm        !< Realm.
   real(R8P),          intent(inout) :: q(:,:,:,:,:) !< Source.
   integer(I4P)                      :: b, i, j, k   !< Counters.
   logical                           :: active(3)    !< Active directions.

   active = .not.realm%adam%grid%null_xyz
   do b=1, realm%adam%field%blocks_number
      do k=1, realm%adam%grid%nk
         do j=1, realm%adam%grid%nj
            do i=1, realm%adam%grid%ni
               q(1,i+realm%adam%grid%ngc,j+realm%adam%grid%ngc,k+realm%adam%grid%ngc,b) = &
                  rho([realm%adam%field%x_cell(i,b), realm%adam%field%y_cell(j,b), realm%adam%field%z_cell(k,b)], active)
            enddo
         enddo
      enddo
   enddo
   endsubroutine fill_source

   subroutine build(realm, ratio, nk, level, sphere, q, periodic, corner)
   !< The realm: uniform at `level`, and with `sphere` the central box [L/4, 3L/4] refined once more (with `corner`, the
   !< corner octant [0, L/2] instead, its leaves on the low domain faces).
   type(realm_object),     intent(inout) :: realm  !< Realm.
   integer(I4P),           intent(in)    :: ratio  !< Tree ratio.
   integer(I4P),           intent(in)    :: nk     !< Cells per block along z.
   integer(I4P),           intent(in)    :: level  !< Base level.
   logical,                intent(in)    :: sphere !< Refine near the sphere.
   real(R8P), allocatable, intent(inout) :: q(:,:,:,:,:) !< The source field.
   logical, optional,      intent(in)    :: periodic !< Periodic boundaries (default true).
   logical, optional,      intent(in)    :: corner   !< Refine the corner octant instead of the central box.
   character(:), allocatable             :: filename !< Input file.
   integer(I4P)                          :: ngc, ni, nj, b, i, j, k, d, ierr !< Counters.
   logical                               :: active(3) !< Active directions.
   type(tree_node_object), pointer       :: node      !< A tree node.
   logical                               :: corner_   !< Refine the corner octant.
   real(R8P)                             :: c(3)      !< A block centre.

   filename = 'test_elliptic_adapter-r'//trim(str(ratio, .true.))//'-l'//trim(str(level, .true.))//'.ini'
   if (mpih%myrank == 0) call write_input(filename=filename, nk=nk, ratio=ratio, level=level+1)
   call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   call realm%initialize(filename=filename, memory_avail=8._R8P, nv=1_I4P) ! 3-D base level 3 + box: 960 blocks
   if (.not.present(periodic)) then
      call realm%adam%grid%set_bc_type(bc_type=[(BC_PERIODIC, d=1, 6)])
   elseif (periodic) then
      call realm%adam%grid%set_bc_type(bc_type=[(BC_PERIODIC, d=1, 6)])
   endif
   ngc = realm%adam%grid%ngc ; ni = realm%adam%grid%ni ; nj = realm%adam%grid%nj
   if (allocated(q)) deallocate(q)
   allocate(q(1:1,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:realm%adam%field%nb))
   q = 0._R8P
   if (level > 0) call realm%adam%refine_uniform(refinement_levels=level, q=q, do_mpi_redistribute=.true., &
                                                 do_blocks_reorder=.false.)
   corner_ = .false.
   if (present(corner)) corner_ = corner
   if (sphere) then ! refine the central box [L/4, 3L/4] (or the corner [0, L/2]): block-aligned from base level 2 on
      do b=1, realm%adam%field%blocks_number
         c = 0.5_R8P * (realm%adam%field%emin(:,b) + realm%adam%field%emax(:,b))
         if ((.not.corner_ .and. all(abs(c - 0.5_R8P * L) < 0.25_R8P * L .or. realm%adam%grid%null_xyz)) .or. &
             (corner_ .and. all(c < 0.5_R8P * L .or. realm%adam%grid%null_xyz))) then
            node => realm%adam%tree%node(code=realm%adam%field%code(b))
            node%refinement_needed = TO_BE_REFINED
         endif
      enddo
      call realm%adam%amr_update(q=q, is_marked_by_tree=.true., do_mpi_redistribute=.true., do_blocks_reorder=.false.)
   endif
   active = .not.realm%adam%grid%null_xyz
   do b=1, realm%adam%field%blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               q(1,i,j,k,b) = rho([realm%adam%field%x_cell(i,b), realm%adam%field%y_cell(j,b), &
                                   realm%adam%field%z_cell(k,b)], active)
            enddo
         enddo
      enddo
   enddo
   endsubroutine build

   pure function wave(m, active) result(kv)
   !< Wave vector of mode m; none along an inactive direction.
   integer(I4P), intent(in) :: m         !< Mode.
   logical,      intent(in) :: active(3) !< Active directions.
   real(R8P)                :: kv(3)     !< Wave vector.

   if (m == 1) then
      kv = 2._R8P * PI * [1._R8P, 2._R8P, 1._R8P] / L
   else
      kv = 2._R8P * PI * [2._R8P, 1._R8P, 1._R8P] / L
   endif
   where (.not.active) kv = 0._R8P
   endfunction wave

   pure function rho(xyz, active) result(r)
   !< The source density.
   real(R8P), intent(in) :: xyz(3)       !< Point.
   logical,   intent(in) :: active(3)    !< Active directions.
   real(R8P)             :: r            !< Density.
   real(R8P)             :: k1(3), k2(3) !< Wave vectors.

   k1 = wave(1_I4P, active) ; k2 = wave(2_I4P, active)
   r = RHO0 + A1 * sin(k1(1) * xyz(1)) * cos(k1(2) * xyz(2)) * cos(k1(3) * xyz(3)) + A2 * cos(dot_product(k2, xyz))
   endfunction rho

   pure function phi_exact(xyz, active) result(p)
   !< The exact (continuum) potential, zero mean.
   real(R8P), intent(in) :: xyz(3)       !< Point.
   logical,   intent(in) :: active(3)    !< Active directions.
   real(R8P)             :: p            !< Potential.
   real(R8P)             :: k1(3), k2(3) !< Wave vectors.

   k1 = wave(1_I4P, active) ; k2 = wave(2_I4P, active)
   p = FACTOR * (A1 * sin(k1(1) * xyz(1)) * cos(k1(2) * xyz(2)) * cos(k1(3) * xyz(3)) / (-dot_product(k1, k1)) + &
                 A2 * cos(dot_product(k2, xyz)) / (-dot_product(k2, k2)))
   endfunction phi_exact

   pure function grad_exact(xyz, active, d) result(gr)
   !< d Phi / d x_d of the exact potential.
   real(R8P),    intent(in) :: xyz(3)              !< Point.
   logical,      intent(in) :: active(3)           !< Active directions.
   integer(I4P), intent(in) :: d                   !< Direction.
   real(R8P)                :: gr                  !< Derivative.
   real(R8P)                :: k1(3), k2(3), t1(3) !< Wave vectors, factors.

   k1 = wave(1_I4P, active) ; k2 = wave(2_I4P, active)
   t1 = [sin(k1(1) * xyz(1)), cos(k1(2) * xyz(2)), cos(k1(3) * xyz(3))]
   select case(d)
   case(1)
      gr = k1(1) * cos(k1(1) * xyz(1)) * t1(2) * t1(3)
   case(2)
      gr = -k1(2) * t1(1) * sin(k1(2) * xyz(2)) * t1(3)
   case default
      gr = -k1(3) * t1(1) * t1(2) * sin(k1(3) * xyz(3))
   endselect
   gr = FACTOR * (A1 * gr / (-dot_product(k1, k1)) - A2 * k2(d) * sin(dot_product(k2, xyz)) / (-dot_product(k2, k2)))
   endfunction grad_exact


   subroutine set_grid_bc(realm, bc)
   !< The grid's periodicity from the kinds: an axis periodic in `bc` is periodic in the grid, the others bounded.
   type(realm_object), intent(inout) :: realm   !< Realm.
   integer(I4P),       intent(in)    :: bc(2,3) !< Kinds per face [lo/hi, axis].
   integer(I4P)                      :: t(6)    !< Grid boundary types.
   integer(I4P)                      :: d       !< Counter.

   t = 0_I4P
   do d=1, 3
      if (all(bc(:,d) == ELISHA_BC_PERIODIC) .and. .not.realm%adam%grid%null_xyz(d)) t(2*d-1:2*d) = BC_PERIODIC
   enddo
   call realm%adam%grid%set_bc_type(bc_type=t)
   endsubroutine set_grid_bc

   pure function phi_m(xyz, active) result(p)
   !< The manufactured potential, prod_d cos(2 pi x_d / L_d + theta_d) over the active directions.
   real(R8P), intent(in) :: xyz(3)    !< Point.
   logical,   intent(in) :: active(3) !< Active directions.
   real(R8P)             :: p         !< Potential.
   integer(I4P)          :: d         !< Counter.

   p = 1._R8P
   do d=1, 3
      if (active(d)) p = p * cos(2._R8P * PI * xyz(d) / L(d) + THETA(d))
   enddo
   endfunction phi_m

   pure function lap_m(xyz, active) result(lp)
   !< The Laplacian of the manufactured potential, -sum_d (2 pi / L_d)^2 phi_m.
   real(R8P), intent(in) :: xyz(3)    !< Point.
   logical,   intent(in) :: active(3) !< Active directions.
   real(R8P)             :: lp        !< Laplacian.

   lp = -sum(merge((2._R8P * PI / L)**2, 0._R8P, active)) * phi_m(xyz, active)
   endfunction lap_m

   pure function grad_m(xyz, active, d) result(gr)
   !< d phi_m / d x_d.
   real(R8P),    intent(in) :: xyz(3)    !< Point.
   logical,      intent(in) :: active(3) !< Active directions.
   integer(I4P), intent(in) :: d         !< Direction.
   real(R8P)                :: gr        !< Derivative.
   integer(I4P)             :: e         !< Counter.

   gr = -2._R8P * PI / L(d) * sin(2._R8P * PI * xyz(d) / L(d) + THETA(d))
   do e=1, 3
      if (active(e) .and. e /= d) gr = gr * cos(2._R8P * PI * xyz(e) / L(e) + THETA(e))
   enddo
   endfunction grad_m

   subroutine build_star(realm, level, refine, boundary, prof, q)
   !< The isolated cube [-1,1]^3 (octree, 8^3 cells per block) uniform at `level`; with `refine` the star's box
   !< [-1/2, 1/2]^3 refined once more (block-aligned from level 2 on), or with `boundary` the octant x, y, z > 0.
   type(realm_object),     intent(inout) :: realm    !< Realm.
   integer(I4P),           intent(in)    :: level    !< Base level.
   logical,                intent(in)    :: refine   !< Refine.
   logical,                intent(in)    :: boundary !< Refine the octant (on the boundary), not the star's box.
   integer(I4P),           intent(in)    :: prof     !< Source.
   real(R8P), allocatable, intent(inout) :: q(:,:,:,:,:) !< The source field.
   character(:), allocatable             :: filename !< Input file.
   integer(I4P)                          :: ngc, ni, nj, nk, b, i, j, k, ierr !< Counters.
   logical                               :: mark     !< Refine the block.
   real(R8P)                             :: c(3)     !< Block centre.
   type(tree_node_object), pointer       :: node     !< A tree node.

   filename = 'test_elliptic_adapter-cube-l'//trim(str(level, .true.))//'.ini'
   if (mpih%myrank == 0) call write_input(filename=filename, nk=8_I4P, ratio=8_I4P, level=level+1, cube=.true.)
   call MPI_BARRIER(MPI_COMM_WORLD, ierr)
   call realm%initialize(filename=filename, memory_avail=8._R8P, nv=1_I4P)
   ngc = realm%adam%grid%ngc ; ni = realm%adam%grid%ni ; nj = realm%adam%grid%nj ; nk = realm%adam%grid%nk
   if (allocated(q)) deallocate(q)
   allocate(q(1:1,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:realm%adam%field%nb))
   q = 0._R8P
   if (level > 0) call realm%adam%refine_uniform(refinement_levels=level, q=q, do_mpi_redistribute=.true., &
                                                 do_blocks_reorder=.false.)
   if (refine) then
      do b=1, realm%adam%field%blocks_number
         c = 0.5_R8P * (realm%adam%field%emin(:,b) + realm%adam%field%emax(:,b))
         if (boundary) then
            mark = all(c > 0._R8P)
         else
            mark = maxval(abs(c)) < A_SPHERE
         endif
         if (mark) then
            node => realm%adam%tree%node(code=realm%adam%field%code(b))
            node%refinement_needed = TO_BE_REFINED
         endif
      enddo
      call realm%adam%amr_update(q=q, is_marked_by_tree=.true., do_mpi_redistribute=.true., do_blocks_reorder=.false.)
   endif
   do b=1, realm%adam%field%blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               q(1,i,j,k,b) = rho_sphere([realm%adam%field%x_cell(i,b), realm%adam%field%y_cell(j,b), &
                                          realm%adam%field%z_cell(k,b)], prof, realm%adam%field%dxyz(:,b))
            enddo
         enddo
      enddo
   enddo
   endsubroutine build_star

   pure function rho_sphere(xyz, prof, dxyz) result(r)
   !< The isolated source: the n = 1 polytrope at the point, or the uniform sphere's cell average (SUB^3 samples), as
   !< test_poisson_fft (SV-6).
   real(R8P),    intent(in) :: xyz(3)  !< Cell centre.
   integer(I4P), intent(in) :: prof    !< Source.
   real(R8P),    intent(in) :: dxyz(3) !< Cell spacing.
   real(R8P)                :: r       !< Density.
   real(R8P)                :: kr      !< k r.
   real(R8P)                :: p(3)    !< Sample point.
   integer(I4P)             :: i, j, k !< Counters.

   if (prof == PROFILE_POLYTROPE) then
      kr = PI / A_SPHERE * norm2(xyz)
      r = 0._R8P
      if (kr < PI) then
         r = 1._R8P
         if (kr > 0._R8P) r = sin(kr) / kr
      endif
   else
      r = 0._R8P
      do k=1, SUB
         do j=1, SUB
            do i=1, SUB
               p = xyz + dxyz * ([real(i, R8P), real(j, R8P), real(k, R8P)] - 0.5_R8P) / SUB - 0.5_R8P * dxyz
               if (norm2(p) < A_SPHERE) r = r + 1._R8P
            enddo
         enddo
      enddo
      r = r / SUB**3
   endif
   endfunction rho_sphere

   pure function phi_sphere(xyz, prof) result(p)
   !< The exact potential of the isolated source (G = 1).
   real(R8P),    intent(in) :: xyz(3) !< Point.
   integer(I4P), intent(in) :: prof   !< Source.
   real(R8P)                :: p      !< Potential.
   real(R8P)                :: rr, kk !< Radius, k.
   real(R8P)                :: mass   !< Mass.

   rr = norm2(xyz)
   if (prof == PROFILE_POLYTROPE) then
      kk = PI / A_SPHERE
      mass = 4._R8P * A_SPHERE**3 / PI
      if (rr < A_SPHERE) then
         p = -mass / A_SPHERE
         if (rr > 0._R8P) then
            p = p - FACTOR / kk**2 * sin(kk * rr) / (kk * rr)
         else
            p = p - FACTOR / kk**2
         endif
      else
         p = -mass / rr
      endif
   else
      mass = 4._R8P * PI * A_SPHERE**3 / 3._R8P
      if (rr < A_SPHERE) then
         p = -2._R8P * PI * (A_SPHERE**2 - rr**2 / 3._R8P)
      else
         p = -mass / rr
      endif
   endif
   endfunction phi_sphere


   subroutine write_input(filename, nk, ratio, level, cube)
   !< Write the input of one configuration (the sections realm_object%initialize reads), box [0,1] x [0,2] x [0,3], or
   !< the cube [-1,1]^3 (isolated).
   character(*),      intent(in) :: filename !< Input file name.
   integer(I4P),      intent(in) :: nk       !< Cells per block along z.
   integer(I4P),      intent(in) :: ratio    !< Tree ratio.
   integer(I4P),      intent(in) :: level    !< Maximum level.
   logical, optional, intent(in) :: cube     !< The cube [-1,1]^3 (default false).
   integer(I4P)                  :: u        !< File unit.
   logical                       :: cube_    !< The cube.

   cube_ = .false.
   if (present(cube)) cube_ = cube
   open(newunit=u, file=filename, action='write', status='replace')
   write(u, '(A)') '[IO]'
   write(u, '(A)') 'output_basename        = test_elliptic_adapter'
   write(u, '(A)') 'it_save                = 999999'
   write(u, '(A)') 'restart                = .false.'
   write(u, '(A)') 'restart_basename       = test_elliptic_adapter-restart'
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
   if (cube_) then
      write(u, '(A)') 'emin_x = -1.0'
      write(u, '(A)') 'emin_y = -1.0'
      write(u, '(A)') 'emin_z = -1.0'
      write(u, '(A)') 'emax_x = 1.0'
      write(u, '(A)') 'emax_y = 1.0'
      write(u, '(A)') 'emax_z = 1.0'
   else
      write(u, '(A)') 'emin_x = 0.0'
      write(u, '(A)') 'emin_y = 0.0'
      write(u, '(A)') 'emin_z = 0.0'
      write(u, '(A)') 'emax_x = 1.0'
      write(u, '(A)') 'emax_y = 2.0'
      write(u, '(A)') 'emax_z = 3.0'
   endif
   write(u, '(A)') 'null_x = .false.'
   write(u, '(A)') 'null_y = .false.'
   if (nk == 1_I4P) then
      write(u, '(A)') 'null_z = .true.'
   else
      write(u, '(A)') 'null_z = .false.'
   endif
   write(u, '(A)') '[amr]'
   write(u, '(A)') 'max_level      = '//trim(str(level, .true.))
   write(u, '(A)') 'ratio          = '//trim(str(ratio, .true.))
   write(u, '(A)') 'iu_ref_levels  = 0'
   write(u, '(A)') 'i_prune        = 0'
   write(u, '(A)') 'j_prune        = 0'
   write(u, '(A)') 'k_prune        = 0'
   write(u, '(A)') 'l_prune        = -1'
   write(u, '(A)') 'frequency      = 999999'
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
endprogram test_elliptic_adapter
