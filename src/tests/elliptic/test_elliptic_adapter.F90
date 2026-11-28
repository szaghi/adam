!< ADAM test (#136 S2): the elliptic adapter (ELISHA) against FLAIL, bit for bit, and its fixed options (D9, D11).
program test_elliptic_adapter
!< ADAM test (#136 S2): the elliptic adapter (ELISHA) against FLAIL, bit for bit, and its fixed options (D9, D11).
!<
!< Every case sets up FLAIL's facade and the adapter on the same realm and solves the same source: phi on every cell and
!< ghost, the energy and the iterations must be equal bit for bit. The cases cover both paths and the clients' uses:
!< periodic and isolated (the James step) boundaries, uniform (spectral) and AMR (hierarchical) grids, 3-D octrees and a
!< 2-D quadtree, every face kind with boundary values (`ghost`), the wide D(G) with zero and free ghosts (PRISM's t0
!< solves), and a regrid (a second setup on the refined grid).
!<
!< D9: on an AMR case, ELISHA's solver set up with its own default V-cycle (the symmetric one) must differ from the
!< adapter's, which is FLAIL's: if ELISHA's defaults or names change again, this test fails before a golden does.
!< D11: a solve capped at one FCG iteration warns (ELISHA_ERR_NOT_CONVERGED) and returns phi, the run goes on.
!< The FNL build runs the same cases on the device backends (cuFFT, OpenACC) against FLAIL's FNL twins.
use :: adam_common_library,     only : realm_object
use :: adam_elliptic_object,    only : elliptic_object, ELISHA_BC_DIRICHLET, ELISHA_BC_DIRICHLET_GHOST, ELISHA_BC_FREE_GHOSTS, &
                                       ELISHA_BC_NEUMANN, ELISHA_BC_PERIODIC, ELISHA_BC_ZERO_GHOSTS, ELISHA_PATH_AUTO, &
                                       ELISHA_PATH_HIERARCHICAL
use :: adam_flail_object,       only : flail_object, FLAIL_BACKEND_AUTO, FLAIL_BACKEND_MULTIGRID
use :: adam_mpih_global,        only : mpih
use :: adam_parameters,         only : BC_PERIODIC, TO_BE_REFINED
use :: adam_tree_node_object,   only : tree_node_object
use :: elisha,                  only : elisha_diagnostics_object, elisha_solver_object, ELISHA_OK
#ifdef _FNL
use :: adam_fnl_device,             only : bind_device
use :: adam_fnl_poisson_fft_object, only : poisson_fft_fnl_object
use :: adam_fnl_poisson_mg_object,  only : poisson_mg_fnl_object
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
integer(I4P), parameter :: Z_=ELISHA_BC_ZERO_GHOSTS      !< Every ghost layer zero (wide D(G)).
integer(I4P), parameter :: F_=ELISHA_BC_FREE_GHOSTS      !< Free-space ghosts (wide D(G)).
integer(I4P), parameter :: BC_A(2,3)=reshape([P_, P_, D_, N_, N_, D_], [2, 3]) !< Mixed periodicity, mixed axes.
integer(I4P), parameter :: BC_B(2,3)=reshape([D_, D_, N_, N_, G_, G_], [2, 3]) !< Every bounded kind, one per axis.
integer(I4P), parameter :: BC_D(2,3)=reshape([N_, D_, P_, P_, P_, P_], [2, 3]) !< 2-D: N/D along x, periodic y.
integer(I4P), parameter :: BC_Z(2,3)=reshape([P_, P_, P_, P_, Z_, Z_], [2, 3]) !< PRISM PEC-like: zero ghosts along z.
integer(I4P), parameter :: BC_F(2,3)=reshape([P_, P_, P_, P_, F_, F_], [2, 3]) !< PRISM open-like: free ghosts along z.
real(R8P),    parameter :: THETA(3)=[0.3_R8P, 0.7_R8P, 1.1_R8P] !< Phases of the manufactured potential.
logical                 :: test_passed               !< Overall result.
integer(I4P)            :: ierr                      !< MPI status.

call mpih%initialize(do_mpi_init=.true., do_device_init=.false.)
#ifdef _FNL
call bind_device()
#endif
test_passed = .true.
call check_pair(label='uniform 3-D, periodic (spectral)            ', ratio=8_I4P, nk=8_I4P, level=1_I4P, amr=.false.)
call check_pair(label='AMR 3-D, periodic (hierarchical)            ', ratio=8_I4P, nk=8_I4P, level=2_I4P, amr=.true., &
                regrid=.true.)
call check_pair(label='uniform 3-D, P/P D/N N/D, D(G) p 4 (spectral) ', ratio=8_I4P, nk=8_I4P, level=1_I4P, amr=.false., &
                bc=BC_A, dg_order=4_I4P)
call check_pair(label='uniform 3-D, P/P P/P Z/Z, D(G) p 4 (spectral) ', ratio=8_I4P, nk=8_I4P, level=1_I4P, amr=.false., &
                bc=BC_Z, dg_order=4_I4P)
call check_pair(label='uniform 3-D, P/P P/P F/F, D(G) p 2 (spectral) ', ratio=8_I4P, nk=8_I4P, level=1_I4P, amr=.false., &
                bc=BC_F, dg_order=2_I4P)
call check_pair(label='AMR 3-D, D/D N/N G/G, ghost values (hier.)  ', ratio=8_I4P, nk=8_I4P, level=2_I4P, amr=.true., &
                bc=BC_B)
call check_pair(label='AMR 2-D, N/D P/P (hierarchical)              ', ratio=4_I4P, nk=1_I4P, level=2_I4P, amr=.true., &
                bc=BC_D)
call check_pair(label='uniform 3-D, P/P D/N N/D, multigrid forced    ', ratio=8_I4P, nk=8_I4P, level=1_I4P, amr=.false., &
                bc=BC_A, force_multigrid=.true.)
call check_isolated(label='isolated uniform cube, polytrope (spectral)', refine=.false.)
call check_isolated(label='isolated AMR star, polytrope (James step)  ', refine=.true.)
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
   subroutine check_pair(label, ratio, nk, level, amr, bc, dg_order, regrid, force_multigrid)
   !< FLAIL and the adapter on one realm, one source: phi (every cell and ghost), energy, iterations, bit for bit; with
   !< `bc` and the hierarchical path, the manufactured potential's boundary values as `ghost`; with `regrid`, the
   !< corner refined once more and both set up again.
   character(*), intent(in)           :: label           !< Label.
   integer(I4P), intent(in)           :: ratio           !< Tree ratio.
   integer(I4P), intent(in)           :: nk              !< Cells per block along z.
   integer(I4P), intent(in)           :: level           !< Base level.
   logical,      intent(in)           :: amr             !< Refine (hierarchical path), else uniform.
   integer(I4P), intent(in), optional :: bc(2,3)         !< Kinds per face.
   integer(I4P), intent(in), optional :: dg_order        !< The wide D(G).
   logical,      intent(in), optional :: regrid          !< Regrid and solve again.
   logical,      intent(in), optional :: force_multigrid !< The hierarchical path on a uniform grid.
   type(realm_object)                 :: realm           !< Realm.
   real(R8P), allocatable             :: q(:,:,:,:,:)    !< Source.
   integer(I4P)                       :: pass            !< Pass (1, and 2 after the regrid).
   type(tree_node_object), pointer    :: node            !< A tree node.
   integer(I4P)                       :: b               !< Counter.
   logical                            :: regrid_         !< Regrid.

   regrid_ = .false. ; if (present(regrid)) regrid_ = regrid
   if (present(bc)) then
      call build(realm, ratio, nk, level, sphere=amr, q=q, periodic=.false., corner=.true.)
      call set_grid_bc(realm, bc)
   else
      call build(realm, ratio, nk, level, sphere=amr, q=q)
   endif
   do pass=1, merge(2_I4P, 1_I4P, regrid_)
      if (pass == 2) then ! refine the leaves at the highest level that touch the low corner once more
         do b=1, realm%adam%field%blocks_number
            if (all(realm%adam%field%emin(:,b) < 0.2_R8P * L .or. realm%adam%grid%null_xyz)) then
               node => realm%adam%tree%node(code=realm%adam%field%code(b))
               node%refinement_needed = TO_BE_REFINED
            endif
         enddo
         call realm%adam%amr_update(q=q, is_marked_by_tree=.true., do_mpi_redistribute=.true., do_blocks_reorder=.false.)
         call fill_source(realm, q)
      endif
      call compare(label//merge(' regrid', '       ', pass == 2), realm, q, isolated=.false., bc=bc, dg_order=dg_order, &
                   force_multigrid=force_multigrid)
   enddo
   endsubroutine check_pair

   subroutine check_isolated(label, refine)
   !< FLAIL and the adapter with isolated boundaries on the cube [-1,1]^3: the spectral path (uniform) or the James step
   !< of the hierarchical one (the star's box refined).
   character(*), intent(in) :: label  !< Label.
   logical,      intent(in) :: refine !< Refine the star's box.
   type(realm_object)       :: realm  !< Realm.
   real(R8P), allocatable   :: q(:,:,:,:,:) !< Source.

   call build_star(realm, level=2_I4P, refine=refine, boundary=.false., prof=PROFILE_POLYTROPE, q=q)
   call compare(label, realm, q, isolated=.true.)
   endsubroutine check_isolated

   subroutine compare(label, realm, q, isolated, bc, dg_order, force_multigrid)
   !< One comparison: FLAIL's facade against the adapter, bit for bit.
   character(*),       intent(in)           :: label           !< Label.
   type(realm_object), intent(inout)        :: realm           !< Realm.
   real(R8P),          intent(in)           :: q(:,:,:,:,:)    !< Source.
   logical,            intent(in)           :: isolated        !< Free-space boundaries.
   integer(I4P),       intent(in), optional :: bc(2,3)         !< Kinds per face.
   integer(I4P),       intent(in), optional :: dg_order        !< The wide D(G).
   logical,            intent(in), optional :: force_multigrid !< The hierarchical path.
   type(flail_object)                       :: flail           !< FLAIL.
   type(elliptic_object)                    :: ell             !< The adapter.
   real(R8P), allocatable                   :: phi_f(:,:,:,:), phi_e(:,:,:,:), ghost(:) !< Potentials, boundary values.
   integer(I4P), allocatable                :: kinds(:), dir(:) !< Boundary faces.
   real(R8P),    allocatable                :: x(:,:)          !< Boundary face positions.
   real(R8P)                                :: e_f, e_e, diff  !< Energies, max |phi_f - phi_e|.
   integer(I4P)                             :: i, it_f, it_e   !< Counter, iterations.
   logical                                  :: ok, active(3), mg !< Pass flag, active directions, hierarchical.

   allocate(phi_f(lbound(q,2):ubound(q,2),lbound(q,3):ubound(q,3),lbound(q,4):ubound(q,4),ubound(q,5)))
   allocate(phi_e, mold=phi_f)
   phi_f = SENTINEL ; phi_e = SENTINEL
   active = .not.realm%adam%grid%null_xyz
   mg = .false. ; if (present(force_multigrid)) mg = force_multigrid
#ifdef _FNL
   allocate(poisson_fft_fnl_object :: flail%fft)
   allocate(poisson_mg_fnl_object :: flail%mg_mold)
   call ell%use_device_backend
#endif
   call flail%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=isolated, &
                    backend=merge(FLAIL_BACKEND_MULTIGRID, FLAIL_BACKEND_AUTO, mg), bc=bc, dg_order=dg_order)
   call ell%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=isolated, &
                  path=merge(ELISHA_PATH_HIERARCHICAL, ELISHA_PATH_AUTO, mg), bc=bc, dg_order=dg_order)
   ok = flail%is_multigrid() .eqv. ell%is_multigrid()
   if (ell%is_multigrid() .and. present(bc)) then
      call ell%boundary_faces(kinds=kinds, dir=dir, x=x)
      ok = ok .and. size(kinds) == flail%mg%nbnd
      allocate(ghost(max(size(kinds),1))) ; ghost = 0._R8P
      do i=1, size(kinds)
         ok = ok .and. kinds(i) == flail%mg%bnd_kind(i) .and. dir(i) == flail%mg%bnd_dir(i) .and. &
              all(x(:,i) == flail%mg%bnd_x(:,i))
         if (kinds(i) == ELISHA_BC_NEUMANN) then
            ghost(i) = sign(1_I4P, dir(i)) * grad_m(x(:,i), active, abs(dir(i)))
         else
            ghost(i) = phi_m(x(:,i), active)
         endif
      enddo
      call flail%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=phi_f, energy=e_f, ghost=ghost)
      call ell%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=phi_e, energy=e_e, ghost=ghost)
   else
      call flail%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=phi_f, energy=e_f)
      call ell%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=phi_e, energy=e_e)
   endif
   it_f = flail%iterations() ; it_e = merge(ell%iterations(), 0_I4P, ell%is_multigrid())
   diff = 0._R8P
   if (size(phi_f) > 0) diff = maxval(abs(phi_f - phi_e))
   call MPI_ALLREDUCE(MPI_IN_PLACE, diff, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
   ok = ok .and. diff == 0._R8P .and. e_f == e_e .and. it_f == it_e
   if (mpih%myrank == 0) print '(A)', '   '//label//' '//trim(merge('hierarchical', 'spectral    ', ell%is_multigrid()))// &
      ' |phi_flail - phi_elisha| '//trim(str(diff, .true.))//', energy '//trim(str(e_f, .true.))//' vs '//    &
      trim(str(e_e, .true.))//', iterations '//trim(str(it_f, .true.))//' vs '//trim(str(it_e, .true.))//     &
      merge('  PASS', '  FAIL', ok)
   test_passed = test_passed .and. ok
   call flail%destroy
   call ell%destroy
   endsubroutine compare

   subroutine check_d9_d11
   !< D9: ELISHA's own default V-cycle differs from the adapter's (FLAIL's) on AMR. D11: a solve capped at one FCG
   !< iteration warns and returns phi.
   type(realm_object)            :: realm  !< Realm.
   type(elliptic_object)         :: ell    !< The adapter.
   type(elisha_solver_object)    :: own    !< ELISHA's solver with its own defaults.
   real(R8P), allocatable        :: q(:,:,:,:,:), phi_e(:,:,:,:), phi_o(:,:,:,:), buf(:) !< Fields, packed source.
   real(R8P)                     :: diff   !< Max |phi_adapter - phi_default|.
   integer(I4P)                  :: stat, b, i, j, k, c !< Status, counters.
   logical                       :: ok     !< Pass flag.
   type(elisha_diagnostics_object) :: diag !< Diagnostics.

   call build(realm, 8_I4P, 8_I4P, 2_I4P, sphere=.true., q=q)
   allocate(phi_e(lbound(q,2):ubound(q,2),lbound(q,3):ubound(q,3),lbound(q,4):ubound(q,4),ubound(q,5)))
   allocate(phi_o, mold=phi_e) ; phi_e = SENTINEL ; phi_o = SENTINEL
#ifdef _FNL
   call ell%use_device_backend
#endif
   call ell%setup(grid=realm%adam%grid, field=realm%adam%field, isolated=.false., path=ELISHA_PATH_AUTO)
   call ell%solve(field=realm%adam%field, q=q, iv=1_I4P, factor=FACTOR, phi=phi_e)
   allocate(buf(max(realm%adam%field%blocks_number*product(ell%mesh%nijk),1)))
   c = 0
   do b=1, realm%adam%field%blocks_number
      do k=1, ell%mesh%nijk(3) ; do j=1, ell%mesh%nijk(2) ; do i=1, ell%mesh%nijk(1)
         c = c + 1 ; buf(c) = q(1,i,j,k,b)
      enddo ; enddo ; enddo
   enddo
   if (allocated(ell%hierarchical_mold)) then ! the device backend: ELISHA's defaults (symmetric V-cycle, device assembly)
      call own%setup(mesh=ell%mesh, comm=ell%comm, stat=stat, spectral_mold=ell%spectral_mold, &
                     hierarchical_mold=ell%hierarchical_mold)
   else
      call own%setup(mesh=ell%mesh, comm=ell%comm, stat=stat) ! ELISHA's defaults: the symmetric V-cycle
   endif
   ok = stat == ELISHA_OK
   call own%solve_packed(mesh=ell%mesh, buf=buf, factor=FACTOR, phi=phi_o, stat=stat)
   ok = ok .and. stat == ELISHA_OK
   diff = 0._R8P
   if (size(phi_e) > 0) diff = maxval(abs(phi_e - phi_o))
   call MPI_ALLREDUCE(MPI_IN_PLACE, diff, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
   ok = ok .and. diff > 0._R8P
   if (mpih%myrank == 0) print '(A)', '   D9, AMR 3-D: the adapter (ADAM V-cycle) vs ELISHA''s default (symmetric): '// &
      '|diff| '//trim(str(diff, .true.))//' (must be > 0)'//merge('  PASS', '  FAIL', ok)
   test_passed = test_passed .and. ok
   call own%destroy
   call ell%destroy
   ! D11: one FCG iteration at most: ELISHA_ERR_NOT_CONVERGED, a warning, phi delivered
   phi_e = SENTINEL
#ifdef _FNL
   call ell%use_device_backend
#endif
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
