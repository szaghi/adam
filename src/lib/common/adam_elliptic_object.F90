!< ADAM, the elliptic solver adapter: ADAM's grid and field onto ELISHA's solver (issue #136, D1).
module adam_elliptic_object
!< ADAM, the elliptic solver adapter: ADAM's grid and field onto ELISHA's solver (issue #136, D1).
!<
!< [ELISHA](https://github.com/szaghi/ELISHA) is the elliptic solver library extracted from ADAM's former FLAIL: the
!< spectral (FFT) and the hierarchical (multigrid FCG) Poisson solvers, their device backends and a facade that chooses
!< between them. This adapter is ADAM's side of it, on the pattern of `adam_stepper_object` for SELAH:
!<
!< - `setup` builds ELISHA's mesh descriptor from ADAM's grid and field (cells per block, ghosts, level-0 blocks and
!<   spacing, the domain corner, periodic and null axes, this rank's block coordinates) and sets the solver up for it;
!<   call it on the initial grid and after every regrid;
!< - `solve` packs one variable of ADAM's conservative array (block-major, `i` fastest), `solve_packed` forwards a
!<   packed source; both fill every ghost layer of phi;
!< - `is_multigrid`, `iterations`, `diagnostics`, `boundary_faces` report what the clients read.
!<
!< **The options that change results are fixed here (D9).** ADAM tracks ELISHA's head, and ELISHA's defaults moved once
!< already (v0.1.2: the symmetric V-cycle, the device assembly). `setup` always passes the V-cycle
!< (`ELISHA_VCYCLE_SYMMETRIC` since #136 S9: FLAIL's, `ELISHA_VCYCLE_ADAM`, never applied the adjoint of the 2:1 seam
!< coupling on the way down, so its preconditioner was not symmetric on AMR and FCG could stall), the assembly
!< (`ELISHA_ASSEMBLY_DEVICE` on the OpenACC hierarchical backend since #136 S10: the right-hand side, the stop's maxima,
!< the ghost values and the energy on the device; `ELISHA_ASSEMBLY_HOST`, the host solver's only one, elsewhere) and
!< the level operators (`ELISHA_OPERATOR_CSR`, on the OpenACC backend too, whose default is the stencil: not bitwise
!< FLAIL FNL's on AMR, medooza jobs 1370720/1370721, szaghi/ELISHA#3). Changing one of them is a results change, with
!< a golden refresh when the goldens move (#136 S9, S10). `test_elliptic_adapter` holds them.
!<
!< **Errors (D3).** A refused setup or solve stops every rank: `mpih%error_stop(msg=<context>: ELISHA_ERR_<NAME>: <text>)`,
!< the context being the client's input key and its value when given (`[gravity].(poisson_solver) = fft`), the
!< adapter's procedure otherwise; scripts match the code names. **Non-convergence (D11)** is not fatal: an iterative
!< solve that stops above its tolerance (`ELISHA_ERR_NOT_CONVERGED`) delivers phi, the adapter warns on rank 0 with the
!< iterations and the residual, and the run goes on, as with FLAIL.
!<
!< **Backends.** Without molds the solvers are ELISHA's host ones (FFTW). `use_device_backend` (FNL builds with cuFFT)
!< sets the cuFFT spectral solver and, for the hierarchical path, the OpenACC one; without `_CUFFT` it stops. One solver
!< per adapter, held as a scalar: nvfortran deallocates a polymorphic array of two or more extended solvers wrongly
!< (szaghi/ELISHA#2).

! ADAM classes
use :: adam_field_object, only : field_object
use :: adam_grid_object,  only : grid_object
use :: adam_mpih_global,  only : mpih
! external libraries
use :: elisha, only : elisha_comm_object, elisha_diagnostics_object, elisha_hierarchical_solver_object,     &
                      elisha_mesh_object, elisha_solver_object, elisha_spectral_solver_object,             &
                      ELISHA_ASSEMBLY_DEVICE, ELISHA_ASSEMBLY_HOST, ELISHA_ERR_NOT_CONVERGED, ELISHA_OK,   &
                      ELISHA_OPERATOR_CSR, ELISHA_PATH_AUTO, ELISHA_PATH_HIERARCHICAL, ELISHA_PATH_SPECTRAL, &
                      ELISHA_VCYCLE_SYMMETRIC, MG_SEAM_GHOST_SCALE,                                        &
                      ELISHA_BC_DIRICHLET, ELISHA_BC_DIRICHLET_GHOST, ELISHA_BC_FREE_GHOSTS, ELISHA_BC_NEUMANN, &
                      ELISHA_BC_PERIODIC, ELISHA_BC_ZERO_GHOSTS
#ifdef _CUFFT
use :: elisha_device, only : elisha_hierarchical_solver_oac_object, elisha_spectral_solver_cufft_object
#endif
use :: mpi
use :: penf,   only : I4P, R8P, str

implicit none
private
public :: elliptic_object
public :: ELISHA_BC_DIRICHLET, ELISHA_BC_DIRICHLET_GHOST, ELISHA_BC_FREE_GHOSTS, ELISHA_BC_NEUMANN, ELISHA_BC_PERIODIC
public :: ELISHA_BC_ZERO_GHOSTS
public :: ELISHA_PATH_AUTO, ELISHA_PATH_HIERARCHICAL, ELISHA_PATH_SPECTRAL
public :: MG_SEAM_GHOST_SCALE

type :: elliptic_object
   !< The elliptic solver of a realm: ELISHA's facade on ADAM's grid and field.
   type(elisha_solver_object)                               :: solver            !< ELISHA's solver.
   type(elisha_mesh_object)                                 :: mesh              !< The mesh of the last setup.
   type(elisha_comm_object)                                 :: comm              !< Communication context.
   class(elisha_spectral_solver_object),     allocatable    :: spectral_mold     !< The spectral backend (none: host).
   class(elisha_hierarchical_solver_object), allocatable    :: hierarchical_mold !< The hierarchical backend (none: host).
   character(:),                             allocatable    :: context           !< Context of the messages.
   contains
      ! public methods
      procedure, pass(self) :: boundary_faces     !< The boundary faces of this rank (hierarchical path).
      procedure, pass(self) :: destroy            !< Destroy the solver.
      procedure, pass(self) :: diagnostics        !< The diagnostics of the last setup and solve.
      procedure, pass(self) :: is_multigrid       !< True when the setup chose the hierarchical (multigrid) solver.
      procedure, pass(self) :: iterations         !< Iterations of the last solve.
      procedure, pass(self) :: release            !< Free the solver, keep the context and the backend.
      procedure, pass(self) :: setup              !< Set the solver up for the current grid.
      procedure, pass(self) :: solve              !< Solve for phi from one variable of q.
      procedure, pass(self) :: solve_packed       !< Solve for phi from the packed interior source.
      procedure, pass(self) :: use_device_backend !< Device backends: cuFFT spectral, OpenACC hierarchical.
      ! private methods
      procedure, pass(self), private :: check !< Stop on a status, warn on non-convergence.
endtype elliptic_object

contains
   ! public methods
   subroutine boundary_faces(self, kinds, dir, x)
   !< The boundary faces of this rank's leaves, in the order `solve(..., ghost)` takes their values (hierarchical path).
   class(elliptic_object),    intent(in)  :: self     !< The adapter.
   integer(I4P), allocatable, intent(out) :: kinds(:) !< Kind of each face [nbnd].
   integer(I4P), allocatable, intent(out) :: dir(:)   !< Outward axis of each face, signed [nbnd].
   real(R8P),    allocatable, intent(out) :: x(:,:)   !< Where each face's value lives [3,nbnd].
   integer(I4P)                           :: stat     !< Status.
   character(:), allocatable              :: errmsg   !< Message.

   call self%solver%boundary_faces(kinds=kinds, dir=dir, x=x, stat=stat, errmsg=errmsg)
   if (stat /= ELISHA_OK) call mpih%error_stop(msg='elliptic_object%boundary_faces: '//errmsg)
   endsubroutine boundary_faces

   subroutine destroy(self)
   !< Destroy the solver, the mesh and the communication context.
   class(elliptic_object), intent(inout) :: self !< The adapter.
   integer(I4P)                          :: stat !< Status.

   call self%solver%destroy
   call self%mesh%destroy
   if (self%comm%is_initialized) call self%comm%destroy(stat=stat)
   if (allocated(self%spectral_mold)) deallocate(self%spectral_mold)
   if (allocated(self%hierarchical_mold)) deallocate(self%hierarchical_mold)
   endsubroutine destroy

   pure function diagnostics(self) result(d)
   !< The diagnostics of the last setup and solve (ELISHA's: path, iterations, residual, pcg, converged, wall).
   class(elliptic_object), intent(in) :: self !< The adapter.
   type(elisha_diagnostics_object)    :: d    !< Diagnostics.

   d = self%solver%diagnostics()
   endfunction diagnostics

   pure function is_multigrid(self)
   !< True when the current setup uses the hierarchical (multigrid) solver.
   class(elliptic_object), intent(in) :: self         !< The adapter.
   logical                            :: is_multigrid !< The hierarchical solver is in use.

   is_multigrid = self%solver%is_hierarchical()
   endfunction is_multigrid

   pure function iterations(self)
   !< Iterations of the last solve: FCG (hierarchical), CG (spectral, wide D(G) with zero or free ghosts), 0 otherwise.
   class(elliptic_object), intent(in) :: self       !< The adapter.
   integer(I4P)                       :: iterations !< Iterations.
   type(elisha_diagnostics_object)    :: d          !< Diagnostics.

   d = self%solver%diagnostics()
   iterations = d%iterations
   endfunction iterations

   subroutine release(self)
   !< Free the solver and the mesh (plans, global arrays) and keep the communication context and the backend molds: a
   !< later `setup` builds the solver on the same backend (PRISM's t0 solves).
   class(elliptic_object), intent(inout) :: self !< The adapter.

   call self%solver%destroy
   call self%mesh%destroy
   endsubroutine release

   subroutine setup(self, grid, field, isolated, path, option_name, bc, dg_order, root_cells, tolerance, max_iterations)
   !< Build the mesh from the grid and the field and set the solver up for it; call it on the initial grid and after
   !< every regrid. `path`: ELISHA_PATH_AUTO (spectral on a uniform grid, hierarchical otherwise), _SPECTRAL or
   !< _HIERARCHICAL. `option_name`: the client's input key, named in the messages. `bc`: the kind of every face
   !< (`ELISHA_BC_*`); `dg_order`: 0 compact, 2-8 the wide D(G) (spectral path); `root_cells`, `tolerance`,
   !< `max_iterations`: the hierarchical solver's controls (ELISHA's defaults, which are FLAIL's, when absent). The
   !< V-cycle, the assembly and the level operators (CSR) are fixed here (D9). Collective.
   class(elliptic_object), intent(inout)        :: self           !< The adapter.
   type(grid_object),      intent(in)           :: grid           !< The grid.
   type(field_object),     intent(in)           :: field          !< The field (block coordinates).
   logical,                intent(in)           :: isolated       !< Free-space boundaries, else periodic or `bc`.
   integer(I4P),           intent(in)           :: path           !< ELISHA_PATH_AUTO, _SPECTRAL or _HIERARCHICAL.
   character(*),           intent(in), optional :: option_name    !< The client's input key, for the messages.
   integer(I4P),           intent(in), optional :: bc(2,3)        !< Kinds per face [lo/hi, axis].
   integer(I4P),           intent(in), optional :: dg_order       !< 0 compact (default); 2, 4, 6, 8: the wide D(G).
   integer(I4P),           intent(in), optional :: root_cells     !< Hierarchical: most cells of the root.
   real(R8P),              intent(in), optional :: tolerance      !< Hierarchical: relative residual to stop.
   integer(I4P),           intent(in), optional :: max_iterations !< Hierarchical: FCG iterations at most.
   integer(I4P)                                 :: stat           !< Status.
   character(:), allocatable                    :: errmsg         !< Message.

   if (present(option_name)) then
      select case(path)
      case(ELISHA_PATH_SPECTRAL)     ; self%context = option_name//' = fft'
      case(ELISHA_PATH_HIERARCHICAL) ; self%context = option_name//' = multigrid'
      case default                   ; self%context = option_name//' = auto'
      endselect
   else
      self%context = 'elliptic_object'
   endif
   if (.not.self%comm%is_initialized) then
      call self%comm%init(comm=MPI_COMM_WORLD, stat=stat, errmsg=errmsg)
      call self%check(stat, errmsg)
   endif
   call self%mesh%init(nijk=[grid%ni, grid%nj, grid%nk], ngc=grid%ngc,                                  &
                       nblk0=nint((grid%domain_emax - grid%domain_emin) / grid%block_dxyz(:,0)),          &
                       dx0=grid%cell_dxyz(:,0), emin=grid%domain_emin, periodic=grid%is_ijk_periodic,      &
                       null=grid%null_xyz, coords=field%coordinates(:,1:field%blocks_number), stat=stat, errmsg=errmsg)
   call self%check(stat, errmsg)
   if (allocated(self%spectral_mold) .and. allocated(self%hierarchical_mold)) then
      call self%solver%setup(mesh=self%mesh, comm=self%comm, stat=stat, errmsg=errmsg, path=path, isolated=isolated,   &
                             bc=bc, dg_order=dg_order, tolerance=tolerance, max_iterations=max_iterations,             &
                             root_cells=root_cells, spectral_mold=self%spectral_mold,                                  &
                             hierarchical_mold=self%hierarchical_mold, level_operator=ELISHA_OPERATOR_CSR,                  &
                             vcycle=ELISHA_VCYCLE_SYMMETRIC, assembly=ELISHA_ASSEMBLY_DEVICE)
   elseif (allocated(self%spectral_mold)) then
      call self%solver%setup(mesh=self%mesh, comm=self%comm, stat=stat, errmsg=errmsg, path=path, isolated=isolated,   &
                             bc=bc, dg_order=dg_order, tolerance=tolerance, max_iterations=max_iterations,             &
                             root_cells=root_cells, spectral_mold=self%spectral_mold, level_operator=ELISHA_OPERATOR_CSR,   &
                             vcycle=ELISHA_VCYCLE_SYMMETRIC, assembly=ELISHA_ASSEMBLY_HOST)
   else
      call self%solver%setup(mesh=self%mesh, comm=self%comm, stat=stat, errmsg=errmsg, path=path, isolated=isolated,   &
                             bc=bc, dg_order=dg_order, tolerance=tolerance, max_iterations=max_iterations,             &
                             root_cells=root_cells, level_operator=ELISHA_OPERATOR_CSR,                                     &
                             vcycle=ELISHA_VCYCLE_SYMMETRIC, assembly=ELISHA_ASSEMBLY_HOST)
   endif
   call self%check(stat, errmsg)
   endsubroutine setup

   subroutine solve(self, field, q, iv, factor, phi, energy, ghost)
   !< Solve for phi from the variable `iv` of q: its interior cells packed block-major (`i` fastest), as FLAIL did, then
   !< `solve_packed`. Every ghost layer of phi is filled. Collective.
   class(elliptic_object), intent(inout)         :: self      !< The adapter.
   type(field_object),     intent(in)            :: field     !< The field (blocks number).
   real(R8P), intent(in) :: q(1:,1-self%mesh%ngc:,1-self%mesh%ngc:,1-self%mesh%ngc:,1:) !< Conservative [nv,i,j,k,nb].
   integer(I4P),           intent(in)            :: iv        !< Variable of q, the source.
   real(R8P),              intent(in)            :: factor    !< Source factor (4 pi G for gravity).
   real(R8P), intent(inout) :: phi(1-self%mesh%ngc:,1-self%mesh%ngc:,1-self%mesh%ngc:,1:) !< Potential [i,j,k,nb].
   real(R8P),              intent(out), optional :: energy    !< sum_cells f phi dV (all ranks).
   real(R8P),              intent(in),  optional :: ghost(1:) !< Boundary value per boundary face (hierarchical path).
   real(R8P), allocatable                        :: buf(:)    !< Packed interior source.
   integer(I4P)                                  :: b, i, j, k, c !< Counters.

   allocate(buf(max(field%blocks_number*product(self%mesh%nijk),1)))
   c = 0
   do b=1, field%blocks_number
      do k=1, self%mesh%nijk(3)
         do j=1, self%mesh%nijk(2)
            do i=1, self%mesh%nijk(1)
               c = c + 1
               buf(c) = q(iv,i,j,k,b)
            enddo
         enddo
      enddo
   enddo
   call self%solve_packed(field=field, buf=buf, factor=factor, phi=phi, energy=energy, ghost=ghost)
   endsubroutine solve

   subroutine solve_packed(self, field, buf, factor, phi, energy, ghost)
   !< Solve for phi from the packed interior source of this rank's blocks (block-major, `i` fastest), every ghost layer
   !< filled; optionally the energy `sum_cells f phi dV` (every rank). Collective.
   class(elliptic_object), intent(inout)         :: self      !< The adapter.
   type(field_object),     intent(in)            :: field     !< The field (unused: the mesh of the setup holds it).
   real(R8P),              intent(in)            :: buf(1:)   !< Packed interior source.
   real(R8P),              intent(in)            :: factor    !< Source factor (4 pi G for gravity).
   real(R8P), intent(inout) :: phi(1-self%mesh%ngc:,1-self%mesh%ngc:,1-self%mesh%ngc:,1:) !< Potential [i,j,k,nb].
   real(R8P),              intent(out), optional :: energy    !< sum_cells f phi dV (all ranks).
   real(R8P),              intent(in),  optional :: ghost(1:) !< Boundary value per boundary face (hierarchical path).
   integer(I4P)                                  :: stat      !< Status.
   character(:), allocatable                     :: errmsg    !< Message.

   if (field%blocks_number /= self%mesh%nb) call mpih%error_stop(msg=self%context//': elliptic_object%solve: the '// &
      'field has '//trim(str(field%blocks_number, .true.))//' blocks, the setup '//trim(str(self%mesh%nb, .true.))// &
      ': call setup after every regrid')
   call self%solver%solve_packed(mesh=self%mesh, buf=buf, factor=factor, phi=phi, stat=stat, errmsg=errmsg, &
                                 energy=energy, ghost=ghost)
   call self%check(stat, errmsg)
   endsubroutine solve_packed

   subroutine use_device_backend(self, spectral_only)
   !< Device backends (FNL builds with cuFFT): the cuFFT spectral solver (also the hierarchical root) and, unless
   !< `spectral_only`, the OpenACC hierarchical solver. Call it before `setup`.
   class(elliptic_object), intent(inout)        :: self          !< The adapter.
   logical,                intent(in), optional :: spectral_only !< Only the spectral backend (default .false.).
   logical                                      :: spectral_only_ !< Only the spectral backend, local.

   spectral_only_ = .false. ; if (present(spectral_only)) spectral_only_ = spectral_only
   if (allocated(self%spectral_mold)) deallocate(self%spectral_mold)
   if (allocated(self%hierarchical_mold)) deallocate(self%hierarchical_mold)
#ifdef _CUFFT
   allocate(elisha_spectral_solver_cufft_object :: self%spectral_mold)
   if (.not.spectral_only_) allocate(elisha_hierarchical_solver_oac_object :: self%hierarchical_mold)
#else
   call mpih%error_stop(msg='elliptic_object%use_device_backend: the device solvers need cuFFT (a *-fnl-nvf-fft or '// &
                            'prism-fnl-nvf mode, -D_CUFFT)')
#endif
   endsubroutine use_device_backend

   ! private methods
   subroutine check(self, stat, errmsg)
   !< Stop every rank on a nonzero status (D3); on ELISHA_ERR_NOT_CONVERGED warn on rank 0 and go on (D11).
   class(elliptic_object),    intent(in) :: self   !< The adapter.
   integer(I4P),              intent(in) :: stat   !< Status.
   character(:), allocatable, intent(in) :: errmsg !< Message.
   type(elisha_diagnostics_object)       :: d      !< Diagnostics.

   if (stat == ELISHA_OK) return
   if (stat == ELISHA_ERR_NOT_CONVERGED) then
      d = self%solver%diagnostics()
      if (mpih%myrank == 0) call mpih%warning(msg=self%context//': '//errmsg//' (iterations '//            &
                                              trim(str(d%iterations, .true.))//', residual '//trim(str(d%residual))// &
                                              '); the run goes on with this phi')
      return
   endif
   if (allocated(errmsg)) then
      call mpih%error_stop(msg=self%context//': '//errmsg)
   else
      call mpih%error_stop(msg=self%context//': ELISHA status '//trim(str(stat, .true.)))
   endif
   endsubroutine check
endmodule adam_elliptic_object
