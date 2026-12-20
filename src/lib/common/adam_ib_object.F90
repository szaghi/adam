!< ADAM, IB class definition, CPU backend.
module adam_ib_object
!< ADAM, IB class definition, CPU backend.

! ADAM singleton objects
use :: adam_field_object, only : field_object
use :: adam_grid_object,  only : grid_object
use :: adam_ib_fractions_library, only : ball_box_volume, disc_rect_area, polygon_rect_area, rect_rect_area
use :: adam_ib_geometry_library, only : convex_edge_tie, convex_edge_foot, &
                                        wall_point_circle, wall_point_rectangle, wall_point_sphere
use :: adam_ini_library, only : ini_check, ini_count_sections, ini_get
use :: adam_mpih_global,  only : mpih
! third party modules
use :: finer
use :: fossil,            only : curve_object, surface_stl_object, BOX_CUT, BOX_INSIDE, BOX_NEAR, CURVE_VALID, FEATURE_FACE, &
                                 SIGN_PSEUDO_NORMAL, integrate_loads, load_samples_2d, load_samples_3d, load_samples_t
use :: mpi
use :: vecfor,            only : vector_R8P
use :: penf

implicit none
private
public :: ib_object
public :: BCS_VISCOUS
public :: BCS_EULER
public :: BCS_ISOTHERMAL
public :: IB_ANALYTICAL_SPHERE
public :: IB_STL
public :: IB_CURVE

character(len=5), parameter :: INI_SECTION_NAME="solid" !< INI (config) file section name containing IB configs.

character(len=20), parameter :: IB_ANALYTICAL_SPHERE   = 'analytical_sphere   ' !< Analytical sphere solid.
character(len=20), parameter :: IB_ANALYTICAL_CIRCLE   = 'analytical_circle   ' !< Analytical circle solid.
character(len=20), parameter :: IB_ANALYTICAL_RECTANGLE= 'analytical_rectangle' !< Analytical rectangle solid.
character(len=20), parameter :: IB_STL                 = 'stl                 ' !< FOSSIL STL surface (3-D, issue #170).
character(len=20), parameter :: IB_CURVE               = 'curve               ' !< FOSSIL curve (2-D, issue #170).
character(len=20), parameter :: IB_DEFINITIONS(5)=[IB_ANALYTICAL_SPHERE,    &
                                                   IB_ANALYTICAL_CIRCLE,    &
                                                   IB_ANALYTICAL_RECTANGLE, &
                                                   IB_STL,                  &
                                                   IB_CURVE] !< Available solid definitions (file.off: refused at load, #57;
                                                             !< an OFF surface is converted to STL and loaded as `stl`).

integer(I4P), parameter :: PLANE_AXES(2,3) = reshape([2_I4P, 3_I4P, 3_I4P, 1_I4P, 1_I4P, 2_I4P], [2,3]) !< (u, v) axes
                                                                                                    !< of a curve's plane.
integer(I4P), parameter :: BCS_VISCOUS = 1_I4P !< Visous wall.
integer(I4P), parameter :: BCS_EULER   = 2_I4P !< Inviscid wall.
integer(I4P), parameter :: BCS_ISOTHERMAL = 3_I4P !< Isothermal no-slip wall, the sharp closure only (#178 6.1).

type :: analytical_sphere_object
   !< Analytical sphere (or circle) solid class.
   real(R8P)    :: center(3) = [0._R8P,0._R8P,0._R8P] !< Sphere center.
   real(R8P)    :: radius    =  0._R8P                !< Sphere radius.
   character(1) :: axis      =  ' '                   !< Axis (x,y,z) normal in case of circle solid.
endtype analytical_sphere_object

type :: analytical_rectangle_object
   !< Analytical rectangle solid class.
   real(R8P)    :: center(3) = [0._R8P,0._R8P,0._R8P] !< Rectangle center.
   real(R8P)    :: edge(2)   =  0._R8P                !< Edge lengths along the two in-plane axes, x, y, z order.
   character(1) :: axis      =  ' '                   !< Axis (x,y,z) normal.
endtype analytical_rectangle_object

type :: fossil_solid_object
   !< FOSSIL solid (issue #170): an STL surface (3-D grids) or a curve (2-D grids, in the plane normal to the null axis),
   !< loaded on every rank. The body frame of the file is placed in the world frame by a uniform scale and a translation,
   !< `x_world = scale * x_body + translate`: the queries map the points into the body frame instead of moving the
   !< surface (FOSSIL's translate/resize leave its tree stale, the old #64 defect F-1).
   character(999)           :: file=''                     !< Geometry file.
   real(R8P)                :: scale=1._R8P                !< Scale, body to world.
   real(R8P)                :: translate(3)=0._R8P         !< Translation, body to world.
   integer(I4P)             :: normal_axis=3_I4P           !< Curve: normal axis of its plane (1, 2, 3 = x, y, z).
   type(surface_stl_object) :: surface                     !< STL surface.
   type(curve_object)       :: curve                       !< Curve.
   real(R8P)                :: features_angle=-1._R8P      !< Angle the sharp features were built with (-1: not built).
   real(R8P), allocatable   :: corners(:,:)                !< Curve: sharp corners [2, n], body frame.
   logical                  :: loads=.false.               !< Wall pressure and loads at the output (`loads`, #170 4.3).
   real(R8P)                :: loads_p_ref=0._R8P          !< Reference pressure of the loads' gauge (`loads_p_ref`).
   type(load_samples_t)     :: samples                     !< FOSSIL load samples (one per facet / segment), body frame.
endtype fossil_solid_object

type :: ib_object
   !< IB class definition, CPU backend.
   integer(I4P)                                   :: solids_number=0 !< Number of solids (only 1 supported now).
   character(99),                     allocatable :: s_name(:)       !< Solid name.
   integer(I4P),                      allocatable :: bc_type(:)      !< Boundary condition type.
   real(R8P),                         allocatable :: wall_temperature(:) !< `[solid_N] wall_temperature` of an
                                                                     !< isothermal wall (#178 6.1), 0 elsewhere.
   logical,                           allocatable :: inside_fluid(:) !< `[solid_N] inside = fluid`: the solid is the outside
                                                                     !< of its analytic primitive, phi negated (an outer
                                                                     !< wall, the annulus of issue #178 0.1).
   real(R8P),                         allocatable :: q(:, :)         !< Variables array for boundary conditions.
   character(99),                     allocatable :: definition(:)   !< (Type of) Solid definition.
   type(analytical_sphere_object),    allocatable :: sphere(:)       !< Analytical sphere/circle solid.
   type(analytical_rectangle_object), allocatable :: rectangle(:)    !< Analytical rectangle solid.
   type(fossil_solid_object),         allocatable :: fossil(:)       !< FOSSIL solid (STL or curve, issue #170).
   integer(I4P)                                   :: n_eikonal=2     !< Number of eikonal integration steps: default
                                                                     !< ngc + 1, at least ngc (issue #178 0.2).
   character(6)                                   :: closure='legacy' !< Wall closure: `legacy` (the extension sweeps and the
                                                                      !< inversion), `silw` (the sharp closure, #178 3.1) or
                                                                      !< `auto` (the key absent: the application takes `silw`
                                                                      !< where it supports it, `legacy` elsewhere, #178 3.4).
   real(R8P)                                      :: silw_alpha=1.25_R8P !< Auxiliary point parameter of the sharp closure.
   character(7)                                   :: silw_extrapolation='hybrid' !< Extrapolation weights of the sharp
                                                                      !< closure: `hybrid` (the linear ones unless the TENO
                                                                      !< indicator flags a discontinuity, #178 3.5),
                                                                      !< `linear` or `mr-weno` (Lu et al. 2021).
   logical                                        :: conservation_history=.false. !< Write the conservation monitors
                                                                      !< of the solids (`[solids] conservation_history`,
                                                                      !< #178 5.1).
   real(R8P)                                      :: conservation_tol=-1._R8P !< Bound of |D_h| / M_h(0), off below 0
                                                                      !< (`[solids] conservation_tol`, #178 5.1).
   logical                                        :: conservation_error=.false. !< Stop, not warn, above the bound.
   logical                                        :: silw_conservative=.false. !< The sharp closure's conservative wall
                                                                              !< fluxes (`[solids] silw_conservative`,
                                                                              !< issue #178 3.6: E1, opt-in, D4 -> A).
   logical                                        :: fossil_device=.false. !< FOSSIL's distance queries on the device
                                                                           !< (`[solids] fossil_device`, issue #170 3.2).
   ! (field is accessed via the adam_field_global module-level singleton)
   ! Large arrays.
   real(R8P), allocatable ::  phi(:,:,:,:,:) !< IB distance function.
   real(R8P), allocatable ::  normal(:,:,:,:,:) !< Wall normal of the FOSSIL solids [3 solids, i, j, k, b] (issue #170):
                                                !< components 3 s - 2 .. 3 s of solid s, the unit gradient of phi (into
                                                !< the solid) at the cell's foot point, 0 on the capped blocks; allocated
                                                !< when a FOSSIL solid exists. The layout of phi (one leading index), so
                                                !< the FNL backend mirrors it with the same transposed copy.
   logical,   allocatable ::  has_normal(:)       !< The solid's normals are stored (FOSSIL), not differenced from phi.
   contains
      ! public methods
      procedure, pass(self) :: compute_phi            !< Compute distance function.
      procedure, pass(self) :: compute_phi_all_solids !< Compute last phi index, all solids summary.
      procedure, pass(self) :: description            !< Return pretty-printed object description.
      procedure, pass(self) :: evolve_eikonal         !< Evolve eikonal equation.
      procedure, pass(self) :: initialize             !< Initialize IB.
      procedure, pass(self) :: invert_eikonal         !< Invert eikonal equation over q inside IB.
      procedure, pass(self) :: load_from_file         !< Load config from file.
      procedure, pass(self) :: move_phi               !< Move phi and the actual ptree representation.
      procedure, pass(self) :: sphere_to_array        !< Convert analytical sphere class data to array data.
      procedure, pass(self) :: check_fossil_dimensions !< Stop on a FOSSIL solid that does not fit the grid's dimensions.
      procedure, pass(self) :: is_fossil               !< True if a solid is a FOSSIL solid.
      procedure, pass(self) :: mark_fossil             !< Blocks near the wall or a sharp feature of a FOSSIL solid.
      procedure, pass(self) :: fossil_loads            !< Wall pressure, force and moment of a FOSSIL solid.
      procedure, pass(self) :: wall_points             !< Foot points, normals, distances of points from a solid's wall.
      procedure, pass(self) :: fluid_fractions         !< Exact fluid fractions of the interior cells (#178 5.1).
      ! private methods
      procedure, pass(self), private :: compute_phi_analytical_sphere    !< Compute distance for analytical sphere solids.
      procedure, pass(self), private :: compute_phi_analytical_circle    !< Compute distance for analytical circle solids.
      procedure, pass(self), private :: compute_phi_analytical_rectangle !< Compute distance for analytical rectangle solids.
      procedure, pass(self), private :: compute_phi_fossil               !< Compute distance for FOSSIL solids.
endtype ib_object
contains
   ! public methods
   subroutine compute_phi(self, field, grid, verbose)
   !< Compute phi, distance from IB solid.
   class(ib_object), intent(inout)        :: self     !< IB.
   type(field_object), intent(in)         :: field    !< Field (sibling realm component, threaded in).
   type(grid_object),             intent(in), target :: grid !< Grid (sibling realm component, threaded in).
   logical,          intent(in), optional :: verbose  !< Flag to trigger verbose prints.
   logical                                :: verbose_ !< Flag to trigger verbose prints, local variable.
   integer(I4P)                           :: ib       !< Counter.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (self%solids_number > 0) then
      if (verbose_) call mpih%print_message('ib_object%compute_phi start')
      do ib=1, self%solids_number
         select case(trim(adjustl(self%definition(ib))))
         case(trim(IB_ANALYTICAL_SPHERE))
            call self%compute_phi_analytical_sphere(field=field, grid=grid, solid=ib, sphere=self%sphere(ib))
         case(trim(IB_ANALYTICAL_CIRCLE))
            call self%compute_phi_analytical_circle(field=field, grid=grid, solid=ib, sphere=self%sphere(ib))
         case(trim(IB_ANALYTICAL_RECTANGLE))
            call self%compute_phi_analytical_rectangle(field=field, grid=grid, solid=ib, rectangle=self%rectangle(ib))
         case(trim(IB_STL), trim(IB_CURVE))
            call self%compute_phi_fossil(field=field, grid=grid, solid=ib)
         endselect
         ! an inverted solid (issue #178 0.1): the outside of the primitive, phi negated on every cell, ghosts included
         if (allocated(self%inside_fluid)) then ! a caller that sets the solids by hand (the unit tests) has no `inside`
            if (self%inside_fluid(ib)) self%phi(ib,:,:,:,1:field%blocks_number) = -self%phi(ib,:,:,:,1:field%blocks_number)
         endif
      enddo
      call self%compute_phi_all_solids(field=field, grid=grid, verbose=verbose)
      if (verbose_) call mpih%print_message('ib_object%compute_phi finish')
   endif
   endsubroutine compute_phi

   subroutine compute_phi_all_solids(self, field, grid, verbose)
   !< Compute the all-solids summary slot of phi, the maximum over the solids, on every cell, ghost cells included.
   !<
   !< The summary used to be computed on the interior cells only, so its ghost cells kept the initial -1 (fluid):
   !< every stencil reading the summary across a block face (the cut spacing of a fluid cell next to the surface)
   !< missed a solid neighbour lying in the next block.
   class(ib_object), intent(inout)        :: self          !< IB.
   type(field_object), intent(in) :: field !< Field (sibling realm component, threaded in).
   type(grid_object),             intent(in), target :: grid !< Grid (sibling realm component, threaded in).
   logical,          intent(in), optional :: verbose       !< Flag to trigger verbose prints.
   logical                                :: verbose_      !< Flag to trigger verbose prints, local variable.
   integer(I4P)                           :: b, i, j, k    !< Counter.
   integer(I4P)                           :: all_solids    !< Last phi index, all solids summary.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (self%solids_number > 0) then
      if (verbose_) call mpih%print_message('ib_object%compute_phi_all_solids start')
      all_solids = ubound(self%phi, dim=1)
      do b=1, field%blocks_number
         do k=1-grid%ngc, grid%nk+grid%ngc
            do j=1-grid%ngc, grid%nj+grid%ngc
               do i=1-grid%ngc, grid%ni+grid%ngc
                  self%phi(all_solids,i,j,k,b) = maxval(self%phi(1:all_solids-1,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
      if (verbose_) call mpih%print_message('ib_object%compute_phi_all_solids finish')
   endif
   endsubroutine compute_phi_all_solids

   pure function description(self) result(desc)
   !< Return a pretty-formatted object description.
   class(ib_object), intent(in)  :: self             !< IB.
   character(len=:), allocatable :: desc             !< Description.
   character(len=1), parameter   :: NL=new_line('a') !< New line character.
   integer(I4P)                  :: s                !< Counter.

   desc =       mpih%myrankstr//'IB main data'//NL
   desc = desc//mpih%myrankstr//'  solids number: '//trim(str(self%solids_number))
   desc = desc//mpih%myrankstr//'  n_eikonal:     '//trim(str(self%n_eikonal))
   do s=1, self%solids_number
      desc = desc//NL//mpih%myrankstr//'  Solid '//trim(str(s,.true.))
      desc = desc//NL//mpih%myrankstr//'    BC type:    '//trim(str(self%bc_type(s)))
      desc = desc//NL//mpih%myrankstr//'    definition: '//trim(self%definition(s))
      if (allocated(self%inside_fluid)) &
      desc = desc//NL//mpih%myrankstr//'    inside:     '//trim(merge('fluid', 'solid', self%inside_fluid(s)))
      select case(trim(adjustl(self%definition(s))))
      case(trim(IB_ANALYTICAL_SPHERE))
      desc = desc//NL//mpih%myrankstr//'    sphere_center_x: '//trim(str(self%sphere(s)%center(1)))
      desc = desc//NL//mpih%myrankstr//'    sphere_center_y: '//trim(str(self%sphere(s)%center(2)))
      desc = desc//NL//mpih%myrankstr//'    sphere_center_z: '//trim(str(self%sphere(s)%center(3)))
      desc = desc//NL//mpih%myrankstr//'    sphere_radius  : '//trim(str(self%sphere(s)%radius   ))
      case(trim(IB_ANALYTICAL_CIRCLE))
      case(trim(IB_ANALYTICAL_RECTANGLE))
      case(trim(IB_STL))
      desc = desc//NL//mpih%myrankstr//'    file:      '//trim(self%fossil(s)%file)
      desc = desc//NL//mpih%myrankstr//'    facets:    '//trim(str(self%fossil(s)%surface%get_facets_number()))
      desc = desc//NL//mpih%myrankstr//'    scale:     '//trim(str(self%fossil(s)%scale))
      desc = desc//NL//mpih%myrankstr//'    translate: '//trim(str(self%fossil(s)%translate))
      case(trim(IB_CURVE))
      desc = desc//NL//mpih%myrankstr//'    file:        '//trim(self%fossil(s)%file)
      desc = desc//NL//mpih%myrankstr//'    segments:    '//trim(str(self%fossil(s)%curve%get_vertices_number()))
      desc = desc//NL//mpih%myrankstr//'    normal axis: '//'xyz'(self%fossil(s)%normal_axis:self%fossil(s)%normal_axis)
      desc = desc//NL//mpih%myrankstr//'    scale:       '//trim(str(self%fossil(s)%scale))
      desc = desc//NL//mpih%myrankstr//'    translate:   '//trim(str(self%fossil(s)%translate))
      endselect
   enddo
   endfunction description

   subroutine initialize(self, field, grid, file_parameters)
   !< Initialize the equation.
   class(ib_object), intent(inout)  :: self            !< IB.
   type(field_object), intent(in) :: field !< Field (sibling realm component, threaded in).
   type(grid_object),             intent(in), target :: grid !< Grid (sibling realm component, threaded in).
   type(file_ini),   intent(inout)  :: file_parameters !< INI file handler.
   integer(I4P)                     :: s               !< Counter.

   call mpih%print_message('ib_object%initialize start')

   call self%load_from_file(file_parameters=file_parameters)
   ! issue #178 0.2 (C-1): each sweep moves the fluid data one cell into the solid, and the WENO stencil of a fluid cell
   ! reads ngc solid cells; fewer sweeps left the deeper layers with stale data (an h-independent 0.2 % error of the
   ! wedge and the cone with 2 sweeps, #170 4.1). Default ngc + 1, fewer than ngc refused.
   if (self%solids_number >= 1_I4P) then
      call ini_get(file_parameters, INI_SECTION_NAME//'s', 'n_eikonal', self%n_eikonal, default=grid%ngc + 1_I4P)
      call ini_check()
      if (self%n_eikonal < grid%ngc) &
         call mpih%error_stop(msg=': [solids].(n_eikonal) = '//trim(str(self%n_eikonal, .true.))//' is below [grid].(ngc) = '// &
                                  trim(str(grid%ngc, .true.))//': the deeper solid layers the stencils read would keep stale data')
   endif
   call self%check_fossil_dimensions(grid=grid)

   ! allocate large arrays
   associate(ngc=>grid%ngc, ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, nb=>field%nb, &
             solids_number=>self%solids_number)
   if (solids_number > 0) then
      ! the phi array is allocated with solids_number + 1 elements: in the last element there is the all-solids-summary, namely it
      ! contains the information if the cell is outside all IB solids or inside of at least one solid
      allocate(self%phi(1:solids_number+1, 1-ngc:ni+ngc, 1-ngc:nj+ngc, 1-ngc:nk+ngc, 1:nb))
      ! the blocks in use only (issue #118): `nb` is the capacity of the blocks budget, which grows with the node's memory,
      ! and assigning all of it touched every page; compute_phi fills every cell of the blocks in use (initialization,
      ! restart, every regrid), and no loop reads past `blocks_number`
      self%phi(:,:,:,:,1:field%blocks_number) = -1._R8P
      ! the FOSSIL solids carry their exact wall normals (issue #170, decision D3): the analytic ones keep the central
      ! differences of phi
      allocate(self%has_normal(solids_number))
      do s=1, solids_number
         self%has_normal(s) = trim(adjustl(self%definition(s))) == trim(IB_STL) .or. &
                              trim(adjustl(self%definition(s))) == trim(IB_CURVE)
      enddo
      if (any(self%has_normal)) then
         allocate(self%normal(1:3*solids_number, 1-ngc:ni+ngc, 1-ngc:nj+ngc, 1-ngc:nk+ngc, 1:nb))
         self%normal(:,:,:,:,1:field%blocks_number) = 0._R8P
      endif
   endif
   endassociate

   print '(A)', self%description()
   call mpih%print_message('ib_object%initialize finish')
   endsubroutine initialize

   subroutine load_from_file(self, file_parameters)
   !< Load config from file.
   class(ib_object), intent(inout)        :: self            !< IB.
   type(file_ini),   intent(in)           :: file_parameters !< Simulation parameters ini file handler.
   character(:), allocatable              :: sname           !< Section name.
   integer(I4P)                           :: i               !< Counter.
   integer(I4P)                           :: c               !< Character counter.
   integer(I4P)                           :: err             !< Error status.
   character(99)                          :: inside          !< `[solid_N] inside`: solid or fluid.
   character(99)                          :: buffer          !< A text option.

   call ini_get(file_parameters, INI_SECTION_NAME//'s', 'number', self%solids_number, &
               default=ini_count_sections(file_parameters, INI_SECTION_NAME//'_'))
   ! the eikonal sweeps act only on solids (issue #80: read on demand)
   if (self%solids_number >= 1_I4P) then
      call ini_get(file_parameters, INI_SECTION_NAME//'s', 'fossil_device', self%fossil_device, default=.false.)
      ! issue #178 3.6: the conservative wall fluxes of the sharp closure (opt-in: exact on closed bodies the limiter
      ! leaves alone; on the Mach 3 cylinder they moved the stand-off by +0.7 %, and the limiter's faces leak again)
      call ini_get(file_parameters, INI_SECTION_NAME//'s', 'silw_conservative', self%silw_conservative, default=.false.)
      ! issue #178 5.1: the conservation monitors (opt-in: they change no result); a bound implies the history
      call ini_get(file_parameters, INI_SECTION_NAME//'s', 'conservation_tol', self%conservation_tol, default=-1._R8P)
      call ini_get(file_parameters, INI_SECTION_NAME//'s', 'conservation_error', self%conservation_error, default=.false.)
      call ini_get(file_parameters, INI_SECTION_NAME//'s', 'conservation_history', self%conservation_history, &
                   default=self%conservation_tol > 0._R8P)
      if (self%conservation_tol > 0._R8P) self%conservation_history = .true.
      ! issue #178 3.1: the wall closure; the sharp one reads its auxiliary point parameter. Without the key (3.4) the
      ! closure is `auto`: the application resolves it, the sharp one where it supports it (FLUME's check_silw)
      call ini_get(file_parameters, INI_SECTION_NAME//'s', 'closure', buffer, default='auto')
      select case(trim(adjustl(buffer)))
      case('legacy', 'silw', 'auto')
         self%closure = trim(adjustl(buffer))
      case default
         call mpih%error_stop(msg=': unknown [solids].(closure) "'//trim(adjustl(buffer))// &
                                  '"; accepted: legacy, silw, auto (the default)')
      endselect
      if (self%closure /= 'legacy') then
         call ini_get(file_parameters, INI_SECTION_NAME//'s', 'silw_alpha', self%silw_alpha, default=1.25_R8P)
         ! the window where the closure is stable with WENO-5 for every cut fraction: SSP-33 at its CFL limit 1.435
         ! ([0.928, 5.070]) within SSP-54's at CFL 0.8 ([0.508, 10]) (src/tests/flume/unit/silw, issue #178 2.2)
         if (self%silw_alpha < 0.93_R8P .or. self%silw_alpha > 5.07_R8P) &
            call mpih%error_stop(msg=': [solids].(silw_alpha) = '//trim(str(self%silw_alpha))// &
                                     ' is outside the stable window [0.93, 5.07] of the sharp closure (#178 2.2)')
         ! the published MR-WENO weights pick the degree-0 member on smooth walls with strong gradients (#178 3.1), the
         ! linear ones blow up at a bow shock (3.3): `hybrid` switches between them per ghost point (3.5, D11)
         call ini_get(file_parameters, INI_SECTION_NAME//'s', 'silw_extrapolation', buffer, default='hybrid')
         select case(trim(adjustl(buffer)))
         case('hybrid', 'linear', 'mr-weno')
            self%silw_extrapolation = trim(adjustl(buffer))
         case default
            call mpih%error_stop(msg=': unknown [solids].(silw_extrapolation) "'//trim(adjustl(buffer))// &
                                     '"; accepted: hybrid, linear, mr-weno')
         endselect
      endif
   endif

   call ini_check()
   if (self%solids_number>=1) then
      allocate(self%s_name(self%solids_number))
      allocate(self%bc_type(self%solids_number))
      allocate(self%wall_temperature(self%solids_number), source=0._R8P)
      allocate(self%inside_fluid(self%solids_number))
      allocate(self%q(6,self%solids_number))
      allocate(self%definition(self%solids_number))
      allocate(self%sphere(self%solids_number))
      allocate(self%rectangle(self%solids_number))
      allocate(self%fossil(self%solids_number))
      do i=1, self%solids_number
         sname = INI_SECTION_NAME//'_'//trim(str(i,.true.))
         call ini_get(file_parameters, sname, 'name', self%s_name(i))
         ! issue #178 3.1: `wall = slip | no-slip` names the wall; `bc_type` (2, 1) is its former spelling: one of the two
         call ini_get(file_parameters, sname, 'wall', buffer, default='')
         call ini_get(file_parameters, sname, 'bc_type', self%bc_type(i), default=0_I4P)
         call ini_get(file_parameters, sname, 'definition', self%definition(i))
         call ini_get(file_parameters, sname, 'inside', inside, default='solid')
         call ini_check()
         select case(trim(adjustl(buffer)))
         case('')
            if (self%bc_type(i) == 0_I4P) &
               call mpih%error_stop(msg=': ['//sname//'] names no wall: give wall = slip or wall = no-slip')
         case('slip', 'no-slip', 'no-slip-isothermal')
            if (self%bc_type(i) /= 0_I4P) &
               call mpih%error_stop(msg=': ['//sname//'] gives both wall and bc_type: give wall only (bc_type is its '// &
                                        'former spelling: 2 = slip, 1 = no-slip)')
            self%bc_type(i) = BCS_VISCOUS
            if (trim(adjustl(buffer)) == 'slip') self%bc_type(i) = BCS_EULER
            ! issue #178 6.1: the isothermal no-slip wall of the sharp closure, at `wall_temperature` (required)
            if (trim(adjustl(buffer)) == 'no-slip-isothermal') then
               self%bc_type(i) = BCS_ISOTHERMAL
               call ini_get(file_parameters, sname, 'wall_temperature', self%wall_temperature(i), default=-1._R8P)
               if (self%wall_temperature(i) <= 0._R8P) &
                  call mpih%error_stop(msg=': ['//sname//'].(wall) = no-slip-isothermal needs a positive '// &
                                           'wall_temperature')
            endif
         case default
            call mpih%error_stop(msg=': unknown ['//sname//'].(wall) "'//trim(adjustl(buffer))// &
                                     '"; accepted: slip, no-slip, no-slip-isothermal')
         endselect
         ! issue #178 0.3 (C-8): any other value applied no inversion, silently
         if (self%bc_type(i) /= BCS_VISCOUS .and. self%bc_type(i) /= BCS_EULER .and. self%bc_type(i) /= BCS_ISOTHERMAL) &
            call mpih%error_stop(msg=': unknown ['//sname//'].(bc_type) '//trim(str(self%bc_type(i), .true.))// &
                                     '; accepted: 1 (viscous: the momentum negated), 2 (Euler: its normal part reflected)')
         select case(trim(adjustl(inside)))
         case('solid')
            self%inside_fluid(i) = .false.
         case('fluid')
            self%inside_fluid(i) = .true.
         case default
            call mpih%error_stop(msg=': unknown ['//sname//'].(inside) "'//trim(adjustl(inside))//'"; accepted: solid, fluid')
         endselect
         do c=1, len(self%definition(i)) ! blank the control characters (a CR of a Windows input)
            if (iachar(self%definition(i)(c:c)) < 32) self%definition(i)(c:c) = ' '
         enddo
         select case(trim(adjustl(self%definition(i))))
         case(trim(IB_ANALYTICAL_SPHERE))
            call ini_get(file_parameters, sname, 'sphere_center_x', self%sphere(i)%center(1))
            call ini_get(file_parameters, sname, 'sphere_center_y', self%sphere(i)%center(2))
            call ini_get(file_parameters, sname, 'sphere_center_z', self%sphere(i)%center(3))
            call ini_get(file_parameters, sname, 'sphere_radius', self%sphere(i)%radius)
            call ini_check()
         case(trim(IB_ANALYTICAL_CIRCLE))
            call ini_get(file_parameters, sname, 'circle_center_x', self%sphere(i)%center(1))
            call ini_get(file_parameters, sname, 'circle_center_y', self%sphere(i)%center(2))
            call ini_get(file_parameters, sname, 'circle_center_z', self%sphere(i)%center(3))
            call ini_get(file_parameters, sname, 'circle_radius', self%sphere(i)%radius)
            call ini_get(file_parameters, sname, 'circle_axis', self%sphere(i)%axis)
            call ini_check()
            call check_axis(axis=self%sphere(i)%axis, option='circle_axis')
         case(trim(IB_ANALYTICAL_RECTANGLE))
            call ini_get(file_parameters, sname, 'rectangle_center_x', self%rectangle(i)%center(1))
            call ini_get(file_parameters, sname, 'rectangle_center_y', self%rectangle(i)%center(2))
            call ini_get(file_parameters, sname, 'rectangle_center_z', self%rectangle(i)%center(3))
            call ini_get(file_parameters, sname, 'rectangle_edge_1', self%rectangle(i)%edge(1))
            call ini_get(file_parameters, sname, 'rectangle_edge_2', self%rectangle(i)%edge(2))
            call ini_get(file_parameters, sname, 'rectangle_axis', self%rectangle(i)%axis)
            call ini_check()
            call check_axis(axis=self%rectangle(i)%axis, option='rectangle_axis')
         case(trim(IB_STL), trim(IB_CURVE))
            ! a FOSSIL solid's inside is its file's orientation (closed volume, counter-clockwise curve)
            if (self%inside_fluid(i)) call mpih%error_stop(msg=': ['//sname//'].(inside) = fluid is accepted only for '// &
                                                           'the analytic solids; orient the FOSSIL geometry instead')
            call load_fossil(fossil=self%fossil(i), definition=trim(adjustl(self%definition(i))))
         case default ! issue #57: compute_phi has no case for any other definition, so the solid got no phi, silently
            call mpih%error_stop(msg=': unknown ['//sname//'].(definition) "'//trim(adjustl(self%definition(i)))// &
                                     '"; accepted: '//trim(IB_ANALYTICAL_SPHERE)//', '//trim(IB_ANALYTICAL_CIRCLE)//', '// &
                                     trim(IB_ANALYTICAL_RECTANGLE)//', '//trim(IB_STL)//', '//trim(IB_CURVE)// &
                                     ' (an OFF surface: convert it to STL)')
         endselect
      enddo
   endif
   call ini_check() ! report every option of this parser that failed to load (#80 P2)
   contains
      subroutine load_fossil(fossil, definition)
      !< Read the keys of a FOSSIL solid and load its geometry (issue #170); stop on a file that cannot be used.
      type(fossil_solid_object), intent(inout) :: fossil     !< FOSSIL solid.
      character(*),              intent(in)    :: definition !< IB_STL or IB_CURVE.
      character(1)                             :: axis       !< Curve normal axis.
      logical                                  :: exists     !< The file exists.
      integer(I4P)                             :: st         !< Load status.

      call ini_get(file_parameters, sname, 'file', fossil%file)
      call ini_get(file_parameters, sname, 'scale', fossil%scale, default=1._R8P)
      call ini_get(file_parameters, sname, 'translate_x', fossil%translate(1), default=0._R8P)
      call ini_get(file_parameters, sname, 'translate_y', fossil%translate(2), default=0._R8P)
      call ini_get(file_parameters, sname, 'translate_z', fossil%translate(3), default=0._R8P)
      call ini_get(file_parameters, sname, 'loads', fossil%loads, default=.false.)
      call ini_get(file_parameters, sname, 'loads_p_ref', fossil%loads_p_ref, default=0._R8P)
      if (definition == trim(IB_CURVE)) then
         call ini_get(file_parameters, sname, 'normal_axis', axis, default='z')
         call check_axis(axis=axis, option='normal_axis')
         fossil%normal_axis = index('xyz', axis)
      endif
      call ini_check()
      if (.not. (fossil%scale > 0._R8P)) &
         call mpih%error_stop(msg=': ['//sname//'].(scale) must be positive, got '//trim(str(fossil%scale)))
      inquire(file=trim(fossil%file), exist=exists)
      if (.not. exists) call mpih%error_stop(msg=': ['//sname//'].(file) "'//trim(fossil%file)//'" not found')
      if (definition == trim(IB_STL)) then
         call fossil%surface%load_from_file(file_name=trim(fossil%file), guess_format=.true., status=st)
         if (st /= 0) call mpih%error_stop(msg=': ['//sname//'] cannot load the STL "'//trim(fossil%file)//'", status '// &
                                               trim(str(st)))
         if (.not. (fossil%surface%is_watertight() .and. fossil%surface%is_manifold() .and. &
                    fossil%surface%is_volume())) &
            call mpih%error_stop(msg=': ['//sname//'] the STL "'//trim(fossil%file)//'" is not a closed volume '// &
                                     '(watertight '//merge('T', 'F', fossil%surface%is_watertight())//', manifold '// &
                                     merge('T', 'F', fossil%surface%is_manifold())//', volume '// &
                                     merge('T', 'F', fossil%surface%is_volume())//'): its inside is undefined')
      else
         call fossil%curve%load_from_file(file_name=trim(fossil%file), normal_axis=fossil%normal_axis, status=st)
         if (st /= 0) call mpih%error_stop(msg=': ['//sname//'] cannot load the curve "'//trim(fossil%file)// &
                                               '", status '//trim(str(st)))
         st = fossil%curve%check_validity(check_self_intersections=.true.)
         if (st /= CURVE_VALID) &
            call mpih%error_stop(msg=': ['//sname//'] the curve "'//trim(fossil%file)//'" is not a valid solid '// &
                                     '(FOSSIL CURVE_* defect '//trim(str(st))//': closed, counter-clockwise loops '// &
                                     'with the solid on their left, no self-intersection)')
      endif
      endsubroutine load_fossil

      subroutine check_axis(axis, option)
      !< Stop on an axis the phi kernels do not select: they would leave the solid without phi (issue #57).
      character(*), intent(in) :: axis   !< Axis value.
      character(*), intent(in) :: option !< Option name, for the message.

      select case(axis)
      case('x', 'y', 'z')
         continue
      case default
         call mpih%error_stop(msg=': unknown ['//sname//'].('//option//') "'//trim(axis)//'"; accepted: x, y, z')
      endselect
      endsubroutine check_axis
   endsubroutine load_from_file

   subroutine check_fossil_dimensions(self, grid)
   !< Stop on a FOSSIL solid that does not fit the grid (issue #170): an STL needs a 3-D grid (no null axis), a curve a
   !< 2-D grid (one null axis) whose null axis is the curve's normal axis.
   class(ib_object),  intent(in) :: self  !< IB.
   type(grid_object), intent(in) :: grid  !< Grid.
   character(:), allocatable     :: sname !< Section name.
   integer(I4P)                  :: s     !< Counter.

   do s=1, self%solids_number
      sname = INI_SECTION_NAME//'_'//trim(str(s,.true.))
      select case(trim(adjustl(self%definition(s))))
      case(trim(IB_STL))
         if (any(grid%null_xyz)) &
            call mpih%error_stop(msg=': ['//sname//'] definition = stl needs a 3-D grid, this one has a null axis; '// &
                                     'a 2-D solid is a FOSSIL curve (definition = curve)')
      case(trim(IB_CURVE))
         if (count(grid%null_xyz) /= 1) &
            call mpih%error_stop(msg=': ['//sname//'] definition = curve needs a 2-D grid (exactly one null axis), '// &
                                     'this one has '//trim(str(count(grid%null_xyz)))//'; a 3-D solid is an STL '// &
                                     '(definition = stl)')
         if (.not. grid%null_xyz(self%fossil(s)%normal_axis)) &
            call mpih%error_stop(msg=': ['//sname//'].(normal_axis) = '// &
                                     'xyz'(self%fossil(s)%normal_axis:self%fossil(s)%normal_axis)// &
                                     ' is not the grid''s null axis: the curve must lie in the plane of the 2-D grid')
      endselect
   enddo
   endsubroutine check_fossil_dimensions

   elemental function is_fossil(self, solid) result(yes)
   !< True if solid `solid` is a FOSSIL solid (stl or curve).
   class(ib_object), intent(in) :: self  !< IB.
   integer(I4P),     intent(in) :: solid !< Solid index.
   logical                      :: yes   !< Result.

   yes = .false.
   if (solid >= 1 .and. solid <= self%solids_number) &
      yes = trim(adjustl(self%definition(solid))) == trim(IB_STL) .or. trim(adjustl(self%definition(solid))) == trim(IB_CURVE)
   endfunction is_fossil

   subroutine fossil_loads(self, field, grid, solid, pressure, p_ref, force, moment, area, wall_p, points, normal, found)
   !< Wall pressure, force and moment of the FOSSIL solid `solid` (issue #170, step 4.3), from the cell pressure.
   !<
   !< The wall is sampled by FOSSIL's load samples of order 1 (`load_samples_3d/2d`): one point per facet (segment), its
   !< centroid, with the facet's outward normal and area (length) as weight, built once in the body frame. Each rank
   !< interpolates `pressure` (cell centres, ghosts included, the state as saved) at the samples that lie in its blocks,
   !< multilinearly over the fluid cells of the stencil only (phi <= 0), the weights renormalised: the committed state
   !< of the solid cells is not the extension (it holds what they started with), so the wall value is extrapolated from
   !< the fluid side, constant along the normal (an inviscid wall: dp/dn = rho u_t^2 kappa, O(h) here). A stencil with
   !< no fluid cell gives nothing. A sample on a face shared by blocks is averaged over them; one in no block (outside the domain, e.g. the
   !< part of a body beyond a symmetry plane, decision D5) is not `found` and carries no load. The samples' gauge
   !< pressure `p - p_ref` (zero where not found) goes to FOSSIL's `integrate_loads`: force `F = -sum w (p - p_ref) n`,
   !< moment about the world origin, wetted area of the found samples; mapped to the world frame (scale^(d-1) for the
   !< force and the area, scale^d for the moment; a curve's (u, v) plane on its axes, per unit depth, its moment along the
   !< normal axis). Collective: every rank returns the same values.
   class(ib_object),       intent(inout) :: self                   !< IB.
   type(field_object),     intent(in)    :: field                  !< Field (realm component).
   type(grid_object),      intent(in)    :: grid                   !< Grid (realm component).
   integer(I4P),           intent(in)    :: solid                  !< Solid index (a FOSSIL solid).
   real(R8P),              intent(in)    :: pressure(1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:) !< Cell pressure.
   real(R8P),              intent(in)    :: p_ref                  !< Reference pressure of the gauge.
   real(R8P),              intent(out)   :: force(3)               !< Force, world frame.
   real(R8P),              intent(out)   :: moment(3)              !< Moment about the world origin.
   real(R8P),              intent(out)   :: area                   !< Wetted area (length per unit depth) of the found samples.
   real(R8P), allocatable, intent(out)   :: wall_p(:)              !< Pressure at the samples [n] (0 where not found).
   real(R8P), allocatable, intent(out)   :: points(:,:)            !< Sample points, world frame [3, n].
   real(R8P), allocatable, intent(out)   :: normal(:,:)            !< Outward unit normals, world frame [3, n].
   logical,   allocatable, intent(out)   :: found(:)               !< The sample lies in the domain.
   real(R8P), allocatable                :: acc(:,:)               !< Sum of the interpolated values, count [2, n].
   real(R8P), allocatable                :: gauge(:)               !< Gauge pressure at the samples.
   real(R8P)                             :: lo(3), hi(3), d(3), t(3), w, m2, f2(2), xb(3) !< Block box, spacing, weights.
   real(R8P)                             :: wc, wsum               !< Weight of a fluid cell, their sum.
   integer(I4P)                          :: c0(3), c(3), nn(3), dims, ax(2), n, s, b, a, i, j, k !< Cells, counters.
   logical                               :: active(3)              !< Non-null axes.

   associate(fs=>self%fossil(solid), ngc=>grid%ngc)
   dims = merge(2_I4P, 3_I4P, trim(adjustl(self%definition(solid))) == trim(IB_CURVE))
   if (fs%samples%n == 0_I4P) then
      if (dims == 3_I4P) then
         call load_samples_3d(fs%surface, samples=fs%samples, order=1_I4P)
      else
         call load_samples_2d(fs%curve, samples=fs%samples, order=1_I4P)
      endif
   endif
   n = fs%samples%n
   allocate(points(3,n), normal(3,n), found(n), wall_p(n), acc(2,n), gauge(n))
   points = 0._R8P ; normal = 0._R8P
   if (dims == 3_I4P) then
      do s=1, n
         points(:,s) = fs%translate + fs%scale * fs%samples%points(:,s)
         normal(:,s) = fs%samples%normal(:,s)
      enddo
   else
      ax = PLANE_AXES(:,fs%normal_axis)
      do s=1, n
         points(ax,s) = fs%translate(ax) + fs%scale * fs%samples%points(:,s)
         normal(ax,s) = fs%samples%normal(:,s)
      enddo
   endif
   active = .not. grid%null_xyz
   nn = [grid%ni, grid%nj, grid%nk]
   ! each rank: multilinear interpolation of the cell pressure at the samples inside its blocks (box of the cells)
   acc = 0._R8P
   do b=1, field%blocks_number
      lo = [field%x_cell(1,b), field%y_cell(1,b), field%z_cell(1,b)]
      d  = [field%x_cell(2,b) - field%x_cell(1,b), field%y_cell(2,b) - field%y_cell(1,b), &
            field%z_cell(2,b) - field%z_cell(1,b)]
      hi = [field%x_cell(grid%ni,b), field%y_cell(grid%nj,b), field%z_cell(grid%nk,b)] + 0.5_R8P * d
      lo = lo - 0.5_R8P * d
      do s=1, n
         if (any(active .and. (points(:,s) < lo .or. points(:,s) > hi))) cycle
         c0 = 1_I4P ; t = 0._R8P
         do a=1, 3
            if (.not. active(a)) cycle
            xb(a) = (points(a,s) - (lo(a) + 0.5_R8P * d(a))) / d(a)          ! in cells from the first cell centre
            c0(a) = min(max(floor(xb(a)) + 1_I4P, 1_I4P - ngc), nn(a) + ngc - 1_I4P)
            t(a) = xb(a) - real(c0(a) - 1_I4P, R8P)
         enddo
         w = 0._R8P
         wsum = 0._R8P
         do k=0, merge(1, 0, active(3))
            do j=0, merge(1, 0, active(2))
               do i=0, merge(1, 0, active(1))
                  c = c0 + [i, j, k]
                  if (self%phi(solid,c(1),c(2),c(3),b) > 0._R8P) cycle ! a solid cell: not the flow
                  wc = merge(t(1), 1._R8P - t(1), i == 1) * merge(t(2), 1._R8P - t(2), j == 1) * &
                       merge(t(3), 1._R8P - t(3), k == 1)
                  w = w + pressure(c(1),c(2),c(3),b) * wc
                  wsum = wsum + wc
               enddo
            enddo
         enddo
         if (.not. (wsum > 0._R8P)) cycle
         acc(1,s) = acc(1,s) + w / wsum
         acc(2,s) = acc(2,s) + 1._R8P
      enddo
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, acc, size(acc), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   found = acc(2,:) > 0._R8P
   wall_p = 0._R8P
   where (found) wall_p = acc(1,:) / acc(2,:)
   gauge = merge(wall_p - p_ref, 0._R8P, found)
   ! FOSSIL's sums in the body frame, about the world origin mapped there; then to the world frame
   force = 0._R8P ; moment = 0._R8P
   if (dims == 3_I4P) then
      call integrate_loads(fs%samples, force, moment, pressure=gauge, about=-fs%translate / fs%scale)
      force = force * fs%scale**2
      moment = moment * fs%scale**3
      area = sum(fs%samples%weight, mask=found) * fs%scale**2
   else
      call integrate_loads(fs%samples, f2, m2, pressure=gauge, about=-fs%translate(ax) / fs%scale)
      force(ax) = f2 * fs%scale
      moment(fs%normal_axis) = m2 * fs%scale**2
      area = sum(fs%samples%weight, mask=found) * fs%scale
   endif
   endassociate
   endsubroutine fossil_loads

   subroutine mark_fossil(self, field, grid, solid, band, feature_band, feature_angle, near)
   !< Blocks near the wall or a sharp feature of the FOSSIL solid `solid` (issue #170, step 2.4): the AMR marker's vote.
   !<
   !< A block's box is that of its cell centres, ghosts included (the cells the solid marker on phi reads). `near(b)` is
   !< true when FOSSIL finds the wall within `band` of the box (`box_classify_many`: cut, or near with radius `band`;
   !< band 0: the blocks the wall cuts, a superset of those where phi changes sign) or, with `feature_band > 0`, a
   !< sharp feature within `feature_band` (the box inflated by it touches a feature edge of an STL, `box_feature_many`,
   !< whose dihedral angle exceeds `feature_angle`, or contains a corner of a curve turning by more, `feature_corners`).
   !< No phi is read: the vote holds at every regrid. The features are built once per angle.
   class(ib_object),   intent(inout)      :: self          !< IB.
   type(field_object), intent(in)         :: field         !< Field (realm component).
   type(grid_object),  intent(in), target :: grid          !< Grid (realm component).
   integer(I4P),       intent(in)         :: solid         !< Solid index (a FOSSIL solid).
   real(R8P),          intent(in)         :: band          !< Wall band, world frame.
   real(R8P),          intent(in)         :: feature_band  !< Feature band, world frame (0: no feature marking).
   real(R8P),          intent(in)         :: feature_angle !< Sharp-feature threshold, degrees.
   logical,            intent(out)        :: near(:)       !< Marked blocks [blocks in use].
   real(R8P),    allocatable              :: lo(:,:), hi(:,:) !< Block boxes, body frame.
   integer(I4P), allocatable              :: codes(:)      !< Box classes.
   integer(I4P), allocatable              :: cv(:)         !< Curve corner vertices.
   logical,      allocatable              :: touched(:)    !< Boxes touching a feature edge.
   real(R8P)                              :: x3(3)         !< Work.
   integer(I4P)                           :: ax(2), na, nbu, b, c !< Plane axes, axes queried, blocks, counters.

   nbu = field%blocks_number
   near = .false.
   if (nbu < 1) return
   associate(fs=>self%fossil(solid), ngc=>grid%ngc, ni=>grid%ni, nj=>grid%nj, nk=>grid%nk)
   if (trim(adjustl(self%definition(solid))) == trim(IB_CURVE)) then
      na = 2 ; ax = PLANE_AXES(:,fs%normal_axis)
   else
      na = 3 ; ax = [1_I4P, 2_I4P]
   endif
   allocate(lo(na,nbu), hi(na,nbu), codes(nbu))
   do b=1, nbu
      x3 = ([field%x_cell(1-ngc,b), field%y_cell(1-ngc,b), field%z_cell(1-ngc,b)] - fs%translate) / fs%scale
      if (na == 3) then ; lo(:,b) = x3 ; else ; lo(:,b) = x3(ax) ; endif
      x3 = ([field%x_cell(ni+ngc,b), field%y_cell(nj+ngc,b), field%z_cell(nk+ngc,b)] - fs%translate) / fs%scale
      if (na == 3) then ; hi(:,b) = x3 ; else ; hi(:,b) = x3(ax) ; endif
   enddo
   if (na == 3) then
      call fs%surface%box_classify_many(lo=lo, hi=hi, codes=codes, radius=band/fs%scale)
   else
      call fs%curve%box_classify_many(lo=lo, hi=hi, codes=codes, radius=band/fs%scale)
   endif
   near = codes(1:nbu) == BOX_CUT .or. codes(1:nbu) == BOX_NEAR
   if (feature_band > 0._R8P) then
      if (fs%features_angle /= feature_angle) then
         if (na == 3) then
            call fs%surface%build_features(angle=feature_angle)
         else
            call fs%curve%feature_corners(corners=cv, angle=feature_angle)
            if (allocated(fs%corners)) deallocate(fs%corners)
            allocate(fs%corners(2,size(cv)))
            do c=1, size(cv)
               fs%corners(:,c) = fs%curve%get_vertex(cv(c))
            enddo
         endif
         fs%features_angle = feature_angle
      endif
      lo = lo - feature_band / fs%scale
      hi = hi + feature_band / fs%scale
      if (na == 3) then
         allocate(touched(nbu))
         call fs%surface%box_feature_many(lo=lo, hi=hi, touched=touched)
         near = near .or. touched
      else
         do b=1, nbu
            do c=1, size(fs%corners, dim=2)
               if (all(fs%corners(:,c) >= lo(:,b) .and. fs%corners(:,c) <= hi(:,b))) near(b) = .true.
            enddo
         enddo
      endif
   endif
   endassociate
   endsubroutine mark_fossil

   subroutine wall_points(self, solid, x, foot, normal, distance, feature, found)
   !< Return the wall points of solid `solid` for the points `x(3, n)` (issue #178 1.1): the foot point (the closest wall
   !< point), the unit normal into the solid (the gradient of phi), the distance and a feature flag (0 smooth, 1 an edge
   !< or a corner: of a rectangle, or a facet edge or vertex of a FOSSIL surface), with `found = .false.` where the foot
   !< point is not unique (a medial axis). FOSSIL reports a point as ambiguous when a second facet (segment) is within a
   !< relative 1e-6 of its distance; inside a faceted body that is every point near the bisector of a convex edge, where
   !< either foot is a closest wall point: when the directions to its two feet are within 120 degrees such a point is
   !< accepted, with `feature = 1` (issue #178 3.2), and takes the edge point along the bisector of the two directions
   !< and the bisector as its normal (`convex_edge_foot`, 3.4: FOSSIL's own foot depends on the facet order, so mirror
   !< images got feet on different sides). Feet in opposed
   !< directions (a thin solid, both faces at the same distance) stay `found = .false.`. Exact for the analytic solids (`adam_ib_geometry_library`); for the FOSSIL
   !< solids FOSSIL's closest point on the facets (`query_many`, body frame mapped back), whose wall position converges
   !< as O(l^2) in the facet size and the normal as O(l). `inside = fluid` solids are handled by both paths.
   class(ib_object), intent(in)  :: self             !< IB.
   integer(I4P),     intent(in)  :: solid            !< Solid index.
   real(R8P),        intent(in)  :: x(:,:)           !< Points [3, n].
   real(R8P),        intent(out) :: foot(:,:)        !< Foot points [3, n].
   real(R8P),        intent(out) :: normal(:,:)      !< Unit normals into the solid [3, n].
   real(R8P),        intent(out) :: distance(:)      !< Distances from the wall [n].
   integer(I4P),     intent(out) :: feature(:)       !< 0 smooth, 1 edge or corner [n].
   logical,          intent(out) :: found(:)         !< The foot point is unique [n].
   logical                       :: inside_fluid     !< The solid is the outside of its primitive.
   type(vector_R8P), allocatable :: p(:)             !< STL query points (body frame).
   real(R8P),        allocatable :: uv(:,:), d(:), nb(:,:), fb(:,:) !< Curve points, distances, normals, feet (body).
   integer(I4P),     allocatable :: feat(:)          !< FOSSIL feature codes.
   logical,          allocatable :: amb(:)           !< FOSSIL ambiguous feet.
   real(R8P),        allocatable :: f2(:,:)          !< FOSSIL second feet (body frame).
   integer(I4P)                  :: n, i, axis, ax(2) !< Points, counter, axes.
   real(R8P)                     :: ta(3), tb(3)     !< Directions to the two tied feet (body frame).
   real(R8P)                     :: off(3), nn(3), dd !< Tied foot offset, normal, distance (body frame).

   n = size(x, dim=2)
   inside_fluid = .false.
   if (allocated(self%inside_fluid)) inside_fluid = self%inside_fluid(solid)
   select case(trim(adjustl(self%definition(solid))))
   case(trim(IB_ANALYTICAL_SPHERE))
      do i=1, n
         call wall_point_sphere(center=self%sphere(solid)%center, radius=self%sphere(solid)%radius, &
                                inside_fluid=inside_fluid, x=x(:,i), foot=foot(:,i), normal=normal(:,i), &
                                distance=distance(i), feature=feature(i), found=found(i))
      enddo
   case(trim(IB_ANALYTICAL_CIRCLE))
      axis = index('xyz', self%sphere(solid)%axis)
      do i=1, n
         call wall_point_circle(center=self%sphere(solid)%center, radius=self%sphere(solid)%radius, axis=axis, &
                                inside_fluid=inside_fluid, x=x(:,i), foot=foot(:,i), normal=normal(:,i), &
                                distance=distance(i), feature=feature(i), found=found(i))
      enddo
   case(trim(IB_ANALYTICAL_RECTANGLE))
      axis = index('xyz', self%rectangle(solid)%axis)
      do i=1, n
         call wall_point_rectangle(center=self%rectangle(solid)%center, edge=self%rectangle(solid)%edge, axis=axis, &
                                   inside_fluid=inside_fluid, x=x(:,i), foot=foot(:,i), normal=normal(:,i), &
                                   distance=distance(i), feature=feature(i), found=found(i))
      enddo
   case(trim(IB_STL))
      associate(fs=>self%fossil(solid))
      allocate(p(n), d(n), nb(3,n), fb(3,n), feat(n), amb(n), f2(3,n))
      do i=1, n
         p(i)%x = (x(1,i) - fs%translate(1)) / fs%scale
         p(i)%y = (x(2,i) - fs%translate(2)) / fs%scale
         p(i)%z = (x(3,i) - fs%translate(3)) / fs%scale
      enddo
      call fs%surface%query_many(points=p, distances=d, closest_points=fb, normals=nb, features=feat, ambiguous=amb, &
                                 second_foot_points=f2, is_signed=.true., sign_algorithm=SIGN_PSEUDO_NORMAL)
      do i=1, n ! FOSSIL: outward normals, negative inside; the normal here points into the solid
         foot(:,i) = fs%scale * fb(:,i) + fs%translate
         normal(:,i) = -nb(:,i) / max(norm2(nb(:,i)), tiny(1._R8P))
         distance(i) = fs%scale * abs(d(i))
         feature(i) = merge(0_I4P, 1_I4P, feat(i) == FEATURE_FACE)
         found(i) = .not.amb(i)
         if (amb(i)) then ! a convex edge's bisector, not a thin solid: the edge point along it (issue #178 3.2, 3.4)
            ta = fb(:,i) - [p(i)%x, p(i)%y, p(i)%z] ; tb = f2(:,i) - [p(i)%x, p(i)%y, p(i)%z]
            found(i) = convex_edge_tie(a=ta, b=tb)
            if (found(i)) then
               feature(i) = 1_I4P
               if (norm2(ta) > 0._R8P .and. norm2(tb) > 0._R8P) then
                  call convex_edge_foot(a=ta, b=tb, nref=normal(:,i), offset=off, normal=normal(:,i), distance=dd)
                  foot(:,i) = x(:,i) + fs%scale * off
                  distance(i) = fs%scale * dd
               endif
            endif
         endif
      enddo
      endassociate
   case(trim(IB_CURVE))
      associate(fs=>self%fossil(solid))
      ax = PLANE_AXES(:,fs%normal_axis)
      allocate(uv(2,n), d(n), nb(2,n), fb(2,n), feat(n), amb(n), f2(2,n))
      do i=1, n
         uv(:,i) = (x(ax,i) - fs%translate(ax)) / fs%scale
      enddo
      call fs%curve%query_many(points=uv, distances=d, closest_points=fb, normals=nb, vertices=feat, ambiguous=amb, &
                               second_foot_points=f2, is_signed=.true., sign_algorithm=SIGN_PSEUDO_NORMAL)
      do i=1, n
         foot(:,i) = x(:,i)
         foot(ax,i) = fs%scale * fb(:,i) + fs%translate(ax)
         normal(:,i) = 0._R8P
         normal(ax,i) = -nb(:,i) / max(norm2(nb(:,i)), tiny(1._R8P))
         distance(i) = fs%scale * abs(d(i))
         feature(i) = merge(0_I4P, 1_I4P, feat(i) == 0_I4P) ! the closest vertex, 0 inside a segment
         found(i) = .not.amb(i)
         if (amb(i)) then ! a convex vertex's bisector, not a thin solid: the vertex along it (issue #178 3.2, 3.4)
            ta = [fb(:,i) - uv(:,i), 0._R8P] ; tb = [f2(:,i) - uv(:,i), 0._R8P]
            found(i) = convex_edge_tie(a=ta, b=tb)
            if (found(i)) then
               feature(i) = 1_I4P
               if (norm2(ta) > 0._R8P .and. norm2(tb) > 0._R8P) then
                  call convex_edge_foot(a=ta, b=tb, nref=[normal(ax,i), 0._R8P], offset=off, normal=nn, distance=dd)
                  foot(ax,i) = x(ax,i) + fs%scale * off(1:2)
                  normal(ax,i) = nn(1:2)
                  distance(i) = fs%scale * dd
               endif
            endif
         endif
      enddo
      endassociate
   endselect
   endsubroutine wall_points

   subroutine fluid_fractions(self, field, grid, blocks_number, frac, exact)
   !< The fluid fraction of every interior cell (issue #178 5.1): 1 minus the measure of the solids inside the cell over
   !< the cell's (over the non-null axes), from `adam_ib_fractions_library`: exact for the analytic circles and
   !< rectangles and the FOSSIL curves (closed loops), a Gauss-Legendre quadrature of exact slices for the spheres (about
   !< 1e-10 of a cell), the disc at the cell's centre for a sphere on a grid with one null axis. The FOSSIL surfaces have
   !< no exact fractions yet (polyhedral clipping, #178 5.1, open): their cells take 0 or 1 from the sign of phi and
   !< `exact` is false. The solids must not overlap in a cell.
   class(ib_object),   intent(in)  :: self              !< IB.
   type(field_object), intent(in)  :: field             !< Field.
   type(grid_object),  intent(in)  :: grid              !< Grid.
   integer(I4P),       intent(in)  :: blocks_number     !< Blocks in use.
   real(R8P),          intent(out) :: frac(1:,1:,1:,1:) !< Fluid fractions [ni, nj, nk, blocks_number].
   logical,            intent(out) :: exact             !< Every fraction exact (up to the sphere's quadrature).
   real(R8P)                       :: lo(3), hi(3), xc(3), cell, solid, m, rr !< Cell box, centre, measures, radius.
   integer(I4P)                    :: b, i, j, k, s, a, l, ax(2), nn         !< Counters, axes.
   integer(I4P)                    :: f1, f2, nl, nc                         !< Loop range, loops, closed loops.
   type :: loops_t
      real(R8P),    allocatable :: uv(:,:)            !< Vertices (body frame) of the closed loops [2, n].
      integer(I4P), allocatable :: first(:), last(:)  !< Range of each closed loop in uv.
   endtype loops_t
   type(loops_t), allocatable      :: loops(:)                               !< Closed loops of the FOSSIL curves.

   allocate(loops(self%solids_number))
   do s=1, self%solids_number ! the closed loops of the curves, once
      allocate(loops(s)%uv(2,0), loops(s)%first(0), loops(s)%last(0))
      if (trim(adjustl(self%definition(s))) /= trim(IB_CURVE)) cycle
      associate(cv=>self%fossil(s)%curve)
      nl = cv%get_loops_number()
      nc = 0
      do l=1, nl
         if (.not.cv%is_loop_closed(l)) cycle
         call cv%get_loop_range(l, f1, f2)
         loops(s)%first = [loops(s)%first, size(loops(s)%uv, dim=2) + 1]
         do i=f1, f2
            loops(s)%uv = reshape([reshape(loops(s)%uv, [2*size(loops(s)%uv, dim=2)]), cv%get_vertex(i)], &
                                  [2, size(loops(s)%uv, dim=2) + 1])
         enddo
         loops(s)%last = [loops(s)%last, size(loops(s)%uv, dim=2)]
         nc = nc + 1
      enddo
      endassociate
   enddo
   exact = .true.
   do s=1, self%solids_number
      if (trim(adjustl(self%definition(s))) == trim(IB_STL)) exact = .false.
      if (trim(adjustl(self%definition(s))) == trim(IB_ANALYTICAL_SPHERE) .and. count(grid%null_xyz) > 1) exact = .false.
   enddo
   do b=1, blocks_number
      do k=1, grid%nk
         do j=1, grid%nj
            do i=1, grid%ni
               xc = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
               lo = xc - 0.5_R8P * field%dxyz(:,b) ; hi = xc + 0.5_R8P * field%dxyz(:,b)
               cell = product(field%dxyz(:,b), mask=.not.grid%null_xyz)
               solid = 0._R8P
               do s=1, self%solids_number
                  select case(trim(adjustl(self%definition(s))))
                  case(trim(IB_ANALYTICAL_CIRCLE), trim(IB_ANALYTICAL_RECTANGLE))
                     if (trim(adjustl(self%definition(s))) == trim(IB_ANALYTICAL_CIRCLE)) then
                        a = index('xyz', self%sphere(s)%axis)
                     else
                        a = index('xyz', self%rectangle(s)%axis)
                     endif
                     ax = pack([1_I4P, 2_I4P, 3_I4P], [1_I4P, 2_I4P, 3_I4P] /= a)
                     if (trim(adjustl(self%definition(s))) == trim(IB_ANALYTICAL_CIRCLE)) then
                        m = disc_rect_area(c=self%sphere(s)%center(ax), r=self%sphere(s)%radius, lo=lo(ax), hi=hi(ax))
                     else
                        m = rect_rect_area(c=self%rectangle(s)%center(ax), e=self%rectangle(s)%edge, lo=lo(ax), hi=hi(ax))
                     endif
                     if (.not.grid%null_xyz(a)) m = m * (hi(a) - lo(a))
                  case(trim(IB_ANALYTICAL_SPHERE))
                     nn = count(grid%null_xyz)
                     if (nn == 0) then
                        m = ball_box_volume(c=self%sphere(s)%center, r=self%sphere(s)%radius, lo=lo, hi=hi)
                     elseif (nn == 1) then
                        a = findloc(grid%null_xyz, .true., dim=1)
                        ax = pack([1_I4P, 2_I4P, 3_I4P], [1_I4P, 2_I4P, 3_I4P] /= a)
                        rr = self%sphere(s)%radius**2 - (xc(a) - self%sphere(s)%center(a))**2
                        m = 0._R8P
                        if (rr > 0._R8P) m = disc_rect_area(c=self%sphere(s)%center(ax), r=sqrt(rr), lo=lo(ax), hi=hi(ax))
                     else
                        m = merge(cell, 0._R8P, self%phi(s,i,j,k,b) > 0._R8P)
                     endif
                  case(trim(IB_CURVE))
                     associate(fs=>self%fossil(s))
                     ax = PLANE_AXES(:,fs%normal_axis)
                     m = 0._R8P
                     do l=1, size(loops(s)%first)
                        m = m + polygon_rect_area(u=loops(s)%uv(1,loops(s)%first(l):loops(s)%last(l)), &
                                                  v=loops(s)%uv(2,loops(s)%first(l):loops(s)%last(l)), &
                                                  lo=(lo(ax) - fs%translate(ax)) / fs%scale,            &
                                                  hi=(hi(ax) - fs%translate(ax)) / fs%scale)
                     enddo
                     m = abs(m) * fs%scale**2
                     if (.not.grid%null_xyz(fs%normal_axis)) m = m * (hi(fs%normal_axis) - lo(fs%normal_axis))
                     endassociate
                  case default ! a FOSSIL surface: the sign of phi (no exact fraction yet)
                     m = merge(cell, 0._R8P, self%phi(s,i,j,k,b) > 0._R8P)
                  endselect
                  if (allocated(self%inside_fluid)) then
                     if (self%inside_fluid(s)) m = cell - m
                  endif
                  solid = solid + m
               enddo
               frac(i,j,k,b) = min(max(1._R8P - solid / cell, 0._R8P), 1._R8P)
            enddo
         enddo
      enddo
   enddo
   endsubroutine fluid_fractions

   subroutine move_phi(self, velocity, s)
   !< Move phi.
   class(ib_object), intent(inout) :: self        !< IB.
   real(R8P),        intent(in)    :: velocity(3) !< Velocity of the movement.
   integer(I4P),     intent(in)    :: s           !< Solid index.

   ! to be implemented
   endsubroutine move_phi

   function sphere_to_array(self, ib) result(array)
   !< Convert analytical sphere class data to array data.
   class(ib_object), intent(in) :: self       !< IB.
   integer(I4P),     intent(in) :: ib         !< Index of IB solid.
   real(R8P)                    :: array(1:4) !< Data array.

   array = [self%sphere(ib)%center(1), self%sphere(ib)%center(2), self%sphere(ib)%center(3), self%sphere(ib)%radius]
   endfunction sphere_to_array

   subroutine evolve_eikonal(self, field, grid, q, dq)
   !< Evolve the eikonal extrapolation one pseudo-time step inside the solids (interior cells).
   !<
   !< Jacobi update, one sweep per solid: every increment is computed from the old state, then all are applied. The
   !< result is independent of the loop order and of the thread count, and equals the FNL twin (`ib_fnl_object`). The
   !< former in-place update read neighbours already updated in the same sweep, which made it order-dependent and,
   !< under OpenMP, a data race. `dq` is an optional work array shaped like `q` (a local one is allocated otherwise).
   !<
   !< The upwind weights are `w_d = 0.9 (|g_d| / D_d) / sum_e (|g_e| / D_e)`, `g` the gradient of phi (or the stored
   !< normal) and `D` the cell spacing: the extension `n . grad q = 0` along the wall normal at pseudo-CFL 0.9 on any cell
   !< shape, with no length in the arithmetic (issue #178 0.3: C-6, the phi differences were not divided by the spacing;
   !< C-4, an absolute 1e-11 was added to the weights' sum). A cell where the gradient vanishes is left unchanged. A cell
   !< inside several solids is extended by one only, its owner (`owner`; C-7).
   class(ib_object),   intent(in)                    :: self                             !< IB.
   type(field_object), intent(in)                    :: field                            !< Field (realm component).
   type(grid_object),  intent(in),           target  :: grid                             !< Grid (realm component).
   real(R8P),          intent(inout)                 :: q(1:,          &
                                                          1-grid%ngc:, &
                                                          1-grid%ngc:, &
                                                          1-grid%ngc:, &
                                                          1:)                            !< Conservative variables.
   real(R8P),          intent(inout), optional, target :: dq(1:,          &
                                                             1-grid%ngc:, &
                                                             1-grid%ngc:, &
                                                             1-grid%ngc:, &
                                                             1:)                         !< Work array.
   real(R8P), allocatable,                   target  :: work(:,:,:,:,:)                  !< Local work array.
   real(R8P), pointer                                :: d(:,:,:,:,:)                     !< Work array in use.
   real(R8P)                                         :: n_phi_x, n_phi_y, n_phi_z, n_phi !< Eikonal directions.
   real(R8P)                                         :: dx, dy, dz                       !< Cell spacing.
   integer(I4P)                                      :: i, j, k, b, s                    !< Counters.
   logical                                           :: use_normal(self%solids_number)   !< Stored normals per solid.

   associate(blocks_number=>field%blocks_number, ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, ngc=>grid%ngc, &
             solids_number=>self%solids_number)
   if (present(dq)) then
      d(1:,1-ngc:,1-ngc:,1-ngc:,1:) => dq
   else
      allocate(work, mold=q)
      d(1:,1-ngc:,1-ngc:,1-ngc:,1:) => work
   endif
   use_normal = .false.
   if (allocated(self%has_normal)) use_normal = self%has_normal
   do s=1, solids_number
      !$omp parallel do collapse(4) default(firstprivate) shared(q,d,self,field)
      do b=1, blocks_number
         do k=1, nk
            do j=1, nj
               do i=1, ni
                  if (self%phi(s,i,j,k,b) > 0._R8P) then
                     d(:,i,j,k,b) = 0._R8P
                     dx = field%dxyz(1,b) ; dy = field%dxyz(2,b) ; dz = field%dxyz(3,b)
                     if (owner(self, i, j, k, b) /= s) cycle
                     if (use_normal(s)) then ! FOSSIL solid: the exact wall normal (issue #170, D3)
                        n_phi_x = self%normal(3*s-2,i,j,k,b)
                        n_phi_y = self%normal(3*s-1,i,j,k,b)
                        n_phi_z = self%normal(3*s,i,j,k,b)
                     else
                        n_phi_x = (self%phi(s,i+1,j,k,b) - self%phi(s,i-1,j,k,b)) / dx
                        n_phi_y = (self%phi(s,i,j+1,k,b) - self%phi(s,i,j-1,k,b)) / dy
                        n_phi_z = (self%phi(s,i,j,k+1,b) - self%phi(s,i,j,k-1,b)) / dz
                     endif
                     n_phi = abs(n_phi_x) / dx + abs(n_phi_y) / dy + abs(n_phi_z) / dz
                     if (.not.(n_phi > 0._R8P)) cycle
                     n_phi = 0.9_R8P / n_phi
                     n_phi_x = n_phi_x / dx * n_phi
                     n_phi_y = n_phi_y / dy * n_phi
                     n_phi_z = n_phi_z / dz * n_phi
                     if (n_phi_x > 0._R8P) then
                        d(:,i,j,k,b) = d(:,i,j,k,b) + abs(n_phi_x) * (q(:,i,j,k,b) - q(:,i-1,j,k,b))
                     else
                        d(:,i,j,k,b) = d(:,i,j,k,b) + abs(n_phi_x) * (q(:,i,j,k,b) - q(:,i+1,j,k,b))
                     endif
                     if (n_phi_y > 0._R8P) then
                        d(:,i,j,k,b) = d(:,i,j,k,b) + abs(n_phi_y) * (q(:,i,j,k,b) - q(:,i,j-1,k,b))
                     else
                        d(:,i,j,k,b) = d(:,i,j,k,b) + abs(n_phi_y) * (q(:,i,j,k,b) - q(:,i,j+1,k,b))
                     endif
                     if (n_phi_z > 0._R8P) then
                        d(:,i,j,k,b) = d(:,i,j,k,b) + abs(n_phi_z) * (q(:,i,j,k,b) - q(:,i,j,k-1,b))
                     else
                        d(:,i,j,k,b) = d(:,i,j,k,b) + abs(n_phi_z) * (q(:,i,j,k,b) - q(:,i,j,k+1,b))
                     endif
                  endif
               enddo
            enddo
         enddo
      enddo
      !$omp end parallel do
      !$omp parallel do collapse(4) default(firstprivate) shared(q,d,self)
      do b=1, blocks_number
         do k=1, nk
            do j=1, nj
               do i=1, ni
                  if (self%phi(s,i,j,k,b) > 0._R8P) q(:,i,j,k,b) = q(:,i,j,k,b) - d(:,i,j,k,b)
               enddo
            enddo
         enddo
      enddo
      !$omp end parallel do
   enddo
   endassociate
   endsubroutine evolve_eikonal

   subroutine invert_eikonal(self, field, grid, q)
   !< Invert eikonal equation over q inside IB.
   class(ib_object), intent(in)    :: self                  !< IB.
   type(field_object), intent(in) :: field !< Field (sibling realm component, threaded in).
   type(grid_object),             intent(in), target :: grid !< Grid (sibling realm component, threaded in).
   real(R8P),        intent(inout) ::  q(1:,               &
                                         1-grid%ngc:, &
                                         1-grid%ngc:, &
                                         1-grid%ngc:, &
                                         1:)                !< Conservative variables.
   integer(I4P)                :: i, j, k, b, s             !< Counter.
   real(R8P)                   :: n_phi_x, n_phi_y, n_phi_z !< Distance function normals.
   real(R8P)                   :: n_phi_mod, un_mod         !< Distance abs normal and normal velocity.
   logical                     :: use_normal(self%solids_number) !< Stored normals per solid.

   associate(blocks_number=>field%blocks_number, ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, ngc=>grid%ngc, &
             solids_number=>self%solids_number)
   use_normal = .false.
   if (allocated(self%has_normal)) use_normal = self%has_normal
   !$omp parallel do collapse(4) default(firstprivate) shared(q,self)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1,ni
               solids_loop : do s=1, solids_number
                  ! issue #178 0.3 (C-7): a cell inside several solids is inverted once, by its owner
                  if (self%phi(s,i,j,k,b) > 0._R8P) then
                     if (owner(self, i, j, k, b) /= s) cycle solids_loop
                  endif
                  if     (self%bc_type(s) == BCS_VISCOUS) then
                     if (self%phi(s,i,j,k,b) > 0) then
                        q(2,i,j,k,b) = - q(2,i,j,k,b)
                        q(3,i,j,k,b) = - q(3,i,j,k,b)
                        q(4,i,j,k,b) = - q(4,i,j,k,b)
                     endif
                  elseif (self%bc_type(s) == BCS_EULER  ) then
                     if (self%phi(s,i,j,k,b) > 0) then
                        if (use_normal(s)) then ! FOSSIL solid: the exact wall normal (issue #170, D3)
                           n_phi_x = self%normal(3*s-2,i,j,k,b)
                           n_phi_y = self%normal(3*s-1,i,j,k,b)
                           n_phi_z = self%normal(3*s,i,j,k,b)
                        else
                           n_phi_x = self%phi(s,i+1,j,k,b) - self%phi(s,i-1,j,k,b)
                           n_phi_y = self%phi(s,i,j+1,k,b) - self%phi(s,i,j-1,k,b)
                           n_phi_z = self%phi(s,i,j,k+1,b) - self%phi(s,i,j,k-1,b)
                        endif
                        n_phi_mod = sqrt(n_phi_x**2 + n_phi_y**2 + n_phi_z**2)
                        ! no normal (a capped FOSSIL block, a gradient that vanishes on a medial axis): the cell is left
                        ! as the extension made it; the division made a NaN (issue #170, 2.3)
                        if (n_phi_mod > 0._R8P) then
                           n_phi_x = n_phi_x/n_phi_mod
                           n_phi_y = n_phi_y/n_phi_mod
                           n_phi_z = n_phi_z/n_phi_mod
                           un_mod = q(2,i,j,k,b)*n_phi_x + q(3,i,j,k,b)*n_phi_y + q(4,i,j,k,b)*n_phi_z

                           q(2,i,j,k,b) = q(2,i,j,k,b) - 2*un_mod*n_phi_x
                           q(3,i,j,k,b) = q(3,i,j,k,b) - 2*un_mod*n_phi_y
                           q(4,i,j,k,b) = q(4,i,j,k,b) - 2*un_mod*n_phi_z
                        endif
                     endif
                  endif
               enddo solids_loop
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endassociate
   endsubroutine invert_eikonal

   ! private methods
   pure function owner(self, i, j, k, b) result(s_owner)
   !< Return the solid that owns cell (i, j, k, b) (issue #178 0.3, C-7): the one of largest phi, the lowest index on a
   !< tie; 0 when the cell is in no solid. Only the owner extends and inverts the cell.
   type(ib_object), intent(in) :: self       !< IB.
   integer(I4P),    intent(in) :: i, j, k, b !< Cell.
   integer(I4P)                :: s_owner    !< Owning solid.
   integer(I4P)                :: s          !< Counter.

   s_owner = 0_I4P
   do s=1, self%solids_number
      if (self%phi(s,i,j,k,b) > 0._R8P) then
         if (s_owner == 0_I4P) then
            s_owner = s
         elseif (self%phi(s,i,j,k,b) > self%phi(s_owner,i,j,k,b)) then
            s_owner = s
         endif
      endif
   enddo
   endfunction owner

   subroutine compute_phi_analytical_sphere(self, field, grid, solid, sphere)
   !< Compute distance for analytical sphere solid.
   class(ib_object),               intent(inout) :: self       !< IB.
   type(field_object), intent(in) :: field !< Field (sibling realm component, threaded in).
   type(grid_object),             intent(in), target :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),                   intent(in)    :: solid      !< Solid index.
   type(analytical_sphere_object), intent(in)    :: sphere     !< Analytical sphere solid.
   integer(I4P)                                  :: b, i, j, k !< Counter.

   associate(blocks_number=>field%blocks_number, ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, ngc=>grid%ngc)
   !$omp parallel do collapse(4) default(firstprivate) shared(self)
   do b=1, blocks_number
      do i=1-ngc, ni+ngc
         do j=1-ngc, nj+ngc
            do k=1-ngc, nk+ngc
               self%phi(solid,i,j,k,b) = - (sqrt((field%x_cell(i,b)-sphere%center(1))**2 + &
                                                 (field%y_cell(j,b)-sphere%center(2))**2 + &
                                                 (field%z_cell(k,b)-sphere%center(3))**2) - sphere%radius)
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endassociate
   endsubroutine compute_phi_analytical_sphere

   subroutine compute_phi_analytical_circle(self, field, grid, solid, sphere)
   !< Compute distance function for analytical circle (2D) solid.
   class(ib_object),               intent(inout) :: self       !< IB.
   type(field_object), intent(in) :: field !< Field (sibling realm component, threaded in).
   type(grid_object),             intent(in), target :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),                   intent(in)    :: solid      !< Solid index.
   type(analytical_sphere_object), intent(in)    :: sphere     !< Analytical circle solid.
   integer(I4P)                                  :: b, i, j, k !< Counter.

   associate(blocks_number=>field%blocks_number, ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, ngc=>grid%ngc)
   select case(sphere%axis)
   case('x')
      !$omp parallel do collapse(4) default(firstprivate) shared(self)
      do b=1, blocks_number
         do i=1-ngc, ni+ngc
            do j=1-ngc, nj+ngc
               do k=1-ngc, nk+ngc
                  self%phi(solid,i,j,k,b) = - (sqrt((field%y_cell(j,b)-sphere%center(2))**2 + &
                                                    (field%z_cell(k,b)-sphere%center(3))**2) - sphere%radius)
               enddo
            enddo
         enddo
      enddo
      !$omp end parallel do
   case('y')
      !$omp parallel do collapse(4) default(firstprivate) shared(self)
      do b=1, blocks_number
         do i=1-ngc, ni+ngc
            do j=1-ngc, nj+ngc
               do k=1-ngc, nk+ngc
                  self%phi(solid,i,j,k,b) = - (sqrt((field%x_cell(i,b)-sphere%center(1))**2 + &
                                                    (field%z_cell(k,b)-sphere%center(3))**2) - sphere%radius)
               enddo
            enddo
         enddo
      enddo
      !$omp end parallel do
   case('z')
      !$omp parallel do collapse(4) default(firstprivate) shared(self)
      do b=1, blocks_number
         do i=1-ngc, ni+ngc
            do j=1-ngc, nj+ngc
               do k=1-ngc, nk+ngc
                  self%phi(solid,i,j,k,b) = - (sqrt((field%x_cell(i,b)-sphere%center(1))**2 + &
                                                    (field%y_cell(j,b)-sphere%center(2))**2) - sphere%radius)
               enddo
            enddo
         enddo
      enddo
      !$omp end parallel do
   endselect
   endassociate
   endsubroutine compute_phi_analytical_circle

   subroutine compute_phi_fossil(self, field, grid, solid)
   !< Compute the distance function of a FOSSIL solid (STL or curve, issue #170): exact in a band around the wall, a
   !< signed cap beyond it (decision D4).
   !<
   !< Every block in use is classified by FOSSIL (`box_classify_many`) on its box of cell centres, ghosts included,
   !< inflated by the band radius `r_b = (ngc + n_eikonal + 2) * max cell spacing` of the block:
   !< - a block cut by the wall or within `r_b` of it (`BOX_CUT`, `BOX_NEAR`) gets the exact signed distance to the faceted
   !<   wall on every cell, ghosts included (`query_many`, OpenMP over the points), sign flipped: FOSSIL is negative inside,
   !<   phi positive inside;
   !< - any other block lies wholly on one side, farther than `r_b` from the wall: phi = +r_b inside, -r_b outside.
   !< Every reader of phi needs only its sign there (the RK masks, the solid AMR marker) or reads it only near the wall
   !< (the cut spacing, the eikonal extension, the inversion: within ngc + n_eikonal cells of a fluid cell).
   !< The points are mapped into the body frame, `(x - translate) / scale`, and the distance back, `scale * d`. A curve is
   !< queried on one plane of cells normal to its axis, then copied along the null axis. Points are queried in chunks of
   !< blocks, so the scratch memory is bounded whatever the number of blocks.
   class(ib_object),   intent(inout)      :: self                !< IB.
   type(field_object), intent(in)         :: field               !< Field (realm component).
   type(grid_object),  intent(in), target :: grid                !< Grid (realm component).
   integer(I4P),       intent(in)         :: solid               !< Solid index.
   integer(I4P), parameter                :: CHUNK_BLOCKS=64_I4P !< Blocks per query chunk.
   real(R8P),    allocatable              :: lo(:,:), hi(:,:)    !< Block boxes, body frame.
   real(R8P),    allocatable              :: radius(:)           !< Band radius of each block, world frame.
   integer(I4P), allocatable              :: codes(:), group(:)  !< Box classes, blocks of one radius.
   integer(I4P), allocatable              :: gcodes(:)           !< Box classes of a group.
   integer(I4P), allocatable              :: near(:)             !< Blocks cut or near the wall.
   real(R8P),    allocatable              :: uv(:,:), d(:)       !< Curve query points (body frame), distances.
   real(R8P),    allocatable              :: nrm(:,:)            !< FOSSIL pseudo-normals (outward) [3 or 2, n].
   real(R8P),    allocatable              :: foot(:,:), foot2(:,:) !< Foot points, second foot points [3 or 2, n].
   logical,      allocatable              :: tie(:)              !< Medial-axis ties (two feet within tolerance).
   real(R8P)                              :: u1(3), u2(3), nb3(3) !< Directions to the two feet, blended normal.
   type(vector_R8P), allocatable          :: p(:)                !< STL query points (body frame).
   logical,      allocatable              :: done(:)             !< Block classified.
   real(R8P)                              :: x(3), r             !< Cell centre, radius of a group.
   integer(I4P)                           :: lb(3), ub(3)        !< Cell index ranges of a query (null axis: one plane).
   integer(I4P)                           :: ax(2), na           !< Curve plane axes (u, v), number of axes queried.
   integer(I4P)                           :: nbu, ng, nn, c0, c1 !< Blocks in use, group size, near blocks, chunk range.
   integer(I4P)                           :: b, i, j, k, n, m, c !< Counters.

   nbu = field%blocks_number
   if (nbu < 1) return
   associate(fs=>self%fossil(solid), ngc=>grid%ngc, ni=>grid%ni, nj=>grid%nj, nk=>grid%nk)
   if (trim(adjustl(self%definition(solid))) == trim(IB_CURVE)) then
      na = 2
      ax = PLANE_AXES(:,fs%normal_axis)
   else
      na = 3
   endif
   ! band radius of each block, from its own cell spacing (non-null axes)
   allocate(radius(nbu))
   do b=1, nbu
      r = 0._R8P
      if (.not. grid%null_xyz(1)) r = max(r, field%x_cell(2,b) - field%x_cell(1,b))
      if (.not. grid%null_xyz(2)) r = max(r, field%y_cell(2,b) - field%y_cell(1,b))
      if (.not. grid%null_xyz(3)) r = max(r, field%z_cell(2,b) - field%z_cell(1,b))
      radius(b) = real(ngc + self%n_eikonal + 2, R8P) * r
   enddo
   ! classify the blocks, one FOSSIL call per distinct radius (one per refinement level)
   allocate(codes(nbu), done(nbu), group(nbu))
   done = .false.
   do b=1, nbu
      if (done(b)) cycle
      r = radius(b)
      ng = 0
      do c=b, nbu
         if ((.not. done(c)) .and. radius(c) == r) then
            ng = ng + 1 ; group(ng) = c ; done(c) = .true.
         endif
      enddo
      allocate(lo(na,ng), hi(na,ng))
      do c=1, ng
         lo(:,c) = body_point([field%x_cell(1-ngc,group(c)), field%y_cell(1-ngc,group(c)), field%z_cell(1-ngc,group(c))])
         hi(:,c) = body_point([field%x_cell(ni+ngc,group(c)), field%y_cell(nj+ngc,group(c)), field%z_cell(nk+ngc,group(c))])
      enddo
      allocate(gcodes(ng))
      if (na == 3) then
         call fs%surface%box_classify_many(lo=lo, hi=hi, codes=gcodes, radius=r/fs%scale)
      else
         call fs%curve%box_classify_many(lo=lo, hi=hi, codes=gcodes, radius=r/fs%scale)
      endif
      codes(group(1:ng)) = gcodes
      deallocate(lo, hi, gcodes)
   enddo
   ! far blocks: the signed cap; near blocks: listed for the queries
   allocate(near(nbu))
   nn = 0
   do b=1, nbu
      if (codes(b) == BOX_CUT .or. codes(b) == BOX_NEAR) then
         nn = nn + 1 ; near(nn) = b
      elseif (codes(b) == BOX_INSIDE) then
         self%phi(solid,:,:,:,b) = radius(b)
         self%normal(3*solid-2:3*solid,:,:,:,b) = 0._R8P
      else
         self%phi(solid,:,:,:,b) = -radius(b)
         self%normal(3*solid-2:3*solid,:,:,:,b) = 0._R8P
      endif
   enddo
   ! the cell ranges of a query: every cell, ghosts included; along a curve's null axis, the first plane only
   lb = 1 - ngc ; ub = [ni, nj, nk] + ngc
   if (na == 2) then
      lb(fs%normal_axis) = 1 ; ub(fs%normal_axis) = 1
   endif
   m = product(ub - lb + 1) ! points per block
   do c0=1, nn, CHUNK_BLOCKS
      c1 = min(nn, c0 + CHUNK_BLOCKS - 1)
      n = (c1 - c0 + 1) * m
      if (na == 3) then
         allocate(p(n))
      else
         allocate(uv(2,n))
      endif
      allocate(d(n), nrm(na,n), foot(na,n), foot2(na,n), tie(n))
      n = 0
      do c=c0, c1
         b = near(c)
         do k=lb(3), ub(3)
            do j=lb(2), ub(2)
               do i=lb(1), ub(1)
                  n = n + 1
                  x = body_point([field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)], all_axes=.true.)
                  if (na == 3) then
                     p(n)%x = x(1) ; p(n)%y = x(2) ; p(n)%z = x(3)
                  else
                     uv(:,n) = x(ax)
                  endif
               enddo
            enddo
         enddo
      enddo
      if (self%fossil_device) then ! the traversal on the device (issue #170, 3.2): the geometry is mapped once
         if (na == 3) then
            call fs%surface%enter_device
            call fs%surface%query_many_device(points=p, distances=d, closest_points=foot, normals=nrm, is_signed=.true., &
                                              sign_algorithm=SIGN_PSEUDO_NORMAL)
         else
            call fs%curve%enter_device
            call fs%curve%query_many_device(points=uv, distances=d, closest_points=foot, normals=nrm, is_signed=.true., &
                                            sign_algorithm=SIGN_PSEUDO_NORMAL)
         endif
      elseif (na == 3) then
         call fs%surface%query_many(points=p, distances=d, closest_points=foot, normals=nrm, is_signed=.true., &
                                    sign_algorithm=SIGN_PSEUDO_NORMAL)
      else
         call fs%curve%query_many(points=uv, distances=d, closest_points=foot, normals=nrm, is_signed=.true., &
                                  sign_algorithm=SIGN_PSEUDO_NORMAL)
      endif
      ! medial-axis ties, a second query on the solid cells the extension reaches only (0 < phi <= (ngc + n_eikonal + 1)
      ! cells): FOSSIL's tie search costs ~2x a plain query, and elsewhere the normal is never read
      call find_ties

      n = 0
      do c=c0, c1
         b = near(c)
         do k=lb(3), ub(3)
            do j=lb(2), ub(2)
               do i=lb(1), ub(1)
                  n = n + 1
                  self%phi(solid,i,j,k,b) = - fs%scale * d(n)
                  ! ADAM's normal is the gradient of phi, into the solid: minus FOSSIL's outward pseudo-normal. A point
                  ! inside on a medial-axis tie (two feet, risk R-2 of #170) takes the bisector of the directions to its
                  ! two feet, so a symmetric body keeps symmetric normals whichever facet FOSSIL reports first.
                  nb3 = 0._R8P
                  if (na == 3) then
                     nb3 = - nrm(:,n)
                  else
                     nb3(ax) = - nrm(:,n)
                  endif
                  if (tie(n) .and. d(n) < 0._R8P) then
                     u1 = 0._R8P ; u2 = 0._R8P
                     if (na == 3) then
                        u1 = foot(:,n) - [p(n)%x, p(n)%y, p(n)%z] ; u2 = foot2(:,n) - [p(n)%x, p(n)%y, p(n)%z]
                     else
                        u1(ax) = foot(:,n) - uv(:,n) ; u2(ax) = foot2(:,n) - uv(:,n)
                     endif
                     if (norm2(u1) > 0._R8P .and. norm2(u2) > 0._R8P) then
                        u1 = u1 / norm2(u1) + u2 / norm2(u2)
                        if (norm2(u1) > 0._R8P) nb3 = - u1 / norm2(u1)
                     endif
                  endif
                  self%normal(3*solid-2:3*solid,i,j,k,b) = nb3
               enddo
            enddo
         enddo
         if (na == 2) then ! copy the plane along the curve's null axis
            select case(fs%normal_axis)
            case(1)
               do i=1-ngc, ni+ngc
                  self%phi(solid,i,:,:,b) = self%phi(solid,1,:,:,b)
                  self%normal(3*solid-2:3*solid,i,:,:,b) = self%normal(3*solid-2:3*solid,1,:,:,b)
               enddo
            case(2)
               do j=1-ngc, nj+ngc
                  self%phi(solid,:,j,:,b) = self%phi(solid,:,1,:,b)
                  self%normal(3*solid-2:3*solid,:,j,:,b) = self%normal(3*solid-2:3*solid,:,1,:,b)
               enddo
            case(3)
               do k=1-ngc, nk+ngc
                  self%phi(solid,:,:,k,b) = self%phi(solid,:,:,1,b)
                  self%normal(3*solid-2:3*solid,:,:,k,b) = self%normal(3*solid-2:3*solid,:,:,1,b)
               enddo
            endselect
         endif
      enddo
      if (allocated(p)) deallocate(p)
      if (allocated(uv)) deallocate(uv)
      deallocate(d, nrm, foot, foot2, tie)
   enddo
   endassociate
   contains
      subroutine find_ties
      !< Flag the medial-axis ties (`tie`, `foot2`) of the solid cells of the current chunk within reach of the extension.
      type(vector_R8P), allocatable :: ps(:)          !< Subset points (STL).
      real(R8P),        allocatable :: uvs(:,:)       !< Subset points (curve).
      real(R8P),        allocatable :: ds(:), f2s(:,:) !< Subset distances, second feet.
      logical,          allocatable :: ts(:)          !< Subset ties.
      integer(I4P),     allocatable :: idx(:)         !< Subset indexes.
      real(R8P)                     :: reach          !< Reach of the extension, world frame.
      integer(I4P)                  :: cc, bb, ii, jj, kk, nn_, ns !< Counters.

      tie = .false.
      allocate(idx(size(d)))
      ns = 0 ; nn_ = 0
      do cc=c0, c1
         bb = near(cc)
         reach = radius(bb) * real(grid%ngc + self%n_eikonal + 1, R8P) / &
                 real(grid%ngc + self%n_eikonal + 2, R8P)
         do kk=lb(3), ub(3)
            do jj=lb(2), ub(2)
               do ii=lb(1), ub(1)
                  nn_ = nn_ + 1
                  if (d(nn_) < 0._R8P .and. - self%fossil(solid)%scale * d(nn_) <= reach) then
                     ns = ns + 1 ; idx(ns) = nn_
                  endif
               enddo
            enddo
         enddo
      enddo
      if (ns == 0) return
      allocate(ds(ns), ts(ns), f2s(na,ns))
      ! on the device path the tie search runs on the device too (FOSSIL #119, issue #170 3.3): the geometry is already
      ! mapped by the primary query, the subset is staged by the call; the outputs are those of the host search
      if (na == 3) then
         allocate(ps(ns))
         ps = p(idx(1:ns))
         if (self%fossil_device) then
            call self%fossil(solid)%surface%query_many_device(points=ps, distances=ds, is_signed=.true.,                 &
                                                              sign_algorithm=SIGN_PSEUDO_NORMAL, ambiguous=ts,         &
                                                              second_foot_points=f2s)
         else
            call self%fossil(solid)%surface%query_many(points=ps, distances=ds, is_signed=.true.,                        &
                                                       sign_algorithm=SIGN_PSEUDO_NORMAL, ambiguous=ts, second_foot_points=f2s)
         endif
      else
         allocate(uvs(2,ns))
         uvs = uv(:,idx(1:ns))
         if (self%fossil_device) then
            call self%fossil(solid)%curve%query_many_device(points=uvs, distances=ds, is_signed=.true.,                  &
                                                            sign_algorithm=SIGN_PSEUDO_NORMAL, ambiguous=ts,           &
                                                            second_foot_points=f2s)
         else
            call self%fossil(solid)%curve%query_many(points=uvs, distances=ds, is_signed=.true.,                         &
                                                     sign_algorithm=SIGN_PSEUDO_NORMAL, ambiguous=ts, second_foot_points=f2s)
         endif
      endif
      tie(idx(1:ns)) = ts
      foot2(:,idx(1:ns)) = f2s
      endsubroutine find_ties

      pure function body_point(xw, all_axes) result(xb)
      !< A world point in the body frame: all three coordinates (`all_axes`), else those FOSSIL queries (3, or the curve's 2).
      real(R8P), intent(in)           :: xw(3)     !< World point.
      logical,   intent(in), optional :: all_axes  !< Return the three coordinates.
      real(R8P), allocatable          :: xb(:)     !< Body point.
      real(R8P)                       :: x3(3)     !< Body point, three coordinates.

      x3 = (xw - self%fossil(solid)%translate) / self%fossil(solid)%scale
      if (present(all_axes)) then
         xb = x3
      elseif (trim(adjustl(self%definition(solid))) == trim(IB_CURVE)) then
         xb = x3(PLANE_AXES(:,self%fossil(solid)%normal_axis))
      else
         xb = x3
      endif
      endfunction body_point
   endsubroutine compute_phi_fossil

   subroutine compute_phi_analytical_rectangle(self, field, grid, solid, rectangle)
   !< Compute distance function for analytical rectangle (2D) solid: the exact signed distance from its boundary, positive
   !< inside, as the sphere's and the circle's. The rectangle lies in the plane normal to its axis, `edge(1)` and
   !< `edge(2)` along the first and the second of the two other axes in x, y, z order (axis x: y, z; y: x, z; z: x, y).
   class(ib_object),                  intent(inout) :: self         !< IB.
   type(field_object), intent(in) :: field !< Field (sibling realm component, threaded in).
   type(grid_object),             intent(in), target :: grid !< Grid (sibling realm component, threaded in).
   integer(I4P),                      intent(in)    :: solid        !< Solid index.
   type(analytical_rectangle_object), intent(in)    :: rectangle    !< Analytical rectangle solid.
   integer(I4P)                                     :: b, i, j, k   !< Counter.
   real(R8P)                                        :: edges_min(2) !< Rectangle min edges position.
   real(R8P)                                        :: edges_max(2) !< Rectangle max edges position.

   associate(blocks_number=>field%blocks_number, ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, ngc=>grid%ngc, &
             x_cell=>field%x_cell, y_cell=>field%y_cell, z_cell=>field%z_cell, phi=>self%phi)
   select case(rectangle%axis)
   case('x')
      edges_min = rectangle%center(2:3) - rectangle%edge * 0.5_R8P
      edges_max = rectangle%center(2:3) + rectangle%edge * 0.5_R8P
      do b=1, blocks_number
         do i=1-ngc, ni+ngc
            do j=1-ngc, nj+ngc
               do k=1-ngc, nk+ngc
                  phi(solid,i,j,k,b) = edges_distance(point=[y_cell(j,b),z_cell(k,b)])
               enddo
            enddo
         enddo
      enddo
   case('y')
      edges_min = [rectangle%center(1),rectangle%center(3)] - rectangle%edge * 0.5_R8P
      edges_max = [rectangle%center(1),rectangle%center(3)] + rectangle%edge * 0.5_R8P
      do b=1, blocks_number
         do i=1-ngc, ni+ngc
            do j=1-ngc, nj+ngc
               do k=1-ngc, nk+ngc
                  phi(solid,i,j,k,b) = edges_distance(point=[x_cell(i,b),z_cell(k,b)])
               enddo
            enddo
         enddo
      enddo
   case('z')
      edges_min = rectangle%center(1:2) - rectangle%edge * 0.5_R8P
      edges_max = rectangle%center(1:2) + rectangle%edge * 0.5_R8P
      do b=1, blocks_number
         do i=1-ngc, ni+ngc
            do j=1-ngc, nj+ngc
               do k=1-ngc, nk+ngc
                  phi(solid,i,j,k,b) = edges_distance(point=[x_cell(i,b),y_cell(j,b)])
               enddo
            enddo
         enddo
      enddo
   endselect
   endassociate
   contains
      function edges_distance(point) result(distance)
      !< Return the exact signed distance of a point from the rectangle's boundary, positive inside (issue #143).
      !<
      !< `q(d)` is the signed distance from the slab of direction `d`, negative inside it: inside the rectangle the
      !< distance is the nearest edge's, `-max(q)`; beside a face (one `q` positive) the face's, `-q`; past a corner (both
      !< positive) the corner's, `-|q|`. The former version took the farther edge inside and combined both directions
      !< in quadrature beside a face.
      real(R8P), intent(in) :: point(2) !< Point coordinate.
      real(R8P)             :: distance !< Point-rectangle signed distance.
      real(R8P)             :: q(2)     !< Signed distances from the two slabs, negative inside.

      q = max(edges_min - point, point - edges_max)
      distance = -(sqrt(max(q(1), 0._R8P)**2 + max(q(2), 0._R8P)**2) + min(max(q(1), q(2)), 0._R8P))
      endfunction edges_distance
   endsubroutine compute_phi_analytical_rectangle
endmodule adam_ib_object
