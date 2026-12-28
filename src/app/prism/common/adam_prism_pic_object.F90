!< ADAM, PRISM Particle-in-Cell class definition, CPU backend.
module adam_prism_pic_object
!< ADAM, PRISM Particle-in-Cell class definition, CPU backend.

! ADAM classes, libraries, parameters
use :: adam_field_object, only : field_object
use :: adam_grid_object,  only : grid_object
use :: gideon,                     only : FV_FACE
! ADAM singleton objects
use :: adam_ini_library, only : ini_check, ini_get, ini_stop
use :: adam_mpih_global,  only : mpih
use :: mpi
! PRISM modules
use :: adam_prism_parameters
use :: adam_prism_pic_bc_object, only : prism_pic_bc_object, wall_model_from_name, FACE_NAMES, WALL_MODEL_ABSORB, &
                                     WALL_MODEL_NAMES, WALL_SELECTOR_FACE, WALL_SELECTOR_SPECIES, WALL_SELECTOR_BARRIER, &
                                     WALL_SELECTOR_NAMES, SPECIES_NAMES
use :: adam_prism_physics_object, only : prism_physics_object, is_adim_model
! third party modules
use :: finer, only : file_ini
use :: penf,  only : I4P, R8P, str

implicit none
private
public :: INI_SECTION_NAME
public :: prism_pic_object
public :: compaction_moves
public :: analytic_centers
!public :: particle_weighting_interface
!public :: current_weighting_interface
!public :: field_weighting_interface
!public :: particle_weighting
!public :: current_weighting
!public :: field_weighting
public :: PLASMA_TYPE_PROBLEM
public :: SINGLE_PARTICLE_TYPE_PROBLEM
public :: UNIFORM_DOMAIN
public :: UNIFORM_CILINDER
public :: UNIFORM_CELL
public :: UNIFORM_SLAB
public :: UNIFORM_BOX
!public :: CIC_WEIGHTING_MODEL
!public :: NGP_WEIGHTING_MODEL
!public :: TSC_WEIGHTING_MODEL
!public :: ZEROD_FIELDS_WEIGHTING_MODEL
!public :: ONED_FIELDS_WEIGHTING_MODEL
public :: NUM_SCHEME_TIME_PIC_LEAPFROG
public :: NUM_SCHEME_TIME_PIC_RUNGE_KUTTA
public :: COHERENT_INITIALIZATION
public :: ELLIPTIC_CLOSURE_GROUNDED
public :: ELLIPTIC_CLOSURE_ISOLATED
public :: ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER
public :: LONDRILLO_CURRENT_CONSERVING_SOLVER
public :: TOTORICA_CURRENT_CONSERVING_SOLVER
public :: totorica_kernels
public :: matched_kernels
public :: matched_factors
public :: CONSERVING_CURRENT_WEIGHTING_MODEL
public :: effective_gaussian_weight
public :: bspline_weight
public :: bspline_closed_weights
public :: bspline_closed_derivative_weights
public :: effective_gaussian_derivative
public :: set_bspline_stencil
!public :: CIC_charge_weighting
!public :: NGP_charge_weighting
!public :: TSC_charge_weighting
!public :: CIC_current_weighting
!public :: NGP_current_weighting
!public :: TSC_current_weighting
!public :: zeroD_field_weighting
!public :: oneD_field_weighting

character(len=3 ), parameter :: INI_SECTION_NAME                 = 'PIC' !< INI file section name for PIC configuration.
character(len=6 ), parameter :: PLASMA_TYPE_PROBLEM              = 'plasma' !< Analyzing physical problem involving the presence of
   !< plasma
character(len=8 ), parameter :: COHERENT_INITIALIZATION          = 'coherent' !< Field initialization through elliptic solver with
   !< the coherent laplacian scheme.
character(len=8 ), parameter :: ELLIPTIC_CLOSURE_GROUNDED        = 'grounded' !< t0 solves: the mean fields of the PEC
   !< cavity zero (walls at one potential, no trapped flux).
character(len=8 ), parameter :: ELLIPTIC_CLOSURE_ISOLATED        = 'isolated' !< t0 solves: the mean fields of the PEC
   !< cavity those of the isolated sources (open space along the non-periodic axis).
character(len=15), parameter :: SINGLE_PARTICLE_TYPE_PROBLEM     = 'single_particle' !< Analyzing physical problem involving the
   !< presence of a single particle
character(len=3 ), parameter :: NGP_WEIGHTING_MODEL              = 'NGP'              !< NGP weighting model.
character(len=3 ), parameter :: CIC_WEIGHTING_MODEL              = 'CIC'              !< CIC weighting model.
character(len=3 ), parameter :: TSC_WEIGHTING_MODEL              = 'TSC'              !< TSC weighting model.
character(len=5 ), parameter :: CUBIC_WEIGHTING_MODEL            = 'cubic'            !< cubic order weighting model.
character(len=7 ), parameter :: QUARTIC_WEIGHTING_MODEL          = 'quartic'          !< quartic order weighting model.
character(len=7 ), parameter :: QUINTIC_WEIGHTING_MODEL          = 'quintic'          !< quintic order weighting model.
character(len=6 ), parameter :: SEXTIC_WEIGHTING_MODEL = 'sextic' !< Sextic B-spline weighting.
character(len=8 ), parameter :: GAUSSIAN_WEIGHTING_MODEL         = 'Gaussian'         !< Gaussian weighting model.
character(len=2 ), parameter :: ZEROD_FIELDS_WEIGHTING_MODEL     = '0D'               !< 0D field weighting.
character(len=2 ), parameter :: ONED_FIELDS_WEIGHTING_MODEL      = '1D'               !< 1D field weighting.
character(len=2 ), parameter :: TWOD_FIELDS_WEIGHTING_MODEL      = '2D'               !< 2D field weighting.
character(len=2 ), parameter :: THREED_FIELDS_WEIGHTING_MODEL    = '3D'               !< 3D field weighting.
character(len=2 ), parameter :: FOURD_FIELDS_WEIGHTING_MODEL     = '4D'               !< 4D field weighting.
character(len=2 ), parameter :: FIVED_FIELDS_WEIGHTING_MODEL     = '5D'               !< 5D field weighting.
character(len=2 ), parameter :: SIXD_FIELDS_WEIGHTING_MODEL = '6D' !< Sextic field weighting.
character(len=8 ), parameter :: NUM_SCHEME_TIME_PIC_LEAPFROG     = 'LEAPFROG' !< Leapfrog numerical scheme for time operator.
character(len=11), parameter :: NUM_SCHEME_TIME_PIC_RUNGE_KUTTA  = 'RUNGE_KUTTA' !< Runge-Kutta numerical scheme for time operator.
character(len=14), parameter :: UNIFORM_DOMAIN                   = 'Uniform_domain'   !<
character(len=16), parameter :: UNIFORM_CILINDER                 = 'Uniform_cilinder' !<
character(len=12), parameter :: UNIFORM_CELL                     = 'Uniform_cell'     !<
character(len=12), parameter :: UNIFORM_SLAB                     = 'Uniform_slab'     !< Slab spanning the transverse domain.
character(len=11), parameter :: UNIFORM_BOX                      = 'Uniform_box'      !< Box inside the domain.
!character(len=32), parameter :: UNIFORM_BOX_SPACE_DISTRIBUTION   = 'Uniform_boxes_space_distribution'
!character(len=31), parameter :: UNIFORM_CELL_SPACE_DISTRIBUTION  = 'Uniform_cell_space_distribution'

character(len=10), parameter :: CONSERVING_CURRENT_WEIGHTING_MODEL = 'conserving'      !< Charge-conserving current model.

character(len=9 ), parameter :: LONDRILLO_CURRENT_CONSERVING_SOLVER = 'londrillo'      !< Esirkepov face flux + inverse
                                                                                       !< reconstruction (P = I, rho unfiltered).

character(len=8 ), parameter :: TOTORICA_CURRENT_CONSERVING_SOLVER = 'totorica'        !< Matched local current with L = m,
                                                                                       !< P = A m, any centered FD order.

character(len=11), parameter :: ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER = 'esirkepov_Q' !< Matched local current family
                                                                                            !< esirkepov_Q<N> (filter in esirkepov_q).

! PIC variables layout in q_pic array:
!q_pic(1) = x
!q_pic(2) = y
!q_pic(3) = z
!q_pic(4) = vx
!q_pic(5) = vy
!q_pic(6) = vz
!q_pic(7) = charge
!q_pic(8) = mass

type :: prism_pic_object
   real(R8P)                 :: plasma_density              !< Plasma density
   real(R8P)                 :: neutral_fraction = 0.0_R8P  !< Neutral fraction
   real(R8P)                 :: particle_weight = 1.0_R8P   !< Real particles per macroparticle.
   real(R8P)		           :: cilinder_length = 0.0_R8P   !<
   real(R8P)		           :: cilinder_radius = 0.0_R8P   !<
   real(R8P)                 :: cilinder_center(3)          !<
   character(len=1)          :: cilinder_axis               !<
   character(len=1)          :: slab_normal = 'x'           !< Slab normal direction (x, y, z).
   real(R8P)                 :: slab_thickness = 0.0_R8P    !< Slab thickness along the normal.
   real(R8P)                 :: slab_center = 0.0_R8P       !< Slab centre coordinate along the normal.
   real(R8P)                 :: box_length(3) = 0.0_R8P     !< Box side lengths along x, y, z.
   real(R8P)                 :: box_center(3) = 0.0_R8P     !< Box centre.
   real(R8P)                 :: plasma_region_min(3) = 0.0_R8P !< Slab/box region at t0, minimum corner.
   real(R8P)                 :: plasma_region_max(3) = 0.0_R8P !< Slab/box region at t0, maximum corner.
   real(R8P)                 :: sigma = 0.0_R8P             !< Standard deviation for a gaussian weighting
   real(R8P)                 :: cutoff_sigma = 0._R8P       !< Gaussian cutoff.
   integer(I4P)              :: gaussian_support_cells = -1_I4P !< Gaussian support radius; negative selects automatic.
   integer(I4P)              :: particle_number  = 0_I4P    !< Number of particles owned by this rank.
   integer(I4P)              :: particle_number_global = 0_I4P !< Total number of particles (all ranks).
   integer(I4P)              :: particle_capacity = 0_I4P   !< Particle arrays capacity of every rank (issue #112).
   real(R8P)                 :: particle_capacity_factor = 0._R8P !< Capacity in units of global/ranks; 0: global.
   real(R8P)                 :: omega_dt_max = 0.05_R8P         !< Accuracy threshold on omega_max dt (plasma frequencies).
   integer(I4P)              :: charge_conservation_save = 0_I4P !< Charge-conservation history every N steps; 0: none.
   integer(I4P)              :: snapshot_save = 0_I4P   !< Particle snapshot (.ppd) every N steps; 0: none.
   integer(I4P)              :: snapshot_stride = 1_I4P !< Snapshot: one particle every snapshot_stride (by identifier).
	integer(I4P)				  :: n_ions = 0_I4P              !< Total ions number
	integer(I4P)				  :: n_electrons = 0_I4P         !< Total electrons number
	integer(I4P)				  :: n_neutrals = 0_I4P          !< Total neutrals number
   integer(I4P), allocatable :: neighbour_list(:,:)         !< Particle grid positions array.
   type(prism_pic_bc_object) :: bc                          !< Particle closures at the domain faces.
   character(len=99)         :: problem_type = ''           !< Type of problem analyzed
   character(len=99)         :: plasma_domain = ''          !< Domain of plasma at t0
   character(len=99)         :: initialization = COHERENT_INITIALIZATION !< Field initialization solver.
   logical                   :: electric_field_elliptic_initialization = .true. !< Solve for phi (div D = rho) at t0.
   logical                   :: magnetic_field_elliptic_initialization = .true. !< Solve for A (curl B = mu J) at t0.
   character(len=99)         :: elliptic_initialization_closure = ELLIPTIC_CLOSURE_GROUNDED !< Mean fields of the t0 solves.
   logical                   :: filter_deposition = .false. !< Binomial filter for deposition and gather weights.
   character(len=99)         :: particle_weighting_model    !< Particle weighting model.
   character(len=99)         :: current_weighting_model     !< Current weighting model.
   character(len=99)         :: field_weighting_model       !< Field weighting model.
   logical                   :: esirkepov_tail_cleanup = .false. !< Remove small current leakage outside each particle's support.
   logical                   :: factorized_filters = .false. !< Matched P and Q applied as passes of <= 7 taps (#112 M3 F2).
   character(len=99)         :: current_conserving_solver = LONDRILLO_CURRENT_CONSERVING_SOLVER !< Conserving current solver.
   integer(I4P)              :: esirkepov_q = 0_I4P         !< Q filter coefficients of esirkepov_Q<N> (5,6,8,10), 0 otherwise.
   integer(I4P)              :: gather_q = 0_I4P            !< Coherent gather esirkepov_Q<N>: N (5,6,8,10), 0 otherwise.
   real(R8P)                 :: gather_p(-7:7) = 0._R8P     !< Coherent matched gather: P kernel of the charge deposit.
   integer(I4P)              :: gather_radius = 0_I4P       !< Coherent matched gather: taps of P.
   integer(I4P)              :: gather_nf = 0_I4P           !< Coherent matched gather: passes of the factorized P.
   real(R8P)                 :: gather_pass(-7:7,3) = 0._R8P !< Coherent matched gather: the factorized P, pass f as a
                                                            !< kernel on the offsets -3..3 (matched_factors, #112 M3 F2).
   logical                   :: gather_dual = .false.       !< Coherent gather of an odd esirkepov_Q<N>: base shape on the
                                                            !< dual nodes x_c+dx/2.
   character(len=99)         :: scheme_time                 !< Numerical scheme for time operator [runge_kutta, leapfrog,...].
   !< Pointer (abstract) TBP.
   procedure(particle_weighting_interface), pass(self), pointer :: particle_weighting =>null() !< Particle weighting.
   procedure(current_weighting_interface),  pass(self), pointer :: current_weighting  =>null() !< Current weighting.
   procedure(field_weighting_interface),    pass(self), pointer :: field_weighting    =>null() !< field weighting.
contains
   procedure, pass(self) :: description                   !< Return pretty-printed object description.
   procedure, pass(self) :: conserving_solver_name        !< Input name of the conserving current solver.
   procedure, pass(self) :: matched_current               !< True for the local matched currents (totorica, esirkepov_Q<N>).
   procedure, pass(self) :: check_esirkepov_q_order       !< Check the esirkepov_Q<N> filter against the FD order.
   procedure, pass(self) :: coherent_gather               !< True for the gathers named after a conserving solver.
   procedure, pass(self) :: matched_gather                !< True for the coherent gathers of totorica and esirkepov_Q<N>.
   procedure, pass(self) :: set_coherent_gather           !< Set the coherent gather kernels, warn on a deposit mismatch.
   procedure, pass(self) :: initialize                    !< Initialize IC.
   procedure, pass(self) :: load_from_file                !< Load config from file.
   procedure, pass(self) :: set_particle_number           !< Scale the plasma inputs, set the particle number at t0.
   procedure, pass(self) :: resize_neighbour_list         !< Reallocate the neighbour list, keeping its first columns.
   procedure, pass(self) :: set_plasma_region             !< Set and check the slab/box region of the plasma at t0.
   procedure, pass(self) :: particle_cartesian_grid_index !< Compute the grid index corresponding to a particle position.
   procedure, pass(self) :: halo_margin_cells             !< Cells a particle may lie outside its block interior.
   procedure, pass(self) :: distribute_particles          !< Keep the injected particles owned by this rank.
   procedure, pass(self) :: exchange_particles            !< Hand departing particles to their owner ranks.
   procedure, pass(self) :: migrate_particles             !< Migrate particles between ranks (host arrays).
   procedure, pass(self) :: absorbing_closure_supported   !< The deposit supports the absorbing (PEC) particle closure.
   procedure, pass(self) :: shape_order                   !< B-spline order of the particle shape (-1 if not a B-spline).
   procedure, pass(self) :: removal_depth                 !< Depth beyond an absorbing face of an empty base shape.
   procedure, pass(self) :: remove_absorbed               !< Remove the particles absorbed by the faces (end of a step).
   procedure, pass(self) :: remove_at_planes              !< Remove the particles absorbed at the PML planes (end of a step).
   procedure, pass(self) :: set_gaussian_support_cells    !< Automatic Gaussian support radius on the final grid.
   procedure, pass(self) :: stencil_radius_cells          !< Max cells reached by deposit/gather stencils beyond the particle cell.
   procedure, pass(self) :: CIC_charge_weighting          !< Cloud-in-Cell weighting of particle quantities to the grid.
   procedure, pass(self) :: NGP_charge_weighting          !< Nearest Grid Point weighting of particle quantities to the grid.
   procedure, pass(self) :: TSC_charge_weighting          !< Triangular Shaped Cloud weighting of particle quantities to the grid.
   procedure, pass(self) :: cubic_charge_weighting        !< 3rd order weighting of particle quantities to the grid.
   procedure, pass(self) :: quartic_charge_weighting      !< 4th order weighting of particle quantities to the grid.
   procedure, pass(self) :: sextic_charge_weighting
   procedure, pass(self) :: sextic_current_weighting
   procedure, pass(self) :: quintic_charge_weighting      !< 5th order weighting of particle quantities to the grid.
   procedure, pass(self) :: Gaussian_charge_weighting     !< Gaussian Shaped Cloud weighting of particle quantities to the grid.
   procedure, pass(self) :: CIC_current_weighting         !< Cloud-in-Cell weighting of particle quantities to the grid.
   procedure, pass(self) :: NGP_current_weighting         !< Nearest Grid Point weighting of particle quantities to the grid.
   procedure, pass(self) :: TSC_current_weighting         !< Triangular Shaped Cloud weighting of particle quantities to the grid.
   procedure, pass(self) :: Gaussian_current_weighting    !< Gaussian Shaped Cloud weighting of particle quantities to the grid.
   procedure, pass(self) :: zeroD_field_weighting
   procedure, pass(self) :: oneD_field_weighting
   procedure, pass(self) :: twoD_field_weighting
   procedure, pass(self) :: threeD_field_weighting
   procedure, pass(self) :: fourD_field_weighting
   procedure, pass(self) :: sixD_field_weighting
   procedure, pass(self) :: fiveD_field_weighting
   procedure, pass(self) :: Gaussian_field_weighting
   procedure, pass(self) :: bspline_field_weighting
   procedure, pass(self) :: shape_field_weighting         !< Gather with the particle shape (charge deposit of the model).
   procedure, pass(self) :: coherent_field_weighting      !< Gather with the transpose of the conserving charge operator.
endtype prism_pic_object

interface
   subroutine particle_weighting_interface(self, field, grid, q, q_pic, nv)
   import :: prism_pic_object, grid_object, field_object, I4P, R8P
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< The grid.
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                               1-grid%ngc:,    &
                                               1-grid%ngc:,1:)    !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.
   endsubroutine particle_weighting_interface

   subroutine current_weighting_interface(self, field, grid, q, q_pic, nv)
   import :: prism_pic_object, grid_object, field_object, I4P, R8P
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< The grid.
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                               1-grid%ngc:,    &
                                               1-grid%ngc:,1:)    !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.
   endsubroutine current_weighting_interface

   subroutine field_weighting_interface(self, field, grid, pic_fields, q, q_pic, nv)
   import :: prism_pic_object, grid_object, field_object, I4P, R8P
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< The grid.
   real(R8P),               intent(inout) :: pic_fields(1:,1:)    !< Fields value at particle locations.
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                               1-grid%ngc:,    &
                                               1-grid%ngc:,1:)    !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.
   endsubroutine field_weighting_interface
endinterface

contains
   function conserving_solver_name(self) result(name)
   !< Input name of the conserving current solver: esirkepov_Q<N> for the matched-current family, the stored tag otherwise.
   class(prism_pic_object), intent(in) :: self !< PIC object.
   character(len=:), allocatable       :: name !< Solver name.

   if (trim(self%current_conserving_solver) == ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER) then
      name = ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER//trim(str(self%esirkepov_q, .true.))
   else
      name = trim(self%current_conserving_solver)
   endif
   endfunction conserving_solver_name

   pure function matched_current(self) result(matched)
   !< True for the local matched currents J_d = L_d P_transverse F_d^E with rho = P rho^P (totorica, esirkepov_Q<N>): they
   !< share the deposit of the filtered charge, the P/Q kernels and the per-particle cleanup.
   class(prism_pic_object), intent(in) :: self    !< PIC object.
   logical                             :: matched !< Matched current flag.

   matched = trim(self%current_conserving_solver) == TOTORICA_CURRENT_CONSERVING_SOLVER .or. &
             trim(self%current_conserving_solver) == ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER
   endfunction matched_current

   pure subroutine totorica_kernels(hs, p, qw, radius, qfirst, nq)
   !< Totorica's matched current (Totorica 2025, eq. 53-54, S^JO = I) for the centered FD of half stencil hs. The derivative
   !< factors as D = delta A, A the face reconstruction FV_FACE(:,hs) (A = m C, m = [1,1]/2); then L = Q = m and P = A m:
   !< center i <- faces i-1/2, i+1/2 (weight 1/2 each) <- centers i+1-m, i+m and i-m, i-1+m (weight a_m). FD2 gives
   !< P = [1,2,1]/4, the former esirkepov_Q2; from FD4 on P has negative lobes (those of C).
   integer(I4P), intent(in)  :: hs     !< FD half stencil.
   real(R8P),    intent(out) :: p(-7:7) !< P kernel on cell centers.
   real(R8P),    intent(out) :: qw(0:9) !< Q kernel from the faces to the centers.
   integer(I4P), intent(out) :: radius  !< Taps of P.
   integer(I4P), intent(out) :: qfirst  !< Offset of the first Q face (flux index = center + qfirst).
   integer(I4P), intent(out) :: nq      !< Taps of Q.
   integer(I4P)              :: m       !< Counter.

   p = 0._R8P ; qw = 0._R8P
   do m=1,hs
      p(1-m) = p(1-m) + 0.5_R8P*FV_FACE(m,hs)
      p(m)   = p(m)   + 0.5_R8P*FV_FACE(m,hs)
      p(-m)  = p(-m)  + 0.5_R8P*FV_FACE(m,hs)
      p(m-1) = p(m-1) + 0.5_R8P*FV_FACE(m,hs)
   enddo
   qw(0:1) = [1._R8P,1._R8P]/2._R8P
   radius = hs ; qfirst = -1_I4P ; nq = 2_I4P
   endsubroutine totorica_kernels

   subroutine check_esirkepov_q_order(self, fdv_order)
   !< The esirkepov_Q<N> filters are built on D = delta A with P = A Q for FD6 (A6 = [1,-8,37,37,-8,1]/60): Q5, Q6, Q8 and
   !< Q10 require fdv_order = 6. No-op for the other solvers (totorica adapts to any centered FD order).
   class(prism_pic_object), intent(in) :: self      !< PIC object.
   integer(I4P),            intent(in) :: fdv_order !< FD order.

   if (trim(self%current_conserving_solver) /= ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER) return
   select case(self%esirkepov_q)
   case(5_I4P, 6_I4P, 8_I4P, 10_I4P)
      if (fdv_order /= 6_I4P) call mpih%error_stop(msg=': '//self%conserving_solver_name()//' requires fdv_order = 6')
   case default
      call mpih%error_stop(msg=': unsupported esirkepov_Q filter '//trim(str(self%esirkepov_q, .true.)))
   endselect
   endsubroutine check_esirkepov_q_order

   subroutine matched_kernels(solver, q, hs, p, qw, radius, qfirst, nq)
   !< P = A Q maps the base-shape nodes to centers, Q maps the face prefix sums to centers (A2 = [1,1]/2 for FD2,
   !< A6 = [1,-8,37,37,-8,1]/60 for FD6, so that D J = P H). Even Q: base on centers, P odd and centered, Q from faces.
   !< Odd Q: base on the dual nodes (node m at x_m+dx/2), P even with taps m=i-N/2-2..i+N/2+2, Q centered on the prefix
   !< sums at centers (flux index f = center-1). radius bounds the taps of P (plus one if odd). totorica: totorica_kernels.
   character(*), intent(in)  :: solver  !< Matched solver (totorica or esirkepov_Q).
   integer(I4P), intent(in)  :: q       !< esirkepov_Q<N> filter N.
   integer(I4P), intent(in)  :: hs      !< FD half stencil (totorica).
   real(R8P),    intent(out) :: p(-7:7) !< P kernel on cell centers.
   real(R8P),    intent(out) :: qw(0:9) !< Q kernel from the faces to the centers.
   integer(I4P), intent(out) :: radius  !< Taps of P.
   integer(I4P), intent(out) :: qfirst  !< Offset of the first Q face (flux index = center + qfirst).
   integer(I4P), intent(out) :: nq      !< Taps of Q.

   if (trim(solver) == TOTORICA_CURRENT_CONSERVING_SOLVER) then
      call totorica_kernels(hs=hs, p=p, qw=qw, radius=radius, qfirst=qfirst, nq=nq)
      return
   endif
   p = 0._R8P ; qw = 0._R8P
   select case(q)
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
      call mpih%error_stop(msg=': unsupported esirkepov_Q filter '//trim(str(q, .true.)))
   endselect
   endsubroutine matched_kernels

   subroutine matched_factors(solver, q, hs, kernel, nf, first, ntaps, w)
   !< Exact factorization of the P or Q kernel of matched_kernels into nf <= 3 passes of at most 7 taps, each within 3 cells
   !< of the output cell, so that a filter on blocks with ngc = 3 ghost layers can apply P and Q one pass at a time (issue
   !< #112, M3 F2). Integer factors normalized to unit sum; the products of their sums are the denominators of
   !< matched_kernels (A6 = (1+z)/2 A4 with A4 = [1,-9,46,-9,1]/30, and P = A6 Q):
   !<   Q10: P = (1+z)^6/64 (1+z)^4/16 A4,          Q = (1+z)^6/64 (1+z)^3/8;
   !<   Q8 : P = (1+z)^4/16 [1,6,15,6,1]/29 A4,     Q = (1+z)^3/8 [1,6,15,6,1]/29;
   !<   Q6 : P = [1,10,45,72,45,10,1]/184 A4,       Q = (1+z)/2 [1,8,28,8,1]/46;
   !<   Q5 : P = (1+z)/2 [1,10,46,10,1]/68 A4,      Q = [1,10,46,10,1]/68;
   !<   totorica: P and Q themselves, one pass each.
   !< A pass is output_c = sum_{t=0}^{ntaps-1} w(t) input_{c+first+t}; the first offsets add up to the kernel's (-radius for
   !< P, qfirst for Q). The product of the passes is checked against matched_kernels (relative 1e-14).
   character(*), intent(in)  :: solver      !< Matched solver (totorica or esirkepov_Q).
   integer(I4P), intent(in)  :: q           !< esirkepov_Q<N> filter N.
   integer(I4P), intent(in)  :: hs          !< FD half stencil (totorica).
   character(1), intent(in)  :: kernel      !< 'P' or 'Q'.
   integer(I4P), intent(out) :: nf          !< Passes number.
   integer(I4P), intent(out) :: first(3)    !< Offset of the first tap of each pass.
   integer(I4P), intent(out) :: ntaps(3)    !< Taps of each pass.
   real(R8P),    intent(out) :: w(0:6,3)    !< Taps of each pass.
   real(R8P)                 :: p(-7:7), qw(0:9), full(-9:9), prod(-9:9), next(-9:9), ref(-9:9)
   integer(I4P)              :: radius, qfirst, nq, f, t, o

   nf = 0_I4P ; first = 0_I4P ; ntaps = 0_I4P ; w = 0._R8P
   call matched_kernels(solver=solver, q=q, hs=hs, p=p, qw=qw, radius=radius, qfirst=qfirst, nq=nq)
   if (trim(solver) == TOTORICA_CURRENT_CONSERVING_SOLVER) then
      if (kernel == 'P') then
         if (2_I4P*radius+1_I4P > 7_I4P) call mpih%error_stop(msg=': totorica P wider than 7 taps cannot be one pass')
         call add_pass(-radius, p(-radius:radius))
      else
         call add_pass(qfirst, qw(0:nq-1))
      endif
   elseif (kernel == 'P') then
      select case(q)
      case(10_I4P)
         call add_pass(-3_I4P, real([1,6,15,20,15,6,1],R8P)/64._R8P)
         call add_pass(-2_I4P, real([1,4,6,4,1],R8P)/16._R8P)
         call add_pass(-2_I4P, real([1,-9,46,-9,1],R8P)/30._R8P)
      case(8_I4P)
         call add_pass(-2_I4P, real([1,4,6,4,1],R8P)/16._R8P)
         call add_pass(-2_I4P, real([1,6,15,6,1],R8P)/29._R8P)
         call add_pass(-2_I4P, real([1,-9,46,-9,1],R8P)/30._R8P)
      case(6_I4P)
         call add_pass(-3_I4P, real([1,10,45,72,45,10,1],R8P)/184._R8P)
         call add_pass(-2_I4P, real([1,-9,46,-9,1],R8P)/30._R8P)
      case(5_I4P)
         call add_pass(-1_I4P, real([1,1],R8P)/2._R8P)
         call add_pass(-2_I4P, real([1,10,46,10,1],R8P)/68._R8P)
         call add_pass(-2_I4P, real([1,-9,46,-9,1],R8P)/30._R8P)
      endselect
   else
      select case(q)
      case(10_I4P)
         call add_pass(-3_I4P, real([1,6,15,20,15,6,1],R8P)/64._R8P)
         call add_pass(-2_I4P, real([1,3,3,1],R8P)/8._R8P)
      case(8_I4P)
         call add_pass(-2_I4P, real([1,3,3,1],R8P)/8._R8P)
         call add_pass(-2_I4P, real([1,6,15,6,1],R8P)/29._R8P)
      case(6_I4P)
         call add_pass(-1_I4P, real([1,1],R8P)/2._R8P)
         call add_pass(-2_I4P, real([1,8,28,8,1],R8P)/46._R8P)
      case(5_I4P)
         call add_pass(-3_I4P, real([1,10,46,10,1],R8P)/68._R8P)
      endselect
   endif
   ! the product of the passes must be the kernel
   ref = 0._R8P
   if (kernel == 'P') then
      ref(-radius:radius) = p(-radius:radius)
   else
      ref(qfirst:qfirst+nq-1) = qw(0:nq-1)
   endif
   prod = 0._R8P ; prod(0) = 1._R8P
   do f=1, nf
      next = 0._R8P
      do o=-9, 9
         if (prod(o) == 0._R8P) cycle
         do t=0, ntaps(f)-1
            if (o+first(f)+t < -9 .or. o+first(f)+t > 9) call mpih%error_stop(msg=': matched_factors out of range')
            next(o+first(f)+t) = next(o+first(f)+t) + prod(o)*w(t,f)
         enddo
      enddo
      prod = next
   enddo
   full = abs(prod - ref)
   if (nf == 0_I4P .or. maxval(full) > 1.e-14_R8P*maxval(abs(ref))) &
      call mpih%error_stop(msg=': the factorized '//kernel//' kernel of '//trim(solver)//' does not match matched_kernels')
   contains
      subroutine add_pass(off, taps)
      !< Append a pass.
      integer(I4P), intent(in) :: off     !< Offset of its first tap.
      real(R8P),    intent(in) :: taps(:) !< Its taps.

      nf = nf + 1_I4P
      first(nf) = off ; ntaps(nf) = size(taps, kind=I4P) ; w(0:size(taps)-1,nf) = taps
      endsubroutine add_pass
   endsubroutine matched_factors

   pure function coherent_gather(self) result(coherent)
   !< True for the gathers named after a conserving solver (londrillo, totorica, esirkepov_Q<N>): E and B are gathered
   !< with the transpose of that solver's charge operator S^rho, the adjoint of its charge deposit.
   class(prism_pic_object), intent(in) :: self     !< PIC object.
   logical                             :: coherent !< Coherent gather flag.

   coherent = trim(self%field_weighting_model) == LONDRILLO_CURRENT_CONSERVING_SOLVER .or. self%matched_gather()
   endfunction coherent_gather

   pure function matched_gather(self) result(matched)
   !< True for the coherent gathers of the matched currents (totorica, esirkepov_Q<N>): P^T on the fields, then the base
   !< shape (on the dual nodes for the odd esirkepov_Q<N>).
   class(prism_pic_object), intent(in) :: self    !< PIC object.
   logical                             :: matched !< Matched gather flag.

   matched = trim(self%field_weighting_model) == TOTORICA_CURRENT_CONSERVING_SOLVER .or. self%gather_q > 0_I4P
   endfunction matched_gather

   subroutine set_coherent_gather(self, hs)
   !< Set the P kernel of the coherent matched gathers (totorica needs the FD half stencil) and warn when the gather is not
   !< the coherent one of the deposit in use: it is then not the adjoint of the charge deposit and self-forces are not
   !< cancelled. A conserving solver is coherent with the gather of its name (londrillo also with the gather of the particle
   !< shape, S^rho = S); a non-conserving deposit with the gather of its particle shape.
   class(prism_pic_object), intent(inout) :: self      !< PIC object.
   integer(I4P),            intent(in)    :: hs        !< FD half stencil.
   real(R8P)                              :: qw(0:9)   !< Q kernel (unused by the gather).
   integer(I4P)                           :: qfirst,nq !< Q layout (unused by the gather).
   integer(I4P)                           :: pfirst(3), pntaps(3), f !< Factorized P layout, pass counter.
   real(R8P)                              :: pw(0:6,3) !< Factorized P taps.
   character(len=:), allocatable          :: deposit   !< Name of the deposit in use.
   character(len=:), allocatable          :: coherent  !< Name of its coherent gather.
   logical                                :: match     !< Gather and deposit agree.

   if (self%matched_gather()) then
      call matched_kernels(solver=self%field_weighting_model, q=self%gather_q, hs=hs, p=self%gather_p, qw=qw, &
                           radius=self%gather_radius, qfirst=qfirst, nq=nq)
      self%gather_dual = mod(self%gather_q, 2_I4P) == 1_I4P
      ! the passes of P^T: read by the factorized gathers (factorized_filters, and the FNL gather on the blocks, #112 M3 F3)
      self%gather_nf = 0_I4P ; self%gather_pass = 0._R8P
      call matched_factors(solver=self%field_weighting_model, q=self%gather_q, hs=hs, kernel='P', nf=self%gather_nf, &
                           first=pfirst, ntaps=pntaps, w=pw)
      do f=1, self%gather_nf
         self%gather_pass(pfirst(f):pfirst(f)+pntaps(f)-1,f) = pw(0:pntaps(f)-1,f)
      enddo
   endif
   if (trim(self%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) then
      deposit = self%conserving_solver_name()
      coherent = deposit
      match = trim(self%field_weighting_model) == deposit
      if (trim(self%current_conserving_solver) == LONDRILLO_CURRENT_CONSERVING_SOLVER) &
         match = match .or. trim(self%field_weighting_model) == shape_field_model(self%particle_weighting_model)
   else
      deposit = trim(self%particle_weighting_model)//' (non-conserving)'
      coherent = shape_field_model(self%particle_weighting_model)
      match = trim(self%field_weighting_model) == coherent
   endif
   if (.not.match) call mpih%print_message('warning: field_weighting_model '//trim(self%field_weighting_model)// &
                                           ' is not the coherent gather of the deposit '//deposit//' (use '//coherent// &
                                           '): the gather is not the adjoint of the charge deposit, self-forces are '// &
                                           'not cancelled')
   contains
      function shape_field_model(model) result(field_model)
      !< Field weighting model of the same shape as a particle weighting model.
      character(*), intent(in)      :: model       !< Particle weighting model.
      character(len=:), allocatable :: field_model !< Field weighting model.

      select case(trim(model))
      case(NGP_WEIGHTING_MODEL)      ; field_model = ZEROD_FIELDS_WEIGHTING_MODEL
      case(CIC_WEIGHTING_MODEL)      ; field_model = ONED_FIELDS_WEIGHTING_MODEL
      case(TSC_WEIGHTING_MODEL)      ; field_model = TWOD_FIELDS_WEIGHTING_MODEL
      case(CUBIC_WEIGHTING_MODEL)    ; field_model = THREED_FIELDS_WEIGHTING_MODEL
      case(QUARTIC_WEIGHTING_MODEL)  ; field_model = FOURD_FIELDS_WEIGHTING_MODEL
      case(QUINTIC_WEIGHTING_MODEL)  ; field_model = FIVED_FIELDS_WEIGHTING_MODEL
      case(SEXTIC_WEIGHTING_MODEL)   ; field_model = SIXD_FIELDS_WEIGHTING_MODEL
      case default                   ; field_model = GAUSSIAN_WEIGHTING_MODEL
      endselect
      endfunction shape_field_model
   endsubroutine set_coherent_gather

   function description(self) result(desc)
   !< Return a pretty-formatted object description.
   implicit none
   class(prism_pic_object), intent(in) :: self             !< External fields.
   character(len=:), allocatable       :: desc             !< Description.
   character(len=1), parameter         :: NL=new_line('a') !< New line character.

   desc =            mpih%myrankstr//'PIC object description:'
   desc = desc//NL//mpih%myrankstr//'    Problem type: '//trim(self%problem_type)
   if (self%problem_type == PLASMA_TYPE_PROBLEM) then
      desc = desc//NL//mpih%myrankstr//'    Plasma initial domain: '//trim(self%plasma_domain)
      desc = desc//NL//mpih%myrankstr//'    Input plasma density [m^(-3)]: '//trim(str(self%plasma_density))
      desc = desc//NL//mpih%myrankstr//'    Neutral fraction: '//trim(str(self%neutral_fraction))
      desc = desc//NL//mpih%myrankstr//'    Particle weight (real particles per macroparticle): '// &
                                       trim(str(self%particle_weight))
      desc = desc//NL//mpih%myrankstr//'    Particle arrays capacity per rank: '// &
                                       trim(str(self%particle_capacity,.true.))
      if (self%plasma_domain == UNIFORM_CILINDER) then
			desc = desc//NL//mpih%myrankstr//'    	Cilinder radius: '//trim(str(self%cilinder_radius))
         desc = desc//NL//mpih%myrankstr//'    	Cilinder length: '//trim(str(self%cilinder_length))
         desc = desc//NL//mpih%myrankstr//'    	Cilinder x centre: '//trim(str(self%cilinder_center(1)))
         desc = desc//NL//mpih%myrankstr//'    	Cilinder y centre: '//trim(str(self%cilinder_center(2)))
         desc = desc//NL//mpih%myrankstr//'    	Cilinder z centre: '//trim(str(self%cilinder_center(3)))
         desc = desc//NL//mpih%myrankstr//'    	Cilinder axis: '//trim(self%cilinder_axis)
		elseif (self%plasma_domain == UNIFORM_SLAB) then
         desc = desc//NL//mpih%myrankstr//'    	Slab normal: '//trim(self%slab_normal)
         desc = desc//NL//mpih%myrankstr//'    	Slab thickness: '//trim(str(self%slab_thickness))
         desc = desc//NL//mpih%myrankstr//'    	Slab centre: '//trim(str(self%slab_center))
		elseif (self%plasma_domain == UNIFORM_BOX) then
         desc = desc//NL//mpih%myrankstr//'    	Box lengths: '//trim(str(self%box_length))
         desc = desc//NL//mpih%myrankstr//'    	Box centre: '//trim(str(self%box_center))
		endif
      if (self%plasma_domain == UNIFORM_SLAB .or. self%plasma_domain == UNIFORM_BOX) then
         desc = desc//NL//mpih%myrankstr//'    	Plasma region minimum: '//trim(str(self%plasma_region_min))
         desc = desc//NL//mpih%myrankstr//'    	Plasma region maximum: '//trim(str(self%plasma_region_max))
      endif
      !desc = desc//NL//mpih%myrankstr//'    Total number of particles: '//trim(str(self%particle_number))
      !desc = desc//NL//mpih%myrankstr//'    of which ions: '//trim(str(self%n_ions))
      !desc = desc//NL//mpih%myrankstr//'    of which electrons: '//trim(str(self%n_electrons))
      !desc = desc//NL//mpih%myrankstr//'    of which neutrals: '//trim(str(self%n_neutrals))
   endif
   desc = desc//NL//mpih%myrankstr//'    Initialization type: '//trim(self%initialization)
   desc = desc//NL//self%bc%description(prefix=mpih%myrankstr//'    ')
   desc = desc//NL//mpih%myrankstr//'    Electric field elliptic initialization: '// &
                     trim(str(self%electric_field_elliptic_initialization))
   desc = desc//NL//mpih%myrankstr//'    Magnetic field elliptic initialization: '// &
                     trim(str(self%magnetic_field_elliptic_initialization))
   desc = desc//NL//mpih%myrankstr//'    Elliptic initialization closure: '//trim(self%elliptic_initialization_closure)
   desc = desc//NL//mpih%myrankstr//'    Filter deposition and gather: '//trim(str(self%filter_deposition))
   desc = desc//NL//mpih%myrankstr//'    Particle weighting model: '//trim(self%particle_weighting_model)
   desc = desc//NL//mpih%myrankstr//'    Current weighting model: '//trim(self%current_weighting_model)
   if (self%current_weighting_model == CONSERVING_CURRENT_WEIGHTING_MODEL) &
      desc = desc//NL//mpih%myrankstr//'    Conserving current solver: '//trim(self%conserving_solver_name())
   if (self%particle_weighting_model == GAUSSIAN_WEIGHTING_MODEL .or. &
         self%current_weighting_model == GAUSSIAN_WEIGHTING_MODEL .or. &
         self%field_weighting_model == GAUSSIAN_WEIGHTING_MODEL) then
      desc = desc//NL//mpih%myrankstr//'    Sigma: '//trim(str(self%sigma))
      desc = desc//NL//mpih%myrankstr//'    Cutoff_sigma: '//trim(str(self%cutoff_sigma))
      desc = desc//NL//mpih%myrankstr//'    Gaussian support cells: '//trim(str(self%gaussian_support_cells))
   endif
   desc = desc//NL//mpih%myrankstr//'    Field weighting model: '//trim(self%field_weighting_model)
   desc = desc//NL//mpih%myrankstr//'    Numerical scheme for time operator: '//trim(self%scheme_time)
   endfunction description

   subroutine initialize(self, field, grid, file_parameters, physics)
   !< Initialize PIC.
   implicit none
   class(prism_pic_object), intent(inout) :: self            !< Pic object.
   type(field_object),      intent(in)    :: field           !< Field (sibling realm component, threaded in).
   type(grid_object),       intent(in)    :: grid            !< Grid (sibling realm component, threaded in).
   type(file_ini),          intent(in)    :: file_parameters !< Simulation parameters ini file handler.
   type(prism_physics_object), intent(in) :: physics
	character(len=:),        allocatable   :: desc
   character(len=1),        parameter     :: NL=new_line('a')

   print '(A)', mpih%myrankstr//'prism_pic_object%initialize start'

   call self%load_from_file(file_parameters=file_parameters)
   ! the absorbing closure of the PEC faces, also next to periodic faces: the matched current is built on the trajectory
   ! boxes for both, closed axis by axis (circular along a periodic axis, odd/even mirror at an absorbing face)
   call self%bc%initialize(grid=grid, absorb=self%absorbing_closure_supported())
   if (self%bc%any_wall()) then
      if (self%shape_order() + 2_I4P > 2_I4P*grid%ngc) &
         call mpih%error_stop(msg=': the absorbing or reflecting PEC closure locates a particle in the boundary ghosts '// &
                                  'until its shape '// &
                                  'has left the domain: ngc >= (shape order)/2 + 1 is needed (ngc '//trim(str(grid%ngc,.true.))//')')
   endif
   call self%set_particle_number(emin=grid%domain_emin, emax=grid%domain_emax, physics=physics)
   ! the automatic Gaussian support depends on the final cell size: set_gaussian_support_cells, after the uniform refinement

   print '(A)', self%description()

   allocate(self%neighbour_list(4, self%particle_capacity))

   select case(self%particle_weighting_model)
   case(CIC_WEIGHTING_MODEL)
      self%particle_weighting => CIC_charge_weighting
   case(NGP_WEIGHTING_MODEL)
      self%particle_weighting => NGP_charge_weighting
   case(TSC_WEIGHTING_MODEL)
      self%particle_weighting => TSC_charge_weighting
   case(CUBIC_WEIGHTING_MODEL)
      self%particle_weighting => cubic_charge_weighting
   case(QUARTIC_WEIGHTING_MODEL)
      self%particle_weighting => quartic_charge_weighting
   case(QUINTIC_WEIGHTING_MODEL)
      self%particle_weighting => quintic_charge_weighting
   case(SEXTIC_WEIGHTING_MODEL)
      self%particle_weighting => sextic_charge_weighting
   case(GAUSSIAN_WEIGHTING_MODEL)
      self%particle_weighting => Gaussian_charge_weighting
   case default
      call mpih%error_stop(msg=': invalid particle weighting model in prism_cpu_object%initialize')
   endselect

   select case(self%current_weighting_model)
   case(CIC_WEIGHTING_MODEL)
      self%current_weighting => CIC_current_weighting
   case(NGP_WEIGHTING_MODEL)
      self%current_weighting => NGP_current_weighting
   case(TSC_WEIGHTING_MODEL)
      self%current_weighting => TSC_current_weighting
   case(CUBIC_WEIGHTING_MODEL)
      self%current_weighting => cubic_current_weighting
   case(QUARTIC_WEIGHTING_MODEL)
      self%current_weighting => quartic_current_weighting
   case(QUINTIC_WEIGHTING_MODEL)
      self%current_weighting => quintic_current_weighting
   case(SEXTIC_WEIGHTING_MODEL)
      self%current_weighting => sextic_current_weighting
   case(GAUSSIAN_WEIGHTING_MODEL)
      self%current_weighting => Gaussian_current_weighting
   case(CONSERVING_CURRENT_WEIGHTING_MODEL)
      select case(self%particle_weighting_model)
      case(CIC_WEIGHTING_MODEL)
         self%current_weighting => CIC_current_weighting
      case(NGP_WEIGHTING_MODEL)
         self%current_weighting => NGP_current_weighting
      case(TSC_WEIGHTING_MODEL)
         self%current_weighting => TSC_current_weighting
      case(CUBIC_WEIGHTING_MODEL)
         self%current_weighting => cubic_current_weighting
      case(QUARTIC_WEIGHTING_MODEL)
         self%current_weighting => quartic_current_weighting
      case(QUINTIC_WEIGHTING_MODEL)
         self%current_weighting => quintic_current_weighting
      case(SEXTIC_WEIGHTING_MODEL)
         self%current_weighting => sextic_current_weighting
      case(GAUSSIAN_WEIGHTING_MODEL)
         self%current_weighting => Gaussian_current_weighting
      case default
         call mpih%error_stop(msg=': invalid particle weighting model for conserving current initialization')
      endselect
   case default
      call mpih%error_stop(msg=': invalid current weighting model in prism_cpu_object%initialize')
   endselect

   select case(self%field_weighting_model)
   case(ZEROD_FIELDS_WEIGHTING_MODEL)
      self%field_weighting => zeroD_field_weighting
   case(ONED_FIELDS_WEIGHTING_MODEL)
      self%field_weighting => oneD_field_weighting
   case(TWOD_FIELDS_WEIGHTING_MODEL)
      self%field_weighting => twoD_field_weighting
   case(THREED_FIELDS_WEIGHTING_MODEL)
      self%field_weighting => threeD_field_weighting
   case(FOURD_FIELDS_WEIGHTING_MODEL)
      self%field_weighting => fourD_field_weighting
   case(FIVED_FIELDS_WEIGHTING_MODEL)
      self%field_weighting => fiveD_field_weighting
   case(SIXD_FIELDS_WEIGHTING_MODEL)
      self%field_weighting => sixD_field_weighting
   case(GAUSSIAN_WEIGHTING_MODEL)
      self%field_weighting => Gaussian_field_weighting
   case default
      if (.not.self%coherent_gather()) &
         call mpih%error_stop(msg=': invalid field weighting model in prism_cpu_object%initialize')
      self%field_weighting => coherent_field_weighting
   endselect

   print '(A)', mpih%myrankstr//'prism_pic_object%initialize finish'
   endsubroutine initialize

   subroutine set_particle_number(self, emin, emax, physics)
   !< Scale the plasma inputs of a non-dimensional model and set the particle number from the plasma volume at t0.
   !<
   !< Needs only the input (`load_from_file`) and the domain corners, so it also serves the memory estimate made before
   !< the grid exists (issue #112). Every rank holds the whole set until `distribute_particles` keeps its own ones.
   implicit none
   class(prism_pic_object),    intent(inout) :: self          !< PIC object.
   real(R8P),                  intent(in)    :: emin(3)       !< Domain minimum corner.
   real(R8P),                  intent(in)    :: emax(3)       !< Domain maximum corner.
   type(prism_physics_object), intent(in)    :: physics       !< Physics.
   real(R8P)                                 :: domain_volume !< Volume where plasma is present at t0.

   if (is_adim_model(physics%physical_model)) then
      if (self%problem_type == PLASMA_TYPE_PROBLEM) then
         self%plasma_density = self%plasma_density*physics%L0**3
         if (self%plasma_domain == UNIFORM_CILINDER) then
            self%cilinder_radius = self%cilinder_radius/physics%L0
            self%cilinder_length = self%cilinder_length/physics%L0
            self%cilinder_center = self%cilinder_center/physics%L0
         elseif (self%plasma_domain == UNIFORM_SLAB) then
            self%slab_thickness = self%slab_thickness/physics%L0
            self%slab_center = self%slab_center/physics%L0
         elseif (self%plasma_domain == UNIFORM_BOX) then
            self%box_length = self%box_length/physics%L0
            self%box_center = self%box_center/physics%L0
         endif
      endif
      if (self%sigma > 0._R8P) self%sigma = self%sigma/physics%L0
   endif

   if (self%problem_type == PLASMA_TYPE_PROBLEM) then
      if (self%plasma_domain==UNIFORM_DOMAIN) then
         domain_volume = (emax(1)-emin(1))*(emax(2)-emin(2))*(emax(3)-emin(3))
      elseif (self%plasma_domain==UNIFORM_CILINDER) then
         domain_volume = PI*self%cilinder_radius**2*self%cilinder_length
      elseif (self%plasma_domain==UNIFORM_SLAB .or. self%plasma_domain==UNIFORM_BOX) then
         call self%set_plasma_region(emin=emin, emax=emax)
         domain_volume = product(self%plasma_region_max-self%plasma_region_min)
      else
         call mpih%error_stop(msg=': invalid plasma_domain for particle number computation')
      endif
      self%particle_number = nint(self%plasma_density*domain_volume/self%particle_weight)
      self%n_neutrals = nint(self%neutral_fraction*real(self%particle_number,R8P))
	   self%n_ions = nint(real(self%particle_number-self%n_neutrals, R8P)/2.0_R8P)
	   self%n_electrons = self%n_ions
      ! the total follows the rounded counts: with an odd total, n_neutrals = total - 2 n_ions was -1 and the last electron
      ! was written one column beyond the injection arrays (sized on the total)
      self%particle_number = self%n_ions + self%n_electrons + self%n_neutrals
   elseif (self%problem_type == SINGLE_PARTICLE_TYPE_PROBLEM) then
      self%particle_number = 1_I4P
   endif
   ! every rank holds the whole set until distribute_particles keeps its own ones
   self%particle_number_global = self%particle_number
   ! the particle arrays of every rank hold particle_capacity particles: the global number, or capacity_factor times the
   ! global number over the ranks (issue #112); fixed for the whole run, like the block slots
   self%particle_capacity = self%particle_number_global
   if (self%particle_capacity_factor > 0._R8P .and. mpih%procs_number > 1_I4P .and. self%particle_number_global > 0_I4P) &
      self%particle_capacity = min(self%particle_number_global,                                                       &
                                   max(1_I4P, ceiling(self%particle_capacity_factor*real(self%particle_number_global, R8P)/&
                                                      real(mpih%procs_number, R8P), I4P)))
   endsubroutine set_particle_number

   subroutine resize_neighbour_list(self, n)
   !< Reallocate the neighbour list to n particles, keeping its first min(n, old) columns (issue #112): the injection and
   !< the distribution index the whole injected set, the run the capacity of the rank.
   class(prism_pic_object), intent(inout) :: self    !< PIC object.
   integer(I4P),            intent(in)    :: n       !< New number of particles.
   integer(I4P), allocatable              :: list(:,:) !< New list.
   integer(I4P)                           :: m       !< Columns kept.

   allocate(list(4, n)) ; list = 0_I4P
   if (allocated(self%neighbour_list)) then
      m = min(n, size(self%neighbour_list, dim=2))
      list(:,1:m) = self%neighbour_list(:,1:m)
   endif
   call move_alloc(from=list, to=self%neighbour_list)
   endsubroutine resize_neighbour_list

   subroutine set_plasma_region(self, emin, emax)
   !< Set the slab/box region of the plasma at t0, stop if it leaves the domain.
   !<
   !< The slab spans the whole domain across its normal; a face of the region may touch a domain face.
   implicit none
   class(prism_pic_object), intent(inout) :: self    !< PIC object.
   real(R8P),               intent(in)    :: emin(3) !< Domain minimum corner.
   real(R8P),               intent(in)    :: emax(3) !< Domain maximum corner.
   character(len=1), parameter            :: AXES(3)=['x', 'y', 'z'] !< Axis names.
   integer(I4P)                           :: d       !< Counter.

   if (self%plasma_domain == UNIFORM_SLAB) then
      if (self%slab_thickness <= 0._R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(slab_thickness) must be > 0')
      self%plasma_region_min = emin
      self%plasma_region_max = emax
      d = findloc(AXES, self%slab_normal, dim=1)
      self%plasma_region_min(d) = self%slab_center - 0.5_R8P*self%slab_thickness
      self%plasma_region_max(d) = self%slab_center + 0.5_R8P*self%slab_thickness
   elseif (self%plasma_domain == UNIFORM_BOX) then
      if (any(self%box_length <= 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(box_length_x/y/z) must be > 0')
      self%plasma_region_min = self%box_center - 0.5_R8P*self%box_length
      self%plasma_region_max = self%box_center + 0.5_R8P*self%box_length
   endif
   do d = 1, 3
      if (self%plasma_region_min(d) < emin(d) .or. self%plasma_region_max(d) > emax(d)) &
         call mpih%error_stop(msg=': plasma '//trim(self%plasma_domain)//' leaves the domain along '//AXES(d)// &
                                  ': ['//trim(str(self%plasma_region_min(d)))//', '//                          &
                                  trim(str(self%plasma_region_max(d)))//'] not in ['//trim(str(emin(d)))//', '// &
                                  trim(str(emax(d)))//']')
   enddo
   endsubroutine set_plasma_region

   subroutine load_from_file(self, file_parameters)
   !< Load PIC configuration from file.
   implicit none
	class(prism_pic_object), intent(inout)   			 :: self             !< PIC object.
	type(file_ini),          intent(in)		  			 :: file_parameters  !< File handler.
   integer(I4P)                                     :: error           	!< Error status.
   character(99)                                    :: buff       		!< Option character buffer.


   buff = ''
   call ini_get(file_parameters, INI_SECTION_NAME, 'problem_type', buff)
   self%problem_type = trim(adjustl(buff))

   call ini_check()
   if(self%problem_type == PLASMA_TYPE_PROBLEM) then
      buff = ''
      call ini_get(file_parameters, INI_SECTION_NAME, 'plasma_domain', buff)
      buff = trim(adjustl(buff))

      call ini_check()
      select case(trim(adjustl(buff)))
      case('uniform', 'Uniform', 'UNIFORM', 'uniform_domain', 'all', 'full', 'Full', 'FULL')
         self%plasma_domain = UNIFORM_DOMAIN
      case('Cilinder', 'cilinder', 'CILINDER', 'uniform_cilinder', 'UNIFORM_CILINDER')
         self%plasma_domain = UNIFORM_CILINDER
      case('Slab', 'slab', 'SLAB', 'uniform_slab', 'UNIFORM_SLAB')
         self%plasma_domain = UNIFORM_SLAB
      case('Box', 'box', 'BOX', 'uniform_box', 'UNIFORM_BOX')
         self%plasma_domain = UNIFORM_BOX
      case default
         call mpih%error_stop(msg=': invalid initial domain for the plasma ['//trim(adjustl(buff))//'] in  &
         ['//INI_SECTION_NAME//'].(plasma_domain)')
      endselect

      if (self%plasma_domain == UNIFORM_CILINDER) then
	      call ini_get(file_parameters, INI_SECTION_NAME, 'cilinder_radius', self%cilinder_radius)

	      call ini_get(file_parameters, INI_SECTION_NAME, 'cilinder_length', self%cilinder_length)

         call ini_get(file_parameters, INI_SECTION_NAME, 'cilinder_x_center', self%cilinder_center(1))

         call ini_get(file_parameters, INI_SECTION_NAME, 'cilinder_y_center', self%cilinder_center(2))

         call ini_get(file_parameters, INI_SECTION_NAME, 'cilinder_z_center', self%cilinder_center(3))

	      call ini_get(file_parameters, INI_SECTION_NAME, 'cilinder_axis', self%cilinder_axis)
	      call ini_check()
      elseif (self%plasma_domain == UNIFORM_SLAB) then
         buff = ''
         call ini_get(file_parameters, INI_SECTION_NAME, 'slab_normal', buff)
         call ini_check()
         select case(trim(adjustl(buff)))
         case('x', 'X') ; self%slab_normal = 'x'
         case('y', 'Y') ; self%slab_normal = 'y'
         case('z', 'Z') ; self%slab_normal = 'z'
         case default
            call mpih%error_stop(msg=': invalid ['//INI_SECTION_NAME//'].(slab_normal) ['//trim(adjustl(buff))// &
                                     '], accepted: x, y, z')
         endselect

         call ini_get(file_parameters, INI_SECTION_NAME, 'slab_thickness', self%slab_thickness)

         call ini_get(file_parameters, INI_SECTION_NAME, 'slab_center', self%slab_center)
         call ini_check()
      elseif (self%plasma_domain == UNIFORM_BOX) then
         call ini_get(file_parameters, INI_SECTION_NAME, 'box_length_x', self%box_length(1))

         call ini_get(file_parameters, INI_SECTION_NAME, 'box_length_y', self%box_length(2))

         call ini_get(file_parameters, INI_SECTION_NAME, 'box_length_z', self%box_length(3))

         call ini_get(file_parameters, INI_SECTION_NAME, 'box_x_center', self%box_center(1))

         call ini_get(file_parameters, INI_SECTION_NAME, 'box_y_center', self%box_center(2))

         call ini_get(file_parameters, INI_SECTION_NAME, 'box_z_center', self%box_center(3))
         call ini_check()
      endif

	   call ini_get(file_parameters, INI_SECTION_NAME, 'plasma_density', self%plasma_density)

      call ini_get(file_parameters, INI_SECTION_NAME, 'neutral_fraction', self%neutral_fraction)

      ! optional, 1 by default (one particle per real particle, the model before the key existed: no input changes).
      ! A macroparticle carries w times the charge and the mass of its species, so q/m and the push are unchanged and
      ! the deposit gives the input density with w times fewer particles; only the sampling noise grows (~ w^(1/2))
      self%particle_weight = 1.0_R8P
      call ini_check()
      call ini_get(file_parameters, INI_SECTION_NAME, 'particle_weight', self%particle_weight, default=1.0_R8P)
      call ini_check()
      if (.not.(self%particle_weight > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(particle_weight) must be > 0, got '// &
                              trim(str(self%particle_weight)))
   endif

   buff = COHERENT_INITIALIZATION
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='initialization', &
   val=buff, error=error)
   if (error > 0) then
      self%initialization = COHERENT_INITIALIZATION
   else
      buff = trim(adjustl(buff))
      select case(trim(adjustl(buff)))
      case('', 'COHERENT', 'coherent', 'Coherent')
         self%initialization = COHERENT_INITIALIZATION
      case default
         call mpih%error_stop(msg=': invalid PIC field initialization ['//trim(buff)//']; only "'// &
                              COHERENT_INITIALIZATION//'" is supported')
      endselect
   endif

   ! elliptic_correction is removed (issue #84, E3d): after the t0 solve on ELISHA div D - rho is at round-off up to the
   ! checkerboard component of rho, which no D can carry and the correction could not remove either. .true. stops the
   ! run, so that no input loses silently a correction it asked for; .false. is ignored
   block
   logical :: elliptic_correction !< The removed key, if present.
   elliptic_correction = .false.
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='elliptic_correction', &
                            val=elliptic_correction, error=error)
   if (error == 0 .and. elliptic_correction) call mpih%error_stop(msg=': ['//INI_SECTION_NAME// &
      '].(elliptic_correction) is removed (issue #84, E3d): the t0 solve leaves div D - rho at round-off, up to the '// &
      'checkerboard component of rho that no D can carry; delete the key')
   endblock

   ! optional: the t0 elliptic solves for D and B, each on by default (the fields are then the IC ones plus the solves)
   self%electric_field_elliptic_initialization = .true.
   call ini_get(file_parameters, INI_SECTION_NAME, 'electric_field_elliptic_initialization', self%electric_field_elliptic_initialization, default=.true.)

   self%magnetic_field_elliptic_initialization = .true.
   call ini_get(file_parameters, INI_SECTION_NAME, 'magnetic_field_elliptic_initialization', self%magnetic_field_elliptic_initialization, default=.true.)

   ! optional, grounded by default (the closure before the key existed: no input changes). The t0 solves on a domain
   ! periodic but along one axis with PEC faces leave two invariants of the cavity free, the potential difference
   ! between the walls (<D_n>) and the trapped magnetic flux (<B_t>): grounded sets them to zero, isolated to the values
   ! of the same sources in open space along that axis. Isolated is exact for the transverse mean (k_perp = 0) only, the
   ! other modes keep the images in the walls (e^(-k_perp d) off open space at a distance d). D and B together, so
   ! isolated needs both solves
   buff = ELLIPTIC_CLOSURE_GROUNDED
   call ini_check()
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='elliptic_initialization_closure', &
                            val=buff, error=error)
   if (error > 0) then
      self%elliptic_initialization_closure = ELLIPTIC_CLOSURE_GROUNDED
   else
      select case(trim(adjustl(buff)))
      case(ELLIPTIC_CLOSURE_GROUNDED)
         self%elliptic_initialization_closure = ELLIPTIC_CLOSURE_GROUNDED
      case(ELLIPTIC_CLOSURE_ISOLATED)
         self%elliptic_initialization_closure = ELLIPTIC_CLOSURE_ISOLATED
      case default
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(elliptic_initialization_closure) = "'//trim(buff)// &
                              '" is not "'//ELLIPTIC_CLOSURE_GROUNDED//'" nor "'//ELLIPTIC_CLOSURE_ISOLATED//'"')
      endselect
   endif
   if (self%elliptic_initialization_closure == ELLIPTIC_CLOSURE_ISOLATED .and.     &
       .not.(self%electric_field_elliptic_initialization .and. self%magnetic_field_elliptic_initialization)) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(elliptic_initialization_closure) = '//              &
                           ELLIPTIC_CLOSURE_ISOLATED//' sets the mean fields of the t0 solves of D and B: it needs '// &
                           'electric_field_elliptic_initialization and magnetic_field_elliptic_initialization = .true.')

   ! optional (issue #112): the particle arrays capacity of every rank, in units of global particles/ranks; absent (0),
   ! every rank keeps the global capacity, the model before the key existed. Like the block slots it is fixed at
   ! initialization and never reallocated: a rank that has to hold more particles stops the run.
   ! threshold of the time-step limit set by the plasma frequencies (adam_prism_plasma_frequencies_object): optional
   self%omega_dt_max = 0.05_R8P
   call ini_get(file_parameters, INI_SECTION_NAME, 'omega_dt_max', self%omega_dt_max, default=0.05_R8P)
   call ini_check()
   if (.not.(self%omega_dt_max > 0._R8P)) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(omega_dt_max) must be > 0, got '//trim(str(self%omega_dt_max)))
   self%particle_capacity_factor = 0._R8P
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='particle_capacity_factor', &
                            val=self%particle_capacity_factor, error=error)
   if (error > 0) self%particle_capacity_factor = 0._R8P
   if (error == 0 .and. .not.(self%particle_capacity_factor >= 1._R8P)) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(particle_capacity_factor) must be >= 1, got '// &
                               trim(str(self%particle_capacity_factor)))

   ! optional (issue #111): the charge-conservation history (<output_basename>-charge_conservation_history.dat) every N
   ! steps; absent or 0, no history, no diagnostic arrays and no stage div(J) (it costs a ghost exchange per RK stage).
   self%charge_conservation_save = 0_I4P
   call ini_get(file_parameters, INI_SECTION_NAME, 'charge_conservation_save', self%charge_conservation_save, default=0_I4P)
   call ini_check()
   if (self%charge_conservation_save < 0_I4P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(charge_conservation_save) must be >= 0, got '// &
                               trim(str(self%charge_conservation_save)))

   ! optional: a light snapshot of the particles every N steps (<output_basename>-particles-<it>-proc<rank>.ppd, the
   ! active particles only: identifier, species, position and velocity in single precision; save_pic_snapshot), one
   ! particle every snapshot_stride, chosen by identifier so that the same particles are kept in every frame
   self%snapshot_save = 0_I4P ; self%snapshot_stride = 1_I4P
   call ini_get(file_parameters, INI_SECTION_NAME, 'snapshot_save', self%snapshot_save, default=0_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'snapshot_stride', self%snapshot_stride, default=1_I4P)
   call ini_check()
   if (self%snapshot_save < 0_I4P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(snapshot_save) must be >= 0, got '//trim(str(self%snapshot_save)))
   if (self%snapshot_stride < 1_I4P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(snapshot_stride) must be >= 1, got '// &
                               trim(str(self%snapshot_stride)))

   call load_wall_models

   self%esirkepov_tail_cleanup = .false.
   call ini_get(file_parameters, INI_SECTION_NAME, 'esirkepov_tail_cleanup', self%esirkepov_tail_cleanup, default=.false.)

   self%filter_deposition = .false.
   call ini_get(file_parameters, INI_SECTION_NAME, 'filter_deposition', self%filter_deposition, default=.false.)

   ! issue #112, M3 F2: the matched P and Q filters of the periodic (box) path and the coherent gather applied as the
   ! passes of matched_factors (equal to the single convolution up to roundoff); off by default
   self%factorized_filters = .false.
   call ini_get(file_parameters, INI_SECTION_NAME, 'factorized_filters', self%factorized_filters, default=.false.)

   buff = ''
   call ini_check()
	call file_parameters%get(section_name=INI_SECTION_NAME, option_name='particle_weighting_model', val=buff,error=error)
   if (error>0) &
      call ini_stop(msg='failed to load ['//INI_SECTION_NAME//'].(particle_weighting_model) from file')
   buff = trim(adjustl(buff))
   select case(trim(adjustl(buff)))
   case('CIC', 'cic', 'Cic')
      self%particle_weighting_model = CIC_WEIGHTING_MODEL
	case('NGP', 'ngp', 'Ngp')
		self%particle_weighting_model = NGP_WEIGHTING_MODEL
	case('TSC', 'tsc', 'Tsc')
		self%particle_weighting_model = TSC_WEIGHTING_MODEL
	case('cubic', '3rd', '3RD')
		self%particle_weighting_model = cubic_WEIGHTING_MODEL
	case('quartic', '4th', '4TH')
		self%particle_weighting_model = quartic_WEIGHTING_MODEL
	case('quintic', '5th', '5TH')
		self%particle_weighting_model = quintic_WEIGHTING_MODEL
   case('sextic', 'Sextic', 'SEXTIC', 'sixth', '6th', '6TH')
      self%particle_weighting_model = SEXTIC_WEIGHTING_MODEL
   case('GAUSSIAN', 'Gaussian', 'gaussian', 'GAUSS', 'gauss')
      self%particle_weighting_model = GAUSSIAN_WEIGHTING_MODEL
	case default
		call mpih%error_stop(msg=': invalid particle weighting model ['//trim(buff)//'] in  &
      ['//INI_SECTION_NAME//'].(particle_weighting_model)')
	endselect

   buff = ''
	call file_parameters%get(section_name=INI_SECTION_NAME, option_name='current_weighting_model', val=buff,error=error)
   if (error>0) &
      call ini_stop(msg='failed to load ['//INI_SECTION_NAME//'].(current_weighting_model) from file')
   buff = trim(adjustl(buff))
   select case(trim(adjustl(buff)))
   case('CIC', 'cic', 'Cic')
      self%current_weighting_model = CIC_WEIGHTING_MODEL
	case('NGP', 'ngp', 'Ngp')
		self%current_weighting_model = NGP_WEIGHTING_MODEL
	case('TSC', 'tsc', 'Tsc')
		self%current_weighting_model = TSC_WEIGHTING_MODEL
	case('cubic', '3rd', '3RD')
		self%current_weighting_model = cubic_WEIGHTING_MODEL
	case('quartic', '4th', '4TH')
		self%current_weighting_model = quartic_WEIGHTING_MODEL
	case('quintic', '5th', '5TH')
		self%current_weighting_model = quintic_WEIGHTING_MODEL
   case('sextic', 'Sextic', 'SEXTIC', 'sixth', '6th', '6TH')
      self%current_weighting_model = SEXTIC_WEIGHTING_MODEL
   case('GAUSSIAN', 'Gaussian', 'gaussian', 'GAUSS', 'gauss')
      self%current_weighting_model = GAUSSIAN_WEIGHTING_MODEL
   case('CONSERVING', 'Conserving', 'conserving', 'charge_conserving', 'CHARGE_CONSERVING')
      self%current_weighting_model = CONSERVING_CURRENT_WEIGHTING_MODEL
	case default
		call mpih%error_stop(msg=': invalid current weighting model ['//trim(buff)//'] in  &
      ['//INI_SECTION_NAME//'].(current_weighting_model)')
	endselect


   buff = ''
   self%gather_q = 0_I4P
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='field_weighting_model', val=buff,error=error)
   if (error>0) &
      call ini_stop(msg='failed to load ['//INI_SECTION_NAME//'].(field_weighting_model) from file')
   buff = trim(adjustl(buff))
   select case(trim(adjustl(buff)))
   case('0D', '0d', '0_d', '0_D')
      self%field_weighting_model = ZEROD_FIELDS_WEIGHTING_MODEL
   case('1D', '1d', '1_d', '1_D')
      self%field_weighting_model = ONED_FIELDS_WEIGHTING_MODEL
   case('2D', '2d', '2_d', '2_D')
      self%field_weighting_model = TWOD_FIELDS_WEIGHTING_MODEL
   case('3D', '3d', '3_d', '3_D')
      self%field_weighting_model = THREED_FIELDS_WEIGHTING_MODEL
   case('4D', '4d', '4_d', '4_D')
      self%field_weighting_model = FOURD_FIELDS_WEIGHTING_MODEL
   case('5D', '5d', '5_d', '5_D')
      self%field_weighting_model = FIVED_FIELDS_WEIGHTING_MODEL
   case('6D', '6d', '6_d', '6_D')
      self%field_weighting_model = SIXD_FIELDS_WEIGHTING_MODEL
   case('GAUSSIAN', 'Gaussian', 'gaussian', 'GAUSS', 'gauss')
      self%field_weighting_model = GAUSSIAN_WEIGHTING_MODEL
   ! coherent gathers, named after the conserving solver whose charge deposit they are the adjoint of
   case('londrillo', 'LONDRILLO', 'Londrillo')
      self%field_weighting_model = LONDRILLO_CURRENT_CONSERVING_SOLVER
   case('totorica', 'TOTORICA', 'Totorica', 'esirkepov_Q2', 'ESIRKEPOV_Q2', 'Esirkepov_Q2', 'esirkepov_q2')
      self%field_weighting_model = TOTORICA_CURRENT_CONSERVING_SOLVER
   case('esirkepov_Q5', 'ESIRKEPOV_Q5', 'Esirkepov_Q5', 'esirkepov_q5')
      self%field_weighting_model = ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER//'5' ; self%gather_q = 5_I4P
   case('esirkepov_Q6', 'ESIRKEPOV_Q6', 'Esirkepov_Q6', 'esirkepov_q6')
      self%field_weighting_model = ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER//'6' ; self%gather_q = 6_I4P
   case('esirkepov_Q8', 'ESIRKEPOV_Q8', 'Esirkepov_Q8', 'esirkepov_q8')
      self%field_weighting_model = ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER//'8' ; self%gather_q = 8_I4P
   case('esirkepov_Q10', 'ESIRKEPOV_Q10', 'Esirkepov_Q10', 'esirkepov_q10')
      self%field_weighting_model = ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER//'10' ; self%gather_q = 10_I4P
   case default
      call mpih%error_stop(msg=': invalid field weighting model ['//trim(buff)//'] in  &
      ['//INI_SECTION_NAME//'].(field_weighting_model)')
   endselect

   self%current_conserving_solver = LONDRILLO_CURRENT_CONSERVING_SOLVER
   self%esirkepov_q = 0_I4P
   buff = ''
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='current_conserving_solver', val=buff, error=error)
   if (error == 0) then
      buff = trim(adjustl(buff))
      select case(trim(adjustl(buff)))
      case('londrillo', 'LONDRILLO', 'Londrillo')
         self%current_conserving_solver = LONDRILLO_CURRENT_CONSERVING_SOLVER
      case('totorica', 'TOTORICA', 'Totorica')
         self%current_conserving_solver = TOTORICA_CURRENT_CONSERVING_SOLVER
      case('esirkepov_Q2', 'ESIRKEPOV_Q2', 'Esirkepov_Q2', 'esirkepov_q2')
         ! alias: with FD2 Totorica's kernels are the former esirkepov_Q2 ones (L = [1,1]/2, P = [1,2,1]/4)
         self%current_conserving_solver = TOTORICA_CURRENT_CONSERVING_SOLVER
      case('esirkepov_Q5', 'ESIRKEPOV_Q5', 'Esirkepov_Q5', 'esirkepov_q5')
         self%current_conserving_solver = ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER ; self%esirkepov_q = 5_I4P
      case('esirkepov_Q6', 'ESIRKEPOV_Q6', 'Esirkepov_Q6', 'esirkepov_q6')
         self%current_conserving_solver = ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER ; self%esirkepov_q = 6_I4P
      case('esirkepov_Q8', 'ESIRKEPOV_Q8', 'Esirkepov_Q8', 'esirkepov_q8')
         self%current_conserving_solver = ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER ; self%esirkepov_q = 8_I4P
      case('esirkepov_Q10', 'ESIRKEPOV_Q10', 'Esirkepov_Q10', 'esirkepov_q10')
         self%current_conserving_solver = ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER ; self%esirkepov_q = 10_I4P
      case('esirkepov', 'ESIRKEPOV', 'Esirkepov')
         call mpih%error_stop(msg=': current conserving solver ['//trim(buff)//'] was renamed: use londrillo in ['// &
                                  INI_SECTION_NAME//'].(current_conserving_solver)')
      case('direct', 'DIRECT', 'Direct', 'line', 'LINE', 'line_solve', 'LINE_SOLVE')
         call mpih%error_stop(msg=': current conserving solver ['//trim(buff)//'] was removed: use londrillo or '// &
                                  'totorica in ['//INI_SECTION_NAME//'].(current_conserving_solver)')
      case('esirkepov-modified', 'ESIRKEPOV-MODIFIED', 'Esirkepov-Modified', 'esirkepov_modified')
         call mpih%error_stop(msg=': current conserving solver ['//trim(buff)//'] was renamed: use esirkepov_Q10 '// &
                                  '(FD6) or totorica (FD2) in ['//INI_SECTION_NAME//'].(current_conserving_solver)')
      case default
         call mpih%error_stop(msg=': invalid current conserving solver ['//trim(buff)//'] in  &
      ['//INI_SECTION_NAME//'].(current_conserving_solver)')
      endselect
   endif
   if (self%current_weighting_model /= CONSERVING_CURRENT_WEIGHTING_MODEL) then
      self%current_conserving_solver = LONDRILLO_CURRENT_CONSERVING_SOLVER
      self%esirkepov_q = 0_I4P
   endif

   if (self%particle_weighting_model == GAUSSIAN_WEIGHTING_MODEL .or. &
         self%current_weighting_model == GAUSSIAN_WEIGHTING_MODEL .or. &
         self%field_weighting_model == GAUSSIAN_WEIGHTING_MODEL) then
         call ini_get(file_parameters, INI_SECTION_NAME, 'sigma', self%sigma)

         call ini_get(file_parameters, INI_SECTION_NAME, 'cutoff_sigma', self%cutoff_sigma)
         self%gaussian_support_cells = -1_I4P
         call ini_check()
         call ini_get(file_parameters, INI_SECTION_NAME, 'gaussian_support_cells', self%gaussian_support_cells, default=-1_I4P)
         call ini_check()
         if (self%sigma <= 0._R8P .or. self%cutoff_sigma <= 0._R8P) &
            call mpih%error_stop(msg=': PIC Gaussian weighting requires positive sigma and cutoff_sigma')
   endif

   buff = ''
   call ini_get(file_parameters, INI_SECTION_NAME, 'scheme_time', buff)
   buff = trim(adjustl(buff))
   call ini_check()
   select case(trim(adjustl(buff)))
   case('LEAPFROG', 'leapfrog', 'Leapfrog')
      self%scheme_time = NUM_SCHEME_TIME_PIC_LEAPFROG
   case('RUNGE_KUTTA', 'runge_kutta', 'Runge_Kutta')
      self%scheme_time = NUM_SCHEME_TIME_PIC_RUNGE_KUTTA
   case default
      call mpih%print_message(msg='warning: numerical scheme "'//trim(buff)//'" unknown. Revert back to RK scheme')
      self%scheme_time = NUM_SCHEME_TIME_PIC_RUNGE_KUTTA
   endselect
   contains
      subroutine load_wall_models
      !< Load the wall models of the PEC faces (particle_outflow plan, phase R): `wall_model` for every PEC face
      !< (absorb, default, specular, diffuse, diffuse_elastic), `wall_model_<face>` (face: x_min ... z_max) to override
      !< it on one face, `wall_temperature` (K, the diffuse walls), `wall_drift_{x,y,z}` (m/s, mean velocity of the
      !< diffuse re-emission, default 0), `wall_seed` (counter-based random numbers of the diffuse walls). Phase R6:
      !< `wall_margin` (cells >= 0, default 0, integer: the reflection plane of a PML face, inwards from the interface),
      !< `wall_selector` (face, default; species: `wall_model_{electrons,ions,neutrals}`, default absorb; barrier:
      !< `wall_barrier` V for every PEC face, `wall_barrier_<face>` to override it, `wall_model_reflect` the model of the
      !< reflected particles, default specular; `wall_barrier_model` fixed, default, or coulomb: the potential of
      !< the particles instead of wall_barrier). EXPERIMENTAL (outflow R1s): `wall_absorb` (layer, default: the absorbed
      !< particles go through the PML to its PEC; plane: removed at the plane of the PML face, with the static correction).
      character(99) :: model_buff !< Option value.
      integer(I4P)  :: model      !< Wall model.
      integer(I4P)  :: f          !< Counter.
      real(R8P)     :: barrier    !< Barrier of every face, V.

      model_buff = ''
      call ini_get(file_parameters, INI_SECTION_NAME, 'wall_model', model_buff, default='absorb')
      call ini_check()
      model = wall_model_from_name(model_buff)
      if (model < 0_I4P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wall_model) unknown: "'//trim(model_buff)// &
                                                  '"; accepted: absorb, specular, diffuse, diffuse_elastic')
      self%bc%wall_model = model
      self%bc%wall_model_set = .false.
      do f=1, 6
         model_buff = ''
         call ini_get(file_parameters, INI_SECTION_NAME, 'wall_model_'//FACE_NAMES(f)(4:8), model_buff, default='')
         call ini_check()
         if (len_trim(model_buff) == 0) cycle
         model = wall_model_from_name(model_buff)
         if (model < 0_I4P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wall_model_'//FACE_NAMES(f)(4:8)// &
                                                     ') unknown: "'//trim(model_buff)//'"; accepted: absorb, specular, '// &
                                                     'diffuse, diffuse_elastic')
         self%bc%wall_model(f) = model
         self%bc%wall_model_set(f) = .true.
      enddo
      call ini_get(file_parameters, INI_SECTION_NAME, 'wall_temperature', self%bc%wall_temperature, default=0._R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'wall_drift_x', self%bc%wall_drift(1), default=0._R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'wall_drift_y', self%bc%wall_drift(2), default=0._R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'wall_drift_z', self%bc%wall_drift(3), default=0._R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'wall_seed', self%bc%wall_seed, default=20261218_I4P)
      call ini_check()
      if (self%bc%wall_temperature < 0._R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wall_temperature) must be >= 0 K')
      call ini_get(file_parameters, INI_SECTION_NAME, 'wall_margin', self%bc%wall_margin, default=0._R8P)
      call ini_check()
      if (self%bc%wall_margin < 0._R8P .or. abs(self%bc%wall_margin - anint(self%bc%wall_margin)) > 1.e-12_R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wall_margin) must be a whole number of cells >= 0')
      model_buff = ''
      call ini_get(file_parameters, INI_SECTION_NAME, 'wall_removal_magnetic', self%bc%removal_magnetic, default=.true.)
      call ini_get(file_parameters, INI_SECTION_NAME, 'pml_static_t0', self%bc%static_t0, default=.true.)
      call ini_get(file_parameters, INI_SECTION_NAME, 'wall_absorb', model_buff, default='layer')
      call ini_check()
      select case(trim(adjustl(model_buff)))
      case('layer')
         self%bc%absorb_at_plane = .false.
      case('plane')
         self%bc%absorb_at_plane = .true.
      case default
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wall_absorb) unknown: "'//trim(model_buff)// &
                                  '"; accepted: layer, plane')
      endselect
      model_buff = ''
      call ini_get(file_parameters, INI_SECTION_NAME, 'wall_selector', model_buff, default='face')
      call ini_check()
      self%bc%wall_selector = -1_I4P
      do f=lbound(WALL_SELECTOR_NAMES,1), ubound(WALL_SELECTOR_NAMES,1)
         if (trim(adjustl(model_buff)) == trim(WALL_SELECTOR_NAMES(f))) self%bc%wall_selector = f
      enddo
      if (self%bc%wall_selector < 0_I4P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wall_selector) unknown: "'//trim(model_buff)// &
                                  '"; accepted: face, species, barrier')
      select case(self%bc%wall_selector)
      case(WALL_SELECTOR_SPECIES)
         do f=1, 3
            model_buff = ''
            call ini_get(file_parameters, INI_SECTION_NAME, 'wall_model_'//trim(SPECIES_NAMES(f)), model_buff, &
                         default='absorb')
            call ini_check()
            model = wall_model_from_name(model_buff)
            if (model < 0_I4P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wall_model_'// &
                                                        trim(SPECIES_NAMES(f))//') unknown: "'//trim(model_buff)//'"')
            self%bc%species_model(f) = model
         enddo
      case(WALL_SELECTOR_BARRIER)
         model_buff = ''
         call ini_get(file_parameters, INI_SECTION_NAME, 'wall_barrier_model', model_buff, default='fixed')
         call ini_check()
         select case(trim(adjustl(model_buff)))
         case('fixed')
            self%bc%barrier_coulomb = .false.
         case('coulomb')
            self%bc%barrier_coulomb = .true.
         case default
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wall_barrier_model) unknown: "'//trim(model_buff)// &
                                     '"; accepted: fixed, coulomb')
         endselect
         call ini_get(file_parameters, INI_SECTION_NAME, 'wall_barrier', barrier, default=0._R8P)
         call ini_check()
         self%bc%wall_barrier = barrier
         do f=1, 6
            barrier = huge(1._R8P)
            call ini_get(file_parameters, INI_SECTION_NAME, 'wall_barrier_'//FACE_NAMES(f)(4:8), barrier, &
                         default=huge(1._R8P))
            call ini_check()
            if (barrier /= huge(1._R8P)) self%bc%wall_barrier(f) = barrier
         enddo
         model_buff = ''
         call ini_get(file_parameters, INI_SECTION_NAME, 'wall_model_reflect', model_buff, default='specular')
         call ini_check()
         model = wall_model_from_name(model_buff)
         if (model <= WALL_MODEL_ABSORB) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wall_model_reflect) '// &
                                                              'must be a reflection: "'//trim(model_buff)//'"')
         self%bc%barrier_model = model
         if (self%bc%barrier_coulomb .and. any(self%bc%wall_barrier /= 0._R8P)) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wall_barrier) is not read with wall_barrier_model '// &
                                     'coulomb: remove it')
      endselect
      if (self%bc%wall_selector /= WALL_SELECTOR_FACE .and. any(self%bc%wall_model_set) .and. mpih%myrank == 0) &
         call mpih%print_message('WARNING: ['//INI_SECTION_NAME//'] wall_model_<face> ignored by the '// &
                                 trim(WALL_SELECTOR_NAMES(self%bc%wall_selector))//' selector')
      if (any(self%bc%wall_model /= WALL_MODEL_ABSORB) .and. mpih%myrank == 0) &
         call mpih%print_message('PIC wall models of the PEC faces (x-, x+, y-, y+, z-, z+): '// &
                                 trim(WALL_MODEL_NAMES(self%bc%wall_model(1)))//' '// &
                                 trim(WALL_MODEL_NAMES(self%bc%wall_model(2)))//' '// &
                                 trim(WALL_MODEL_NAMES(self%bc%wall_model(3)))//' '// &
                                 trim(WALL_MODEL_NAMES(self%bc%wall_model(4)))//' '// &
                                 trim(WALL_MODEL_NAMES(self%bc%wall_model(5)))//' '// &
                                 trim(WALL_MODEL_NAMES(self%bc%wall_model(6))))
      endsubroutine load_wall_models
   endsubroutine load_from_file

   subroutine particle_cartesian_grid_index(self, field, grid, q_pic, owned_only)
   !< Compute the grid index corresponding to a particle position. Good for cartesian grids only.
   !<
   !< A particle is first searched in the interior cells of the local blocks (ownership). With several ranks a particle may
   !< leave the blocks of its rank within a time step (RK stages, end-of-step deposit before the migration): it is then
   !< located in the ghost cells of a local block, at most halo_margin_cells() cells outside the interior, so that its
   !< stencil stays within the ghosts (deposits are folded back by reduce_ghost_local/mpi, gathers read exchanged ghosts).
   !< With owned_only the halo search is skipped and a non-owned particle gets a zero row, without errors (injection,
   !< migration). A particle beyond a periodic face is located the same way, in the ghost halo of the block on that face
   !< (the periodic ghosts are images of the opposite interior), until its position is wrapped at the end of the step. A
   !< particle outside the domain across a face without particle closure, or beyond the halo of every local block, stops
   !< the run.
   class(prism_pic_object), intent(inout)        :: self               !< PIC object.
   type(field_object),      intent(in)           :: field              !< The field.
   type(grid_object),       intent(in)           :: grid               !< Grid (sibling realm component, threaded in)
   real(R8P),               intent(in)           :: q_pic(1:,1:)       !< PIC variables.
   logical,                 intent(in), optional :: owned_only         !< Locate owned particles only, no halo search.
   logical                                       :: owned_only_        !< Locate owned particles only, local var.
   integer(I4P)                                  :: n, b               !< Counters
   integer(I4P)                                  :: i_p, j_p, k_p      !< Particle grid indices
   integer(I4P)                                  :: m                  !< Halo margin in cells.
   real(R8P)                                     :: x_own(3)           !< Position clamped inside along absorbing faces.
   logical                                       :: absorbing          !< Some face absorbs.
   integer(I4P)                                  :: d                  !< Counter.

   owned_only_ = .false. ; if (present(owned_only)) owned_only_ = owned_only
   absorbing = self%bc%any_wall()
   associate(blocks_number=>field%blocks_number, ni=>grid%ni, nj=>grid%nj,                                   &
            nk=>grid%nk, ngc=>grid%ngc, dx => field%dxyz(1,:), dy => field%dxyz(2,:), dz => field%dxyz(3,:), &
            np => self%particle_number, emin => field%emin, neighbour_list => self%neighbour_list)

   ! Multi-block: a stencil spilling beyond the owner-block ghosts would be truncated, while the single-block run of the same
   ! domain keeps it (deposits are folded back with field%reduce_ghost_local, gathers read the exchanged ghosts).
   if (blocks_number > 1_I4P .and. self%stencil_radius_cells() > ngc) &
      call mpih%error_stop(msg=': PIC multi-block needs deposit/gather stencils within ngc cells (stencil radius '// &
                               trim(str(self%stencil_radius_cells(),.true.))//', ngc '//trim(str(ngc,.true.))//')')
   ! a particle that leaves the blocks of its rank within a step (towards another rank, or across a periodic face) is
   ! found in the ghost halo, m cells deep, until the end-of-step migration or wrap: with m = 0 the first one stops the run
   if ((mpih%procs_number > 1_I4P .or. any(self%bc%is_periodic)) .and. self%halo_margin_cells(ngc=ngc) < 1_I4P) &
      call mpih%error_stop(msg=': PIC needs ngc >= stencil radius + 2 = '//trim(str(self%stencil_radius_cells()+2_I4P,.true.))// &
                               ' (ngc '//trim(str(ngc,.true.))//'): one ghost cell of halo for the particles that leave '// &
                               'the blocks of their rank within a time step (more ranks or periodic faces)')
   m = self%halo_margin_cells(ngc=ngc)
   do n = 1, np
      ! a particle owned by no block must not keep a stale index
      neighbour_list(:,n) = 0_I4P
      ! beyond an absorbing face (shape partly inside, not yet removed) a particle is owned by the block on that face (the
      ! position clamped inside) and located at its true cell, in the boundary ghosts: its deposits there are dropped
      ! (the part gone to ground), its gathers read zero filtered fields there
      x_own = q_pic(1:3,n)
      if (absorbing) then
         do d=1, 3
            if (self%bc%is_wall(2*d-1)) x_own(d) = max(x_own(d), self%bc%domain_emin(d) + 0.5_R8P*field%dxyz(d,1))
            if (self%bc%is_wall(2*d  )) x_own(d) = min(x_own(d), self%bc%domain_emax(d) - 0.5_R8P*field%dxyz(d,1))
         enddo
      endif
      do b = 1, blocks_number
         i_p = ceiling((x_own(1) - emin(1,b)) / dx(b))
         j_p = ceiling((x_own(2) - emin(2,b)) / dy(b))
         k_p = ceiling((x_own(3) - emin(3,b)) / dz(b))
         if (i_p >= 1_I4P .and. i_p <= ni .and. &
             j_p >= 1_I4P .and. j_p <= nj .and. &
             k_p >= 1_I4P .and. k_p <= nk) then
            if (absorbing) then
               i_p = ceiling((q_pic(1,n) - emin(1,b)) / dx(b))
               j_p = ceiling((q_pic(2,n) - emin(2,b)) / dy(b))
               k_p = ceiling((q_pic(3,n) - emin(3,b)) / dz(b))
               if (min(i_p, j_p, k_p) < 1_I4P-ngc .or. i_p > ni+ngc .or. j_p > nj+ngc .or. k_p > nk+ngc) &
                  call mpih%error_stop(msg=': PIC particle '//trim(str(n,.true.))//' is beyond an absorbing face by more '// &
                                           'than the ghost cells before its removal')
            endif
            neighbour_list(:,n) = [b, i_p, j_p, k_p]
            exit
         endif
      enddo
      if (neighbour_list(1,n) /= 0_I4P .or. owned_only_) cycle
      if (self%bc%is_outside(q_pic(1:3,n))) &
         call mpih%error_stop(msg=': PIC particle '//trim(str(n,.true.))//' is outside the domain across a face without '// &
                                  'particle closure (periodic and absorbing PEC are implemented)')
      do b = 1, blocks_number
         ! the halo of a local block, the position clamped inside along the absorbing faces (as for the ownership)
         i_p = ceiling((x_own(1) - emin(1,b)) / dx(b))
         j_p = ceiling((x_own(2) - emin(2,b)) / dy(b))
         k_p = ceiling((x_own(3) - emin(3,b)) / dz(b))
         if (i_p >= 1_I4P-m .and. i_p <= ni+m .and. &
             j_p >= 1_I4P-m .and. j_p <= nj+m .and. &
             k_p >= 1_I4P-m .and. k_p <= nk+m) then
            if (absorbing) then
               i_p = ceiling((q_pic(1,n) - emin(1,b)) / dx(b))
               j_p = ceiling((q_pic(2,n) - emin(2,b)) / dy(b))
               k_p = ceiling((q_pic(3,n) - emin(3,b)) / dz(b))
               if (min(i_p, j_p, k_p) < 1_I4P-ngc .or. i_p > ni+ngc .or. j_p > nj+ngc .or. k_p > nk+ngc) &
                  call mpih%error_stop(msg=': PIC particle '//trim(str(n,.true.))//' is beyond an absorbing face by more '// &
                                           'than the ghost cells before its removal')
            endif
            neighbour_list(:,n) = [b, i_p, j_p, k_p]
            exit
         endif
      enddo
      if (neighbour_list(1,n) == 0_I4P) &
         call mpih%error_stop(msg=': PIC particle '//trim(str(n,.true.))//' moved beyond the ghost halo of its rank '// &
                                  'within a time step')
   enddo
   endassociate
   endsubroutine particle_cartesian_grid_index

   function halo_margin_cells(self, ngc) result(m)
   !< Cells a particle may lie outside the interior of a local block while its deposit/gather stencil stays within the ghosts.
   class(prism_pic_object), intent(in) :: self !< PIC object.
   integer(I4P),            intent(in) :: ngc  !< Ghost cells number.
   integer(I4P)                        :: m    !< Halo margin in cells.

   m = max(0_I4P, ngc - self%stencil_radius_cells() - 1_I4P)
   endfunction halo_margin_cells

   pure function absorbing_closure_supported(self) result(supported)
   !< The deposit supports the absorbing PEC closure: a conserving current with a matched solver (totorica,
   !< esirkepov_Q6/Q8/Q10; not Q5, whose base lives on the dual nodes), a B-spline particle shape, no tail cleanup.
   class(prism_pic_object), intent(in) :: self      !< PIC object.
   logical                             :: supported !< Absorbing closure supported.

   supported = trim(self%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL .and. self%matched_current() &
               .and. self%esirkepov_q /= 5_I4P .and. (.not.self%esirkepov_tail_cleanup) .and. self%shape_order() >= 0_I4P
   endfunction absorbing_closure_supported

   pure function shape_order(self) result(order)
   !< B-spline order of the particle shape (NGP 0 ... sextic 6), -1 for the other shapes (Gaussian).
   class(prism_pic_object), intent(in) :: self  !< PIC object.
   integer(I4P)                        :: order !< B-spline order.

   select case(trim(self%particle_weighting_model))
   case('NGP')     ; order = 0_I4P
   case('CIC')     ; order = 1_I4P
   case('TSC')     ; order = 2_I4P
   case('cubic')   ; order = 3_I4P
   case('quartic') ; order = 4_I4P
   case('quintic') ; order = 5_I4P
   case('sextic')  ; order = 6_I4P
   case default    ; order = -1_I4P
   endselect
   endfunction shape_order

   pure function removal_depth(self, dxyz) result(depth)
   !< Depth beyond an absorbing face at which a B-spline base shape of order o leaves no weight on the interior nodes: the
   !< support half width (o+1)/2 cells minus the half cell from the face to the last interior node, o/2 cells.
   class(prism_pic_object), intent(in) :: self     !< PIC object.
   real(R8P),               intent(in) :: dxyz(3)  !< Cell sizes.
   real(R8P)                           :: depth(3) !< Depth along each axis.

   depth = 0.5_R8P*real(self%shape_order(), R8P)*dxyz
   endfunction removal_depth

   subroutine remove_absorbed(self, q_pic, dxyz)
   !< Remove the particles whose base shape is entirely beyond an absorbing face (end of a step, after the end-of-step
   !< deposit, before the migration): their charge is added to the absorbed charge, the slots compacted as the migration
   !< does. The caller locates the particles again.
   class(prism_pic_object), intent(inout) :: self         !< PIC object.
   real(R8P),               intent(inout) :: q_pic(1:,1:) !< PIC variables.
   real(R8P),               intent(in)    :: dxyz(3)      !< Cell sizes.
   integer(I4P), allocatable              :: departed(:)  !< Indexes of the absorbed particles.
   integer(I4P), allocatable              :: moves(:,:)   !< Compaction moves [from/to, move].
   real(R8P)                              :: depth(3)     !< Removal depth.
   integer(I4P)                           :: n, n_abs, n_moves

   if (.not.self%bc%any_absorbing()) return
   depth = self%removal_depth(dxyz)
   n_abs = 0_I4P
   do n=1, self%particle_number
      if (self%bc%is_absorbed(q_pic(1:3,n), depth)) n_abs = n_abs + 1_I4P
   enddo
   if (n_abs == 0_I4P) return
   allocate(departed(n_abs))
   n_abs = 0_I4P
   do n=1, self%particle_number
      if (.not.self%bc%is_absorbed(q_pic(1:3,n), depth)) cycle
      n_abs = n_abs + 1_I4P
      departed(n_abs) = n
      self%bc%absorbed_charge = self%bc%absorbed_charge + q_pic(7,n)
   enddo
   self%bc%absorbed_number = self%bc%absorbed_number + n_abs
   call mpih%print_message('PIC absorbed by the faces: '//trim(str(n_abs,.true.))//' particles this step, '// &
                           trim(str(self%bc%absorbed_number,.true.))//' in all, charge '//trim(str(self%bc%absorbed_charge))//' C')
   call compaction_moves(particle_number=self%particle_number, departed=departed, moves=moves, n_moves=n_moves)
   do n=1, n_moves
      q_pic(:,moves(2,n)) = q_pic(:,moves(1,n))
   enddo
   q_pic(:,self%particle_number-n_abs+1:self%particle_number) = 0._R8P
   self%particle_number = self%particle_number - n_abs
   endsubroutine remove_absorbed

   subroutine remove_at_planes(self, q_pic, removed)
   !< Remove the particles absorbed at the planes of the PML faces (bc%removed_at_plane; EXPERIMENTAL, outflow R1s), end
   !< of a step after the end-of-step deposit: their charge is added to the absorbed charge, the slots compacted as the
   !< migration does. The caller deposits the charge again and corrects the field; it locates the particles again.
   class(prism_pic_object), intent(inout) :: self         !< PIC object.
   real(R8P),               intent(inout) :: q_pic(1:,1:) !< PIC variables.
   integer(I4P),            intent(out)   :: removed      !< Particles removed on this rank.
   integer(I4P), allocatable              :: departed(:)  !< Indexes of the removed particles.
   integer(I4P), allocatable              :: moves(:,:)   !< Compaction moves [from/to, move].
   integer(I4P)                           :: n, n_moves

   removed = 0_I4P
   do n=1, self%particle_number
      if (self%bc%removed_at_plane(q_pic(:,n))) removed = removed + 1_I4P
   enddo
   if (removed == 0_I4P) return
   allocate(departed(removed))
   removed = 0_I4P
   do n=1, self%particle_number
      if (.not.self%bc%removed_at_plane(q_pic(:,n))) cycle
      removed = removed + 1_I4P
      departed(removed) = n
      self%bc%absorbed_charge = self%bc%absorbed_charge + q_pic(7,n)
   enddo
   self%bc%absorbed_number = self%bc%absorbed_number + removed
   call compaction_moves(particle_number=self%particle_number, departed=departed, moves=moves, n_moves=n_moves)
   do n=1, n_moves
      q_pic(:,moves(2,n)) = q_pic(:,moves(1,n))
   enddo
   q_pic(:,self%particle_number-removed+1:self%particle_number) = 0._R8P
   self%particle_number = self%particle_number - removed
   endsubroutine remove_at_planes

   subroutine distribute_particles(self, field, grid, q_pic)
   !< Keep only the particles owned by the local blocks: the injection fills the whole set on every rank (same sequence),
   !< each rank keeps its own ones, in injection order, and the local count becomes particle_number. Every particle must be
   !< owned by exactly one rank (checked globally). With one rank nothing moves.
   class(prism_pic_object), intent(inout) :: self         !< PIC object.
   type(field_object),      intent(in)    :: field        !< The field.
   type(grid_object),       intent(in)    :: grid         !< Grid (sibling realm component, threaded in)
   real(R8P),               intent(inout) :: q_pic(1:,1:) !< PIC variables.
   integer(I4P)                           :: n, kept      !< Counters.
   integer(I4P)                           :: total        !< Particles owned by all ranks.
   integer(I4P)                           :: kept_max     !< Largest number of particles owned by one rank.

   self%particle_number = self%particle_number_global
   call self%particle_cartesian_grid_index(field=field, grid=grid, q_pic=q_pic, owned_only=.true.)
   kept = 0_I4P
   do n=1, self%particle_number
      if (self%neighbour_list(1,n) == 0_I4P) cycle
      kept = kept + 1_I4P
      if (kept /= n) q_pic(:,kept) = q_pic(:,n)
   enddo
   if (kept < size(q_pic, dim=2)) q_pic(:,kept+1:) = 0._R8P
   call MPI_ALLREDUCE(kept, total, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (total /= self%particle_number_global) &
      call mpih%error_stop(msg=': PIC particles owned by the ranks '//trim(str(total,.true.))//' instead of '// &
                               trim(str(self%particle_number_global,.true.))//' (particle outside the domain?)')
   call MPI_ALLREDUCE(kept, kept_max, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   if (kept_max > self%particle_capacity) &
      call mpih%error_stop(msg=': PIC distribution: a rank owns '//trim(str(kept_max,.true.))//' particles, more than '// &
                               'the capacity '//trim(str(self%particle_capacity,.true.))//' of its arrays: raise ['// &
                               INI_SECTION_NAME//'].(particle_capacity_factor) to at least '//                       &
                               trim(str(real(kept_max,R8P)*real(mpih%procs_number,R8P)/                               &
                                        real(self%particle_number_global,R8P)))//' (or remove it)')
   self%particle_number = kept
   call self%particle_cartesian_grid_index(field=field, grid=grid, q_pic=q_pic)
   endsubroutine distribute_particles

   subroutine exchange_particles(self, field, grid, departing, arrived, n_arrived)
   !< Hand the departing particles (no longer owned by this rank) to the ranks that own them: every rank receives all the
   !< departing particles (MPI_Allgatherv) and keeps the ones owned by its local blocks, in rank order. Every departing
   !< particle must be claimed by exactly one rank (checked globally; one beyond an absorbing face, not yet removed, is
   !< claimed by the block on that face, its position clamped inside as in the localization).
   class(prism_pic_object), intent(inout) :: self              !< PIC object.
   type(field_object),      intent(in)    :: field             !< The field.
   type(grid_object),       intent(in)    :: grid              !< Grid (sibling realm component, threaded in)
   real(R8P),               intent(in)    :: departing(1:,1:)  !< Departing particles [variable, particle].
   real(R8P), allocatable,  intent(inout) :: arrived(:,:)      !< Arrived particles owned by this rank [variable, particle].
   integer(I4P),            intent(out)   :: n_arrived         !< Number of arrived particles.
   real(R8P),    allocatable              :: all_departing(:,:) !< Departing particles of every rank.
   integer(I4P), allocatable              :: counts(:), displs(:) !< Allgatherv layout (values).
   integer(I4P)                           :: nvar, n_dep, n_all, p, n, b, i_p, j_p, k_p
   integer(I4P)                           :: claimed           !< Particles claimed by all ranks.
   real(R8P)                              :: x_own(3)          !< Position clamped inside along absorbing faces.
   integer(I4P)                           :: d                 !< Axis counter.

   nvar = size(departing, dim=1)
   n_dep = size(departing, dim=2)
   allocate(counts(0:mpih%procs_number-1), displs(0:mpih%procs_number-1))
   call MPI_ALLGATHER(n_dep*nvar, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, MPI_COMM_WORLD, mpih%error)
   displs(0) = 0_I4P
   do p=1, mpih%procs_number-1
      displs(p) = displs(p-1) + counts(p-1)
   enddo
   n_all = sum(counts) / nvar
   n_arrived = 0_I4P
   if (n_all == 0_I4P) return
   allocate(all_departing(nvar, n_all))
   call MPI_ALLGATHERV(departing, n_dep*nvar, MPI_REAL8, all_departing, counts, displs, MPI_REAL8, MPI_COMM_WORLD, &
                       mpih%error)
   if (allocated(arrived)) deallocate(arrived)
   allocate(arrived(nvar, n_all))
   associate(ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, dx=>field%dxyz(1,:), dy=>field%dxyz(2,:), dz=>field%dxyz(3,:), &
             emin=>field%emin)
   do n=1, n_all
      ! beyond an absorbing face (not yet removed) a particle belongs to the block on that face, as in the localization
      x_own = all_departing(1:3,n)
      do d=1, 3
         if (self%bc%is_wall(2*d-1)) x_own(d) = max(x_own(d), self%bc%domain_emin(d) + 0.5_R8P*field%dxyz(d,1))
         if (self%bc%is_wall(2*d  )) x_own(d) = min(x_own(d), self%bc%domain_emax(d) - 0.5_R8P*field%dxyz(d,1))
      enddo
      do b=1, field%blocks_number
         i_p = ceiling((x_own(1) - emin(1,b)) / dx(b))
         j_p = ceiling((x_own(2) - emin(2,b)) / dy(b))
         k_p = ceiling((x_own(3) - emin(3,b)) / dz(b))
         if (i_p >= 1_I4P .and. i_p <= ni .and. j_p >= 1_I4P .and. j_p <= nj .and. k_p >= 1_I4P .and. k_p <= nk) then
            n_arrived = n_arrived + 1_I4P
            arrived(:,n_arrived) = all_departing(:,n)
            exit
         endif
      enddo
   enddo
   endassociate
   call MPI_ALLREDUCE(n_arrived, claimed, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (claimed /= n_all) &
      call mpih%error_stop(msg=': PIC migration: '//trim(str(n_all,.true.))//' departing particles, '// &
                               trim(str(claimed,.true.))//' claimed (particle outside the domain?)')
   endsubroutine exchange_particles

   subroutine migrate_particles(self, field, grid, q_pic)
   !< Hand the particles that left the local blocks to the owner ranks (end of a time step, host arrays). The departed slots
   !< are filled by the last particles (stable for the particles that stay before the first hole), the arrived ones are
   !< appended, then the particles are located again. Collective; with one rank it is a no-op.
   class(prism_pic_object), intent(inout) :: self          !< PIC object.
   type(field_object),      intent(in)    :: field         !< The field.
   type(grid_object),       intent(in)    :: grid          !< Grid (sibling realm component, threaded in)
   real(R8P),               intent(inout) :: q_pic(1:,1:)  !< PIC variables.
   integer(I4P), allocatable              :: departed(:)   !< Indexes of the departing particles.
   integer(I4P), allocatable              :: moves(:,:)    !< Compaction moves [from/to, move].
   real(R8P),    allocatable              :: departing(:,:), arrived(:,:)
   integer(I4P)                           :: n, n_dep, n_arrived, n_moves

   if (mpih%procs_number == 1_I4P) return
   call self%particle_cartesian_grid_index(field=field, grid=grid, q_pic=q_pic, owned_only=.true.)
   n_dep = count(self%neighbour_list(1,1:self%particle_number) == 0_I4P)
   allocate(departed(n_dep), departing(size(q_pic,dim=1), n_dep))
   n_dep = 0_I4P
   do n=1, self%particle_number
      if (self%neighbour_list(1,n) /= 0_I4P) cycle
      n_dep = n_dep + 1_I4P
      departed(n_dep) = n
      departing(:,n_dep) = q_pic(:,n)
   enddo
   call self%exchange_particles(field=field, grid=grid, departing=departing, arrived=arrived, n_arrived=n_arrived)
   call compaction_moves(particle_number=self%particle_number, departed=departed, moves=moves, n_moves=n_moves)
   do n=1, n_moves
      q_pic(:,moves(2,n)) = q_pic(:,moves(1,n))
   enddo
   self%particle_number = self%particle_number - n_dep
   if (self%particle_number + n_arrived > size(q_pic, dim=2)) &
      call mpih%error_stop(msg=': PIC migration: local particles exceed the particle arrays capacity '// &
                               trim(str(size(q_pic, dim=2),.true.))//': raise ['//INI_SECTION_NAME//               &
                               '].(particle_capacity_factor) (or remove it)')
   do n=1, n_arrived
      q_pic(:,self%particle_number+n) = arrived(:,n)
   enddo
   if (self%particle_number + n_arrived < size(q_pic, dim=2)) q_pic(:,self%particle_number+n_arrived+1:) = 0._R8P
   self%particle_number = self%particle_number + n_arrived
   call self%particle_cartesian_grid_index(field=field, grid=grid, q_pic=q_pic)
   endsubroutine migrate_particles

   subroutine set_gaussian_support_cells(self, field)
   !< Automatic Gaussian support radius (gaussian_support_cells < 0 in input): ceiling(cutoff_sigma*sigma/dx_min) + 1 over all
   !< blocks of all ranks. To be called once the grid is final (after the uniform refinement): on the root blocks the support
   !< would be underestimated by 2**iu_ref_levels.
   class(prism_pic_object), intent(inout) :: self    !< PIC object.
   type(field_object),      intent(in)    :: field   !< Field (sibling realm component, threaded in).
   integer(I4P)                           :: b       !< Counter.
   integer(I4P)                           :: support !< Local support radius.

   if (self%gaussian_support_cells >= 0_I4P) return
   if (self%particle_weighting_model /= GAUSSIAN_WEIGHTING_MODEL .and. &
       self%current_weighting_model  /= GAUSSIAN_WEIGHTING_MODEL .and. &
       self%field_weighting_model    /= GAUSSIAN_WEIGHTING_MODEL) return
   support = 0_I4P
   do b=1, field%blocks_number
      support = max(support, ceiling(self%cutoff_sigma*self%sigma/minval(field%dxyz(:,b)), kind=I4P) + 1_I4P)
   enddo
   call MPI_ALLREDUCE(support, self%gaussian_support_cells, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   call mpih%print_message('prism_pic_object: automatic Gaussian support cells = '// &
                           trim(str(self%gaussian_support_cells, .true.)))
   endsubroutine set_gaussian_support_cells

   function stencil_radius_cells(self) result(radius)
   !< Max number of cells, beyond the particle cell, reached by the configured charge, current and field stencils.
   !< B-spline of order o (NGP=0 ... sextic=6, field nD = order n): (o+1)/2 cells; Gaussian: gaussian_support_cells;
   !< binomial filter: one more cell. A conserving current deposits with the particle shape.
   class(prism_pic_object), intent(in) :: self   !< PIC object.
   integer(I4P)                        :: radius !< Stencil radius in cells.

   radius = model_radius(self%particle_weighting_model)
   if (trim(self%current_weighting_model) /= CONSERVING_CURRENT_WEIGHTING_MODEL) &
      radius = max(radius, model_radius(self%current_weighting_model))
   radius = max(radius, model_radius(self%field_weighting_model))
   ! a coherent gather reads with the particle shape, one more cell for the dual nodes of the odd esirkepov_Q<N>
   if (self%coherent_gather()) &
      radius = max(radius, model_radius(self%particle_weighting_model) + merge(1_I4P, 0_I4P, self%gather_dual))
   contains
      function model_radius(model) result(r)
      character(*), intent(in) :: model
      integer(I4P)             :: r
      select case(trim(model))
      case('NGP', '0D')                ; r = 0_I4P
      case('CIC', 'TSC', '1D', '2D')   ; r = 1_I4P
      case('cubic', 'quartic', '3D', '4D') ; r = 2_I4P
      case('quintic', 'sextic', '5D', '6D'); r = 3_I4P
      case('Gaussian')                 ; r = max(0_I4P, self%gaussian_support_cells)
      case default                     ; r = 0_I4P
      endselect
      if (self%filter_deposition) r = r + 1_I4P
      endfunction model_radius
   endfunction stencil_radius_cells

   subroutine NGP_charge_weighting(self, field, grid, q, q_pic, nv)
   !!< Nearest Grid Point weighting of particle quantities to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:,&
                                                  1-grid%ngc:,&
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.

   call bspline_charge_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=0_I4P)
   endsubroutine NGP_charge_weighting

   subroutine CIC_charge_weighting(self, field, grid, q, q_PIC, nv)
   !< Cloud-in-Cell weighting of particle quantities to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_PIC(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.

   call bspline_charge_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=1_I4P)
   endsubroutine CIC_charge_weighting

   subroutine TSC_charge_weighting(self, field, grid, q, q_pic, nv)
   !!< Triangular Shaped Cloud weighting of particle quantities to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.

   call bspline_charge_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=2_I4P)
   endsubroutine TSC_charge_weighting

   subroutine cubic_charge_weighting(self, field, grid, q, q_pic, nv)
   !!< Cubic B-spline weighting of particle charge to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< PIC object.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Charge variable index.

   call bspline_charge_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=3_I4P)
   endsubroutine cubic_charge_weighting

   subroutine quartic_charge_weighting(self, field, grid, q, q_pic, nv)
   !!< Quartic B-spline weighting of particle charge to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< PIC object.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Charge variable index.

   call bspline_charge_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=4_I4P)
   endsubroutine quartic_charge_weighting

   subroutine quintic_charge_weighting(self, field, grid, q, q_pic, nv)
   !!< Quintic B-spline weighting of particle charge to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< PIC object.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Charge variable index.

   call bspline_charge_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=5_I4P)
   endsubroutine quintic_charge_weighting

   subroutine sextic_charge_weighting(self, field, grid, q, q_pic, nv)
   !!< Sextic B-spline weighting of particle charge to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< PIC object.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Charge variable index.

   call bspline_charge_weighting( &
        self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=6_I4P)
   endsubroutine sextic_charge_weighting

   subroutine bspline_charge_weighting(self, field, grid, q, q_pic, nv, order)
   !< Deposit particle charge density with the fixed (order+1)^3 B-spline support.
   implicit none
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv
   integer(I4P),            intent(in)    :: order
   integer(I4P)                           :: n, i, j, k
   integer(I4P)                           :: i_p, j_p, k_p, b_p
   integer(I4P)                           :: i_min, i_max
   integer(I4P)                           :: j_min, j_max
   integer(I4P)                           :: k_min, k_max
   real(R8P)                              :: dx, dy, dz
   real(R8P)                              :: wx, wy, wz, weight
   integer(I4P)                           :: i_lo, j_lo, k_lo
   real(R8P)                              :: wx_closed(7), wy_closed(7), wz_closed(7)
   logical                                :: in_bounds !< The stencil is within the cell-center arrays.
   real(R8P)                              :: charge_density
   logical                                :: closed

   associate(x_cell=>field%x_cell, y_cell=>field%y_cell, z_cell=>field%z_cell)

   q(nv,:,:,:,:) = 0.0_R8P

   do n = 1, self%particle_number
      b_p = self%neighbour_list(1,n)
      i_p = self%neighbour_list(2,n)
      j_p = self%neighbour_list(3,n)
      k_p = self%neighbour_list(4,n)

      dx = field%dxyz(1,b_p)
      dy = field%dxyz(2,b_p)
      dz = field%dxyz(3,b_p)
      charge_density = q_pic(7,n) / (dx * dy * dz)

      call set_bspline_stencil(order=order, x_p=q_pic(1,n), x_c=x_cell(i_p,b_p), &
                               i_p=i_p, i_min=i_min, i_max=i_max)
      call set_bspline_stencil(order=order, x_p=q_pic(2,n), x_c=y_cell(j_p,b_p), &
                               i_p=j_p, i_min=j_min, i_max=j_max)
      call set_bspline_stencil(order=order, x_p=q_pic(3,n), x_c=z_cell(k_p,b_p), &
                               i_p=k_p, i_min=k_min, i_max=k_max)

      if (self%filter_deposition) then
         i_min = i_min - 1_I4P ; i_max = i_max + 1_I4P
         j_min = j_min - 1_I4P ; j_max = j_max + 1_I4P
         k_min = k_min - 1_I4P ; k_max = k_max + 1_I4P
      endif

      ! Unfiltered shapes: close each 1D stencil to sum exactly 1 (bspline_closed_weights); the Esirkepov current is built
      ! from the same closed weights, so rho and the current stay consistent.
      closed = .not.self%filter_deposition
      in_bounds = i_min >= lbound(x_cell,1) .and. i_max <= ubound(x_cell,1) .and. &
                  j_min >= lbound(y_cell,1) .and. j_max <= ubound(y_cell,1) .and. &
                  k_min >= lbound(z_cell,1) .and. k_max <= ubound(z_cell,1)
      if (closed .and. (.not.in_bounds) .and. self%bc%any_wall()) then
         ! a particle beyond an absorbing face: its stencil may pass the ghost cells, whose part is dropped below; the
         ! closed weights on the analytic centers of the whole stencil, as the Esirkepov current builds them
         i_lo = i_min ; j_lo = j_min ; k_lo = k_min
         call bspline_closed_weights(order=order,x_p=q_pic(1,n),x_cell=analytic_centers(x_cell(1,b_p),dx,i_min,i_max), &
                                     dx=dx,w=wx_closed(1:i_max-i_min+1))
         call bspline_closed_weights(order=order,x_p=q_pic(2,n),x_cell=analytic_centers(y_cell(1,b_p),dy,j_min,j_max), &
                                     dx=dy,w=wy_closed(1:j_max-j_min+1))
         call bspline_closed_weights(order=order,x_p=q_pic(3,n),x_cell=analytic_centers(z_cell(1,b_p),dz,k_min,k_max), &
                                     dx=dz,w=wz_closed(1:k_max-k_min+1))
      elseif (closed .and. in_bounds) then
         i_lo = i_min ; j_lo = j_min ; k_lo = k_min
         call bspline_closed_weights(order=order,x_p=q_pic(1,n),x_cell=x_cell(i_min:i_max,b_p),dx=dx, &
                                     w=wx_closed(1:i_max-i_min+1))
         call bspline_closed_weights(order=order,x_p=q_pic(2,n),x_cell=y_cell(j_min:j_max,b_p),dx=dy, &
                                     w=wy_closed(1:j_max-j_min+1))
         call bspline_closed_weights(order=order,x_p=q_pic(3,n),x_cell=z_cell(k_min:k_max,b_p),dx=dz, &
                                     w=wz_closed(1:k_max-k_min+1))
      else
         closed = .false.
      endif

      i_min = max(i_min, lbound(q,dim=2)) ; i_max = min(i_max, ubound(q,dim=2))
      j_min = max(j_min, lbound(q,dim=3)) ; j_max = min(j_max, ubound(q,dim=3))
      k_min = max(k_min, lbound(q,dim=4)) ; k_max = min(k_max, ubound(q,dim=4))

      do k = k_min, k_max
         if (closed) then
            wz = wz_closed(k-k_lo+1)
         else
            wz = effective_bspline_weight(order=order, r=(q_pic(3,n) - z_cell(k,b_p)) / dz, &
                                          filter=self%filter_deposition)
         endif
         do j = j_min, j_max
            if (closed) then
               wy = wy_closed(j-j_lo+1)
            else
               wy = effective_bspline_weight(order=order, r=(q_pic(2,n) - y_cell(j,b_p)) / dy, &
                                             filter=self%filter_deposition)
            endif
            do i = i_min, i_max
               if (closed) then
                  wx = wx_closed(i-i_lo+1)
               else
                  wx = effective_bspline_weight(order=order, r=(q_pic(1,n) - x_cell(i,b_p)) / dx, &
                                                filter=self%filter_deposition)
               endif
               weight = wx * wy * wz
               q(nv,i,j,k,b_p) = q(nv,i,j,k,b_p) + charge_density * weight
            enddo
         enddo
      enddo
   enddo

   endassociate
   endsubroutine bspline_charge_weighting

   pure subroutine bspline_closed_weights(order, x_p, x_cell, dx, w, pu_error)
   !< Close the unfiltered B-spline weights of one stencil to sum to 1 by changing only the largest one.
   !< The raw sum misses 1 by the roundoff of the cell-center spacing (x_cell is not exactly equispaced in floating point).
   !< That residual depends on the stencil: for a C0 shape (CIC) it jumps when the stencil changes, so the Esirkepov line
   !< sums no longer vanish and a spurious current runs to the domain boundary. Closing every stencil removes it.
   implicit none
   integer(I4P), intent(in)            :: order     !< B-spline order (0=NGP ... 6=sextic).
   real(R8P),    intent(in)            :: x_p       !< Particle coordinate.
   real(R8P),    intent(in)            :: x_cell(1:) !< Cell centers of the stencil.
   real(R8P),    intent(in)            :: dx        !< Cell size.
   real(R8P),    intent(out)           :: w(1:)     !< Closed weights of the stencil.
   real(R8P),    intent(out), optional :: pu_error  !< |raw sum - 1| before the closure.
   real(R8P)                           :: sum_other
   integer(I4P)                        :: i, largest, n

   n = size(x_cell)
   do i=1,n
      w(i) = bspline_weight(order=order,r=(x_p-x_cell(i))/dx)
   enddo
   largest = maxloc(w(1:n),dim=1)
   sum_other = 0._R8P
   do i=1,n
      if (i /= largest) sum_other = sum_other + w(i)
   enddo
   if (present(pu_error)) pu_error = abs(sum_other + w(largest) - 1._R8P)
   w(largest) = 1._R8P - sum_other
   endsubroutine bspline_closed_weights

   pure subroutine bspline_closed_derivative_weights(order, x_p, x_cell, dx, dw)
   !< Derivative with respect to the particle coordinate of the B-spline weights of one stencil, d w_i / d x_p, closed to
   !< sum to 0 by changing only the largest in magnitude (the weights sum to 1 at every x_p). The cardinal identity
   !< B_m'(r) = B_(m-1)(r + 1/2) - B_(m-1)(r - 1/2) gives it exactly from the weights one order lower: no difference of
   !< nearby values, no roundoff growth. B_m' is continuous for m >= 2 (TSC and up); for CIC it is the NGP convention at a
   !< node (the owning cell is (-1/2, +1/2]). Used by the t0 current, the dt -> 0 limit of the Esirkepov chord
   !< (initialize_pic_conserving_current_time_zero): order >= 1 only, NGP has no derivative.
   implicit none
   integer(I4P), intent(in)  :: order      !< B-spline order (1=CIC ... 6=sextic).
   real(R8P),    intent(in)  :: x_p        !< Particle coordinate.
   real(R8P),    intent(in)  :: x_cell(1:) !< Cell centers of the stencil.
   real(R8P),    intent(in)  :: dx         !< Cell size.
   real(R8P),    intent(out) :: dw(1:)     !< Closed derivative weights of the stencil [1/length].
   real(R8P)                 :: r, sum_other
   integer(I4P)              :: i, largest, n

   n = size(x_cell)
   do i=1,n
      r = (x_p-x_cell(i))/dx
      dw(i) = (bspline_weight(order=order-1_I4P,r=r+0.5_R8P) - bspline_weight(order=order-1_I4P,r=r-0.5_R8P))/dx
   enddo
   largest = maxloc(abs(dw(1:n)),dim=1)
   sum_other = 0._R8P
   do i=1,n
      if (i /= largest) sum_other = sum_other + dw(i)
   enddo
   dw(largest) = -sum_other
   endsubroutine bspline_closed_derivative_weights

   pure function effective_gaussian_derivative(r, shift, cutoff_limit, filter) result(dweight)
   !< Derivative with respect to r of effective_gaussian_weight (zero beyond the cutoff, as the weight).
   implicit none
   real(R8P), intent(in) :: r
   real(R8P), intent(in) :: shift
   real(R8P), intent(in) :: cutoff_limit
   logical,   intent(in) :: filter
   real(R8P)             :: dweight

   if (filter) then
      dweight = -0.25_R8P*(r + shift)*gaussian_weight(r=r + shift, cutoff_limit=cutoff_limit) &
                -0.50_R8P* r         *gaussian_weight(r=r,         cutoff_limit=cutoff_limit) &
                -0.25_R8P*(r - shift)*gaussian_weight(r=r - shift, cutoff_limit=cutoff_limit)
   else
      dweight = -r*gaussian_weight(r=r, cutoff_limit=cutoff_limit)
   endif
   endfunction effective_gaussian_derivative

   subroutine Gaussian_charge_weighting(self, field, grid, q, q_PIC, nv)
   !< Gaussian weighting of particle charge density to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                    !< PIC object.
   type(field_object),      intent(inout) :: field                   !< The field.
   type(grid_object),       intent(in)    :: grid                    !< Grid object.
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                   1-grid%ngc:, &
                                                   1-grid%ngc:,1:)   !< Field variables.
   real(R8P),               intent(in)    :: q_PIC(1:,1:)            !< PIC variables.
   integer(I4P),            intent(in)    :: nv                      !< Charge-density variable index.
   integer(I4P)                           :: n                       !< Particle counter.
   integer(I4P)                           :: i,j,k                   !< Grid counters.
   integer(I4P)                           :: i_p,j_p,k_p,b_p         !< Particle grid indices.
   integer(I4P)                           :: i_min,i_max             !< Weighting bounds.
   integer(I4P)                           :: j_min,j_max             !< Weighting bounds.
   integer(I4P)                           :: k_min,k_max             !< Weighting bounds.
   integer(I4P)                           :: ni_sigma                !< Support radius along x.
   integer(I4P)                           :: nj_sigma                !< Support radius along y.
   integer(I4P)                           :: nk_sigma                !< Support radius along z.
   real(R8P)                              :: dx,dy,dz                !< Grid spacings.
   real(R8P)                              :: sigma_x                 !< Gaussian standard deviation along x.
   real(R8P)                              :: sigma_y                 !< Gaussian standard deviation along y.
   real(R8P)                              :: sigma_z                 !< Gaussian standard deviation along z.
   real(R8P)                              :: rx,ry,rz                !< Normalized particle-cell distances.
   real(R8P)                              :: wx,wy,wz                !< One-dimensional Gaussian weights.
   real(R8P)                              :: weight                  !< Three-dimensional Gaussian weight.
   real(R8P)                              :: weight_sum              !< Discrete normalization factor.
   real(R8P)                              :: inverse_cell_volume     !< Inverse cell volume.
   real(R8P)                              :: cutoff_limit            !< Cutoff including roundoff tolerance.
   real(R8P)                              :: sx, sy, sz              !< Grid spacing in Gaussian-width units.

   associate(x_cell=>field%x_cell, y_cell=>field%y_cell, z_cell=>field%z_cell, sigma=>self%sigma, cutoff_sigma=>self%cutoff_sigma)

   ! Reset the charge density before depositing the current particle distribution.
   q(nv,:,:,:,:) = 0._R8P

   do n=1, self%particle_number
      ! Get particle block and grid indices.
      b_p = self%neighbour_list(1,n)
      i_p = self%neighbour_list(2,n)
      j_p = self%neighbour_list(3,n)
      k_p = self%neighbour_list(4,n)

      dx = field%dxyz(1,b_p)
      dy = field%dxyz(2,b_p)
      dz = field%dxyz(3,b_p)

      sigma_x = sigma
      sigma_y = sigma
      sigma_z = sigma
      cutoff_limit = cutoff_sigma + 64._R8P*epsilon(cutoff_sigma)*max(1._R8P, abs(cutoff_sigma))
      sx = dx / sigma_x
      sy = dy / sigma_y
      sz = dz / sigma_z

      inverse_cell_volume = 1._R8P / (dx*dy*dz)

      ! Fixed compact support radius for Gaussian loops.
      ni_sigma = self%gaussian_support_cells
      nj_sigma = self%gaussian_support_cells
      nk_sigma = self%gaussian_support_cells
      if (self%filter_deposition) then
         ni_sigma = ni_sigma + 1_I4P
         nj_sigma = nj_sigma + 1_I4P
         nk_sigma = nk_sigma + 1_I4P
      endif

      ! Restrict the support to the locally available grid, including ghost cells. !Parte da rivedere, perchè alla frontiera hai una
      ! distribuzione asimmetrica, che taglia e riscala di conseguenza
      i_min = max(i_p-ni_sigma, lbound(q,dim=2))
      i_max = min(i_p+ni_sigma, ubound(q,dim=2))

      j_min = max(j_p-nj_sigma, lbound(q,dim=3))
      j_max = min(j_p+nj_sigma, ubound(q,dim=3))

      k_min = max(k_p-nk_sigma, lbound(q,dim=4))
      k_max = min(k_p+nk_sigma, ubound(q,dim=4))

      ! Compute the discrete normalization factor over the effective support.
      weight_sum = 0._R8P

      do k=k_min, k_max
         rz = (q_PIC(3,n)-z_cell(k,b_p))/sigma_z
         wz = effective_gaussian_weight(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
         if (wz <= 0._R8P) cycle
         do j=j_min, j_max
            ry = (q_PIC(2,n)-y_cell(j,b_p))/sigma_y
            wy = effective_gaussian_weight(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wy <= 0._R8P) cycle
            do i=i_min, i_max
               rx = (q_PIC(1,n)-x_cell(i,b_p))/sigma_x
               wx = effective_gaussian_weight(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wx <= 0._R8P) cycle
               weight_sum = weight_sum + wx*wy*wz
            enddo
         enddo
      enddo

      ! Deposit the particle charge density.
      if (weight_sum > tiny(1._R8P)) then
         do k=k_min, k_max
            rz = (q_PIC(3,n)-z_cell(k,b_p))/sigma_z
            wz = effective_gaussian_weight(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wz <= 0._R8P) cycle
            do j=j_min, j_max
               ry = (q_PIC(2,n)-y_cell(j,b_p))/sigma_y
               wy = effective_gaussian_weight(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wy <= 0._R8P) cycle
               do i=i_min, i_max
                  rx = (q_PIC(1,n)-x_cell(i,b_p))/sigma_x
                  wx = effective_gaussian_weight(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
                  if (wx <= 0._R8P) cycle
                  weight = wx*wy*wz/weight_sum
                  q(nv,i,j,k,b_p) = q(nv,i,j,k,b_p) + q_PIC(7,n)*inverse_cell_volume*weight
               enddo
            enddo
         enddo
      endif
   enddo
   endassociate
   endsubroutine Gaussian_charge_weighting

   subroutine NGP_current_weighting(self, field, grid, q, q_pic, nv)
   !!< Nearest Grid Point weighting of particle quantities to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:,&
                                                  1-grid%ngc:,&
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.

   call bspline_current_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=0_I4P)
   endsubroutine NGP_current_weighting

   subroutine CIC_current_weighting(self, field, grid, q, q_pic, nv)
   !< Cloud-in-Cell weighting of particle quantities to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.

   call bspline_current_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=1_I4P)
   endsubroutine CIC_current_weighting

   subroutine TSC_current_weighting(self, field, grid, q, q_pic, nv)
   !< Triangular-Shaped-Cloud weighting of particle current density to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.

   call bspline_current_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=2_I4P)
   endsubroutine TSC_current_weighting

   subroutine cubic_current_weighting(self, field, grid, q, q_pic, nv)
   !< Cubic B-spline weighting of particle current density to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.

   call bspline_current_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=3_I4P)
   endsubroutine cubic_current_weighting

   subroutine quartic_current_weighting(self, field, grid, q, q_pic, nv)
   !< Quartic B-spline weighting of particle current density to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.

   call bspline_current_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=4_I4P)
   endsubroutine quartic_current_weighting

   subroutine quintic_current_weighting(self, field, grid, q, q_pic, nv)
   !< Quintic B-spline weighting of particle current density to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.

   call bspline_current_weighting(self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=5_I4P)
   endsubroutine quintic_current_weighting

   subroutine sextic_current_weighting(self, field, grid, q, q_pic, nv)
   !< Sextic B-spline weighting of particle current density to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                 !< External fields.
   type(field_object),      intent(inout) :: field                !< The field.
   type(grid_object),       intent(in)    :: grid                 !< Grid (sibling realm component, threaded in).
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:) !< Field variables.
   real(R8P),               intent(in)    :: q_pic(1:,1:)         !< PIC variables.
   integer(I4P),            intent(in)    :: nv                   !< Number of variables.

   call bspline_current_weighting( &
        self=self, field=field, grid=grid, q=q, q_pic=q_pic, nv=nv, order=6_I4P)
   endsubroutine sextic_current_weighting

   subroutine bspline_current_weighting(self, field, grid, q, q_pic, nv, order)
   !< Deposit particle current density with B-spline support and optional binomial filtering.
   implicit none
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv
   integer(I4P),            intent(in)    :: order
   integer(I4P)                           :: n, i, j, k
   integer(I4P)                           :: i_p, j_p, k_p, b_p
   integer(I4P)                           :: i_min, i_max
   integer(I4P)                           :: j_min, j_max
   integer(I4P)                           :: k_min, k_max
   real(R8P)                              :: dx, dy, dz
   real(R8P)                              :: wx, wy, wz, weight
   real(R8P)                              :: prefactor
   real(R8P)                              :: jx, jy, jz

   associate(x_cell=>field%x_cell, y_cell=>field%y_cell, z_cell=>field%z_cell)

   q(nv-3:nv-1,:,:,:,:) = 0.0_R8P

   do n = 1, self%particle_number
      b_p = self%neighbour_list(1,n)
      i_p = self%neighbour_list(2,n)
      j_p = self%neighbour_list(3,n)
      k_p = self%neighbour_list(4,n)

      dx = field%dxyz(1,b_p)
      dy = field%dxyz(2,b_p)
      dz = field%dxyz(3,b_p)
      prefactor = q_pic(7,n) / (dx * dy * dz)
      jx = prefactor * q_pic(4,n)
      jy = prefactor * q_pic(5,n)
      jz = prefactor * q_pic(6,n)

      call set_bspline_stencil(order=order, x_p=q_pic(1,n), x_c=x_cell(i_p,b_p), &
                               i_p=i_p, i_min=i_min, i_max=i_max)
      call set_bspline_stencil(order=order, x_p=q_pic(2,n), x_c=y_cell(j_p,b_p), &
                               i_p=j_p, i_min=j_min, i_max=j_max)
      call set_bspline_stencil(order=order, x_p=q_pic(3,n), x_c=z_cell(k_p,b_p), &
                               i_p=k_p, i_min=k_min, i_max=k_max)

      if (self%filter_deposition) then
         i_min = i_min - 1_I4P ; i_max = i_max + 1_I4P
         j_min = j_min - 1_I4P ; j_max = j_max + 1_I4P
         k_min = k_min - 1_I4P ; k_max = k_max + 1_I4P
      endif

      i_min = max(i_min, lbound(q,dim=2)) ; i_max = min(i_max, ubound(q,dim=2))
      j_min = max(j_min, lbound(q,dim=3)) ; j_max = min(j_max, ubound(q,dim=3))
      k_min = max(k_min, lbound(q,dim=4)) ; k_max = min(k_max, ubound(q,dim=4))

      do k = k_min, k_max
         wz = effective_bspline_weight(order=order, r=(q_pic(3,n) - z_cell(k,b_p)) / dz, &
                                       filter=self%filter_deposition)
         do j = j_min, j_max
            wy = effective_bspline_weight(order=order, r=(q_pic(2,n) - y_cell(j,b_p)) / dy, &
                                          filter=self%filter_deposition)
            do i = i_min, i_max
               wx = effective_bspline_weight(order=order, r=(q_pic(1,n) - x_cell(i,b_p)) / dx, &
                                             filter=self%filter_deposition)
               weight = wx * wy * wz
               q(nv-3,i,j,k,b_p) = q(nv-3,i,j,k,b_p) + jx * weight
               q(nv-2,i,j,k,b_p) = q(nv-2,i,j,k,b_p) + jy * weight
               q(nv-1,i,j,k,b_p) = q(nv-1,i,j,k,b_p) + jz * weight
            enddo
         enddo
      enddo
   enddo

   endassociate
   endsubroutine bspline_current_weighting

   subroutine Gaussian_current_weighting(self, field, grid, q, q_PIC, nv)
   !< Gaussian weighting of particle current density to the grid.
   implicit none
   class(prism_pic_object), intent(inout) :: self                    !< PIC object.
   type(field_object),      intent(inout) :: field                   !< The field.
   type(grid_object),       intent(in)    :: grid                    !< Grid object.
   real(R8P),               intent(inout) :: q(1:,1-grid%ngc:,  &
                                                   1-grid%ngc:, &
                                                   1-grid%ngc:,1:)   !< Field variables.
   real(R8P),               intent(in)    :: q_PIC(1:,1:)            !< PIC variables.
   integer(I4P),            intent(in)    :: nv                      !< Index following Jx, Jy, Jz.
   integer(I4P)                           :: n                       !< Particle counter.
   integer(I4P)                           :: i,j,k                   !< Grid counters.
   integer(I4P)                           :: i_p,j_p,k_p,b_p         !< Particle grid indices.
   integer(I4P)                           :: i_min,i_max             !< Weighting bounds.
   integer(I4P)                           :: j_min,j_max             !< Weighting bounds.
   integer(I4P)                           :: k_min,k_max             !< Weighting bounds.
   integer(I4P)                           :: ni_sigma                !< Support radius along x.
   integer(I4P)                           :: nj_sigma                !< Support radius along y.
   integer(I4P)                           :: nk_sigma                !< Support radius along z.
   real(R8P)                              :: dx,dy,dz                !< Grid spacings.
   real(R8P)                              :: sigma_x                 !< Gaussian standard deviation along x.
   real(R8P)                              :: sigma_y                 !< Gaussian standard deviation along y.
   real(R8P)                              :: sigma_z                 !< Gaussian standard deviation along z.
   real(R8P)                              :: rx,ry,rz                !< Normalized particle-cell distances.
   real(R8P)                              :: wx,wy,wz                !< One-dimensional Gaussian weights.
   real(R8P)                              :: weight                  !< Normalized three-dimensional weight.
   real(R8P)                              :: weight_sum              !< Discrete normalization factor.
   real(R8P)                              :: inverse_cell_volume     !< Inverse cell volume.
   real(R8P)                              :: current_prefactor(3)    !< Qp*vp/volume.
   real(R8P)                              :: cutoff_limit            !< Cutoff including roundoff tolerance.
   real(R8P)                              :: sx, sy, sz              !< Grid spacing in Gaussian-width units.

   associate(x_cell=>field%x_cell, y_cell=>field%y_cell, z_cell=>field%z_cell, sigma=>self%sigma, cutoff_sigma=>self%cutoff_sigma)

   ! Reset the current density before depositing the current particle distribution.
   q(nv-3:nv-1,:,:,:,:) = 0._R8P

   do n=1, self%particle_number
      ! Get particle block and grid indices.
      b_p = self%neighbour_list(1,n)
      i_p = self%neighbour_list(2,n)
      j_p = self%neighbour_list(3,n)
      k_p = self%neighbour_list(4,n)
      dx = field%dxyz(1,b_p)
      dy = field%dxyz(2,b_p)
      dz = field%dxyz(3,b_p)
      sigma_x = sigma
      sigma_y = sigma
      sigma_z = sigma
      cutoff_limit = cutoff_sigma + 64._R8P*epsilon(cutoff_sigma)*max(1._R8P, abs(cutoff_sigma))
      sx = dx/sigma_x
      sy = dy/sigma_y
      sz = dz/sigma_z
      inverse_cell_volume = 1._R8P/(dx*dy*dz)
      current_prefactor(1) = q_PIC(7,n)*q_PIC(4,n)*inverse_cell_volume
      current_prefactor(2) = q_PIC(7,n)*q_PIC(5,n)*inverse_cell_volume
      current_prefactor(3) = q_PIC(7,n)*q_PIC(6,n)*inverse_cell_volume

      ! Fixed compact support radius for Gaussian loops.
      ni_sigma = self%gaussian_support_cells
      nj_sigma = self%gaussian_support_cells
      nk_sigma = self%gaussian_support_cells
      if (self%filter_deposition) then
         ni_sigma = ni_sigma + 1_I4P
         nj_sigma = nj_sigma + 1_I4P
         nk_sigma = nk_sigma + 1_I4P
      endif

      ! Restrict the support to the locally available grid, including ghost cells.
      i_min = max(i_p-ni_sigma, lbound(q,dim=2))
      i_max = min(i_p+ni_sigma, ubound(q,dim=2))
      j_min = max(j_p-nj_sigma, lbound(q,dim=3))
      j_max = min(j_p+nj_sigma, ubound(q,dim=3))
      k_min = max(k_p-nk_sigma, lbound(q,dim=4))
      k_max = min(k_p+nk_sigma, ubound(q,dim=4))

      ! Compute the discrete normalization factor over the effective support.
      weight_sum = 0._R8P
      do k=k_min, k_max
         rz = (q_PIC(3,n)-z_cell(k,b_p))/sigma_z
         wz = effective_gaussian_weight(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
         if (wz <= 0._R8P) cycle
         do j=j_min, j_max
            ry = (q_PIC(2,n)-y_cell(j,b_p))/sigma_y
            wy = effective_gaussian_weight(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wy <= 0._R8P) cycle
            do i=i_min, i_max
               rx = (q_PIC(1,n)-x_cell(i,b_p))/sigma_x
               wx = effective_gaussian_weight(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wx <= 0._R8P) cycle
               weight_sum = weight_sum + wx*wy*wz
            enddo
         enddo
      enddo

      ! Deposit the particle current density.
      if (weight_sum > tiny(1._R8P)) then
         do k=k_min, k_max
            rz = (q_PIC(3,n)-z_cell(k,b_p))/sigma_z
            wz = effective_gaussian_weight(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wz <= 0._R8P) cycle
            do j=j_min, j_max
               ry = (q_PIC(2,n)-y_cell(j,b_p))/sigma_y
               wy = effective_gaussian_weight(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wy <= 0._R8P) cycle
               do i=i_min, i_max
                  rx = (q_PIC(1,n)-x_cell(i,b_p))/sigma_x
                  wx = effective_gaussian_weight(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
                  if (wx <= 0._R8P) cycle
                  weight = wx*wy*wz/weight_sum
                  q(nv-3,i,j,k,b_p) = q(nv-3,i,j,k,b_p) + &
                                       current_prefactor(1)*weight
                  q(nv-2,i,j,k,b_p) = q(nv-2,i,j,k,b_p) + &
                                       current_prefactor(2)*weight
                  q(nv-1,i,j,k,b_p) = q(nv-1,i,j,k,b_p) + &
                                       current_prefactor(3)*weight
               enddo
            enddo
         enddo
      endif
   enddo
   endassociate
   end subroutine Gaussian_current_weighting

      subroutine zeroD_field_weighting(self, field, grid, pic_fields, q, q_pic, nv)
   !< Zeroth-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: pic_fields(1:,1:)
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv

   call bspline_field_weighting(self       = self,       &
                                field      = field,      &
                                grid       = grid,       &
                                pic_fields = pic_fields, &
                                q          = q,          &
                                q_pic      = q_pic,      &
                                nv         = nv,         &
                                order      = 0_I4P)
   endsubroutine zeroD_field_weighting

   subroutine oneD_field_weighting(self, field, grid, pic_fields, q, q_pic, nv)
   !< First-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: pic_fields(1:,1:)
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv

   call bspline_field_weighting(self       = self,       &
                                field      = field,      &
                                grid       = grid,       &
                                pic_fields = pic_fields, &
                                q          = q,          &
                                q_pic      = q_pic,      &
                                nv         = nv,         &
                                order      = 1_I4P)
   endsubroutine oneD_field_weighting

   subroutine twoD_field_weighting(self, field, grid, pic_fields, q, q_pic, nv)
   !< Second-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: pic_fields(1:,1:)
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv

   call bspline_field_weighting(self       = self,       &
                                field      = field,      &
                                grid       = grid,       &
                                pic_fields = pic_fields, &
                                q          = q,          &
                                q_pic      = q_pic,      &
                                nv         = nv,         &
                                order      = 2_I4P)
   endsubroutine twoD_field_weighting

   subroutine threeD_field_weighting(self, field, grid, pic_fields, q, q_pic, nv)
   !< Third-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: pic_fields(1:,1:)
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv

   call bspline_field_weighting(self       = self,       &
                                field      = field,      &
                                grid       = grid,       &
                                pic_fields = pic_fields, &
                                q          = q,          &
                                q_pic      = q_pic,      &
                                nv         = nv,         &
                                order      = 3_I4P)
   endsubroutine threeD_field_weighting

   subroutine fourD_field_weighting(self, field, grid, pic_fields, q, q_pic, nv)
   !< Fourth-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: pic_fields(1:,1:)
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv

   call bspline_field_weighting(self       = self,       &
                                field      = field,      &
                                grid       = grid,       &
                                pic_fields = pic_fields, &
                                q          = q,          &
                                q_pic      = q_pic,      &
                                nv         = nv,         &
                                order      = 4_I4P)
   endsubroutine fourD_field_weighting

   subroutine fiveD_field_weighting(self, field, grid, pic_fields, q, q_pic, nv)
   !< Fifth-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: pic_fields(1:,1:)
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv

   call bspline_field_weighting(self       = self,       &
                                field      = field,      &
                                grid       = grid,       &
                                pic_fields = pic_fields, &
                                q          = q,          &
                                q_pic      = q_pic,      &
                                nv         = nv,         &
                                order      = 5_I4P)
   endsubroutine fiveD_field_weighting

   subroutine sixD_field_weighting(self, field, grid, pic_fields, q, q_pic, nv)
   !< Sixth-order spatial interpolation of cell-centered fields to particle locations.
   implicit none
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: pic_fields(1:,1:)
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv

   call bspline_field_weighting(self       = self,       &
                                field      = field,      &
                                grid       = grid,       &
                                pic_fields = pic_fields, &
                                q          = q,          &
                                q_pic      = q_pic,      &
                                nv         = nv,         &
                                order      = 6_I4P)
   endsubroutine sixD_field_weighting

   subroutine Gaussian_field_weighting(self, field, grid, pic_fields, q, q_PIC, nv)
   !< Gaussian interpolation of cell-centered fields to particle locations.
   implicit none
   class(prism_pic_object), intent(inout) :: self                    !< PIC object.
   type(field_object),      intent(inout) :: field                   !< The field.
   type(grid_object),       intent(in)    :: grid                    !< Grid object.
   real(R8P),               intent(inout) :: pic_fields(1:,1:)       !< Fields at particle locations.
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)   !< Field variables.
   real(R8P),               intent(in)    :: q_PIC(1:,1:)            !< PIC variables.
   integer(I4P),            intent(in)    :: nv                      !< Number of variables.
   integer(I4P)                           :: n                       !< Particle counter.
   integer(I4P)                           :: i,j,k                   !< Grid counters.
   integer(I4P)                           :: i_p,j_p,k_p,b_p         !< Particle grid indices.
   integer(I4P)                           :: i_min,i_max             !< Weighting bounds.
   integer(I4P)                           :: j_min,j_max             !< Weighting bounds.
   integer(I4P)                           :: k_min,k_max             !< Weighting bounds.
   integer(I4P)                           :: ni_sigma                !< Support radius along x.
   integer(I4P)                           :: nj_sigma                !< Support radius along y.
   integer(I4P)                           :: nk_sigma                !< Support radius along z.
   real(R8P)                              :: dx,dy,dz                !< Grid spacings.
   real(R8P)                              :: sigma_x                 !< Gaussian standard deviation along x.
   real(R8P)                              :: sigma_y                 !< Gaussian standard deviation along y.
   real(R8P)                              :: sigma_z                 !< Gaussian standard deviation along z.
   real(R8P)                              :: rx,ry,rz                !< Normalized particle-cell distances.
   real(R8P)                              :: wx,wy,wz                !< One-dimensional Gaussian weights.
   real(R8P)                              :: weight                  !< Normalized three-dimensional weight.
   real(R8P)                              :: weight_sum              !< Discrete normalization factor.
   real(R8P)                              :: cutoff_limit            !< Cutoff including roundoff tolerance.
   real(R8P)                              :: sx, sy, sz              !< Grid spacing in Gaussian-width units.

   associate(x_cell      => field%x_cell,       &
             y_cell      => field%y_cell,       &
             z_cell      => field%z_cell,       &
             sigma       => self%sigma,         &
             cutoff_sigma=> self%cutoff_sigma)

   do n=1, self%particle_number
      ! Get particle block and grid indices.
      b_p = self%neighbour_list(1,n)
      i_p = self%neighbour_list(2,n)
      j_p = self%neighbour_list(3,n)
      k_p = self%neighbour_list(4,n)

      ! Get local grid spacings.
      dx = field%dxyz(1,b_p)
      dy = field%dxyz(2,b_p)
      dz = field%dxyz(3,b_p)

      ! Isotropic Gaussian width.
      sigma_x = sigma
      sigma_y = sigma
      sigma_z = sigma
      cutoff_limit = cutoff_sigma + 64._R8P*epsilon(cutoff_sigma)*max(1._R8P, abs(cutoff_sigma))
      sx = dx / sigma_x
      sy = dy / sigma_y
      sz = dz / sigma_z

      ! Fixed compact support radius for Gaussian loops.
      ni_sigma = self%gaussian_support_cells
      nj_sigma = self%gaussian_support_cells
      nk_sigma = self%gaussian_support_cells
      if (self%filter_deposition) then
         ni_sigma = ni_sigma + 1_I4P
         nj_sigma = nj_sigma + 1_I4P
         nk_sigma = nk_sigma + 1_I4P
      endif

      ! Restrict the support to the locally available grid, including ghost cells.
      i_min = max(i_p-ni_sigma, lbound(q,dim=2))
      i_max = min(i_p+ni_sigma, ubound(q,dim=2))

      j_min = max(j_p-nj_sigma, lbound(q,dim=3))
      j_max = min(j_p+nj_sigma, ubound(q,dim=3))

      k_min = max(k_p-nk_sigma, lbound(q,dim=4))
      k_max = min(k_p+nk_sigma, ubound(q,dim=4))

      ! Compute the discrete normalization factor over the effective support.
      weight_sum = 0._R8P

      do k=k_min, k_max
         rz = (q_PIC(3,n)-z_cell(k,b_p))/sigma_z
         wz = effective_gaussian_weight(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
         if (wz <= 0._R8P) cycle

         do j=j_min, j_max
            ry = (q_PIC(2,n)-y_cell(j,b_p))/sigma_y
            wy = effective_gaussian_weight(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wy <= 0._R8P) cycle

            do i=i_min, i_max
               rx = (q_PIC(1,n)-x_cell(i,b_p))/sigma_x
               wx = effective_gaussian_weight(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wx <= 0._R8P) cycle

               weight_sum = weight_sum + wx*wy*wz
            enddo
         enddo
      enddo

      ! Gaussian field gather.
      pic_fields(1:6,n) = 0._R8P

      if (weight_sum > tiny(1._R8P)) then
         do k=k_min, k_max
            rz = (q_PIC(3,n)-z_cell(k,b_p))/sigma_z
            wz = effective_gaussian_weight(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wz <= 0._R8P) cycle

            do j=j_min, j_max
               ry = (q_PIC(2,n)-y_cell(j,b_p))/sigma_y
               wy = effective_gaussian_weight(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wy <= 0._R8P) cycle

               do i=i_min, i_max
                  rx = (q_PIC(1,n)-x_cell(i,b_p))/sigma_x
                  wx = effective_gaussian_weight(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
                  if (wx <= 0._R8P) cycle

                  weight = wx*wy*wz/weight_sum

                  pic_fields(1:6,n) = pic_fields(1:6,n) + weight * &
                                      q(1:6,i,j,k,b_p)
               enddo
            enddo
         enddo
      endif
   enddo

   endassociate
   endsubroutine Gaussian_field_weighting

   subroutine bspline_field_weighting(self, field, grid, pic_fields, q, q_pic, nv, order)
   !< B-spline interpolation of cell-centered fields to particle locations.
   implicit none
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: pic_fields(1:,1:)
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv
   integer(I4P),            intent(in)    :: order
   integer(I4P)                           :: n, i, j, k
   integer(I4P)                           :: i_p, j_p, k_p, block_p
   integer(I4P)                           :: i_min, i_max
   integer(I4P)                           :: j_min, j_max
   integer(I4P)                           :: k_min, k_max
   real(R8P)                              :: dx, dy, dz
   real(R8P)                              :: rx, ry, rz
   real(R8P)                              :: wx, wy, wz
   real(R8P)                              :: weight
   logical                                :: fold(6)         !< Walls folding the gather of the particle (phase R6).
   integer(I4P)                           :: windex(6)       !< Global face index of the walls.
   integer(I4P)                           :: ii, jj, kk      !< Folded node.
   real(R8P)                              :: sgn(6)          !< Vector parity of the folded node.
   logical                                :: folding         !< Some wall folds the gather of the particle.
   integer(I4P)                           :: f               !< Counter.

   associate(x_cell=>field%x_cell, y_cell=>field%y_cell, z_cell=>field%z_cell)
   do n = 1, self%particle_number
      ! a reflected particle beyond its wall (unfolded within the step) reads the folded nodes with the vector parity, the
      ! adjoint of its folded deposit; not where the ghosts already hold the mirror images (a PEC face reflecting every
      ! particle, images_in_ghosts) nor for a particle no wall reflects
      folding = .false.
      if (self%bc%any_reflecting()) then
         call self%bc%particle_folds(qp=q_pic(:,n), fold=fold, index=windex)
         do f=1, 6
            fold(f) = fold(f) .and. .not.self%bc%images_in_ghosts(f)
         enddo
         folding = any(fold)
      endif
      ! Get particle grid indices.
      block_p = self%neighbour_list(1,n)
      i_p     = self%neighbour_list(2,n)
      j_p     = self%neighbour_list(3,n)
      k_p     = self%neighbour_list(4,n)
      ! Get grid spacing.
      dx = field%dxyz(1,block_p)
      dy = field%dxyz(2,block_p)
      dz = field%dxyz(3,block_p)
      ! Select B-spline stencil along x.
      call set_bspline_stencil(order = order,               &
                               x_p   = q_pic(1,n),          &
                               x_c   = x_cell(i_p,block_p), &
                               i_p   = i_p,                 &
                               i_min = i_min,               &
                               i_max = i_max)
      ! Select B-spline stencil along y.
      call set_bspline_stencil(order = order,               &
                               x_p   = q_pic(2,n),          &
                               x_c   = y_cell(j_p,block_p), &
                               i_p   = j_p,                 &
                               i_min = j_min,               &
                               i_max = j_max)
      ! Select B-spline stencil along z.
      call set_bspline_stencil(order = order,               &
                               x_p   = q_pic(3,n),          &
                               x_c   = z_cell(k_p,block_p), &
                               i_p   = k_p,                 &
                               i_min = k_min,               &
                               i_max = k_max)
      if (self%filter_deposition) then
         i_min = i_min - 1_I4P ; i_max = i_max + 1_I4P
         j_min = j_min - 1_I4P ; j_max = j_max + 1_I4P
         k_min = k_min - 1_I4P ; k_max = k_max + 1_I4P
      endif
      i_min = max(i_min, lbound(q,dim=2)) ; i_max = min(i_max, ubound(q,dim=2))
      j_min = max(j_min, lbound(q,dim=3)) ; j_max = min(j_max, ubound(q,dim=3))
      k_min = max(k_min, lbound(q,dim=4)) ; k_max = min(k_max, ubound(q,dim=4))
      ! B-spline field gather.
      pic_fields(1:6,n) = 0.0_R8P
      do k = k_min, k_max
         rz = (q_pic(3,n) - z_cell(k,block_p)) / dz
         wz = effective_bspline_weight(order=order, r=rz, filter=self%filter_deposition)
         do j = j_min, j_max
            ry = (q_pic(2,n) - y_cell(j,block_p)) / dy
            wy = effective_bspline_weight(order=order, r=ry, filter=self%filter_deposition)
            do i = i_min, i_max
               rx = (q_pic(1,n) - x_cell(i,block_p)) / dx
               wx = effective_bspline_weight(order=order, r=rx, filter=self%filter_deposition)
               weight = wx * wy * wz
               if (folding) then
                  sgn = 1._R8P
                  ii = fold_node(i, 1_I4P) ; jj = fold_node(j, 2_I4P) ; kk = fold_node(k, 3_I4P)
                  pic_fields(1:6,n) = pic_fields(1:6,n) + weight * sgn * q(1:6,ii,jj,kk,block_p)
               else
                  pic_fields(1:6,n) = pic_fields(1:6,n) + weight * &
                                      q(1:6,i,j,k,block_p)
               endif
            enddo
         enddo
      enddo
   enddo
   endassociate
   contains
      function fold_node(i_node, a) result(i_fold)
      !< Node folded about the walls of axis a that fold the particle (global = local index, single block), the vector
      !< parity of the fold multiplied into sgn: D_a odd, D_t even, B_a even, B_t odd.
      integer(I4P), intent(in) :: i_node !< Node.
      integer(I4P), intent(in) :: a      !< Axis.
      integer(I4P)             :: i_fold !< Folded node.

      i_fold = i_node
      if (fold(2*a-1) .and. i_fold <= windex(2*a-1)) then
         i_fold = 2_I4P*windex(2*a-1) + 1_I4P - i_fold ; call parity(a)
      endif
      if (fold(2*a) .and. i_fold > windex(2*a)) then
         i_fold = 2_I4P*windex(2*a) + 1_I4P - i_fold ; call parity(a)
      endif
      endfunction fold_node

      subroutine parity(a)
      !< Vector parity of a fold about a wall of normal axis a.
      integer(I4P), intent(in) :: a !< Axis.

      sgn(a) = -sgn(a)                            ! D_a odd, D_t even
      sgn(4:6) = -sgn(4:6) ; sgn(3+a) = -sgn(3+a) ! B_t odd, B_a even
      endsubroutine parity
   endsubroutine bspline_field_weighting

   subroutine shape_field_weighting(self, field, grid, pic_fields, q, q_pic, nv, filter)
   !< Gather with the particle shape of particle_weighting_model (the transpose of its charge deposit), with or without the
   !< binomial filter.
   implicit none
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: pic_fields(1:,1:)
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv
   logical,                 intent(in)    :: filter     !< Binomial filter of the shape.
   logical                                :: old_filter !< filter_deposition of the input.

   old_filter = self%filter_deposition
   self%filter_deposition = filter
   select case(trim(self%particle_weighting_model))
   case(NGP_WEIGHTING_MODEL)
      call self%bspline_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q, q_pic=q_pic, nv=nv, order=0_I4P)
   case(CIC_WEIGHTING_MODEL)
      call self%bspline_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q, q_pic=q_pic, nv=nv, order=1_I4P)
   case(TSC_WEIGHTING_MODEL)
      call self%bspline_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q, q_pic=q_pic, nv=nv, order=2_I4P)
   case(CUBIC_WEIGHTING_MODEL)
      call self%bspline_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q, q_pic=q_pic, nv=nv, order=3_I4P)
   case(QUARTIC_WEIGHTING_MODEL)
      call self%bspline_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q, q_pic=q_pic, nv=nv, order=4_I4P)
   case(QUINTIC_WEIGHTING_MODEL)
      call self%bspline_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q, q_pic=q_pic, nv=nv, order=5_I4P)
   case(SEXTIC_WEIGHTING_MODEL)
      call self%bspline_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q, q_pic=q_pic, nv=nv, order=6_I4P)
   case(GAUSSIAN_WEIGHTING_MODEL)
      call self%Gaussian_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q, q_pic=q_pic, nv=nv)
   endselect
   self%filter_deposition = old_filter
   endsubroutine shape_field_weighting

   subroutine coherent_field_weighting(self, field, grid, pic_fields, q, q_pic, nv)
   !< Gather E and B with the transpose of the charge operator S^rho of the conserving solver the gather is named after, the
   !< adjoint of its charge deposit (cancels the electrostatic and magnetostatic self-forces, as the polynomial gathers do
   !< for their deposits):
   !<   londrillo              : rho = S rho^P (binomial filter included), gather with the particle shape S;
   !<   totorica, esirkepov_Q<N>: rho = P S rho^P (no binomial filter), gather P^T on the fields, then the unfiltered base
   !<                            shape, on the dual nodes x_c+dx/2 for the odd esirkepov_Q<N> (the particle seen at x-dx/2).
   !< P^T is applied block by block with the zero extension of deposit_pic_modified_charge, circular along a periodic axis
   !< (whose filtered ghosts are then the periodic images), odd mirror across an absorbing PEC face (the transpose of the
   !< odd closure of the charge deposit there; the filtered ghosts beyond it stay zero: a particle beyond the face gathers
   !< only with its interior nodes): single block, single rank (the multi-block conserving path is FNL only).
   implicit none
   class(prism_pic_object), intent(inout) :: self
   type(field_object),      intent(inout) :: field
   type(grid_object),       intent(in)    :: grid
   real(R8P),               intent(inout) :: pic_fields(1:,1:)
   real(R8P),               intent(in)    :: q(1:,1-grid%ngc:, &
                                                  1-grid%ngc:, &
                                                  1-grid%ngc:,1:)
   real(R8P),               intent(in)    :: q_pic(1:,1:)
   integer(I4P),            intent(in)    :: nv
   real(R8P), allocatable                 :: q_filtered(:,:,:,:,:) !< E and B filtered by P^T, zero ghosts.
   real(R8P), allocatable                 :: a(:,:,:,:), z(:,:,:,:) !< Block interior work arrays.
   real(R8P), allocatable                 :: q_dual(:,:)           !< Particles seen at x-dx/2 (odd esirkepov_Q<N>).
   real(R8P), allocatable                 :: t(:,:,:,:)            !< Swap of a and z (factorized passes).
   integer(I4P)                           :: b, n, axis, f         !< Counters.
   integer(I4P)                           :: c                     !< Component counter.
   real(R8P)                              :: sgn6(6)               !< Mirror signs of a reflecting face.

   if (.not.self%matched_gather()) then
      call self%shape_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q, q_pic=q_pic, nv=nv, &
                                      filter=self%filter_deposition)
      return
   endif
   if (field%blocks_number > 1_I4P .or. mpih%procs_number > 1_I4P) &
      call mpih%error_stop(msg=': the coherent gather '//trim(self%field_weighting_model)//' is single-block, '// &
                               'single-rank on the host (multi-block and multi-rank: FNL device gather)')
   associate(ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, ngc=>grid%ngc)
   allocate(q_filtered(1:6,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:field%blocks_number))
   allocate(a(1:6,1:ni,1:nj,1:nk), z(1:6,1:ni,1:nj,1:nk))
   q_filtered = 0._R8P
   do b=1, field%blocks_number
      a = q(1:6,1:ni,1:nj,1:nk,b)
      if (self%factorized_filters) then
         ! P^T as the transposes of the passes of P (convolutions commute), result in a after every swap
         do axis=1, 3
            do f=1, self%gather_nf
               call transposed_filter_axis(input=a, output=z, axis=axis, p=self%gather_pass(:,f), radius=3_I4P, &
                                           periodic=self%bc%is_periodic(axis), odd_lo=self%bc%is_wall(2*axis-1), &
                                           odd_hi=self%bc%is_wall(2*axis))
               call move_alloc(z, t) ; call move_alloc(a, z) ; call move_alloc(t, a)
            enddo
         enddo
         call move_alloc(a, t) ; call move_alloc(z, a) ; call move_alloc(t, z)
      else
         call transposed_filter_axis(input=a, output=z, axis=1_I4P, p=self%gather_p, radius=self%gather_radius, &
                                     periodic=self%bc%is_periodic(1), odd_lo=self%bc%is_wall(1), &
                                     odd_hi=self%bc%is_wall(2))
         call transposed_filter_axis(input=z, output=a, axis=2_I4P, p=self%gather_p, radius=self%gather_radius, &
                                     periodic=self%bc%is_periodic(2), odd_lo=self%bc%is_wall(3), &
                                     odd_hi=self%bc%is_wall(4))
         call transposed_filter_axis(input=a, output=z, axis=3_I4P, p=self%gather_p, radius=self%gather_radius, &
                                     periodic=self%bc%is_periodic(3), odd_lo=self%bc%is_wall(5), &
                                     odd_hi=self%bc%is_wall(6))
      endif
      q_filtered(1:6,1:ni,1:nj,1:nk,b) = z
      ! periodic axes: the ghosts are the periodic images (a particle beyond the face gathers them), axis by axis so that
      ! the edges and corners take the images of the images
      if (self%bc%is_periodic(1)) then
         do n=1, ngc
            q_filtered(:,1-n,:,:,b) = q_filtered(:,ni+1-n,:,:,b) ; q_filtered(:,ni+n,:,:,b) = q_filtered(:,n,:,:,b)
         enddo
      endif
      if (self%bc%is_periodic(2)) then
         do n=1, ngc
            q_filtered(:,:,1-n,:,b) = q_filtered(:,:,nj+1-n,:,b) ; q_filtered(:,:,nj+n,:,b) = q_filtered(:,:,n,:,b)
         enddo
      endif
      if (self%bc%is_periodic(3)) then
         do n=1, ngc
            q_filtered(:,:,:,1-n,b) = q_filtered(:,:,:,nk+1-n,b) ; q_filtered(:,:,:,nk+n,b) = q_filtered(:,:,:,n,b)
         enddo
      endif
      ! reflecting faces: P^T closes odd as at an absorbing face (the deposit of a reflection is the sum of two sinks, the
      ! unfolded particle and its mirror image); the ghosts are the mirror images of the filtered interior with the vector
      ! parity (E_n odd, E_t even, B_n even, B_t odd; prism_pic_bc_object%mirror_signs): a particle beyond the face
      ! (unfolded within the step) reads with its nodes there the force on its mirror image, mirrored
      do f=1, 6
         if (.not.self%bc%images_in_ghosts(f)) cycle
         sgn6 = self%bc%mirror_signs(f)
         do n=1, ngc
            do c=1, 6
               select case(f)
               case(1) ; q_filtered(c,1-n,:,:,b)  = sgn6(c)*q_filtered(c,n,:,:,b)
               case(2) ; q_filtered(c,ni+n,:,:,b) = sgn6(c)*q_filtered(c,ni+1-n,:,:,b)
               case(3) ; q_filtered(c,:,1-n,:,b)  = sgn6(c)*q_filtered(c,:,n,:,b)
               case(4) ; q_filtered(c,:,nj+n,:,b) = sgn6(c)*q_filtered(c,:,nj+1-n,:,b)
               case(5) ; q_filtered(c,:,:,1-n,b)  = sgn6(c)*q_filtered(c,:,:,n,b)
               case(6) ; q_filtered(c,:,:,nk+n,b) = sgn6(c)*q_filtered(c,:,:,nk+1-n,b)
               endselect
            enddo
         enddo
      enddo
   enddo
   endassociate
   if (self%gather_dual) then
      ! the gather reads the base shape on the dual nodes as the deposit writes it: shift, gather, restore the real lookup
      allocate(q_dual, source=q_pic)
      do n=1, self%particle_number
         q_dual(1:3,n) = q_pic(1:3,n) - 0.5_R8P*field%dxyz(:,1)
      enddo
      call self%particle_cartesian_grid_index(field=field, grid=grid, q_pic=q_dual)
      call self%shape_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q_filtered, q_pic=q_dual, nv=nv, &
                                      filter=.false.)
      call self%particle_cartesian_grid_index(field=field, grid=grid, q_pic=q_pic)
   else
      call self%shape_field_weighting(field=field, grid=grid, pic_fields=pic_fields, q=q_filtered, q_pic=q_pic, nv=nv, &
                                      filter=.false.)
   endif
   endsubroutine coherent_field_weighting

   pure subroutine transposed_filter_axis(input, output, axis, p, radius, periodic, odd_lo, odd_hi)
   !< Transpose of the P filter along one axis of a block interior, zero extension (circular along a periodic axis, single
   !< block; odd mirror across an absorbing face, odd_lo/odd_hi): output_m = sum_s p(s) input_{m-s} (P^T, equal to P for the
   !< symmetric kernels). The odd mirror is its own transpose (P_m(i,j) = p(i-j) - p(i+j-1) is symmetric).
   implicit none
   real(R8P),    intent(in)  :: input(1:,1:,1:,1:) !< Fields (6, ni, nj, nk).
   real(R8P),    intent(out) :: output(1:,1:,1:,1:) !< Filtered fields.
   integer(I4P), intent(in)  :: axis               !< Filter axis.
   real(R8P),    intent(in)  :: p(-7:7)            !< P kernel.
   integer(I4P), intent(in)  :: radius             !< Taps of P.
   logical,      intent(in)  :: periodic           !< Periodic axis.
   logical,      intent(in)  :: odd_lo, odd_hi     !< Odd mirror closure at the low/high end (absorbing face).
   integer(I4P)              :: i, j, k, s, ii, jj, kk, n, m
   real(R8P)                 :: sgn

   n = size(input,axis+1)
   output = 0._R8P
   do k=1,size(input,4)
      do j=1,size(input,3)
         do i=1,size(input,2)
            do s=-radius,radius
               ii=i ; jj=j ; kk=k
               sgn = 1._R8P
               select case(axis)
               case(1) ; ii=i-s ; if (periodic) ii = modulo(ii-1,n)+1 ; m = ii
               case(2) ; jj=j-s ; if (periodic) jj = modulo(jj-1,n)+1 ; m = jj
               case(3) ; kk=k-s ; if (periodic) kk = modulo(kk-1,n)+1 ; m = kk
               endselect
               ! odd mirror of the centers across the face: m <-> 1-m (low), m <-> 2n+1-m (high)
               if (m < 1 .and. odd_lo) then
                  m = 1 - m ; sgn = -1._R8P
               elseif (m > n .and. odd_hi) then
                  m = 2*n + 1 - m ; sgn = -1._R8P
               endif
               select case(axis)
               case(1) ; ii = m
               case(2) ; jj = m
               case(3) ; kk = m
               endselect
               if (ii<1 .or. ii>size(input,2) .or. jj<1 .or. jj>size(input,3) .or. &
                   kk<1 .or. kk>size(input,4)) cycle
               output(:,i,j,k) = output(:,i,j,k) + sgn*p(s)*input(:,ii,jj,kk)
            enddo
         enddo
      enddo
   enddo
   endsubroutine transposed_filter_axis

   pure function analytic_centers(x_first, dx, i_min, i_max) result(xc)
   !< Cell centers i_min..i_max of a uniform axis whose cell 1 is centered at x_first (beyond the cell-center arrays).
   real(R8P),    intent(in) :: x_first      !< Center of cell 1.
   real(R8P),    intent(in) :: dx           !< Cell size.
   integer(I4P), intent(in) :: i_min, i_max !< Cells.
   real(R8P)                :: xc(i_max-i_min+1)
   integer(I4P)             :: i

   do i=i_min, i_max
      xc(i-i_min+1) = x_first + real(i-1_I4P, R8P)*dx
   enddo
   endfunction analytic_centers

   pure subroutine set_bspline_stencil(order, x_p, x_c, i_p, i_min, i_max)
   !< Compute the one-dimensional B-spline stencil.
   implicit none
   integer(I4P), intent(in)  :: order
   real(R8P),    intent(in)  :: x_p, x_c
   integer(I4P), intent(in)  :: i_p
   integer(I4P), intent(out) :: i_min, i_max

   select case(order)
   case(0_I4P)
      i_min = i_p
      i_max = i_p
   case(1_I4P)
      if (x_p <= x_c) then
         i_min = i_p - 1_I4P
         i_max = i_p
      else
         i_min = i_p
         i_max = i_p + 1_I4P
      endif
   case(2_I4P)
      i_min = i_p - 1_I4P
      i_max = i_p + 1_I4P
   case(3_I4P)
      if (x_p <= x_c) then
         i_min = i_p - 2_I4P
         i_max = i_p + 1_I4P
      else
         i_min = i_p - 1_I4P
         i_max = i_p + 2_I4P
      endif
   case(4_I4P)
      i_min = i_p - 2_I4P
      i_max = i_p + 2_I4P
   case(5_I4P)
      if (x_p <= x_c) then
         i_min = i_p - 3_I4P
         i_max = i_p + 2_I4P
      else
         i_min = i_p - 2_I4P
         i_max = i_p + 3_I4P
      endif
   case(6_I4P)
      i_min = i_p - 3_I4P
      i_max = i_p + 3_I4P
   case default
      i_min = i_p
      i_max = i_p
   endselect
   endsubroutine set_bspline_stencil

   pure function effective_bspline_weight(order, r, filter) result(weight)
   !< Return the optionally binomial-filtered one-dimensional B-spline weight.
   implicit none
   integer(I4P), intent(in) :: order
   real(R8P),    intent(in) :: r
   logical,      intent(in) :: filter
   real(R8P)                :: weight
   real(R8P), parameter     :: tol = 64.0_R8P * epsilon(1.0_R8P)

   if (filter) then
      if (order == 0_I4P) then
         if (r > -0.5_R8P + tol .and. r <= 0.5_R8P + tol) then
            weight = 0.50_R8P
         elseif ((r > 0.5_R8P - tol .and. r <= 1.5_R8P + tol) .or. &
                 (r > -1.5_R8P - tol .and. r <= -0.5_R8P + tol)) then
            weight = 0.25_R8P
         else
            weight = 0.0_R8P
         endif
      else
         weight = 0.25_R8P*bspline_weight(order=order, r=r + 1.0_R8P) &
                + 0.50_R8P*bspline_weight(order=order, r=r)           &
                + 0.25_R8P*bspline_weight(order=order, r=r - 1.0_R8P)
      endif
   else
      weight = bspline_weight(order=order, r=r)
   endif
   endfunction effective_bspline_weight

   pure function gaussian_weight(r, cutoff_limit) result(weight)
   !< Return an unnormalized one-dimensional Gaussian weight with compact cutoff.
   implicit none
   real(R8P), intent(in) :: r
   real(R8P), intent(in) :: cutoff_limit
   real(R8P)             :: weight

   if (abs(r) <= cutoff_limit) then
      weight = exp(-0.5_R8P*r*r)
   else
      weight = 0.0_R8P
   endif
   endfunction gaussian_weight

   pure function effective_gaussian_weight(r, shift, cutoff_limit, filter) result(weight)
   !< Return the optionally binomial-filtered one-dimensional Gaussian weight.
   implicit none
   real(R8P), intent(in) :: r
   real(R8P), intent(in) :: shift
   real(R8P), intent(in) :: cutoff_limit
   logical,   intent(in) :: filter
   real(R8P)             :: weight

   if (filter) then
      weight = 0.25_R8P*gaussian_weight(r=r + shift, cutoff_limit=cutoff_limit) &
             + 0.50_R8P*gaussian_weight(r=r,         cutoff_limit=cutoff_limit) &
             + 0.25_R8P*gaussian_weight(r=r - shift, cutoff_limit=cutoff_limit)
   else
      weight = gaussian_weight(r=r, cutoff_limit=cutoff_limit)
   endif
   endfunction effective_gaussian_weight

   pure function bspline_weight(order, r) result(weight)
   !< Return the centered cardinal B-spline weight.
   implicit none
   integer(I4P), intent(in) :: order
   real(R8P),    intent(in) :: r
   real(R8P)                :: weight
   real(R8P)                :: a

   a = abs(r)

   select case(order)
   case(0_I4P)
      ! Nearest Grid Point, with the same tie convention as the ceiling-based
      ! particle cell lookup: the owning cell is (-1/2, +1/2].
      if (r > -0.5_R8P .and. r <= 0.5_R8P) then
         weight = 1.0_R8P
      else
         weight = 0.0_R8P
      endif
   case(1_I4P)
      ! Linear B-spline: support |r| <= 1.
      if (a <= 1.0_R8P) then
         weight = 1.0_R8P - a
      else
         weight = 0.0_R8P
      endif
   case(2_I4P)
      ! Quadratic B-spline: support |r| <= 3/2.
      if (a <= 0.5_R8P) then
         weight = 0.75_R8P - a*a
      elseif (a <= 1.5_R8P) then
         weight = 0.5_R8P * (1.5_R8P - a)**2
      else
         weight = 0.0_R8P
      endif
   case(3_I4P)
      ! Cubic B-spline: support |r| <= 2.
      if (a <= 1.0_R8P) then
         weight = (4.0_R8P - 6.0_R8P*a*a + 3.0_R8P*a**3) / 6.0_R8P
      elseif (a <= 2.0_R8P) then
         weight = (2.0_R8P - a)**3 / 6.0_R8P
      else
         weight = 0.0_R8P
      endif
   case(4_I4P)
      ! Quartic B-spline: support |r| <= 5/2.
      if (a <= 0.5_R8P) then
         weight = ((2.5_R8P - a)**4                          &
                  - 5.0_R8P  * (1.5_R8P - a)**4              &
                  + 10.0_R8P * (0.5_R8P - a)**4) / 24.0_R8P
      elseif (a <= 1.5_R8P) then
         weight = ((2.5_R8P - a)**4                          &
                  - 5.0_R8P * (1.5_R8P - a)**4) / 24.0_R8P
      elseif (a <= 2.5_R8P) then
         weight = (2.5_R8P - a)**4 / 24.0_R8P
      else
         weight = 0.0_R8P
      endif
   case(5_I4P)
      ! Quintic B-spline: support |r| <= 3.
      if (a <= 1.0_R8P) then
         weight = ((3.0_R8P - a)**5                          &
                  - 6.0_R8P  * (2.0_R8P - a)**5              &
                  + 15.0_R8P * (1.0_R8P - a)**5) / 120.0_R8P
      elseif (a <= 2.0_R8P) then
         weight = ((3.0_R8P - a)**5                          &
                  - 6.0_R8P * (2.0_R8P - a)**5) / 120.0_R8P
      elseif (a <= 3.0_R8P) then
         weight = (3.0_R8P - a)**5 / 120.0_R8P
      else
         weight = 0.0_R8P
      endif
   case(6_I4P)
      ! Sextic B-spline: support |r| <= 7/2.
      if (a <= 0.5_R8P) then
         weight = ((3.5_R8P - a)**6                         &
                  - 7.0_R8P  * (2.5_R8P - a)**6             &
                  + 21.0_R8P * (1.5_R8P - a)**6             &
                  - 35.0_R8P * (0.5_R8P - a)**6) / 720.0_R8P
      elseif (a <= 1.5_R8P) then
         weight = ((3.5_R8P - a)**6                         &
                  - 7.0_R8P  * (2.5_R8P - a)**6             &
                  + 21.0_R8P * (1.5_R8P - a)**6) / 720.0_R8P
      elseif (a <= 2.5_R8P) then
         weight = ((3.5_R8P - a)**6                         &
                  - 7.0_R8P * (2.5_R8P - a)**6) / 720.0_R8P
      elseif (a <= 3.5_R8P) then
         weight = (3.5_R8P - a)**6 / 720.0_R8P
      else
         weight = 0.0_R8P
      endif
   case default
      weight = 0.0_R8P
   endselect
   endfunction bspline_weight

   ! non type-bound procedures
   pure subroutine compaction_moves(particle_number, departed, moves, n_moves)
   !< Moves that compact the particle arrays after the departure of the particles listed (ascending) in departed: the holes
   !< within the first particle_number-size(departed) slots are filled, in order, by the particles that stay among the last
   !< size(departed) slots. Deterministic, and the particles before the first hole do not move.
   integer(I4P),              intent(in)  :: particle_number !< Particles before the departure.
   integer(I4P),              intent(in)  :: departed(1:)    !< Departing particles, ascending.
   integer(I4P), allocatable, intent(out) :: moves(:,:)      !< Moves [from/to, move].
   integer(I4P),              intent(out) :: n_moves         !< Number of moves.
   integer(I4P)                           :: n_keep, h, d, src

   n_keep = particle_number - size(departed)
   allocate(moves(2, size(departed)))
   n_moves = 0_I4P
   d = size(departed)            ! departed are scanned from the end to skip the tail ones
   src = particle_number
   do h=1, size(departed)
      if (departed(h) > n_keep) exit
      ! next survivor of the tail
      do while (d > 0)
         if (departed(d) /= src) exit
         d = d - 1_I4P
         src = src - 1_I4P
      enddo
      n_moves = n_moves + 1_I4P
      moves(:,n_moves) = [src, departed(h)]
      src = src - 1_I4P
   enddo
   endsubroutine compaction_moves
endmodule adam_prism_pic_object
