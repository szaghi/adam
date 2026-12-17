!< ADAM, FLUME boundary conditions class definition.
module adam_flume_bc_object
!< ADAM, FLUME boundary conditions class definition.
!<
!< `periodic` is the library `BC_PERIODIC`, so the tree builds true periodic neighbors and the ghost exchange fills
!< periodic ghosts across blocks and ranks (verified by `src/tests/amr/test_periodic_ghost`); the other kinds are
!< filled by the backends on the boundary crown maps.
!<
!< **Realm edges and corners.** A crown row beyond several realm faces (an edge or a corner of the realm) is filled by
!< the kind of one of those faces, `realm_edge_face`, applied to the donor `realm_edge_donor`: mirrored (wall) or
!< clamped (extrapolation) along that face's axis, so the donor lies beyond the other faces only and is a ghost
!< already filled. The backends fill the rows beyond one face first, then two, then three (issue #65 P0).
!<
!< **No-slip walls** (issue #65, D-M4-7). `wall-noslip` (adiabatic) and `wall-isothermal` mirror the interior cell like
!< `wall-inviscid` but reflect the whole velocity about the wall velocity, `u_g = 2 u_w - u` (`wall_u, wall_v, wall_w`,
!< tangential, default 0; a normal component is fatal), so the mean of the two cells is the wall velocity. The pressure
!< is mirrored. The adiabatic wall mirrors the temperature (and the density); the isothermal wall sets the ghost
!< temperature to the geometric mirror `T_g = wall_temperature^2 / T`, so the geometric mean of the two cells is the wall
!< temperature, and the density from the mirrored pressure, `rho_g = p / (R T_g)`. The geometric mirror is positive for
!< any positive T; the linear one, `2 wall_temperature - T` (P1), gave a negative ghost density beside gas hotter than
!< twice the wall (issue #65 P2). For `T = T_w + delta` the two differ by `delta^2 / T_w`, so both are second-order at
!< the wall. The field follows the MHD wall rule of `wall-inviscid` (normal component odd), psi is even.
!<
!< **Modelled wall** (issue #119, T3.3). `wall-modelled`, with `wall_temperature`: the ghosts mirror as `wall-inviscid`; the flux through the face comes from the wall model
!< (`adam_flume_wall_model_library`), sampled at the 3rd cell off the wall or at `wall_model_height` (interpolated between cells), damping
!< `wall_model_damping` classical (wall units) or semi-local (local density and viscosity), the samples averaged in time over `wall_model_filter`
!< (an exponential filter, 0 for none). `wall_model = inverse-transformation` (T3.5) takes the model of Griffin, Fu & Moin (2023) instead of the equilibrium
!< one, with the state at the edge of the layer `wall_model_edge_velocity`, `wall_model_edge_temperature`. Euler with a viscosity only.
!< `wall_model_eddy_viscosity = .true.` (default `.false.`) adds in the cells below the matching height the model's own eddy viscosity,
!< `kappa y sqrt(rho tau_w) D^2` from the instantaneous (unfiltered) sample's `tau_w`, the damping of the face (semi-local for the inverse model), the cell's
!< density and viscosity, the larger of it and a subgrid-scale model's: the resolved layer then carries the modelled stress and heat flux to the face. Without
!< it nothing below `h` does (issue #119, the Mach 3 first-cell drain).
!< `wall_model_pressure_gradient = .true.` (default `.false.`, equilibrium model only) adds the pressure gradient along the sample velocity to the model's
!< momentum balance, `(mu + mu_t) dU/dy = tau_w + (dp/dx) y` (`wall_model_solve_pressure`, issue #121, S4d): `tau_w` turns negative under an adverse gradient
!< strong enough while the sample still moves downstream. The gradient is the central difference of the wall-parallel neighbours of the sample cell,
!< averaged in time over `wall_model_pressure_gradient_filter` (an exponential filter of its own, 0 for none): the turbulent wall-pressure gradient of an
!< LES sample is as large as tau_w / h, and the model is not linear in it (a zero-pressure-gradient layer moves by +13 % unfiltered, S4b a priori).
!< The eddy viscosity below the matching height stays the equilibrium model's.
!< `wall_model_pressure_gradient_ypg` (default 0, with `wall_model_pressure_gradient` only) > 0 takes the Bernoulli-consistent variant of Hickel, Touber,
!< Bodart & Larsson (2012, eq. 4.1; issue #121, P1): above the viscous layer convection balances the pressure gradient, modelled as
!< `-(dp/dx) min(y / y_pg, 1)` with `y_pg = ypg (mu_w^2 / (rho_w |dp/dx|))^(1/3)` (their value 4); 0 keeps the model above, bit for bit.
!< `wall_model_convection = .true.` (default `.false.`, with `wall_model_pressure_gradient` and its filter > 0; issue #121, P2) feeds the model with
!< the flow's own convection instead (`wall_model_solve_convective`): along the sample velocity, `div(rho u u)` of the resolved cells up to the
!< sample (at most `WM_CONV_CELLS`), filtered in time as the gradient is; the stress is `tau_w + int_0^y (dp/dx + C)`. Excludes the ypg.
!< `wall_model_resolved_stress = .true.` (default `.false.`, with `wall_model_convection`; #121 P3) removes from that stress the resolved shear
!< stress `<rho u'_e u'_eta>` of the same cells (filtered averages of rho, rho u_e, rho u_eta, rho u_e u_eta): the mean of the instantaneous
!< convection holds its gradient, which the model's eddy viscosity already carries (the stress form of Park & Moin's 2014 correction); and
!< takes the eddy viscosity's velocity scale from tau_w alone (the forcing linear in the balance, Wang & Moin 2002): the filtered forcing
!< fluctuates as much as tau_w, and |S| in the scale biases the mean tau_w up.
!< `wall_model_velocity_scale = tau | sum` (with `wall_model_convection`; #121 P4b) sets that scale apart: `tau` sqrt(|tau_w| / rho), `sum`
!< sqrt((|tau_w| + |S|) / rho); the default is `tau` with `wall_model_resolved_stress` and `sum` without it (the models above, bit for bit).
!< `sum` with the resolved stress removed and a filter long against the forcing's fluctuation (`wall_model_pressure_gradient_filter`) is
!< the slow-forcing model: the scale keeps the eddy viscosity under an adverse gradient, where tau_w's alone vanishes.
!< `wall_model_coupling = flux | viscosity` (default `flux`, any model; issue #126) sets how the model's stress reaches the flow. `flux`: the
!< ghosts mirror as `wall-inviscid` and the face takes the model's `tau_w` along the sample velocity, whatever the first cell does. `viscosity`
!< (De Vanna et al. 2022): the ghosts are `wall-noslip`'s (velocity reflected, the inviscid fluxes through the face closed but the pressure), and
!< the face takes the stress of the first cell's no-slip gradient with the wall viscosity raised until it reaches the model's: magnitude
!< `max(mu_w 2 |v_1| / dy, |tau_w|)` along the first cell's wall-parallel velocity `v_1` (`wall_coupling_viscosity`), so a reversed first cell
!< reverses the wall stress. The heat flux stays the model's. The wall history records the stress applied.
!<
!< **Hydrostatic** (issue #73, M7-G0). `hydrostatic` closes a stratified atmosphere under the constant gravity of
!< `[gravity]`: the ghost density and pressure continue the isothermal hydrostatic equilibrium from the first interior
!< cell along the normal, `rho_g = rho_1 exp(g_d s / T_1)`, `p_g = rho_g T_1` (`T_1 = p_1 / rho_1`, `s` the signed
!< distance from that cell to the ghost along the axis `d`), so an isothermal atmosphere has exact ghosts; the velocity
!< is mirrored as at `wall-inviscid` (normal component odd, no mass flux), the field and psi are mirrored even (the
!< field lines pass through the boundary, so a uniform field along or across gravity stays uniform; a reflecting wall
!< is `wall-inviscid`). Without gravity along the normal it is a slip wall that copies the thermodynamic state of the
!< first interior cell (Zingale et al. 2002, ApJS 143, 539: hydrostatic ghosts integrated at constant temperature,
!< reflecting velocity).
!<
!< **Non-reflecting** (issue #121, S2). `non-reflecting`, with the target state `r, u, v, w, p`, `nr_sigma` (default 0.28) and `nr_length` (L,
!< required), is a characteristic boundary for outflow and far-field faces in ghost-cell form: the ghosts are the first interior cell plus
!< the jumps of the characteristic variables linearised about it (outward normal velocity u_n, sound speed c). An outgoing wave
!< (speed > 0) is extrapolated (zero jump). The incoming acoustic wave (u_n - c < 0) has its normal gradient set by the relaxation of
!< Rudy & Strikwerda (1980) and Poinsot & Lele (1992), d(p - rho c u_n)/dn = K (p - p_t) / (u_n - c), K = sigma (1 - M^2) c / L, so
!< the mean pressure is pulled toward the target and a wave leaving the box is not sent back; ghost m lies m cells off the
!< interior cell. Flow into the domain (u_n < 0) takes the entropy and the tangential velocity of the target; u_n + c <= 0
!< (supersonic inflow) the whole target state. A supersonic outflow, or sigma = 0 at an outflow, is extrapolation bit for bit. Euler (ideal gas, no
!< passive scalars, no dual energy) only; the edge and corner rows beyond it are extrapolated.
!< **Digital-filter inflow** (issue #119, T3.7). `inflow-digital-filter` feeds a turbulent boundary layer through the face:
!< the keys and the method are in `adam_flume_inflow_df_object` (component `df`). The backends write its ghost states after
!< the face pass; in the edge and corner passes it is extrapolated.
!< **Recycling-rescaling inflow** (issue #121, S5). `inflow-recycling` feeds a turbulent boundary layer through the face with
!< the fluctuations of a plane downstream, rescaled: the keys and the method are in `adam_flume_inflow_rr_object` (component
!< `rr`); its ghost states are written as the digital filter's.

! ADAM classes, libraries, parameters
use :: adam_parameters,           only : BC_PERIODIC, BC_SEAM, FEC_TO_DELTA
! ADAM singleton objects
use :: adam_ini_library, only : ini_check, ini_error, ini_get
use :: adam_mpih_global,          only : mpih
! FLUME modules
use :: adam_flume_parameters,     only : IQ_BX, IQ_BZ, IQ_R, IQ_RE, IQ_RU, IQ_RW, MODEL_EULER, MODEL_EULER_DE, &
                                        MODEL_EULER_PS, MODEL_EULER_DE_PS, MODEL_MHD, MODEL_MHD_EGLM, MODEL_MHD_GLM, &
                                        MODEL_MHD_ISO, MODEL_MHD_GLM_ISO, MODEL_MHD_BARO, MODEL_MHD_GLM_BARO, &
                                        MODEL_EULER_ISO, MODEL_EULER_BARO, has_inert_energy
use :: adam_flume_physics_object, only : flume_physics_object, primitive_state_to_conservative
use :: adam_flume_inflow_df_object, only : flume_inflow_df_object
use :: adam_flume_inflow_rr_object, only : flume_inflow_rr_object
! third party modules
use :: finer,                     only : file_ini
use :: penf,                      only : I4P, R8P, str

implicit none
private
public :: flume_bc_object
public :: BC_EXTRAPOLATION
public :: BC_INFLOW
public :: BC_WALL_INVISCID
public :: BC_WALL_NOSLIP
public :: BC_WALL_ISOTHERMAL
public :: BC_HYDROSTATIC
public :: BC_INFLOW_DF
public :: BC_INFLOW_RR
public :: BC_NONREFLECTING
public :: BC_SHOCK_GENERATOR
public :: BC_DOUBLE_MACH
public :: double_mach_ghost
public :: oblique_shock
public :: hydrostatic_ghost
public :: nonreflecting_ghost
public :: wall_noslip_ghost
public :: BC_PERIODIC
public :: realm_edge_donor
public :: realm_edge_face

integer(I4P), parameter :: BC_EXTRAPOLATION = 1_I4P !< Zeroth-order extrapolation.
integer(I4P), parameter :: BC_INFLOW        = 2_I4P !< Prescribed state.
integer(I4P), parameter :: BC_WALL_INVISCID = 3_I4P !< Inviscid (slip) wall: mirror with normal momentum negated.
integer(I4P), parameter :: BC_WALL_NOSLIP = 4_I4P   !< No-slip adiabatic wall: velocity reflected about the wall's.
integer(I4P), parameter :: BC_WALL_ISOTHERMAL = 5_I4P !< No-slip isothermal wall: also the temperature set.
integer(I4P), parameter :: BC_HYDROSTATIC = 6_I4P     !< Hydrostatic ghosts under gravity, mirrored velocity.
integer(I4P), parameter :: BC_INFLOW_DF = 7_I4P       !< Digital-filter turbulent inflow (issue #119, T3.7).
integer(I4P), parameter :: BC_NONREFLECTING = 8_I4P   !< Characteristic non-reflecting outflow (issue #121, S2).
integer(I4P), parameter :: BC_SHOCK_GENERATOR = 9_I4P !< Oblique-shock generator on a y face (issue #121, S3).
integer(I4P), parameter :: BC_INFLOW_RR = 10_I4P      !< Recycling-rescaling turbulent inflow (issue #121, S5).
integer(I4P), parameter :: BC_DOUBLE_MACH = 11_I4P    !< Double Mach reflection faces of Woodward & Colella (issue #178, 3.7).

character(len=13), parameter :: BC_EXTRAPOLATION_STR="extrapolation"          !< Accepted spelling of BC_EXTRAPOLATION.
character(len=6),  parameter :: BC_INFLOW_STR="inflow"                        !< Accepted spelling of BC_INFLOW.
character(len=13), parameter :: BC_WALL_MODELLED_STR="wall-modelled"          !< A modelled wall: mirrored as wall-inviscid, the wall-face flux by the wall model (issue #119, T3.3).
character(len=13), parameter :: BC_WALL_INVISCID_STR="wall-inviscid"          !< Accepted spelling of BC_WALL_INVISCID.
character(len=8),  parameter :: BC_PERIODIC_STR="periodic"                    !< Accepted spelling of BC_PERIODIC.
character(len=11), parameter :: BC_WALL_NOSLIP_STR="wall-noslip"              !< Accepted spelling of BC_WALL_NOSLIP.
character(len=15), parameter :: BC_WALL_ISOTHERMAL_STR="wall-isothermal"      !< Accepted spelling of BC_WALL_ISOTHERMAL.
character(len=11), parameter :: BC_HYDROSTATIC_STR="hydrostatic"              !< Accepted spelling of BC_HYDROSTATIC.
character(len=21), parameter :: BC_INFLOW_DF_STR="inflow-digital-filter"      !< Accepted spelling of BC_INFLOW_DF.
character(len=14), parameter :: BC_NONREFLECTING_STR="non-reflecting"        !< Accepted spelling of BC_NONREFLECTING.
character(len=15), parameter :: BC_SHOCK_GENERATOR_STR="shock-generator"     !< Accepted spelling of BC_SHOCK_GENERATOR.
character(len=16), parameter :: BC_INFLOW_RR_STR="inflow-recycling"           !< Accepted spelling of BC_INFLOW_RR.
character(len=11), parameter :: BC_DOUBLE_MACH_STR="double-mach"              !< Accepted spelling of BC_DOUBLE_MACH.
real(R8P),         parameter :: NR_SIGMA_DEFAULT=0.28_R8P                     !< Non-reflecting: relaxation (Rudy & Strikwerda 1980).
character(len=6),  parameter :: WALL_VELOCITY_KEY(3)=['wall_u', 'wall_v', 'wall_w'] !< Wall velocity keys.
character(len=2),  parameter :: INFLOW_KEY(8)=['r ', 'u ', 'v ', 'w ', &
                                               'p ', 'bx', 'by', 'bz']       !< Inflow primitive state keys (MHD: all 8).
character(len=8),  parameter :: SECTION_NAME(6)=['bc_x_min', 'bc_x_max', &
                                                 'bc_y_min', 'bc_y_max', &
                                                 'bc_z_min', 'bc_z_max']      !< INI section names of the 6 faces.

type :: flume_bc_object
   !< FLUME boundary conditions class definition.
   integer(I4P)           :: bc_type(6)=0_I4P !< Boundary condition type of each face.
   real(R8P), allocatable :: q_inflow(:,:)    !< Conservative inflow state of each face [nv, 6].
   real(R8P), allocatable :: wall_sign(:,:)   !< Wall mirror sign of each variable per direction [nv, 3] (+1 or -1).
   real(R8P)              :: wall_velocity(3,6)=0._R8P !< No-slip walls: wall velocity of each face.
   logical                :: wall_modelled(6)=.false.   !< Faces of a wall model (issue #119, T3.3).
   real(R8P)              :: wm_height(6)=0._R8P        !< Wall model: matching height per face, 0 for the 3rd cell.
   logical                :: wm_semilocal(6)=.false.    !< Wall model: semi-local damping per face.
   real(R8P)              :: wm_filter(6)=0._R8P        !< Wall model: time scale of the input filter per face, 0 for none.
   logical                :: wm_viscosity(6)=.false.    !< Wall model: its eddy viscosity in the cells below the matching height per face.
   logical                :: wm_inverse(6)=.false.      !< Wall model: the inverse-transformation model (Griffin et al. 2023) per face, else the equilibrium one.
   logical                :: wm_pressure(6)=.false.     !< Wall model: the pressure gradient in the equilibrium model's momentum balance per face (issue #121, S4d).
   real(R8P)              :: wm_pg_filter(6)=0._R8P     !< Wall model: time scale of the pressure gradient's filter per face, 0 for none.
   real(R8P)              :: wm_ypg(6)=0._R8P           !< Wall model: y_pg of the Bernoulli-consistent pressure gradient per face, 0 for none (#121 P1).
   logical                :: wm_conv(6)=.false.         !< Wall model: fed with the resolved convection per face (#121 P2).
   logical                :: wm_rstress(6)=.false.      !< Wall model: the resolved shear stress removed from the convection's forcing per face (#121 P3).
   logical                :: wm_ftau(6)=.false.         !< Wall model: the convection-fed model's eddy viscosity on sqrt(|tau_w|/rho) per face (#121 P4b).
   logical                :: wm_vcoupling(6)=.false.    !< Wall model: coupled through the wall viscosity, no-slip kept, per face (#126), else by the flux.
   real(R8P)              :: wm_edge_u(6)=0._R8P        !< Inverse model: speed at the edge of the layer per face.
   real(R8P)              :: wm_edge_t(6)=0._R8P        !< Inverse model: temperature at the edge of the layer per face.
   real(R8P)              :: wall_temperature(6)=0._R8P !< Isothermal walls: wall temperature of each face.
   real(R8P)              :: nr_par(7,6)=0._R8P         !< Non-reflecting faces: target r, u, v, w, p, then sigma and L.
   real(R8P)              :: sg_par(7,6)=0._R8P         !< Shock generators: the post-shock conservative state, then the x range [x0, x1).
   real(R8P)              :: dm_par(13,6)=0._R8P        !< Double Mach faces: post- and pre-shock conservative states, x0, cot(beta), foot speed.
   real(R8P)              :: dm_time=0._R8P             !< Double Mach faces: the time of the ghosts being filled (the stage time, CPU).
   type(flume_inflow_df_object) :: df                   !< Digital-filter inflow (issue #119, T3.7).
   type(flume_inflow_rr_object) :: rr                   !< Recycling-rescaling inflow (issue #121, S5).
   contains
      ! public methods
      procedure, pass(self) :: description    !< Return pretty-printed object description.
      procedure, pass(self) :: initialize     !< Initialize boundary conditions.
      procedure, pass(self) :: load_from_file !< Load config from file.
endtype flume_bc_object

contains
   ! public methods
   function description(self) result(desc)
   !< Return a pretty-formatted object description.
   class(flume_bc_object), intent(in) :: self             !< Boundary conditions.
   character(len=:), allocatable      :: desc             !< Description.
   character(len=1), parameter        :: NL=new_line('a') !< New line character.
   integer(I4P)                       :: f                !< Counter.

   desc = mpih%myrankstr//'Boundary conditions main data'
   do f=1, 6
      desc = desc//NL//mpih%myrankstr//'  '//SECTION_NAME(f)//': '//trim(str(self%bc_type(f)))
   enddo
   endfunction description

   subroutine initialize(self, file_parameters, physics)
   !< Initialize boundary conditions.
   class(flume_bc_object),     intent(inout) :: self            !< Boundary conditions.
   type(file_ini),             intent(in)    :: file_parameters !< Simulation parameters ini file handler.
   type(flume_physics_object), intent(in)    :: physics         !< Physics (for the inflow state conversion).

   print '(A)', mpih%myrankstr//'flume_bc_object%initialize start'
   call self%load_from_file(file_parameters=file_parameters, physics=physics)
   print '(A)', self%description()
   print '(A)', mpih%myrankstr//'flume_bc_object%initialize finish'
   endsubroutine initialize

   subroutine load_from_file(self, file_parameters, physics)
   !< Load config from file; `type` is required on every face and an unknown value is fatal.
   class(flume_bc_object),     intent(inout) :: self            !< Boundary conditions.
   type(file_ini),             intent(in)    :: file_parameters !< Simulation parameters ini file handler.
   type(flume_physics_object), intent(in)    :: physics         !< Physics (for the inflow state conversion).
   character(999)                            :: buff            !< Option value buffer.
   character(:), allocatable                 :: bc_str          !< BC type string.
   real(R8P)                                 :: sk              !< Specific value of a passive scalar (issue #92).
   real(R8P)                                 :: prim(8)         !< Inflow primitive state (first nprim used).
   integer(I4P)                              :: nprim           !< Primitive keys number: 5 (Euler) or 8 (MHD).
   integer(I4P)                              :: error           !< Error status.
   integer(I4P)                              :: d, f, k         !< Counters.

   if (allocated(self%q_inflow)) deallocate(self%q_inflow)
   if (allocated(self%wall_sign)) deallocate(self%wall_sign)
   allocate(self%q_inflow(physics%nv,6), self%wall_sign(physics%nv,3))
   self%q_inflow = 0._R8P
   self%df = flume_inflow_df_object() ! a fresh inflow: load counts its faces
   self%rr = flume_inflow_rr_object()
   ! wall rule (issue #41, section 3.6): the mirror state negates the wall-normal momentum; MHD (perfectly conducting
   ! reflecting wall, D-12) also negates the wall-normal magnetic field, psi stays even
   self%wall_sign = 1._R8P
   select case(physics%model)
   case(MODEL_EULER, MODEL_EULER_DE, MODEL_EULER_PS, MODEL_EULER_DE_PS, MODEL_EULER_ISO, MODEL_EULER_BARO)
      nprim = 5_I4P
      do d=1, 3
         self%wall_sign(IQ_RU+d-1,d) = -1._R8P
      enddo
   case(MODEL_MHD, MODEL_MHD_GLM, MODEL_MHD_EGLM, MODEL_MHD_ISO, MODEL_MHD_GLM_ISO, MODEL_MHD_BARO, MODEL_MHD_GLM_BARO)
      nprim = 8_I4P
      do d=1, 3
         self%wall_sign(IQ_RU+d-1,d) = -1._R8P
         self%wall_sign(IQ_BX+d-1,d) = -1._R8P
      enddo
   case default
      nprim = 0_I4P
      call mpih%error_stop(msg=': no boundary conditions for physical model "'//physics%physical_model//'"')
   endselect
   prim = 0._R8P
   do f=1, 6
      call ini_get(file_parameters, SECTION_NAME(f), 'type', buff)
      bc_str = trim(adjustl(buff))
      call ini_check()
      select case(bc_str)
      case(BC_EXTRAPOLATION_STR)
         self%bc_type(f) = BC_EXTRAPOLATION
      case(BC_INFLOW_STR)
         self%bc_type(f) = BC_INFLOW
         do k=1, nprim
            call file_parameters%get(section_name=SECTION_NAME(f), option_name=trim(INFLOW_KEY(k)), val=prim(k), &
                                     error=error)
            ! a barotropic gas has no pressure input (P = P(rho), issue #100): `p` optional, ignored
            if (error > 0 .and. k == 5_I4P .and. has_inert_energy(physics%model)) then
               prim(k) = 0._R8P
               cycle
            endif
            if (error > 0) &
               call ini_error(msg='failed to load ['//SECTION_NAME(f)//'].('//trim(INFLOW_KEY(k))//')')
         enddo
         call ini_check()
         call primitive_state_to_conservative(model=physics%model, gamma=physics%gamma, prim=prim, q=self%q_inflow(:,f))
         ! passive scalars (issue #92): the specific values s1 .. sN of the inflow, optional, 0 when absent
         do k=1, physics%passive_scalars
            call ini_get(file_parameters, SECTION_NAME(f), 's'//trim(str(k, .true.)), sk, default=0._R8P)
            self%q_inflow(physics%iq_scalar1+k-1,f) = prim(1) * sk
            call ini_check()
         enddo
      case(BC_WALL_MODELLED_STR)
         self%bc_type(f) = BC_WALL_INVISCID
         self%wall_modelled(f) = .true.
         call ini_get(file_parameters, SECTION_NAME(f), 'wall_temperature', self%wall_temperature(f))
         call ini_check()
         if (.not.(self%wall_temperature(f) > 0._R8P)) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_temperature) must be positive')
         call ini_get(file_parameters, SECTION_NAME(f), 'wall_model_height', self%wm_height(f), default=0._R8P)
         call ini_check()
         if (self%wm_height(f) < 0._R8P) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_height) must be >= 0')
         call ini_get(file_parameters, SECTION_NAME(f), 'wall_model', buff, default='equilibrium')
         call ini_check()
         select case(trim(adjustl(buff)))
         case('equilibrium')
         case('inverse-transformation')
            self%wm_inverse(f) = .true.
            call file_parameters%get(section_name=SECTION_NAME(f), option_name='wall_model_edge_velocity', val=self%wm_edge_u(f), error=error)
            if (error /= 0 .or. .not.(self%wm_edge_u(f) > 0._R8P)) &
               call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_edge_velocity) must be given and positive with wall_model = inverse-transformation')
            call file_parameters%get(section_name=SECTION_NAME(f), option_name='wall_model_edge_temperature', val=self%wm_edge_t(f), error=error)
            if (error /= 0 .or. .not.(self%wm_edge_t(f) > 0._R8P)) &
               call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_edge_temperature) must be given and positive with wall_model = inverse-transformation')
         case default
            call mpih%error_stop(msg=': unknown ['//SECTION_NAME(f)//'].(wall_model); expected equilibrium or inverse-transformation')
         endselect
         call file_parameters%get(section_name=SECTION_NAME(f), option_name='wall_model_damping', val=buff, error=error)
         if (error == 0 .and. self%wm_inverse(f)) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_damping) belongs to wall_model = equilibrium (the inverse model has no damping choice)')
         if (error /= 0) buff = 'classical'
         select case(trim(adjustl(buff)))
         case('classical')
         case('semi-local')
            self%wm_semilocal(f) = .true.
         case default
            call mpih%error_stop(msg=': unknown ['//SECTION_NAME(f)//'].(wall_model_damping); expected classical or semi-local')
         endselect
         call ini_get(file_parameters, SECTION_NAME(f), 'wall_model_filter', self%wm_filter(f), default=0._R8P)
         call ini_check()
         if (self%wm_filter(f) < 0._R8P) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_filter) must be >= 0')
         call ini_get(file_parameters, SECTION_NAME(f), 'wall_model_eddy_viscosity', self%wm_viscosity(f), default=.false.)
         call ini_get(file_parameters, SECTION_NAME(f), 'wall_model_pressure_gradient', self%wm_pressure(f), default=.false.)
         call ini_check()
         if (self%wm_pressure(f) .and. self%wm_inverse(f)) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_pressure_gradient) belongs to wall_model = equilibrium')
         call ini_get(file_parameters, SECTION_NAME(f), 'wall_model_pressure_gradient_filter', self%wm_pg_filter(f), default=0._R8P)
         call ini_check()
         if (self%wm_pg_filter(f) < 0._R8P) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_pressure_gradient_filter) must be >= 0')
         call ini_get(file_parameters, SECTION_NAME(f), 'wall_model_pressure_gradient_ypg', self%wm_ypg(f), default=0._R8P)
         call ini_check()
         if (self%wm_ypg(f) < 0._R8P) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_pressure_gradient_ypg) must be >= 0')
         if (.not.self%wm_pressure(f)) self%wm_pg_filter(f) = 0._R8P
         if (.not.self%wm_pressure(f)) self%wm_ypg(f) = 0._R8P
         call ini_get(file_parameters, SECTION_NAME(f), 'wall_model_convection', self%wm_conv(f), default=.false.)
         call ini_check()
         if (self%wm_conv(f) .and. .not.self%wm_pressure(f)) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_convection) needs wall_model_pressure_gradient = .true.')
         if (self%wm_conv(f) .and. .not.(self%wm_pg_filter(f) > 0._R8P)) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_convection) needs wall_model_pressure_gradient_filter > 0 '// &
                                 '(the instantaneous convection is as noisy as the gradient)')
         if (self%wm_conv(f) .and. self%wm_ypg(f) > 0._R8P) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_convection) excludes wall_model_pressure_gradient_ypg')
         call ini_get(file_parameters, SECTION_NAME(f), 'wall_model_resolved_stress', self%wm_rstress(f), default=.false.)
         call ini_check()
         if (self%wm_rstress(f) .and. .not.self%wm_conv(f)) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_resolved_stress) needs wall_model_convection = .true.')
         call file_parameters%get(section_name=SECTION_NAME(f), option_name='wall_model_velocity_scale', val=buff, error=error)
         if (error /= 0) then
            self%wm_ftau(f) = self%wm_rstress(f) ! the default: P3's models bit for bit
         else
            select case(trim(adjustl(buff)))
            case('tau')
               self%wm_ftau(f) = .true.
            case('sum')
               self%wm_ftau(f) = .false.
            case default
               call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_velocity_scale)='//trim(adjustl(buff))// &
                                        ' unknown: tau or sum')
            endselect
            if (.not.self%wm_conv(f)) &
               call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_velocity_scale) needs wall_model_convection = .true.')
         endif
         call file_parameters%get(section_name=SECTION_NAME(f), option_name='wall_model_coupling', val=buff, error=error)
         if (error == 0) then
            select case(trim(adjustl(buff)))
            case('flux')
               self%wm_vcoupling(f) = .false.
            case('viscosity')
               self%wm_vcoupling(f) = .true.
               self%bc_type(f) = BC_WALL_NOSLIP ! the no-slip ghosts of a resting wall (wall_velocity 0) and the closed inviscid face fluxes
            case default
               call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_model_coupling)='//trim(adjustl(buff))// &
                                        ' unknown: flux or viscosity')
            endselect
         endif
      case(BC_WALL_INVISCID_STR)
         self%bc_type(f) = BC_WALL_INVISCID
      case(BC_WALL_NOSLIP_STR, BC_WALL_ISOTHERMAL_STR)
         ! the no-slip ghost rebuilds the energy from the pressure and the temperature (gamma-law, issue #65)
         if (has_inert_energy(physics%model)) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(type)='//bc_str//' is refused with [eos].(type)='// &
                                     physics%eos//' (issue #100)')
         self%bc_type(f) = BC_WALL_NOSLIP
         if (bc_str == BC_WALL_ISOTHERMAL_STR) self%bc_type(f) = BC_WALL_ISOTHERMAL
         ! the wall velocity: tangential, optional (a resting wall by default)
         do d=1, 3
            call ini_get(file_parameters, SECTION_NAME(f), WALL_VELOCITY_KEY(d), self%wall_velocity(d,f), default=0._R8P)
            call ini_check()
         enddo
         if (self%wall_velocity((f+1)/2,f) /= 0._R8P) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].('//WALL_VELOCITY_KEY((f+1)/2)//') is the normal '// &
                                     'component of the wall velocity and must be 0 (the wall does not move through '// &
                                     'the domain)')
         if (self%bc_type(f) == BC_WALL_ISOTHERMAL) then
            call ini_get(file_parameters, SECTION_NAME(f), 'wall_temperature', self%wall_temperature(f))
            call ini_check()
            if (.not.(self%wall_temperature(f) > 0._R8P)) &
               call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(wall_temperature) must be positive')
         endif
      case(BC_PERIODIC_STR)
         self%bc_type(f) = BC_PERIODIC
      case(BC_INFLOW_DF_STR)
         self%bc_type(f) = BC_INFLOW_DF
         call self%df%load(file_parameters=file_parameters, section=SECTION_NAME(f), face=f, model=physics%model, &
                           gamma=physics%gamma)
      case(BC_INFLOW_RR_STR)
         self%bc_type(f) = BC_INFLOW_RR
         call self%rr%load(file_parameters=file_parameters, section=SECTION_NAME(f), face=f, model=physics%model, &
                           gamma=physics%gamma)
      case(BC_NONREFLECTING_STR)
         if (physics%model /= MODEL_EULER .or. physics%passive_scalars > 0_I4P) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(type)='//bc_str//' needs [physics].(physical_model)=euler '// &
                                     '(ideal gas, no dual energy, no passive scalars)')
         self%bc_type(f) = BC_NONREFLECTING
         do k=1, 5
            call file_parameters%get(section_name=SECTION_NAME(f), option_name=trim(INFLOW_KEY(k)), val=self%nr_par(k,f), &
                                     error=error)
            if (error > 0) call ini_error(msg='failed to load ['//SECTION_NAME(f)//'].('//trim(INFLOW_KEY(k))// &
                                                    ') (the target state of '//bc_str//')')
         enddo
         call ini_check()
         if (.not.(self%nr_par(1,f) > 0._R8P .and. self%nr_par(5,f) > 0._R8P)) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(r, p) must be positive')
         call ini_get(file_parameters, SECTION_NAME(f), 'nr_sigma', self%nr_par(6,f), default=NR_SIGMA_DEFAULT)
         call ini_check()
         if (self%nr_par(6,f) < 0._R8P) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(nr_sigma) must be >= 0')
         call ini_get(file_parameters, SECTION_NAME(f), 'nr_length', self%nr_par(7,f))
         call ini_check()
         if (.not.(self%nr_par(7,f) > 0._R8P)) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(nr_length) must be positive')
      case(BC_SHOCK_GENERATOR_STR)
         call load_shock_generator
      case(BC_DOUBLE_MACH_STR)
         call load_double_mach
      case(BC_HYDROSTATIC_STR)
         ! the hydrostatic ghost extrapolates the temperature through the gamma-law energy (issue #73)
         if (has_inert_energy(physics%model)) &
            call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(type)='//bc_str//' is refused with [eos].(type)='// &
                                     physics%eos//' (issue #100)')
         self%bc_type(f) = BC_HYDROSTATIC
      case default
         call mpih%error_stop(msg=': unknown ['//SECTION_NAME(f)//'].(type) "'//bc_str//'"; expected one of '// &
                                  BC_EXTRAPOLATION_STR//', '//BC_INFLOW_STR//', '//BC_WALL_INVISCID_STR//', '// &
                                  BC_WALL_NOSLIP_STR//', '//BC_WALL_ISOTHERMAL_STR//', '//BC_WALL_MODELLED_STR//', '//BC_PERIODIC_STR//', '// &
                                  BC_HYDROSTATIC_STR//', '//BC_INFLOW_DF_STR//', '//BC_INFLOW_RR_STR//', '//BC_NONREFLECTING_STR//', '// &
                                  BC_SHOCK_GENERATOR_STR//', '//BC_DOUBLE_MACH_STR)
      endselect
   enddo
   do f=1, 5, 2
      if ((self%bc_type(f) == BC_PERIODIC) .neqv. (self%bc_type(f+1) == BC_PERIODIC)) &
         call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'] and ['//SECTION_NAME(f+1)//'] must be both periodic or neither')
   enddo
   contains
      subroutine load_shock_generator
      !< A shock generator on face `f` (issue #121, S3): the upstream state `r, u, v, w, p`, the shock by `shock_deflection` (the
      !< flow turning, degrees, the weak solution) or `shock_angle` (degrees, from the upstream velocity), where it enters
      !< `shock_x` and, optionally, `shock_x_end` (the ghosts with x >= it extrapolated again).
      real(R8P) :: up(5)          !< Upstream primitive state.
      real(R8P) :: deg, x0, x1    !< Angle input, x range.
      real(R8P) :: beta, theta    !< Shock angle, deflection.
      real(R8P) :: post(5), ratio !< Post-shock primitive state, pressure ratio.
      logical   :: by_angle       !< The shock given by its angle.
      integer(I4P) :: e1, e2      !< Error statuses.

      if (physics%model /= MODEL_EULER .or. physics%passive_scalars > 0_I4P) &
         call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(type)='//bc_str//' needs [physics].(physical_model)=euler '// &
                                  '(ideal gas, no dual energy, no passive scalars)')
      if (f /= 3_I4P .and. f /= 4_I4P) &
         call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(type)='//bc_str//' is accepted on bc_y_min and bc_y_max only '// &
                                  '(the shock turns the flow in the x-y plane)')
      self%bc_type(f) = BC_SHOCK_GENERATOR
      do k=1, 5
         call file_parameters%get(section_name=SECTION_NAME(f), option_name=trim(INFLOW_KEY(k)), val=up(k), error=error)
         if (error > 0) call ini_error(msg='failed to load ['//SECTION_NAME(f)//'].('//trim(INFLOW_KEY(k))// &
                                                 ') (the upstream state of '//bc_str//')')
      enddo
      call ini_check()
      if (.not.(up(1) > 0._R8P .and. up(5) > 0._R8P)) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(r, p) must be positive')
      call file_parameters%get(section_name=SECTION_NAME(f), option_name='shock_deflection', val=deg, error=e1)
      call file_parameters%get(section_name=SECTION_NAME(f), option_name='shock_angle', val=beta, error=e2)
      if ((e1 > 0) .eqv. (e2 > 0)) &
         call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'] needs exactly one of shock_deflection and shock_angle (degrees)')
      by_angle = e2 == 0
      if (by_angle) deg = beta
      call ini_get(file_parameters, SECTION_NAME(f), 'shock_x', x0)
      call ini_check()
      call ini_get(file_parameters, SECTION_NAME(f), 'shock_x_end', x1, default=huge(1._R8P))
      call ini_check()
      if (.not.(x1 > x0)) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(shock_x_end) must be greater than shock_x')
      call oblique_shock(gamma=physics%gamma, s=merge(1._R8P, -1._R8P, f == 4_I4P), up=up, deg=deg, by_angle=by_angle, &
                         post=post, beta=beta, theta=theta, error=error)
      select case(error)
      case(1)
         call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'] the upstream flow is not supersonic in the x-y plane')
      case(2)
         call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(shock_angle) must lie between the Mach angle and 90 degrees')
      case(3)
         call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(shock_deflection) must be positive and below the detachment angle')
      endselect
      prim = 0._R8P
      prim(1:5) = post
      call primitive_state_to_conservative(model=physics%model, gamma=physics%gamma, prim=prim, q=self%sg_par(1:5,f))
      self%sg_par(6,f) = x0
      self%sg_par(7,f) = x1
      ratio = post(5) / up(5)
      if (mpih%myrank == 0) print '(A)', 'flume: ['//SECTION_NAME(f)//'] shock generator: shock angle '//trim(str(beta, .true.))// &
         ' deg, deflection '//trim(str(theta, .true.))//' deg, p2/p1 '//trim(str(ratio, .true.))
      endsubroutine load_shock_generator

      subroutine load_double_mach
      !< The double Mach reflection faces of Woodward & Colella (1984) on face `f` (issue #178, 3.7): a plane shock of
      !< Mach `shock_mach` moving into the gas at rest `r, p`, its line at `shock_angle` degrees to the x axis, meeting
      !< y = 0 at `shock_x` at t = 0. On bc_y_min the ghosts with x < shock_x hold the post-shock state and the others
      !< mirror a slip wall; on bc_y_max the ghosts hold the post-shock state left of the shock's exact position at the
      !< stage time and the pre-shock state right of it. A test fixture: CPU only (the FNL backend refuses it).
      real(R8P) :: up(5)           !< Pre-shock primitive state (at rest).
      real(R8P) :: post(5)         !< Post-shock primitive state.
      real(R8P) :: mach, beta, x0  !< Shock Mach number, angle (degrees), foot at t = 0.
      real(R8P) :: c1, w, r21, un  !< Pre-shock sound speed, shock speed, density ratio, post-shock normal velocity.

      if (physics%model /= MODEL_EULER .or. physics%passive_scalars > 0_I4P) &
         call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(type)='//bc_str//' needs [physics].(physical_model)=euler '// &
                                  '(ideal gas, no dual energy, no passive scalars)')
      if (f /= 3_I4P .and. f /= 4_I4P) &
         call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(type)='//bc_str//' is accepted on bc_y_min and bc_y_max only')
      self%bc_type(f) = BC_DOUBLE_MACH
      up = 0._R8P
      call ini_get(file_parameters, SECTION_NAME(f), 'r', up(1))
      call ini_get(file_parameters, SECTION_NAME(f), 'p', up(5))
      call ini_get(file_parameters, SECTION_NAME(f), 'shock_mach', mach)
      call ini_get(file_parameters, SECTION_NAME(f), 'shock_angle', beta)
      call ini_get(file_parameters, SECTION_NAME(f), 'shock_x', x0)
      call ini_check()
      if (.not.(up(1) > 0._R8P .and. up(5) > 0._R8P)) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(r, p) must be positive')
      if (.not.(mach > 1._R8P)) call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(shock_mach) must be greater than 1')
      if (.not.(beta > 0._R8P .and. beta < 180._R8P)) &
         call mpih%error_stop(msg=': ['//SECTION_NAME(f)//'].(shock_angle) must lie in (0, 180) degrees')
      ! normal-shock relations, the gas ahead at rest; the shock normal (sin beta, -cos beta) points downstream
      c1 = sqrt(physics%gamma * up(5) / up(1))
      w = mach * c1
      r21 = (physics%gamma + 1._R8P) * mach**2 / ((physics%gamma - 1._R8P) * mach**2 + 2._R8P)
      un = w * (1._R8P - 1._R8P / r21)
      post(1) = up(1) * r21
      post(2) = un * sin(beta * (acos(-1._R8P) / 180._R8P))
      post(3) = -un * cos(beta * (acos(-1._R8P) / 180._R8P))
      post(4) = 0._R8P
      post(5) = up(5) * (1._R8P + 2._R8P * physics%gamma / (physics%gamma + 1._R8P) * (mach**2 - 1._R8P))
      prim = 0._R8P
      prim(1:5) = post
      call primitive_state_to_conservative(model=physics%model, gamma=physics%gamma, prim=prim, q=self%dm_par(1:5,f))
      prim(1:5) = up
      call primitive_state_to_conservative(model=physics%model, gamma=physics%gamma, prim=prim, q=self%dm_par(6:10,f))
      self%dm_par(11,f) = x0
      self%dm_par(12,f) = cos(beta * (acos(-1._R8P) / 180._R8P)) / sin(beta * (acos(-1._R8P) / 180._R8P))
      self%dm_par(13,f) = w / sin(beta * (acos(-1._R8P) / 180._R8P))
      if (mpih%myrank == 0) print '(A)', 'flume: ['//SECTION_NAME(f)//'] double Mach face: post-shock r, u, v, p '// &
         trim(str(post(1), .true.))//' '//trim(str(post(2), .true.))//' '//trim(str(post(3), .true.))//' '//trim(str(post(5), .true.))
      endsubroutine load_double_mach
   endsubroutine load_from_file
   ! public procedures
   pure function realm_edge_face(fec, face_kind) result(face)
   !< Face whose condition fills a crown row beyond the realm faces of the edge or corner `fec`: the first inflow face
   !< among them (an inflow ghost holds the inflow state whatever else it lies beyond), else the first physical one,
   !< 0 when every one is a seam (the row lies outside the forest).
   integer(I4P), intent(in) :: fec          !< Tree boundary fec of the row (7..26).
   integer(I4P), intent(in) :: face_kind(6) !< Kind of each realm face (-x, +x, -y, +y, -z, +z), BC_SEAM for a seam.
   integer(I4P)             :: face         !< Face (1..6), 0 if none.
   integer(I4P)             :: d, f         !< Axis, face.
   !$acc routine seq
   !$omp declare target

   face = 0_I4P
   do d=1_I4P, 3_I4P
      if (FEC_TO_DELTA(d,fec) == 0_I4P) cycle
      f = 2_I4P * d - 1_I4P + (FEC_TO_DELTA(d,fec) + 1_I4P) / 2_I4P
      if (face_kind(f) == BC_INFLOW) then
         face = f
         return
      endif
   enddo
   do d=1_I4P, 3_I4P
      if (FEC_TO_DELTA(d,fec) == 0_I4P) cycle
      f = 2_I4P * d - 1_I4P + (FEC_TO_DELTA(d,fec) + 1_I4P) / 2_I4P
      if (face_kind(f) /= BC_SEAM) then
         face = f
         return
      endif
   enddo
   endfunction realm_edge_face

   pure subroutine double_mach_ghost(face, par, time, x, y, wall_sign, qm, qg)
   !< Ghost state of a double Mach face (issue #178, 3.7; Woodward & Colella 1984): on bc_y_min (`face` 3) the post-shock
   !< state left of the shock's foot `par(11)` and the slip-wall mirror `wall_sign * qm` of the donor `qm` right of it;
   !< on bc_y_max (`face` 4) the post-shock state left of the shock line at `time`,
   !< `x_s = par(11) + y cot(beta) + time * par(13)`, and the pre-shock state right of it. `x`, `y`: the ghost's centre.
   integer(I4P), intent(in)  :: face         !< Face, 3 or 4.
   real(R8P),    intent(in)  :: par(13)      !< Post- and pre-shock conservative states, x0, cot(beta), foot speed.
   real(R8P),    intent(in)  :: time         !< Time of the ghosts.
   real(R8P),    intent(in)  :: x, y         !< Ghost centre.
   real(R8P),    intent(in)  :: wall_sign(:) !< Slip-wall sign of each variable (y axis).
   real(R8P),    intent(in)  :: qm(:)        !< Mirrored donor (bc_y_min).
   real(R8P),    intent(inout) :: qg(:)      !< Ghost state.

   if (face == 3_I4P) then
      if (x < par(11)) then
         qg(1:5) = par(1:5)
      else
         qg = wall_sign * qm
      endif
   else
      if (x < par(11) + y * par(12) + time * par(13)) then
         qg(1:5) = par(1:5)
      else
         qg(1:5) = par(6:10)
      endif
   endif
   endsubroutine double_mach_ghost

   pure subroutine realm_edge_donor(face, face_kind, ni, nj, nk, i, j, k, iref, jref, kref)
   !< Donor of the ghost `(i, j, k)` filled by the condition of `face`: the cell mirrored about the face (walls) or the
   !< first interior cell along its normal (extrapolation); the indexes along the other axes are kept.
   integer(I4P), intent(in)  :: face             !< Face (1..6: -x, +x, -y, +y, -z, +z).
   integer(I4P), intent(in)  :: face_kind        !< Kind of the face.
   integer(I4P), intent(in)  :: ni, nj, nk       !< Grid dimensions.
   integer(I4P), intent(in)  :: i, j, k          !< Ghost cell.
   integer(I4P), intent(out) :: iref, jref, kref !< Donor cell.
   logical                   :: mirror           !< Wall: mirror, else clamp.
   !$acc routine seq
   !$omp declare target

   mirror = any(face_kind == [BC_WALL_INVISCID, BC_WALL_NOSLIP, BC_WALL_ISOTHERMAL, BC_HYDROSTATIC])
   iref = i ; jref = j ; kref = k
   select case(face)
   case(1_I4P)
      iref = merge(1_I4P - i, 1_I4P, mirror)
   case(2_I4P)
      iref = merge(2_I4P * ni + 1_I4P - i, ni, mirror)
   case(3_I4P)
      jref = merge(1_I4P - j, 1_I4P, mirror)
   case(4_I4P)
      jref = merge(2_I4P * nj + 1_I4P - j, nj, mirror)
   case(5_I4P)
      kref = merge(1_I4P - k, 1_I4P, mirror)
   case(6_I4P)
      kref = merge(2_I4P * nk + 1_I4P - k, nk, mirror)
   endselect
   endsubroutine realm_edge_donor
   pure subroutine wall_noslip_ghost(nv, nv_mhd, nv_entropy, d, gamma, R, psi_energy, isothermal, wall_velocity,        &
                                     wall_temperature, q, qg)
   !< Ghost state of a no-slip wall (normal axis `d`) from its mirrored interior state `q`: the velocity reflected about
   !< the wall velocity, `u_g = 2 u_w - u`; the pressure mirrored; the temperature mirrored (adiabatic) or set to the
   !< geometric mirror `T_w^2 / T` (isothermal, the density then `p / (R T_g)`, positive for any positive T); the normal
   !< field odd, psi even.
   !<
   !< Model-agnostic: the field components are `IQ_BX..min(IQ_BZ, nv_mhd)` (none for Euler) and psi the slots beyond them
   !< up to `nv_mhd`; `psi_energy` (1 with EGLM, 0 otherwise) says whether the total energy holds `psi^2 / 2`. The slots
   !< beyond `nv_mhd` up to `nv_entropy` are the advected entropy (Euler with dual energy, issue #91): the ghost's own,
   !< `p rho_g^(1-gamma)`; those beyond `nv_entropy` are passive scalars (issue #92), their specific value mirrored.
   integer(I4P), intent(in)  :: nv                  !< Conservative variables number.
   integer(I4P), intent(in)  :: nv_mhd              !< Last slot of the MHD state: 5 (hydrodynamic models) or nv (MHD).
   integer(I4P), intent(in)  :: nv_entropy          !< Last entropy slot: 6 (dual energy) or nv_mhd.
   integer(I4P), intent(in)  :: d                   !< Wall-normal axis.
   real(R8P),    intent(in)  :: gamma               !< Specific heats ratio.
   real(R8P),    intent(in)  :: R                   !< Gas constant.
   real(R8P),    intent(in)  :: psi_energy          !< 1 if the total energy holds psi^2 / 2 (EGLM), else 0.
   logical,      intent(in)  :: isothermal          !< Isothermal (else adiabatic) wall.
   real(R8P),    intent(in)  :: wall_velocity(3)    !< Wall velocity.
   real(R8P),    intent(in)  :: wall_temperature    !< Wall temperature (isothermal).
   real(R8P),    intent(in)  :: q(nv)               !< Mirrored interior state.
   real(R8P),    intent(out) :: qg(nv)              !< Ghost state.
   real(R8P)                 :: u(3), ug(3)         !< Interior and ghost velocity.
   real(R8P)                 :: e_mag               !< Magnetic (and EGLM psi) energy, unchanged by the mirror.
   real(R8P)                 :: p                   !< Mirrored pressure.
   real(R8P)                 :: rho_g               !< Ghost density.
   integer(I4P)              :: v                   !< Counter.
   !$acc routine seq
   !$omp declare target

   u = q(IQ_RU:IQ_RW) / q(IQ_R)
   ug = 2._R8P * wall_velocity - u
   e_mag = 0._R8P
   do v=IQ_BX, min(IQ_BZ, nv_mhd)
      e_mag = e_mag + 0.5_R8P * q(v) * q(v)
      qg(v) = q(v)
      if (v - IQ_BX + 1_I4P == d) qg(v) = -q(v)
   enddo
   do v=IQ_BZ + 1_I4P, nv_mhd
      e_mag = e_mag + psi_energy * 0.5_R8P * q(v) * q(v)
      qg(v) = q(v)
   enddo
   p = (gamma - 1._R8P) * (q(IQ_RE) - 0.5_R8P * q(IQ_R) * dot_product(u, u) - e_mag)
   rho_g = q(IQ_R)
   if (isothermal) rho_g = p / (R * (wall_temperature**2 / (p / (q(IQ_R) * R))))
   qg(IQ_R) = rho_g
   qg(IQ_RU:IQ_RW) = rho_g * ug
   qg(IQ_RE) = p / (gamma - 1._R8P) + 0.5_R8P * rho_g * dot_product(ug, ug) + e_mag
   do v=nv_mhd + 1_I4P, nv_entropy ! the advected entropy of the ghost state
      qg(v) = p * rho_g**(1._R8P - gamma)
   enddo
   do v=nv_entropy + 1_I4P, nv ! passive scalars: the specific value mirrored
      qg(v) = rho_g * q(v) / q(IQ_R)
   enddo
   endsubroutine wall_noslip_ghost

   pure subroutine oblique_shock(gamma, s, up, deg, by_angle, post, beta, theta, error)
   !< The state behind an oblique shock in the x-y plane (issue #121, S3; Anderson, Modern Compressible Flow, ch. 4): the upstream
   !< primitive state `up` (r, u, v, w, p), the shock entering through a y face of outward sign `s` (+1 the top), so that it turns
   !< the flow by -s theta (toward the face opposite). `deg` is the deflection theta (the weak solution) or, `by_angle`, the shock
   !< angle beta from the upstream velocity, in degrees. The normal Mach number M_n = M sin(beta), with M of the in-plane velocity;
   !< w, tangent to the shock, is unchanged. `error`: 0, 1 not supersonic, 2 beta out of (mu, 90], 3 theta out of (0, theta_max).
   real(R8P),    intent(in)  :: gamma        !< Specific heats ratio.
   real(R8P),    intent(in)  :: s            !< Outward normal sign of the face along y.
   real(R8P),    intent(in)  :: up(5)        !< Upstream primitive state.
   real(R8P),    intent(in)  :: deg          !< Deflection or shock angle, degrees.
   logical,      intent(in)  :: by_angle     !< `deg` is the shock angle.
   real(R8P),    intent(out) :: post(5)      !< Post-shock primitive state.
   real(R8P),    intent(out) :: beta, theta  !< Shock angle and deflection, degrees.
   integer(I4P), intent(out) :: error        !< Error status.
   real(R8P), parameter      :: PI=acos(-1._R8P), RAD=PI / 180._R8P !< Degrees to radians.
   real(R8P)                 :: c1, v1, m1, mu, phi, b, t, lo, hi, bm, mn1, mn2, r21, p21, c2, m2, v2 !< Work.
   integer(I4P)              :: it           !< Counter.

   post = up ; beta = 0._R8P ; theta = 0._R8P ; error = 0_I4P
   c1 = sqrt(gamma * up(5) / up(1))
   v1 = sqrt(up(2) * up(2) + up(3) * up(3))
   m1 = v1 / c1
   if (.not.(m1 > 1._R8P)) then
      error = 1_I4P
      return
   endif
   mu = asin(1._R8P / m1)
   if (by_angle) then
      b = deg * RAD
      if (.not.(b > mu .and. b <= 0.5_R8P * PI)) then
         error = 2_I4P
         return
      endif
      t = deflection(b)
   else
      t = deg * RAD
      ! the maximum deflection: theta(beta) rises from 0 at mu to theta_max, then falls to 0 at 90 degrees (ternary search)
      lo = mu ; hi = 0.5_R8P * PI
      do it=1, 200
         if (deflection(lo + (hi - lo) / 3._R8P) < deflection(hi - (hi - lo) / 3._R8P)) then
            lo = lo + (hi - lo) / 3._R8P
         else
            hi = hi - (hi - lo) / 3._R8P
         endif
      enddo
      bm = 0.5_R8P * (lo + hi)
      if (.not.(t > 0._R8P .and. t < deflection(bm))) then
         error = 3_I4P
         return
      endif
      lo = mu ; hi = bm ! the weak solution: theta rises monotonically on (mu, beta_max)
      do it=1, 200
         b = 0.5_R8P * (lo + hi)
         if (deflection(b) < t) then
            lo = b
         else
            hi = b
         endif
      enddo
      b = 0.5_R8P * (lo + hi)
   endif
   mn1 = m1 * sin(b)
   p21 = 1._R8P + 2._R8P * gamma / (gamma + 1._R8P) * (mn1 * mn1 - 1._R8P)
   r21 = (gamma + 1._R8P) * mn1 * mn1 / ((gamma - 1._R8P) * mn1 * mn1 + 2._R8P)
   mn2 = sqrt((1._R8P + 0.5_R8P * (gamma - 1._R8P) * mn1 * mn1) / (gamma * mn1 * mn1 - 0.5_R8P * (gamma - 1._R8P)))
   m2 = mn2 / sin(b - t)
   post(1) = up(1) * r21
   post(5) = up(5) * p21
   c2 = sqrt(gamma * post(5) / post(1))
   v2 = m2 * c2
   phi = atan2(up(3), up(2)) - s * t
   post(2) = v2 * cos(phi)
   post(3) = v2 * sin(phi)
   post(4) = up(4)
   beta = b / RAD
   theta = t / RAD
   contains
      pure function deflection(bb) result(tt)
      !< The theta-beta-M relation: tan(theta) = 2 cot(beta) (M^2 sin^2(beta) - 1) / (M^2 (gamma + cos(2 beta)) + 2).
      real(R8P), intent(in) :: bb !< Shock angle, radians.
      real(R8P)             :: tt !< Deflection, radians.

      tt = atan(2._R8P / tan(bb) * (m1 * m1 * sin(bb)**2 - 1._R8P) / (m1 * m1 * (gamma + cos(2._R8P * bb)) + 2._R8P))
      endfunction deflection
   endsubroutine oblique_shock

   pure subroutine nonreflecting_ghost(gamma, d, s, dist, par, q1, qg)
   !< Ghost state of a non-reflecting face (issue #121, S2) from the first interior cell `q1` (Euler, conservative), `dist` off it
   !< along the outward normal of axis `d`, sign `s` (-1 for a min face, +1 for a max face); `par` = target r, u, v, w, p, sigma, L.
   !< The jumps of the characteristic variables linearised about `q1` (outward normal velocity u_n, sound speed c): outgoing waves none;
   !< the incoming acoustic one, w1 = p - rho c u_n with speed u_n - c < 0, `dist K (p - p_t) / (u_n - c)`, K = sigma (1 - M^2) c / L,
   !< with w5 = p + rho c u_n unchanged, so dp = A / 2, du_n = -A / (2 rho c); inflow through the face (u_n < 0) the entropy
   !< rho - p / c^2 and the tangential velocity of the target; u_n + c <= 0 the whole target.
   real(R8P),    intent(in)  :: gamma  !< Specific heats ratio.
   integer(I4P), intent(in)  :: d      !< Normal axis.
   real(R8P),    intent(in)  :: s      !< Outward normal sign along `d`.
   real(R8P),    intent(in)  :: dist   !< Distance from the interior cell to the ghost.
   real(R8P),    intent(in)  :: par(7) !< Target r, u, v, w, p, sigma, L.
   real(R8P),    intent(in)  :: q1(5)  !< First interior cell, conservative.
   real(R8P),    intent(out) :: qg(5)  !< Ghost state, conservative.
   real(R8P)                 :: rho, u(3), p, c, un, mach, kr, a, dp, rho_g, ug(3), p_g !< Work.
   integer(I4P)              :: t      !< Tangential axis.
   !$acc routine seq
   !$omp declare target

   rho = q1(1)
   u = q1(2:4) / rho
   p = (gamma - 1._R8P) * (q1(5) - 0.5_R8P * rho * (u(1) * u(1) + u(2) * u(2) + u(3) * u(3)))
   c = sqrt(gamma * p / rho)
   un = s * u(d)
   if (un + c <= 0._R8P) then ! supersonic inflow: every wave comes in
      rho_g = par(1) ; ug = par(2:4) ; p_g = par(5)
   else
      dp = 0._R8P ; a = 0._R8P
      if (un - c < 0._R8P) then ! the incoming acoustic wave, relaxed toward the target pressure
         mach = min(abs(un) / c, 1._R8P)
         kr = par(6) * (1._R8P - mach * mach) * c / par(7)
         a = dist * kr * (p - par(5)) / (un - c)
         dp = 0.5_R8P * a
      endif
      if (a == 0._R8P .and. un >= 0._R8P) then ! no jump (sigma 0, a supersonic outflow, p at the target): the interior cell itself,
         qg = q1                               ! bit for bit as extrapolation
         return
      endif
      p_g = p + dp
      rho_g = rho + dp / (c * c)
      ug = u
      ug(d) = u(d) - s * 0.5_R8P * a / (rho * c)
      if (un < 0._R8P) then ! inflow through the face: the entropy and the tangential velocity of the target
         rho_g = rho_g + (par(1) - par(5) / (c * c)) - (rho - p / (c * c))
         do t=1, 3
            if (t /= d) ug(t) = par(1 + t)
         enddo
      endif
   endif
   qg(1) = rho_g
   qg(2:4) = rho_g * ug
   qg(5) = p_g / (gamma - 1._R8P) + 0.5_R8P * rho_g * (ug(1) * ug(1) + ug(2) * ug(2) + ug(3) * ug(3))
   endsubroutine nonreflecting_ghost

   pure subroutine hydrostatic_ghost(nv, nv_mhd, nv_entropy, gamma, psi_energy, gs, wall_sign, qm, q1, qg)
   !< Ghost state of a hydrostatic boundary (issue #73, M7-G0): the density and the pressure of the isothermal
   !< hydrostatic equilibrium continued from the first interior cell `q1`, `rho_g = rho_1 exp(gs / T_1)`,
   !< `p_g = rho_g T_1`, `T_1 = p_1 / rho_1`, `gs = g_d s` (the gravity along the normal times the signed distance from
   !< `q1` to the ghost); the velocity of the mirrored cell `qm` times the wall signs (normal component odd), its field
   !< and psi unchanged (even).
   !<
   !< Model-agnostic as `wall_noslip_ghost`: the field components are `IQ_BX..min(IQ_BZ, nv_mhd)`, psi the slots beyond
   !< up to `nv_mhd`, the advected entropy past `nv_mhd` up to `nv_entropy` (issue #91) the ghost's own, the passive
   !< scalars beyond (issue #92) the mirrored cell's specific value.
   integer(I4P), intent(in)  :: nv            !< Conservative variables number.
   integer(I4P), intent(in)  :: nv_mhd        !< Last slot of the MHD state: 5 (hydrodynamic models) or nv (MHD).
   integer(I4P), intent(in)  :: nv_entropy    !< Last entropy slot: 6 (dual energy) or nv_mhd.
   real(R8P),    intent(in)  :: gamma         !< Specific heats ratio.
   real(R8P),    intent(in)  :: psi_energy    !< 1 if the total energy holds psi^2 / 2 (EGLM), else 0.
   real(R8P),    intent(in)  :: gs            !< Gravity along the normal times the distance from `q1` to the ghost.
   real(R8P),    intent(in)  :: wall_sign(nv) !< Wall mirror sign of each variable along the normal (momentum used).
   real(R8P),    intent(in)  :: qm(nv)        !< Mirrored interior state.
   real(R8P),    intent(in)  :: q1(nv)        !< First interior state along the normal.
   real(R8P),    intent(out) :: qg(nv)        !< Ghost state.
   real(R8P)                 :: u1(3), ug(3)  !< First interior and ghost velocity.
   real(R8P)                 :: e1, eg        !< Magnetic (and EGLM psi) energy of the first interior cell and the ghost.
   real(R8P)                 :: t1            !< Temperature (p / rho) of the first interior cell.
   integer(I4P)              :: v             !< Counter.
   !$acc routine seq
   !$omp declare target

   u1 = q1(IQ_RU:IQ_RW) / q1(IQ_R)
   ug = wall_sign(IQ_RU:IQ_RW) * qm(IQ_RU:IQ_RW) / qm(IQ_R)
   e1 = 0._R8P
   eg = 0._R8P
   do v=IQ_BX, min(IQ_BZ, nv_mhd)
      e1 = e1 + 0.5_R8P * q1(v) * q1(v)
      qg(v) = qm(v)
      eg = eg + 0.5_R8P * qg(v) * qg(v)
   enddo
   do v=IQ_BZ + 1_I4P, nv_mhd
      e1 = e1 + psi_energy * 0.5_R8P * q1(v) * q1(v)
      qg(v) = qm(v)
      eg = eg + psi_energy * 0.5_R8P * qg(v) * qg(v)
   enddo
   t1 = (gamma - 1._R8P) * (q1(IQ_RE) - 0.5_R8P * q1(IQ_R) * dot_product(u1, u1) - e1) / q1(IQ_R)
   qg(IQ_R) = q1(IQ_R) * exp(gs / t1)
   qg(IQ_RU:IQ_RW) = qg(IQ_R) * ug
   qg(IQ_RE) = qg(IQ_R) * t1 / (gamma - 1._R8P) + 0.5_R8P * qg(IQ_R) * dot_product(ug, ug) + eg
   do v=nv_mhd + 1_I4P, nv_entropy ! the advected entropy of the ghost state, p_g = rho_g t1
      qg(v) = qg(IQ_R) * t1 * qg(IQ_R)**(1._R8P - gamma)
   enddo
   do v=nv_entropy + 1_I4P, nv ! passive scalars: the mirrored cell's specific value
      qg(v) = qg(IQ_R) * qm(v) / qm(IQ_R)
   enddo
   endsubroutine hydrostatic_ghost
endmodule adam_flume_bc_object
