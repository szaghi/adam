!< ADAM, FLUME numerics class definition.
module adam_flume_numerics_object
!< ADAM, FLUME numerics class definition.
!<
!< The time scheme is not duplicated here: it is the library `[runge_kutta].(scheme)`.
!<
!< `reflux` switches the Berger-Colella correction at AMR coarse-fine faces: `.true.` for every production run;
!< `.false.` is a diagnostic (the negative control of the conservation test, issue #35 V3), since a run on a grid
!< with coarse-fine faces is then not conservative. `reflux_cadence` (optional, issue #81 P5c): `step` (default) corrects
!< the coarse cells once, at the end of the step, from the step's fluxes (Berger-Colella, the AMReX cadence); `stage`
!< corrects the coarse cells' residual at every Runge-Kutta stage from that stage's fluxes, so every stage advances the
!< coarse cells with the fine fluxes and the scheme is the conservative composite one at every stage (the time
!< integration then keeps its order on what the step cadence makes first order, e.g. the E + W of self-gravity).
!< `reflux_check` (optional, default `.false.`, issue #172) is a verification diagnostic: after each end-of-step reflux
!< every coarse cell's correction is compared with the one its seam faces owe it (`reflux_cell_residuals` of the flux
!< register library), and a mismatch stops the run naming the cell, the step, the variable and the faces; it needs the
!< `step` cadence and no positivity limiter (a limited cell receives a fraction of its correction by design).
!<
!< `scheme_space = weno-riemann` (issue #47) interpolates the `reconstruction_variables` (`characteristic` or
!< `primitive`) to the faces by WENO, takes the `riemann_solver` flux of the two face states and adds the
!< `flux_correction` (6th or 4th order, or none), switched off at a face by the `flux_correction_sensor`.
!<
!< `positivity_limiter = cell` (issue #47, D-9; optional, default `none`) blends every face flux with the first-order
!< local Lax-Friedrichs backbone so that each stage keeps the density and the pressure positive.

! ADAM singleton objects
use :: adam_ini_library, only : ini_check, ini_get
use :: adam_mpih_global,      only : mpih
! FLUME modules
use :: adam_flume_parameters, only : FLUX_CORRECTION_4TH, FLUX_CORRECTION_6TH, FLUX_CORRECTION_NONE,                  &
                                     FLUX_CORRECTION_SENSOR_NONE, FLUX_CORRECTION_SENSOR_TAU, FLUX_CORRECTION_SENSOR_WENO, &
                                     POSITIVITY_LIMITER_CELL, POSITIVITY_LIMITER_NONE, RECON_CHARACTERISTIC,               &
                                     RECON_CONSERVATIVE, RECON_PRIMITIVE, RIEMANN_SOLVER_HLL, RIEMANN_SOLVER_HLLC,         &
                                     RIEMANN_SOLVER_HLLC_APC, RIEMANN_SOLVER_HLLC_THORNBER,                                &
                                     RIEMANN_SOLVER_HLLD, RIEMANN_SOLVER_LLF, SCHEME_SPACE_WENO, REFLUX_POLICY_ALWAYS,     &
                                     REFLUX_POLICY_TROUBLED, REFLUX_CADENCE_STAGE, REFLUX_CADENCE_STEP,             &
                                     SCHEME_SPACE_RSW_EC6, SCHEME_SPACE_WENO_RIEMANN
! third party modules
use :: finer,                 only : file_ini
use :: penf,                  only : I4P, R8P, str

implicit none
private
public :: flume_numerics_object

character(len=8), parameter :: INI_SECTION_NAME="numerics" !< INI (config) file section name containing numerics configs.

type :: flume_numerics_object
   !< FLUME numerics class definition.
   character(:), allocatable :: scheme_space             !< Spatial scheme.
   character(:), allocatable :: reconstruction_variables !< Variables reconstructed at cell interfaces.
   logical                   :: reflux=.true.            !< Berger-Colella reflux at AMR coarse-fine faces.
   character(:), allocatable :: riemann_solver           !< Riemann solver (weno-riemann only).
   character(:), allocatable :: flux_correction          !< Face flux correction order (weno-riemann only).
   character(:), allocatable :: flux_correction_sensor   !< Face flux correction sensor (weno-riemann only).
   character(:), allocatable :: positivity_limiter       !< Positivity limiter: none or cell.
   character(:), allocatable :: reflux_policy            !< Reflux policy (with reflux on): always or troubled (#68 E1).
   character(:), allocatable :: reflux_cadence           !< Reflux cadence (with reflux on): step or stage (#81 P5c).
   logical                   :: reflux_check=.false.     !< Cell-by-cell check of the reflux corrections (#172).
   integer(I4P)              :: dissipative_order=4_I4P  !< Order of the dissipative face fluxes, 2 or 4 (issue #65).
   logical                   :: is_hybrid=.false.        !< Hybrid central/WENO on the `weno` operator (issue #119, T2).
   logical                   :: is_rsw_ec6=.false.       !< Sixth-order energy-conserving shallow-water split flux (#186, 2.1).
   real(R8P)                 :: hybrid_threshold=0.2_R8P !< Hybrid: Ducros sensor threshold.
   real(R8P)                 :: hybrid_floor=1.e-8_R8P   !< Hybrid: floor of the sensor denominator over (a / dx)^2.
   real(R8P)                 :: hybrid_jump=0.1_R8P      !< Hybrid: largest relative density jump of a central cell.
   logical                   :: hybrid_skin_seams=.true. !< Hybrid: WENO on the skin of resolution jumps (T2.4).
   logical                   :: hybrid_sensor_diagnostics=.false. !< Write the shock and smoothness sensors with the fields (#165).
   logical                   :: hybrid_skin_bcs=.true.   !< Hybrid: WENO on the skin of boundary faces, forest seams included (T2.4).
   contains
      ! public methods
      procedure, pass(self) :: correction_coefficients !< Return the face flux correction coefficients.
      procedure, pass(self) :: correction_threshold    !< Return the face flux correction sensor threshold.
      procedure, pass(self) :: description    !< Return pretty-printed object description.
      procedure, pass(self) :: initialize     !< Initialize numerics.
      procedure, pass(self) :: load_from_file !< Load config from file.
endtype flume_numerics_object

contains
   ! public methods
   pure function correction_coefficients(self) result(c)
   !< Return the face flux correction coefficients `c`, `F^ = c(1) F + c(2) (f_i + f_i+1) + c(3) (f_i-1 + f_i+2)`.
   !<
   !< `F` is the Riemann flux of the face `i+1/2`, `f_m` the physical flux of cell `m`. The 6th- and 4th-order weights
   !< match `F^ = f - h^2/24 f_xx + 7 h^4/5760 f_xxxx` at the face (Chen, Toth & Gombosi 2016; derived with sympy, issue
   !< #47); `none` returns `F^ = F`. Passing them to the kernels keeps the order choice out of the device code.
   class(flume_numerics_object), intent(in) :: self !< Numerics.
   real(R8P)                                :: c(3) !< Correction coefficients.

   select case(self%flux_correction)
   case(FLUX_CORRECTION_6TH)
      c = [64._R8P/45._R8P, -13._R8P/60._R8P, 1._R8P/180._R8P]
   case(FLUX_CORRECTION_4TH)
      c = [4._R8P/3._R8P, -1._R8P/6._R8P, 0._R8P]
   case default
      c = [1._R8P, 0._R8P, 0._R8P]
   endselect
   endfunction correction_coefficients

   pure function correction_threshold(self) result(tau)
   !< Return the sensor threshold: the correction is kept at a face where the WENO weights ratio `min_k w_k/d_k >= tau`
   !< in every interpolated field on both sides; `tau = 0` keeps it everywhere (sensor `none`).
   class(flume_numerics_object), intent(in) :: self !< Numerics.
   real(R8P)                                :: tau  !< Threshold.

   tau = 0._R8P
   if (self%flux_correction_sensor == FLUX_CORRECTION_SENSOR_WENO) tau = FLUX_CORRECTION_SENSOR_TAU
   endfunction correction_threshold

   function description(self) result(desc)
   !< Return a pretty-formatted object description.
   class(flume_numerics_object), intent(in) :: self             !< Numerics.
   character(len=:), allocatable            :: desc             !< Description.
   character(len=1), parameter              :: NL=new_line('a') !< New line character.

   desc =       mpih%myrankstr//'Numerics main data'//NL
   desc = desc//mpih%myrankstr//'  scheme_space:             '//self%scheme_space//NL
   if (self%is_rsw_ec6) desc = desc//mpih%myrankstr//'  rsw-ec6:                  '// &
                               'sixth-order energy-conserving shallow-water split flux'//NL
   if (self%is_hybrid) desc = desc//mpih%myrankstr//'  hybrid-kep-weno, threshold, floor: '//trim(str(self%hybrid_threshold))//', '// &
                              trim(str(self%hybrid_floor))//NL
   desc = desc//mpih%myrankstr//'  reconstruction_variables: '//self%reconstruction_variables//NL
   desc = desc//mpih%myrankstr//'  reflux:                   '//trim(merge('.true. ', '.false.', self%reflux))
   if (self%reflux) desc = desc//NL//mpih%myrankstr//'  reflux_policy:            '//self%reflux_policy
   if (self%reflux) desc = desc//NL//mpih%myrankstr//'  reflux_cadence:           '//self%reflux_cadence
   if (self%reflux_check) desc = desc//NL//mpih%myrankstr//'  reflux_check:             .true.'
   desc = desc//NL//mpih%myrankstr//'  positivity_limiter:       '//self%positivity_limiter
   desc = desc//NL//mpih%myrankstr//'  dissipative_order:        '//trim(str(self%dissipative_order))
   if (self%scheme_space == SCHEME_SPACE_WENO_RIEMANN) then
      desc = desc//NL//mpih%myrankstr//'  riemann_solver:           '//self%riemann_solver
      desc = desc//NL//mpih%myrankstr//'  flux_correction:          '//self%flux_correction
      desc = desc//NL//mpih%myrankstr//'  flux_correction_sensor:   '//self%flux_correction_sensor
   endif
   endfunction description

   subroutine initialize(self, file_parameters)
   !< Initialize numerics.
   class(flume_numerics_object), intent(inout) :: self            !< Numerics.
   type(file_ini),               intent(in)    :: file_parameters !< Simulation parameters ini file handler.

   print '(A)', mpih%myrankstr//'flume_numerics_object%initialize start'
   call self%load_from_file(file_parameters=file_parameters)
   print '(A)', self%description()
   print '(A)', mpih%myrankstr//'flume_numerics_object%initialize finish'
   endsubroutine initialize

   subroutine load_from_file(self, file_parameters)
   !< Load config from file; every key is required and an unknown value is fatal.
   class(flume_numerics_object), intent(inout) :: self            !< Numerics.
   type(file_ini),               intent(in)    :: file_parameters !< Simulation parameters ini file handler.
   character(999)                              :: buff            !< Option value buffer.
   integer(I4P)                                :: error           !< Error status.

   call ini_get(file_parameters, INI_SECTION_NAME, 'scheme_space', buff)
   self%scheme_space = trim(adjustl(buff))
   ! issue #119, T2: the central flux overwrites the `weno` one, which every other path goes on seeing
   call ini_check()
   if (self%scheme_space == SCHEME_SPACE_RSW_EC6) then
      ! issue #186, 2.1: sixth-order energy-conserving shallow-water two-point split flux on the `weno` pipeline
      self%is_rsw_ec6 = .true.
      self%scheme_space = SCHEME_SPACE_WENO
   elseif (self%scheme_space == 'hybrid-kep-weno') then
      self%is_hybrid = .true.
      self%scheme_space = SCHEME_SPACE_WENO
      call ini_get(file_parameters, INI_SECTION_NAME, 'hybrid_threshold', self%hybrid_threshold, default=0.2_R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'hybrid_floor', self%hybrid_floor, default=1.e-8_R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'hybrid_jump', self%hybrid_jump, default=0.1_R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'hybrid_skin', buff, default='weno')
      call ini_check()
      select case(trim(adjustl(buff)))
      case('weno')
      case('central-seams')
         self%hybrid_skin_seams = .false.
      case('central-bcs')
         self%hybrid_skin_bcs = .false.
      case('central')
         self%hybrid_skin_seams = .false.
         self%hybrid_skin_bcs = .false.
      case default
         call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(hybrid_skin); expected weno, central-seams, central-bcs or central')
      endselect
      if (.not.(self%hybrid_threshold > 0._R8P .and. self%hybrid_floor > 0._R8P .and. self%hybrid_jump > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(hybrid_threshold), (hybrid_floor) and (hybrid_jump) must be positive')
   endif
   ! a diagnostic of the fields, whatever the scheme (issue #165)
   call ini_get(file_parameters, INI_SECTION_NAME, 'hybrid_sensor_diagnostics', self%hybrid_sensor_diagnostics, default=.false.)
   select case(self%scheme_space)
   case(SCHEME_SPACE_WENO, SCHEME_SPACE_WENO_RIEMANN)
   case default
      call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(scheme_space) "'//self%scheme_space// &
                               '"; expected one of '//SCHEME_SPACE_WENO//', '//SCHEME_SPACE_WENO_RIEMANN// &
                               ', hybrid-kep-weno, '//SCHEME_SPACE_RSW_EC6)
   endselect

   if (self%is_rsw_ec6) then
      call ini_get(file_parameters, INI_SECTION_NAME, 'reconstruction_variables', buff, default=RECON_CONSERVATIVE)
   else
      call ini_get(file_parameters, INI_SECTION_NAME, 'reconstruction_variables', buff)
   endif
   self%reconstruction_variables = trim(adjustl(buff))
   call ini_check()
   if (self%is_rsw_ec6) then
      select case(self%reconstruction_variables)
      case(RECON_CHARACTERISTIC, RECON_CONSERVATIVE, RECON_PRIMITIVE)
      case default
         call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(reconstruction_variables) "'// &
                                  self%reconstruction_variables//'"; expected one of '//RECON_CHARACTERISTIC//', '// &
                                  RECON_CONSERVATIVE//', '//RECON_PRIMITIVE)
      endselect
   elseif (self%scheme_space == SCHEME_SPACE_WENO) then
      select case(self%reconstruction_variables)
      case(RECON_CHARACTERISTIC, RECON_CONSERVATIVE)
      case default
         call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(reconstruction_variables) "'// &
                                  self%reconstruction_variables//'"; expected one of '//RECON_CHARACTERISTIC//', '// &
                                  RECON_CONSERVATIVE)
      endselect
   else
      select case(self%reconstruction_variables)
      case(RECON_CHARACTERISTIC, RECON_PRIMITIVE)
      case default
         call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(reconstruction_variables) "'// &
                                  self%reconstruction_variables//'" with scheme_space = '//SCHEME_SPACE_WENO_RIEMANN// &
                                  '; expected one of '//RECON_CHARACTERISTIC//', '//RECON_PRIMITIVE)
      endselect
      call load_choice(key='riemann_solver', val=self%riemann_solver, accepted=[character(13) :: RIEMANN_SOLVER_LLF, &
                       RIEMANN_SOLVER_HLL, RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER,                        &
                       RIEMANN_SOLVER_HLLC_APC, RIEMANN_SOLVER_HLLD])
      call load_choice(key='flux_correction', val=self%flux_correction, accepted=[character(4) :: FLUX_CORRECTION_6TH, &
                       FLUX_CORRECTION_4TH, FLUX_CORRECTION_NONE])
      call load_choice(key='flux_correction_sensor', val=self%flux_correction_sensor,                        &
                       accepted=[character(4) :: FLUX_CORRECTION_SENSOR_WENO, FLUX_CORRECTION_SENSOR_NONE])
   endif

   call ini_get(file_parameters, INI_SECTION_NAME, 'reflux', self%reflux)
   ! optional (default always, issue #68 E1): with `troubled` the reflux corrects only the seam face cells the WENO
   ! sensor (FLUX_CORRECTION_SENSOR_TAU) or the positivity limiter flags in a stage of the step
   call ini_check()
   call load_choice(key='reflux_policy', val=self%reflux_policy,                                              &
                    accepted=[character(8) :: REFLUX_POLICY_ALWAYS, REFLUX_POLICY_TROUBLED], default=REFLUX_POLICY_ALWAYS)
   ! optional (default step, issue #81 P5c): the end-of-step correction, or the per-stage one
   call load_choice(key='reflux_cadence', val=self%reflux_cadence,                                            &
                    accepted=[character(5) :: REFLUX_CADENCE_STEP, REFLUX_CADENCE_STAGE], default=REFLUX_CADENCE_STEP)

   ! optional (default none): an absent key keeps every pre-M3-P5 input valid
   call load_choice(key='positivity_limiter', val=self%positivity_limiter,                                    &
                    accepted=[character(4) :: POSITIVITY_LIMITER_NONE, POSITIVITY_LIMITER_CELL],                   &
                    default=POSITIVITY_LIMITER_NONE)

   ! optional (default .false., issue #172): the cell-by-cell check of the end-of-step reflux, a verification diagnostic
   call ini_get(file_parameters, INI_SECTION_NAME, 'reflux_check', self%reflux_check, default=.false.)
   call ini_check()
   if (self%reflux_check) then
      if (.not.self%reflux) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(reflux_check) = .true. needs reflux = .true.')
      if (self%reflux_cadence /= REFLUX_CADENCE_STEP) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(reflux_check) checks the end-of-step reflux: it needs '// &
                                  'reflux_cadence = '//REFLUX_CADENCE_STEP)
      if (self%positivity_limiter /= POSITIVITY_LIMITER_NONE) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(reflux_check) needs positivity_limiter = '// &
                                  POSITIVITY_LIMITER_NONE//': the limiter gives a cell a fraction of its correction')
   endif

   ! optional (default 4): the order of the dissipative face fluxes (issue #65, D-M4-2), read only by the dissipative
   ! kernels
   call ini_get(file_parameters, INI_SECTION_NAME, 'dissipative_order', self%dissipative_order, default=4_I4P)
   call ini_check()
   if (.not.any(self%dissipative_order == [2_I4P, 4_I4P])) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(dissipative_order) must be 2 or 4, got '// &
                               trim(str(self%dissipative_order)))
   contains
      subroutine load_choice(key, val, accepted, default)
      !< Load a key whose value must be one of `accepted`: required, or `default` when absent.
      character(*),              intent(in)  :: key         !< Key name.
      character(:), allocatable, intent(out) :: val         !< Loaded value.
      character(*),              intent(in)  :: accepted(:) !< Accepted values (blank-padded).
      character(*), optional,    intent(in)  :: default     !< Value when the key is absent (optional key).
      character(999)                         :: text        !< Option value, local (see below).
      character(:), allocatable              :: list        !< Accepted values list for the message.
      integer(I4P)                           :: a           !< Counter.

      ! A local buffer, not the host's `buff`: nvfortran 26.9 does not see that FiNeR's get (its value an unlimited
      ! polymorphic dummy) wrote the host-associated buffer, and read back the value of the key loaded before
      ! (`riemann_solver` came back "characteristic"; on medooza the stale state crashed in the string copy). The
      ! `strip_control(buff)` call this line had until #80 P1 happened to force a fresh read.
      ! Nothing of the host here, not even len(buff): nvfortran 26.9 then passed the host's `buff` badly through FiNeR's
      ! class(*) get (a crash in the string copy on medooza, #80 P2), so the optional keys are read here too, with
      ! their default, instead of being probed with a get into `buff`.
      if (present(default)) then
         call ini_get(file_parameters, INI_SECTION_NAME, key, text, default=default)
         call ini_check()
      else
         call ini_get(file_parameters, INI_SECTION_NAME, key, text)
         call ini_check()
      endif
      val = trim(adjustl(text))
      call ini_check()
      if (any(accepted == val)) return
      list = trim(accepted(1))
      do a=2, size(accepted)
         list = list//', '//trim(accepted(a))
      enddo
      call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].('//key//') "'//val//'"; expected one of '//list)
      endsubroutine load_choice
   endsubroutine load_from_file
endmodule adam_flume_numerics_object
