!< ADAM, FLUME `[hevi]` vertical HEVI-IMEX column solver and atmospheric forcing configuration (issue #186, 3.3).
module adam_flume_hevi_object
!< ADAM, FLUME `[hevi]` vertical HEVI-IMEX column solver and atmospheric forcing configuration (issue #186, 3.3).
!<
!< Optional `[hevi]` section enabling Horizontally Explicit / Vertically Implicit (HEVI) additive Runge-Kutta splitting
!< (`R^E = R_xy`, `R^I = R_z + S_hevi`) on full-height vertical columns (`1..nk` per `(b, i, j)` column, `D3 = A`),
!< coupled to SELAH's IMEX steppers (`ars-222`, `ars-232`, `ars-343`, `ars-443`, `kc-ark-3`, `kc-ark-4`, `kc-ark-5`)
!< together with optional atmospheric column forcing:
!<
!< * `active` (logical, default `.true.` when `[hevi]` is present): enables 1-D vertical HEVI-IMEX splitting;
!< * `acoustic_damping` (real, default `0.015`, `>= 0`): dimensionless low-Mach vertical face stabilization `alpha_ac`;
!< * `newton_iters` (integer, default `2`, `1..16`): per-stage scalar-pentadiagonal Helmholtz/Newton iterations;
!< * `sponge_rate` (`>= 0`, 1/time) and `sponge_z_start` (length): mass-conserving top Klemp `sin^2` vertical momentum
!<   Rayleigh damping sponge over `[sponge_z_start, emax_z]`;
!< * `thermal_relax_rate` (`>= 0`, 1/time) and optional `thermal_eq_temperature` (`> 0`, temperature; `0` uses the
!<   local hydrostatic equilibrium temperature `T_eq(b, i, j, k)` when `[gravity] equilibrium = atmosphere`): implicit
!<   Newtonian thermal relaxation toward `T_eq`;
!< * `basal_drag_rate` (`>= 0`, 1/time), `basal_drag_depth` (`>= 0`, length), and `basal_drag_target` (`'zero'`,
!<   `'hex'`, or `'int'`): implicit `cos^2` basal Rayleigh drag over `[emin_z, emin_z + basal_drag_depth]` toward
!<   stationary wind (`'zero'`), `[planetary]`'s deep-jet profile in the hexagon frame (`'hex'`), or deep-interior
!<   differential rotation + deep jet (`'int'`), precomputed on the host as a degree-14 Chebyshev polynomial in `r^2`.

use :: adam_ini_library,             only : ini_check, ini_get
use :: adam_mpih_global,             only : mpih
use :: adam_flume_planetary_library, only : PLANETARY_NCOEF, snyder_axis_distance, snyder_phi_abs_of_radius
use :: adam_flume_planetary_object,  only : flume_planetary_object
use :: finer,                        only : file_ini
use :: penf,                         only : I4P, R8P, str

implicit none
private
public :: HEVI_NK_MAX
public :: DRAG_TARGET_ZERO
public :: DRAG_TARGET_HEX
public :: DRAG_TARGET_INT
public :: flume_hevi_object

integer(I4P),     parameter :: HEVI_NK_MAX      = 160_I4P !< Compile-time vertical column capacity (`nk <= 160`).
character(len=4), parameter :: DRAG_TARGET_ZERO = 'zero'  !< Stationary basal Rayleigh drag target (`u_t = v_t = 0`).
character(len=3), parameter :: DRAG_TARGET_HEX  = 'hex'   !< Hexagon-frame deep-jet basal drag target.
character(len=3), parameter :: DRAG_TARGET_INT  = 'int'   !< Deep-interior rotation + deep-jet basal drag target.
character(len=4), parameter :: INI_SECTION_NAME = 'hevi'  !< INI section name.
real(R8P),        parameter :: PI = acos(-1.0_R8P)        !< Pi.

type :: flume_hevi_object
   !< FLUME `[hevi]` vertical HEVI-IMEX column solver and atmospheric forcing parameters (code units).
   logical                   :: is_active=.false.               !< Vertical HEVI-IMEX active.
   logical                   :: has_sponge=.false.              !< Top Klemp vertical Rayleigh sponge active.
   logical                   :: has_thermal_relax=.false.       !< Implicit Newtonian thermal relaxation active.
   logical                   :: thermal_eq_3d=.false.           !< Relax toward 3-D axisymmetric `polar-jet` `T_eq(r, z)`.
   logical                   :: has_basal_drag=.false.          !< Implicit basal Rayleigh drag active.
   logical                   :: has_drag_profile=.false.        !< Non-zero target velocity Chebyshev profile active.
   logical                   :: has_storm=.false.               !< Scheduled 3-D Gaussian convective-storm plume active.
   integer(I4P)              :: newton_iters=2_I4P              !< Scalar-pentadiagonal Helmholtz/Newton iterations per stage.
   real(R8P)                 :: acoustic_damping=0.015_R8P      !< Low-Mach vertical face acoustic stabilization `alpha_ac`.
   real(R8P)                 :: sponge_rate=0.0_R8P             !< Top Klemp sponge peak damping rate [1/time].
   real(R8P)                 :: sponge_z_start=0.0_R8P          !< Vertical coordinate `z_sp` where top sponge starts.
   real(R8P)                 :: inv_sponge_thick=0.0_R8P        !< `1 / (emax_z - sponge_z_start)`, set once grid is loaded.
   real(R8P)                 :: thermal_relax_rate=0.0_R8P      !< Newtonian thermal relaxation rate `1 / tau_rad` [1/time].
   real(R8P)                 :: thermal_eq_temperature=0.0_R8P  !< Uniform `T_eq` (`0`: use local hydrostatic `T_eq`).
   real(R8P)                 :: basal_drag_rate=0.0_R8P         !< Basal Rayleigh drag peak rate [1/time].
   real(R8P)                 :: basal_drag_depth=0.0_R8P        !< Basal Rayleigh drag layer thickness [length].
   real(R8P)                 :: z_min=0.0_R8P                   !< Domain bottom `emin_z`, set once grid is loaded.
   real(R8P)                 :: basal_z_end=0.0_R8P             !< `emin_z + basal_drag_depth`, set once grid is loaded.
   real(R8P)                 :: inv_basal_depth=0.0_R8P         !< `1 / basal_drag_depth`, set once grid is loaded.
   real(R8P)                 :: storm_temperature_amp=0.0_R8P   !< Integrated peak convective-storm temperature anomaly.
   real(R8P)                 :: storm_time_start=0.0_R8P        !< Start time of convective-storm heating pulse.
   real(R8P)                 :: storm_duration=0.0_R8P          !< Duration of `sin^2` convective-storm heating pulse.
   real(R8P)                 :: storm_x=0.0_R8P                 !< Storm center stereographic x coordinate.
   real(R8P)                 :: storm_y=0.0_R8P                 !< Storm center stereographic y coordinate.
   real(R8P)                 :: storm_z=0.0_R8P                 !< Storm center vertical z coordinate.
   real(R8P)                 :: storm_radius_xy=1.0_R8P         !< Horizontal Gaussian half-width `sigma_xy` (`> 0`).
   real(R8P)                 :: storm_radius_z=1.0_R8P          !< Vertical Gaussian half-width `sigma_z` (`> 0`).
   character(:), allocatable :: basal_drag_target               !< `'zero'`, `'hex'`, or `'int'`.
   real(R8P)                 :: com_drag(PLANETARY_NCOEF)=0.0_R8P !< Chebyshev coefficients of `omega_target(r^2)`.
   contains
      procedure, pass(self) :: description             !< Return pretty-formatted `[hevi]` summary.
      procedure, pass(self) :: is_storm_active         !< True when `has_storm` and `t` lies inside storm window.
      procedure, pass(self) :: load_from_file          !< Parse `[hevi]` options and build basal drag Chebyshev profile.
      procedure, pass(self) :: setup_geometry          !< Bind domain vertical bounds `[emin_z, emax_z]` once `[grid]` is loaded.
      procedure, pass(self) :: storm_heating_prefactor !< Instantaneous `R / (gamma - 1) * dT_storm/dt` at time `t`.
endtype flume_hevi_object

contains
   function description(self) result(desc)
   !< Return pretty-formatted `[hevi]` summary.
   class(flume_hevi_object), intent(in) :: self             !< HEVI object.
   character(len=:), allocatable        :: desc             !< Description string.
   character(len=1), parameter          :: NL=new_line('a') !< Newline character.

   if (.not.self%is_active) then
      desc = mpih%myrankstr//'  hevi:            none'
      return
   endif
   desc = mpih%myrankstr//'  hevi:            active (alpha_ac '//trim(str(self%acoustic_damping))// &
          ', newton_iters '//trim(str(self%newton_iters, .true.))//')'
   if (self%has_sponge) &
      desc = desc//NL//mpih%myrankstr//'  hevi sponge:     rate '//trim(str(self%sponge_rate))// &
             ', z_start '//trim(str(self%sponge_z_start))
   if (self%has_thermal_relax) &
      desc = desc//NL//mpih%myrankstr//'  hevi thermal:    rate '//trim(str(self%thermal_relax_rate))// &
             ', T_eq '//trim(str(self%thermal_eq_temperature))//', 3d '//trim(str(self%thermal_eq_3d))
   if (self%has_basal_drag) &
      desc = desc//NL//mpih%myrankstr//'  hevi basal drag: rate '//trim(str(self%basal_drag_rate))// &
             ', depth '//trim(str(self%basal_drag_depth))//', target '//self%basal_drag_target
   if (self%has_storm) &
      desc = desc//NL//mpih%myrankstr//'  hevi storm:      dT '//trim(str(self%storm_temperature_amp))// &
             ', t0 '//trim(str(self%storm_time_start))//', dur '//trim(str(self%storm_duration))
   endfunction description

   pure function is_storm_active(self, t) result(active)
   !< Return true when a convective-storm pulse is configured and `t` lies strictly inside `[t_start, t_start + dur)`.
   class(flume_hevi_object), intent(in) :: self   !< HEVI object.
   real(R8P),                intent(in) :: t      !< Stage or step time.
   logical                              :: active !< Storm active at `t`.

   active = .false.
   if (.not.self%has_storm) return
   active = (t >= self%storm_time_start) .and. (t <= self%storm_time_start + self%storm_duration)
   endfunction is_storm_active

   pure function storm_heating_prefactor(self, t, R_gas, gamma) result(q_pref)
   !< Return specific energy-per-mass heating rate `[R_gas / (gamma - 1)] * (2 * dT / dur) * sin^2(pi * (t - t0) / dur)`.
   class(flume_hevi_object), intent(in) :: self          !< HEVI object.
   real(R8P),                intent(in) :: t, R_gas, gamma !< Stage time, gas constant, adiabatic index.
   real(R8P)                            :: q_pref        !< Specific heating rate (`dq(IQ_RE) += q_pref * rho * gauss`).
   real(R8P)                            :: phase

   q_pref = 0.0_R8P
   if (.not.self%is_storm_active(t=t)) return
   phase  = PI * (t - self%storm_time_start) / self%storm_duration
   q_pref = (R_gas / (gamma - 1.0_R8P)) * (2.0_R8P * self%storm_temperature_amp / self%storm_duration) * (sin(phase)**2)
   endfunction storm_heating_prefactor

   subroutine load_from_file(self, file_parameters, planetary)
   !< Load `[hevi]` options and precompute basal-drag target angular-velocity Chebyshev coefficients on the host.
   class(flume_hevi_object),     intent(inout) :: self            !< HEVI object.
   type(file_ini),               intent(in)    :: file_parameters !< Simulation INI handler.
   type(flume_planetary_object), intent(in)    :: planetary       !< Loaded `[planetary]` object.
   character(999)                              :: buff            !< String buffer.

   self%is_active              = .false.
   self%has_sponge             = .false.
   self%has_thermal_relax      = .false.
   self%thermal_eq_3d          = .false.
   self%has_basal_drag         = .false.
   self%has_drag_profile       = .false.
   self%has_storm              = .false.
   self%newton_iters           = 2_I4P
   self%acoustic_damping       = 0.015_R8P
   self%sponge_rate            = 0.0_R8P
   self%sponge_z_start         = 0.0_R8P
   self%inv_sponge_thick       = 0.0_R8P
   self%thermal_relax_rate     = 0.0_R8P
   self%thermal_eq_temperature = 0.0_R8P
   self%basal_drag_rate        = 0.0_R8P
   self%basal_drag_depth       = 0.0_R8P
   self%z_min                  = 0.0_R8P
   self%basal_z_end            = 0.0_R8P
   self%inv_basal_depth        = 0.0_R8P
   self%storm_temperature_amp  = 0.0_R8P
   self%storm_time_start       = 0.0_R8P
   self%storm_duration         = 0.0_R8P
   self%storm_x                = 0.0_R8P
   self%storm_y                = 0.0_R8P
   self%storm_z                = 0.0_R8P
   self%storm_radius_xy        = 1.0_R8P
   self%storm_radius_z         = 1.0_R8P
   self%basal_drag_target      = DRAG_TARGET_ZERO
   self%com_drag               = 0.0_R8P
   if (.not.file_parameters%has_section(section_name=INI_SECTION_NAME)) return

   call ini_get(file_parameters, INI_SECTION_NAME, 'active',                 self%is_active,              default=.true.)
   call ini_get(file_parameters, INI_SECTION_NAME, 'acoustic_damping',       self%acoustic_damping,       default=0.015_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'newton_iters',           self%newton_iters,           default=2_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'sponge_rate',            self%sponge_rate,            default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'sponge_z_start',         self%sponge_z_start,         default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'thermal_relax_rate',     self%thermal_relax_rate,     default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'thermal_eq_temperature', self%thermal_eq_temperature, default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'thermal_eq_3d',          self%thermal_eq_3d,          default=.false.)
   call ini_get(file_parameters, INI_SECTION_NAME, 'basal_drag_rate',        self%basal_drag_rate,        default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'basal_drag_depth',       self%basal_drag_depth,       default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'storm_temperature_amp',  self%storm_temperature_amp,  default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'storm_time_start',       self%storm_time_start,       default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'storm_duration',         self%storm_duration,         default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'storm_x',                self%storm_x,                default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'storm_y',                self%storm_y,                default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'storm_z',                self%storm_z,                default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'storm_radius_xy',        self%storm_radius_xy,        default=1.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'storm_radius_z',         self%storm_radius_z,         default=1.0_R8P)
   buff = ''
   call ini_get(file_parameters, INI_SECTION_NAME, 'basal_drag_target',      buff,                        default=DRAG_TARGET_ZERO)
   self%basal_drag_target = trim(adjustl(buff))
   call ini_check()

   if (self%acoustic_damping < 0.0_R8P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(acoustic_damping) must be >= 0')
   if (self%newton_iters < 1_I4P .or. self%newton_iters > 16_I4P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(newton_iters) must lie in 1..16')
   if (self%sponge_rate < 0.0_R8P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(sponge_rate) must be >= 0')
   if (self%thermal_relax_rate < 0.0_R8P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(thermal_relax_rate) must be >= 0')
   if (self%thermal_eq_temperature < 0.0_R8P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(thermal_eq_temperature) must be >= 0')
   if (self%basal_drag_rate < 0.0_R8P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(basal_drag_rate) must be >= 0')
   if (self%basal_drag_depth < 0.0_R8P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(basal_drag_depth) must be >= 0')
   select case(self%basal_drag_target)
   case(DRAG_TARGET_ZERO, DRAG_TARGET_HEX, DRAG_TARGET_INT)
   case default
      call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(basal_drag_target) "'//self%basal_drag_target// &
                               '"; expected zero, hex, or int')
   endselect

   if (.not.self%is_active) return
   self%has_sponge        = self%sponge_rate > 0.0_R8P
   self%has_thermal_relax = self%thermal_relax_rate > 0.0_R8P
   self%has_basal_drag    = self%basal_drag_rate > 0.0_R8P
   self%has_storm         = abs(self%storm_temperature_amp) > 0.0_R8P
   if (self%has_basal_drag .and. .not.(self%basal_drag_depth > 0.0_R8P)) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(basal_drag_rate) > 0 needs basal_drag_depth > 0')
   if (self%has_storm) then
      if (.not.(self%storm_duration > 0.0_R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(storm_temperature_amp) /= 0 needs storm_duration > 0')
      if (.not.(self%storm_radius_xy > 0.0_R8P .and. self%storm_radius_z > 0.0_R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] storm_radius_xy and storm_radius_z must be > 0')
   endif

   if (self%has_basal_drag .and. self%basal_drag_target /= DRAG_TARGET_ZERO) then
      if (.not.planetary%is_active) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(basal_drag_target)='//self%basal_drag_target// &
                                  ' requires an active [planetary] section')
      call build_drag_omega_chebyshev(planetary=planetary, target=self%basal_drag_target, com=self%com_drag, &
                                      nonzero=self%has_drag_profile)
   endif
   endsubroutine load_from_file

   subroutine setup_geometry(self, emin_z, emax_z, gravity_balanced)
   !< Validate and precompute vertical sponge / basal-drag geometry scales once `[grid]` and `[gravity]` are loaded.
   class(flume_hevi_object), intent(inout) :: self             !< HEVI object.
   real(R8P),                intent(in)    :: emin_z, emax_z   !< Domain vertical bounds.
   logical,                  intent(in)    :: gravity_balanced !< `[gravity] equilibrium = atmosphere`.

   if (.not.self%is_active) return
   self%z_min = emin_z
   if (self%has_sponge) then
      if (.not.(self%sponge_z_start >= emin_z .and. self%sponge_z_start < emax_z)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(sponge_z_start) must lie in [emin_z, emax_z)')
      self%inv_sponge_thick = 1.0_R8P / (emax_z - self%sponge_z_start)
   endif
   if (self%has_basal_drag) then
      self%basal_z_end = emin_z + self%basal_drag_depth
      self%inv_basal_depth = 1.0_R8P / self%basal_drag_depth
   endif
   if (self%has_thermal_relax .and. .not.(self%thermal_eq_temperature > 0.0_R8P) .and. .not.gravity_balanced) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(thermal_relax_rate) > 0 without '// &
                               'thermal_eq_temperature > 0 requires [gravity].(equilibrium) = atmosphere')
   endsubroutine setup_geometry

   pure subroutine build_drag_omega_chebyshev(planetary, target, com, nonzero)
   !< Precompute degree-14 Chebyshev coefficients in `u = 2 (r / r_max)^2 - 1` of the target stereographic angular
   !< rate `omega_target(r)` (`u_target = -omega_target * (y - y0)`, `v_target = +omega_target * (x - x0)`).
   type(flume_planetary_object), intent(in)  :: planetary              !< Planetary configuration.
   character(*),                 intent(in)  :: target                 !< `'hex'` or `'int'`.
   real(R8P),                    intent(out) :: com(PLANETARY_NCOEF)   !< Chebyshev coefficients.
   logical,                      intent(out) :: nonzero                !< True when `max |com| > 0`.
   integer(I4P), parameter                   :: N = PLANETARY_NCOEF - 1_I4P
   real(R8P)                                 :: fval(0:N), u_j, r2, r, phi_abs, rcyl, sig_deg, sig_r
   real(R8P)                                 :: dom, u_jet, vtheta, s_sum, fac
   integer(I4P)                              :: j, k

   com = 0.0_R8P
   dom = merge(planetary%delta_omega_deep, 0.0_R8P, trim(target) == DRAG_TARGET_INT)
   u_jet = planetary%deep_jet_velocity
   if (u_jet == 0.0_R8P .and. dom == 0.0_R8P) then
      nonzero = .false.
      return
   endif
   sig_deg = planetary%deep_jet_fwhm_deg / (2.0_R8P * sqrt(2.0_R8P * log(2.0_R8P)))
   sig_r   = sig_deg

   do j = 0, N
      u_j = cos(PI * real(j, R8P) / real(N, R8P))
      r2  = max(0.0_R8P, 0.5_R8P * (u_j + 1.0_R8P) * planetary%r_max * planetary%r_max)
      r   = sqrt(r2)
      if (planetary%is_conformal) then
         if (r > 1.0e-12_R8P * planetary%a) then
            phi_abs = snyder_phi_abs_of_radius(a=planetary%a, b=planetary%b, r=r)
            rcyl    = snyder_axis_distance(a=planetary%a, b=planetary%b, phi_abs=phi_abs)
            vtheta  = u_jet * exp(-0.5_R8P * ((phi_abs * 180.0_R8P / PI - planetary%deep_jet_lat_deg) / sig_deg)**2) &
                    + dom * rcyl
            fval(j) = planetary%hemisphere_sign * vtheta / r
         else
            fval(j) = planetary%hemisphere_sign * dom * (planetary%a * planetary%a / (planetary%b * planetary%b))
         endif
      else
         if (r > 1.0e-12_R8P * planetary%r_max) then
            vtheta  = u_jet * exp(-0.5_R8P * ((r - planetary%deep_jet_lat_deg) / sig_r)**2) + dom * r
            fval(j) = planetary%hemisphere_sign * vtheta / r
         else
            fval(j) = planetary%hemisphere_sign * dom
         endif
      endif
   enddo

   do k = 0, N
      s_sum = 0.5_R8P * (fval(0) + fval(N) * cos(PI * real(k, R8P)))
      do j = 1, N - 1_I4P
         s_sum = s_sum + fval(j) * cos(PI * real(k * j, R8P) / real(N, R8P))
      enddo
      fac = 2.0_R8P / real(N, R8P)
      if (k == 0_I4P .or. k == N) fac = 1.0_R8P / real(N, R8P)
      com(k + 1_I4P) = fac * s_sum
   enddo
   nonzero = maxval(abs(com)) > 0.0_R8P
   endsubroutine build_drag_omega_chebyshev

endmodule adam_flume_hevi_object
