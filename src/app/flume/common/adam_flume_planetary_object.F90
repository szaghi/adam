!< ADAM, FLUME `[planetary]` rotating oblate polar stereographic frame configuration (issue #186, 1.1).
module adam_flume_planetary_object
!< ADAM, FLUME `[planetary]` rotating oblate polar stereographic frame configuration (issue #186, 1.1).
!<
!< Optional `[planetary]` section defining a polar rotating frame:
!<
!< * `metric = conformal` (default) or `f-plane`:
!<   - `conformal`: Snyder oblate polar stereographic chart of equatorial radius `a` and polar radius `b` (`0 < b <= a`),
!<     pole at `(x0, y0)` (default `(0, 0)`), chart minimum latitude `min_latitude_deg` (default `35`), rotation given by
!<     either `omega_frame` (`>= 0`, rad/time) or `rotation_period` (`> 0`, time; `omega_frame = 2 pi / rotation_period`);
!<   - `f-plane`: flat Cartesian metric (`m_map = 1`), constant signed Coriolis frequency given either directly as
!<     `f_coriolis` or from `omega_frame` / `rotation_period` and `reference_latitude_deg` (default `90`);
!< * `hemisphere = north` (default, `+2 omega sin|phi_pg|`) or `south` (`-2 omega sin|phi_pg|`);
!< * `coriolis_integrator = explicit` (default: stage source `+-f_cor (rho v, -rho u)`, zero splitting error on steady
!<   gradient-wind balance) or `cayley` (Strang-split two half-step orthogonal 2x2 Cayley rotations conserving
!<   `|u|^2 + |v|^2` to machine precision at any time step).
!<
!< Without `[planetary]`, `is_active` is `.false.` and every solver path runs untouched and bitwise identical.

use :: adam_ini_library,             only : ini_check, ini_get
use :: adam_mpih_global,             only : mpih
use :: adam_flume_parameters,        only : EOS_BAROTROPIC, EOS_IDEAL
use :: adam_flume_planetary_library, only : build_conformal_chebyshev, build_deep_jet_chebyshev, CORIOLIS_CAYLEY,    &
                                            CORIOLIS_EXPLICIT, EQUILIBRIUM_LAKE, EQUILIBRIUM_NONE, HEMISPHERE_NORTH, &
                                            HEMISPHERE_SOUTH, METRIC_CONFORMAL, METRIC_FPLANE, PLANETARY_DEEP_NCOEF, &
                                            PLANETARY_NCOEF, PLANETARY_SPONGE_NCOEF
use :: finer,                        only : file_ini
use :: penf,                         only : I4P, R8P, str

implicit none
private
public :: flume_planetary_object

character(len=9), parameter :: INI_SECTION_NAME = 'planetary' !< INI section name.
real(R8P),        parameter :: PI = acos(-1._R8P)             !< Pi.

type :: flume_planetary_object
   !< FLUME polar planetary metric and rotating-frame parameters (code units).
   logical                   :: is_active=.false.         !< `[planetary]` section present.
   logical                   :: is_conformal=.false.      !< `metric == 'conformal'`.
   logical                   :: is_cayley=.false.         !< `coriolis_integrator == 'cayley'`.
   logical                   :: has_basal=.false.         !< Axisymmetric basal topography or deep-jet geopotential active.
   logical                   :: has_deep_cheb=.false.     !< Chebyshev deep-jet equivalent topography active.
   logical                   :: is_balanced=.false.       !< `equilibrium == 'lake-at-rest'` well-balanced subtraction.
   logical                   :: has_sponge=.false.        !< Axisymmetric circular outer sponge & equilibrium collar active.
   integer(I4P)              :: sp_iq_s1=0_I4P            !< Conservative slot of passive scalar 1 relaxed by sponge (`0`: none).
   character(:), allocatable :: metric                    !< `'conformal'` or `'f-plane'`.
   character(:), allocatable :: hemisphere                !< `'north'` or `'south'`.
   character(:), allocatable :: coriolis_integrator       !< `'explicit'` or `'cayley'`.
   character(:), allocatable :: equilibrium               !< `'none'` or `'lake-at-rest'`.
   real(R8P)                 :: hemisphere_sign=1._R8P    !< `+1` (`north`) or `-1` (`south`).
   real(R8P)                 :: a=0._R8P                  !< Equatorial 1-bar radius (`conformal`).
   real(R8P)                 :: b=0._R8P                  !< Polar 1-bar radius (`conformal`).
   real(R8P)                 :: x0=0._R8P                 !< Stereographic pole x coordinate.
   real(R8P)                 :: y0=0._R8P                 !< Stereographic pole y coordinate.
   real(R8P)                 :: min_latitude_deg=35._R8P  !< Minimum `|phi_pg|` covered by Chebyshev chart [deg].
   real(R8P)                 :: ref_latitude_deg=90._R8P  !< Reference `|phi_pg|` for `f-plane` [deg].
   real(R8P)                 :: omega_frame=0._R8P        !< Rotating-frame angular velocity [rad / code time].
   real(R8P)                 :: two_omega_sgn=0._R8P      !< `+-2 * omega_frame` (`conformal`) or constant `f_0` (`f-plane`).
   real(R8P)                 :: f_max=0._R8P              !< Maximum `|f_cor|` on the chart (for explicit CFL bound).
   real(R8P)                 :: r_max=1._R8P              !< Outer stereographic chart radius.
   real(R8P)                 :: inv_rmax2=0._R8P          !< `1 / r_max^2`.
   real(R8P)                 :: m_map_max=1._R8P          !< Maximum conformal map factor on `[0, r_max]`.
   real(R8P)                 :: g_reduced=0._R8P          !< Reduced gravity `g'` (`2 c0^2 / rho_ref` on `Gamma = 2` RSW).
   real(R8P)                 :: topo_amplitude=0._R8P     !< Analytic Gaussian basal bump/ring amplitude.
   real(R8P)                 :: topo_radius=0._R8P        !< Analytic Gaussian ring radius (`0`: centered bump).
   real(R8P)                 :: topo_width=1._R8P         !< Analytic Gaussian width (`> 0`).
   real(R8P)                 :: deep_jet_velocity=0._R8P  !< Peak eastward speed of 1.5-layer deep jet.
   real(R8P)                 :: deep_jet_lat_deg=78._R8P  !< Deep-jet center `|phi_pg|` [deg] (or radius on `f-plane`).
   real(R8P)                 :: deep_jet_fwhm_deg=4._R8P  !< Deep-jet FWHM [deg] (or width on `f-plane`).
   real(R8P)                 :: delta_omega_deep=0._R8P   !< Solid-body deep rotation offset `omega_deep - omega_frame`.
   real(R8P)                 :: sponge_radius=0._R8P      !< Inner radius `R_sponge` of axisymmetric circular sponge (`0`: off).
   real(R8P)                 :: sponge_outer_radius=0._R8P!< Outer collar radius `R_outer > R_sponge` (`dq = 0` for `r >= R_outer`).
   real(R8P)                 :: sponge_rate=0._R8P        !< Peak sponge relaxation rate `sigma_max >= 0` [1/time].
   real(R8P)                 :: sp_r_in2=0._R8P           !< `R_sponge^2`.
   real(R8P)                 :: sp_r_out2=0._R8P          !< `R_outer^2`.
   real(R8P)                 :: sp_inv_dr2_out=0._R8P     !< `1 / (R_outer^2 - R_sponge^2)`.
   real(R8P)                 :: sp_inv_span2=0._R8P       !< `1 / (R_sp_max^2 - R_sponge^2)` for sponge Chebyshev table.
   real(R8P)                 :: cm(PLANETARY_NCOEF)=0._R8P   !< Chebyshev coefficients of `m_map(r)`.
   real(R8P)                 :: cdm(PLANETARY_NCOEF)=0._R8P  !< Chebyshev coefficients of `(1/r) dm_map/dr`.
   real(R8P)                 :: cs(PLANETARY_NCOEF)=0._R8P   !< Chebyshev coefficients of `sin|phi_pg|(r)`.
   real(R8P)                 :: chb(PLANETARY_DEEP_NCOEF)=0._R8P  !< Chebyshev coefficients of deep-jet `h_B(r)`.
   real(R8P)                 :: cdhb(PLANETARY_DEEP_NCOEF)=0._R8P !< Chebyshev coefficients of deep-jet `(1/r) dh_B/dr`.
   real(R8P)                 :: ch_sp(PLANETARY_SPONGE_NCOEF)=0._R8P  !< Sponge equilibrium `H_eq(r^2)`.
   real(R8P)                 :: com_sp(PLANETARY_SPONGE_NCOEF)=0._R8P !< Sponge equilibrium `v_theta,eq(r) / r`.
   real(R8P)                 :: chq_sp(PLANETARY_SPONGE_NCOEF)=0._R8P !< Sponge equilibrium `(H s_1)_eq(r^2)`.
   contains
      procedure, pass(self) :: description    !< Return pretty-printed object description.
      procedure, pass(self) :: load_from_file !< Parse `[planetary]` and build Chebyshev metric tables.
endtype flume_planetary_object

contains
   function description(self) result(desc)
   !< Return pretty-formatted `[planetary]` summary.
   class(flume_planetary_object), intent(in) :: self             !< Planetary object.
   character(len=:), allocatable             :: desc             !< Description string.
   character(len=1), parameter               :: NL=new_line('a') !< Newline character.

   if (.not.self%is_active) then
      desc = mpih%myrankstr//'  planetary:       none'
      return
   endif
   desc = mpih%myrankstr//'  planetary:       metric '//self%metric//', hemisphere '//self%hemisphere// &
          ', coriolis '//self%coriolis_integrator
   if (self%is_conformal) then
      desc = desc//NL//mpih%myrankstr//'  planetary axes:  a '//trim(str(self%a))//', b '//trim(str(self%b))// &
             ', omega '//trim(str(self%omega_frame))//', m_max '//trim(str(self%m_map_max))
   else
      desc = desc//', f0 '//trim(str(self%two_omega_sgn))
   endif
   if (self%has_basal .or. self%is_balanced .or. self%g_reduced > 0._R8P) &
      desc = desc//NL//mpih%myrankstr//'  planetary RSW:   g_reduced '//trim(str(self%g_reduced))//           &
             ', equilibrium '//self%equilibrium//', topo_amp '//trim(str(self%topo_amplitude))//              &
             ', deep_jet_u '//trim(str(self%deep_jet_velocity))
   if (self%has_sponge) &
      desc = desc//NL//mpih%myrankstr//'  planetary sponge: R_in '//trim(str(self%sponge_radius))//           &
             ', R_out '//trim(str(self%sponge_outer_radius))//', rate '//trim(str(self%sponge_rate))
   endfunction description

   subroutine load_from_file(self, file_parameters, eos, sound_speed, rho_ref, eos_exponents)
   !< Load `[planetary]` options and precompute degree-14 Chebyshev metric and deep-jet expansions on the host.
   class(flume_planetary_object), intent(inout)        :: self             !< Planetary object.
   type(file_ini),                intent(in)           :: file_parameters  !< Simulation INI handler.
   character(*),                  intent(in), optional :: eos              !< `[eos].(type)`.
   real(R8P),                     intent(in), optional :: sound_speed      !< `[eos].(sound_speed)`.
   real(R8P),                     intent(in), optional :: rho_ref          !< `[eos].(reference_density)`.
   real(R8P),                     intent(in), optional :: eos_exponents(:) !< `[eos].(exponents)`.
   character(999)                                      :: buff             !< String buffer.
   real(R8P), parameter                                :: UNSET = -0.5_R8P * huge(1._R8P) !< Optional-option sentinel.
   real(R8P)                                           :: om_in, period, f_in, g_in !< Optional numeric reads.
   real(R8P)                                           :: deep_om, deep_per!< Deep-interior rotation rate / period.
   real(R8P)                                           :: g_eos            !< Exact `2 c0^2 / rho_ref` of `Gamma = 2` EOS.
   logical                                             :: has_om, has_per, has_f, has_g, is_rsw_eos !< Option flags.
   logical                                             :: has_dom, has_dper, is_ideal_eos, has_deep_wind !< Flags.

   self%is_active     = .false.
   self%is_conformal  = .false.
   self%is_cayley     = .false.
   self%has_basal     = .false.
   self%has_deep_cheb = .false.
   self%is_balanced   = .false.
   self%has_sponge    = .false.
   self%sp_iq_s1      = 0_I4P
   self%m_map_max     = 1._R8P
   self%f_max         = 0._R8P
   self%g_reduced     = 0._R8P
   self%delta_omega_deep    = 0._R8P
   self%sponge_radius       = 0._R8P
   self%sponge_outer_radius = 0._R8P
   self%sponge_rate         = 0._R8P
   self%sp_r_in2            = 0._R8P
   self%sp_r_out2           = 0._R8P
   self%sp_inv_dr2_out      = 0._R8P
   self%sp_inv_span2        = 0._R8P
   self%cm            = 0._R8P ; self%cm(1) = 1._R8P
   self%cdm           = 0._R8P
   self%cs            = 0._R8P ; self%cs(1) = 1._R8P
   self%chb           = 0._R8P
   self%cdhb          = 0._R8P
   self%ch_sp         = 0._R8P
   self%com_sp        = 0._R8P
   self%chq_sp        = 0._R8P
   if (.not.file_parameters%has_section(section_name=INI_SECTION_NAME)) return

   self%is_active           = .true.
   self%metric              = METRIC_CONFORMAL
   self%hemisphere          = HEMISPHERE_NORTH
   self%coriolis_integrator = CORIOLIS_EXPLICIT
   self%equilibrium         = EQUILIBRIUM_NONE

   ! Read all keys strictly through `ini_get` (avoids nvfortran 26.x FiNeR class(*) stale-buffer state)
   buff = ''
   call ini_get(file_parameters, INI_SECTION_NAME, 'metric', buff, default=METRIC_CONFORMAL)
   self%metric = trim(adjustl(buff))
   buff = ''
   call ini_get(file_parameters, INI_SECTION_NAME, 'hemisphere', buff, default=HEMISPHERE_NORTH)
   self%hemisphere = trim(adjustl(buff))
   buff = ''
   call ini_get(file_parameters, INI_SECTION_NAME, 'coriolis_integrator', buff, default=CORIOLIS_EXPLICIT)
   self%coriolis_integrator = trim(adjustl(buff))
   buff = ''
   call ini_get(file_parameters, INI_SECTION_NAME, 'equilibrium', buff, default=EQUILIBRIUM_NONE)
   self%equilibrium = trim(adjustl(buff))
   call ini_check()

   select case(self%metric)
   case(METRIC_CONFORMAL)
      self%is_conformal = .true.
   case(METRIC_FPLANE)
      self%is_conformal = .false.
   case default
      call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(metric) "'//self%metric//'"; expected '// &
                               METRIC_CONFORMAL//' or '//METRIC_FPLANE)
   endselect

   select case(self%hemisphere)
   case(HEMISPHERE_NORTH)
      self%hemisphere_sign = 1._R8P
   case(HEMISPHERE_SOUTH)
      self%hemisphere_sign = -1._R8P
   case default
      call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(hemisphere) "'//self%hemisphere//'"; expected '// &
                               HEMISPHERE_NORTH//' or '//HEMISPHERE_SOUTH)
   endselect

   select case(self%coriolis_integrator)
   case(CORIOLIS_EXPLICIT)
      self%is_cayley = .false.
   case(CORIOLIS_CAYLEY)
      self%is_cayley = .true.
   case default
      call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(coriolis_integrator) "'// &
                               self%coriolis_integrator//'"; expected '//CORIOLIS_EXPLICIT//' or '//CORIOLIS_CAYLEY)
   endselect

   select case(self%equilibrium)
   case(EQUILIBRIUM_NONE)
      self%is_balanced = .false.
   case(EQUILIBRIUM_LAKE)
      self%is_balanced = .true.
   case default
      call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(equilibrium) "'// &
                               self%equilibrium//'"; expected '//EQUILIBRIUM_NONE//' or '//EQUILIBRIUM_LAKE)
   endselect

   call ini_get(file_parameters, INI_SECTION_NAME, 'x0',              self%x0, default=0._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'y0',              self%y0, default=0._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'omega_frame',     om_in,   default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'rotation_period', period,  default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'f_coriolis',      f_in,    default=UNSET)
   call ini_check()
   has_om  = om_in  > 0.5_R8P * UNSET
   has_per = period > 0.5_R8P * UNSET
   has_f   = f_in   > 0.5_R8P * UNSET
   if (has_om) then
      self%omega_frame = om_in
   else
      self%omega_frame = 0._R8P
   endif

   if (has_om .and. has_per) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] takes either omega_frame or rotation_period, not both')
   if (has_per) then
      if (.not.(period > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(rotation_period) must be positive')
      self%omega_frame = 2._R8P * PI / period
   elseif (has_om) then
      if (self%omega_frame < 0._R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(omega_frame) must be non-negative')
   endif

   if (self%is_conformal) then
      if (has_f) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(f_coriolis) is only valid with metric = '//METRIC_FPLANE)
      if (.not.(has_om .or. has_per)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] metric = '//METRIC_CONFORMAL// &
                                  ' needs omega_frame or rotation_period')
      call ini_get(file_parameters, INI_SECTION_NAME, 'a', self%a)
      call ini_get(file_parameters, INI_SECTION_NAME, 'b', self%b)
      call ini_get(file_parameters, INI_SECTION_NAME, 'min_latitude_deg', self%min_latitude_deg, default=35._R8P)
      call ini_check()
      if (.not.(self%b > 0._R8P .and. self%a >= self%b)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] requires 0 < b <= a')
      if (.not.(self%min_latitude_deg >= 10._R8P .and. self%min_latitude_deg < 89._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(min_latitude_deg) must lie in [10, 89)')
      self%two_omega_sgn = self%hemisphere_sign * 2._R8P * self%omega_frame
      self%f_max         = 2._R8P * self%omega_frame
      call build_conformal_chebyshev(a=self%a, b=self%b, phi_min_deg=self%min_latitude_deg, r_max=self%r_max, &
                                     inv_rmax2=self%inv_rmax2, m_max=self%m_map_max, cm=self%cm, cdm=self%cdm, cs=self%cs)
   else
      if (has_f .and. (has_om .or. has_per)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] f-plane takes either f_coriolis or '// &
                                  'omega_frame/rotation_period, not both')
      if (.not.(has_f .or. has_om .or. has_per)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] f-plane needs f_coriolis or omega_frame/rotation_period')
      call ini_get(file_parameters, INI_SECTION_NAME, 'reference_latitude_deg', self%ref_latitude_deg, default=90._R8P)
      call ini_check()
      if (has_f) then
         self%two_omega_sgn = f_in
      else
         self%two_omega_sgn = self%hemisphere_sign * 2._R8P * self%omega_frame * &
                              sin(abs(self%ref_latitude_deg) * PI / 180._R8P)
      endif
      self%f_max = abs(self%two_omega_sgn)
   endif

   ! 1.5-layer RSW reduced gravity, analytic Gaussian topography, and deep-jet equivalent topography (issue #186, 1.2)
   is_rsw_eos = .false.
   g_eos      = 0._R8P
   if (present(eos) .and. present(sound_speed) .and. present(rho_ref) .and. present(eos_exponents)) then
      if (eos == EOS_BAROTROPIC .and. size(eos_exponents) == 1_I4P) then
         if (abs(eos_exponents(1) - 2._R8P) <= 1.e-12_R8P) then
            is_rsw_eos = .true.
            g_eos      = 2._R8P * (sound_speed * sound_speed) / rho_ref
         endif
      endif
   endif
   call ini_get(file_parameters, INI_SECTION_NAME, 'reduced_gravity', g_in, default=UNSET)
   call ini_check()
   has_g = g_in > 0.5_R8P * UNSET
   if (has_g) then
      self%g_reduced = g_in
      if (.not.(self%g_reduced > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(reduced_gravity) must be positive')
      if (is_rsw_eos) then
         if (abs(self%g_reduced - g_eos) > 1.e-11_R8P * g_eos) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(reduced_gravity)='//trim(str(self%g_reduced))// &
                                     ' disagrees with 2 * sound_speed^2 / reference_density = '//trim(str(g_eos))// &
                                     ' of the Gamma = 2 barotropic shallow-water EOS')
         self%g_reduced = g_eos
      endif
   elseif (is_rsw_eos) then
      self%g_reduced = g_eos
   endif

   call ini_get(file_parameters, INI_SECTION_NAME, 'topo_amplitude',       self%topo_amplitude,    default=0._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'topo_radius',          self%topo_radius,       default=0._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'topo_width',           self%topo_width,        default=1._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'deep_jet_velocity',    self%deep_jet_velocity, default=0._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'deep_jet_lat_deg',     self%deep_jet_lat_deg,  default=78._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'deep_jet_fwhm_deg',    self%deep_jet_fwhm_deg, default=4._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'deep_omega',           deep_om,                default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'deep_rotation_period', deep_per,               default=UNSET)
   call ini_check()
   has_dom  = deep_om  > 0.5_R8P * UNSET
   has_dper = deep_per > 0.5_R8P * UNSET
   if (has_dom .and. has_dper) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] takes either deep_omega or deep_rotation_period, not both')
   if (has_dper) then
      if (.not.(deep_per > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(deep_rotation_period) must be positive')
      self%delta_omega_deep = (2._R8P * PI / deep_per) - self%omega_frame
   elseif (has_dom) then
      if (deep_om < 0._R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(deep_omega) must be non-negative')
      self%delta_omega_deep = deep_om - self%omega_frame
   endif

   if (self%topo_radius < 0._R8P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(topo_radius) must be >= 0')
   if (self%topo_amplitude /= 0._R8P .and. .not.(self%topo_width > 0._R8P)) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(topo_width) must be positive when topo_amplitude /= 0')
   if (self%deep_jet_velocity /= 0._R8P .and. .not.(self%deep_jet_fwhm_deg > 0._R8P)) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(deep_jet_fwhm_deg) must be positive when deep_jet_velocity /= 0')

   is_ideal_eos  = .false.
   if (present(eos)) is_ideal_eos = (eos == EOS_IDEAL)
   has_deep_wind = (self%deep_jet_velocity /= 0._R8P) .or. (abs(self%delta_omega_deep) > 0._R8P)
   if (has_deep_wind .and. .not.self%is_conformal) then
      self%r_max     = max(4._R8P * (abs(self%deep_jet_lat_deg) + self%deep_jet_fwhm_deg), 1._R8P)
      self%inv_rmax2 = 1._R8P / (self%r_max * self%r_max)
   endif
   self%has_deep_cheb = has_deep_wind .and. (.not.is_ideal_eos .or. self%g_reduced > 0._R8P)
   self%has_basal     = (self%topo_amplitude /= 0._R8P) .or. self%has_deep_cheb
   if ((self%has_basal .or. self%is_balanced) .and. .not.(self%g_reduced > 0._R8P)) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] basal topography / lake-at-rest needs reduced_gravity > 0 '// &
                               '(or single-segment [eos] type = barotropic, exponents = 2)')
   if (self%has_deep_cheb) then
      call build_deep_jet_chebyshev(a=self%a, b=self%b, r_max=self%r_max, hemisphere_sign=self%hemisphere_sign, &
                                    two_omega_sgn=self%two_omega_sgn, is_conformal=self%is_conformal,           &
                                    g_reduced=self%g_reduced, u_deep=self%deep_jet_velocity,                    &
                                    lat_deg=self%deep_jet_lat_deg, fwhm_deg=self%deep_jet_fwhm_deg,             &
                                    delta_omega_deep=self%delta_omega_deep, chb=self%chb, cdhb=self%cdhb)
   endif

   call ini_get(file_parameters, INI_SECTION_NAME, 'sponge_radius',       self%sponge_radius,       default=0._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'sponge_outer_radius', self%sponge_outer_radius, default=0._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'sponge_rate',         self%sponge_rate,         default=0._R8P)
   call ini_check()
   if (self%sponge_rate < 0._R8P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(sponge_rate) must be >= 0')
   if (self%sponge_radius < 0._R8P .or. self%sponge_outer_radius < 0._R8P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(sponge_radius / sponge_outer_radius) must be >= 0')
   if (self%sponge_rate > 0._R8P) then
      if (is_ideal_eos) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] circular RSW sponge is valid only on barotropic/'// &
                                  'isothermal shallow-water models; use [hevi] sponge_rate on 3-D ideal-gas atmospheres')
      if (.not.(self%sponge_radius > 0._R8P .and. self%sponge_outer_radius > self%sponge_radius)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] sponge_rate > 0 requires 0 < sponge_radius < sponge_outer_radius')
      self%has_sponge     = .true.
      self%sp_r_in2       = self%sponge_radius * self%sponge_radius
      self%sp_r_out2      = self%sponge_outer_radius * self%sponge_outer_radius
      self%sp_inv_dr2_out = 1._R8P / (self%sp_r_out2 - self%sp_r_in2)
   elseif (self%sponge_radius > 0._R8P .or. self%sponge_outer_radius > 0._R8P) then
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] sponge_radius / sponge_outer_radius requires sponge_rate > 0')
   endif
   endsubroutine load_from_file
endmodule adam_flume_planetary_object
