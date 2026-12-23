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
use :: adam_flume_planetary_library, only : build_conformal_chebyshev, CORIOLIS_CAYLEY, CORIOLIS_EXPLICIT,           &
                                            HEMISPHERE_NORTH, HEMISPHERE_SOUTH, METRIC_CONFORMAL, METRIC_FPLANE,     &
                                            PLANETARY_NCOEF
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
   character(:), allocatable :: metric                    !< `'conformal'` or `'f-plane'`.
   character(:), allocatable :: hemisphere                !< `'north'` or `'south'`.
   character(:), allocatable :: coriolis_integrator       !< `'explicit'` or `'cayley'`.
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
   real(R8P)                 :: cm(PLANETARY_NCOEF)=0._R8P  !< Chebyshev coefficients of `m_map(r)`.
   real(R8P)                 :: cdm(PLANETARY_NCOEF)=0._R8P !< Chebyshev coefficients of `(1/r) dm_map/dr`.
   real(R8P)                 :: cs(PLANETARY_NCOEF)=0._R8P  !< Chebyshev coefficients of `sin|phi_pg|(r)`.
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
   endfunction description

   subroutine load_from_file(self, file_parameters)
   !< Load `[planetary]` options and precompute degree-14 Chebyshev metric expansions on the host.
   class(flume_planetary_object), intent(inout) :: self            !< Planetary object.
   type(file_ini),                intent(in)    :: file_parameters !< Simulation INI handler.
   character(999)                               :: buff            !< String buffer.
   real(R8P)                                    :: period, f_in    !< Rotation period, direct `f_coriolis`.
   logical                                      :: has_om, has_per, has_f !< Option presence flags.
   integer(I4P)                                 :: error           !< FiNeR error status.

   self%is_active    = .false.
   self%is_conformal = .false.
   self%is_cayley    = .false.
   self%m_map_max    = 1._R8P
   self%f_max        = 0._R8P
   self%cm           = 0._R8P ; self%cm(1) = 1._R8P
   self%cdm          = 0._R8P
   self%cs           = 0._R8P ; self%cs(1) = 1._R8P
   if (.not.file_parameters%has_section(section_name=INI_SECTION_NAME)) return

   self%is_active           = .true.
   self%metric              = METRIC_CONFORMAL
   self%hemisphere          = HEMISPHERE_NORTH
   self%coriolis_integrator = CORIOLIS_EXPLICIT

   ! Read character keys before optional numeric probes (nvfortran 26.x FiNeR class(*) precaution, see gravity_object)
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='metric', val=buff, error=error)
   if (error <= 0) self%metric = trim(adjustl(buff))
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='hemisphere', val=buff, error=error)
   if (error <= 0) self%hemisphere = trim(adjustl(buff))
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='coriolis_integrator', val=buff, error=error)
   if (error <= 0) self%coriolis_integrator = trim(adjustl(buff))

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

   call ini_get(file_parameters, INI_SECTION_NAME, 'x0', self%x0, default=0._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'y0', self%y0, default=0._R8P)
   call ini_check()

   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='omega_frame', val=self%omega_frame, error=error)
   has_om = error <= 0
   if (.not.has_om) self%omega_frame = 0._R8P
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='rotation_period', val=period, error=error)
   has_per = error <= 0
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='f_coriolis', val=f_in, error=error)
   has_f = error <= 0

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
   endsubroutine load_from_file
endmodule adam_flume_planetary_object
