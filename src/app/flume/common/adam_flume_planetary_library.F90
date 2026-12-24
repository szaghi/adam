!< ADAM, FLUME oblate conformal polar stereographic metric and Coriolis kernels (issue #186, 1.1).
module adam_flume_planetary_library
!< ADAM, FLUME oblate conformal polar stereographic metric and Coriolis kernels (issue #186, 1.1).
!<
!< Exact Snyder (1987, USGS Prof. Paper 1395, eq. 21-33/34) oblate polar stereographic projection on a spheroid of
!< equatorial radius `a` and polar radius `b` (`0 < b <= a`, eccentricity `e = sqrt(1 - (b/a)^2)`), normalized so the
!< conformal map factor `m_map = rho_st / s -> 1` at the pole (`|phi_pg| = pi/2`).
!<
!< At initialization on the host (`build_conformal_chebyshev`), `m_map(r)`, `(1/r) dm_map/dr` (using the cancellation-free
!< identity `1 - sin|phi_pg| = 2 sin^2(pi/4 - |phi_pg|/2)` and exact polar limit `b^2 / (2 a^4)`), and `sin|phi_pg|(r)` are
!< expanded in degree-14 Chebyshev polynomials of `u = 2 (r / r_max)^2 - 1 in [-1, 1]` (`r_max = rho_st(phi_min)`).
!< Inside CPU and device kernels (`planetary_metric_point`, `planetary_clenshaw`), evaluation takes 14 scalar FMAs with
!< zero `sqrt`, zero divisions, zero branches at the coordinate pole `r = 0`, and relative error `<= 1e-13` for
!< `|phi_pg| >= phi_min`.

use :: adam_flume_parameters, only : S_MAX
use :: penf, only : I4P, R8P
use :: seth, only : seth_weno1_js, seth_weno3_js, seth_weno5_js, seth_weno7_js, seth_weno9_js

implicit none
private
public :: PLANETARY_CHEB_DEG
public :: PLANETARY_NCOEF
public :: PLANETARY_DEEP_DEG
public :: PLANETARY_DEEP_NCOEF
public :: PLANETARY_SPONGE_DEG
public :: PLANETARY_SPONGE_NCOEF
public :: POLAR_JET_NQ
public :: PRESET_NORTH_HEX
public :: PRESET_SOUTH_74S
public :: PRESET_SOUTH_60S
public :: PRESET_ROSTAMI_N
public :: PRESET_CUSTOM
public :: SATURN_PERIOD_HEX_S
public :: SATURN_PERIOD_INT_S
public :: METRIC_CONFORMAL
public :: METRIC_FPLANE
public :: CORIOLIS_EXPLICIT
public :: CORIOLIS_CAYLEY
public :: HEMISPHERE_NORTH
public :: HEMISPHERE_SOUTH
public :: EQUILIBRIUM_NONE
public :: EQUILIBRIUM_LAKE
public :: snyder_eccentricity
public :: snyder_axis_distance
public :: snyder_meridional_curvature
public :: snyder_stereographic_radius
public :: snyder_conformal_factor
public :: snyder_phi_abs_of_radius
public :: build_conformal_chebyshev
public :: build_deep_jet_chebyshev
public :: build_sponge_chebyshev
public :: build_polar_jet_table
public :: eval_polar_jet_point
public :: planetary_clenshaw
public :: planetary_clenshaw_sponge
public :: planetary_metric_point
public :: planetary_topo_point
public :: planetary_sponge_point
public :: planetary_cayley_pair
public :: inert_scalar_flux_1d

integer(I4P),     parameter :: PLANETARY_CHEB_DEG   = 14_I4P       !< Chebyshev polynomial degree in `u = 2 (r/r_max)^2 - 1`.
integer(I4P),     parameter :: PLANETARY_NCOEF      = 15_I4P       !< Number of Chebyshev coefficients (`PLANETARY_CHEB_DEG + 1`).
integer(I4P),     parameter :: PLANETARY_DEEP_DEG   = 64_I4P       !< Chebyshev degree for localized 1.5-layer deep-jet `h_B(r)`.
integer(I4P),     parameter :: PLANETARY_DEEP_NCOEF = 65_I4P       !< Number of deep-jet Chebyshev coefficients (`PLANETARY_DEEP_DEG + 1`).
integer(I4P),     parameter :: PLANETARY_SPONGE_DEG   = 32_I4P     !< Chebyshev degree in `r^2` for outer axisymmetric sponge collar.
integer(I4P),     parameter :: PLANETARY_SPONGE_NCOEF = 33_I4P     !< Number of sponge Chebyshev coefficients (`PLANETARY_SPONGE_DEG + 1`).
integer(I4P),     parameter :: POLAR_JET_NQ        = 4097_I4P     !< Radial quadrature nodes for `polar-jet` balance (`4096` intervals).
character(len=17),parameter :: PRESET_NORTH_HEX    = 'north_hexagon_78N' !< Saturn North 78.33 deg N hexagon jet + NPV.
character(len=18),parameter :: PRESET_SOUTH_74S    = 'south_subpolar_74S'!< Saturn South 73.85 deg S subpolar jet + SPV.
character(len=17),parameter :: PRESET_SOUTH_60S    = 'south_decagon_60S' !< Saturn South 60.50 deg S decagon jet.
character(len=17),parameter :: PRESET_ROSTAMI_N    = 'rostami2017_north' !< Rostami et al. (2017) planar gamma-plane North benchmark.
character(len=6), parameter :: PRESET_CUSTOM       = 'custom'            !< Custom Gaussian jet + optional polar cyclone.
real(R8P),        parameter :: SATURN_PERIOD_HEX_S = 38363.01_R8P        !< Cassini System III / North hexagon period [s] (10h 39m 23.01s).
real(R8P),        parameter :: SATURN_PERIOD_INT_S = 38018.0_R8P         !< Mankovich et al. (2019) ring-seismology interior period [s].
character(len=9), parameter :: METRIC_CONFORMAL   = 'conformal'   !< `[planetary] metric`: Snyder oblate polar stereographic.
character(len=7), parameter :: METRIC_FPLANE      = 'f-plane'     !< `[planetary] metric`: flat Cartesian `m_map = 1`, constant `f`.
character(len=8), parameter :: CORIOLIS_EXPLICIT  = 'explicit'    !< `[planetary] coriolis_integrator`: unsplit stage source.
character(len=6), parameter :: CORIOLIS_CAYLEY    = 'cayley'      !< `[planetary] coriolis_integrator`: Strang 2x2 Cayley rotation.
character(len=5), parameter :: HEMISPHERE_NORTH   = 'north'       !< `[planetary] hemisphere`: North pole (`+2 omega sin|phi|`).
character(len=5), parameter :: HEMISPHERE_SOUTH   = 'south'       !< `[planetary] hemisphere`: South pole (`-2 omega sin|phi|`).
character(len=4), parameter :: EQUILIBRIUM_NONE   = 'none'        !< `[planetary] equilibrium`: no well-balanced subtraction.
character(len=12),parameter :: EQUILIBRIUM_LAKE   = 'lake-at-rest'!< `[planetary] equilibrium`: well-balanced rest subtraction.
real(R8P),        parameter :: PI = acos(-1._R8P)                 !< Pi.

contains
   pure function snyder_eccentricity(a, b) result(ecc)
   !< First eccentricity `e = sqrt(1 - (b/a)^2)` of an oblate spheroid (`0 < b <= a`).
   real(R8P), intent(in) :: a   !< Equatorial semi-major axis.
   real(R8P), intent(in) :: b   !< Polar semi-minor axis.
   real(R8P)             :: ecc !< First eccentricity.

   ecc = sqrt(max(0._R8P, 1._R8P - (b / a)**2))
   endfunction snyder_eccentricity

   pure function snyder_axis_distance(a, b, phi_abs) result(s)
   !< Cylindrical distance `s(|phi_pg|)` from the planetary spin axis on the 1-bar spheroid.
   real(R8P), intent(in) :: a       !< Equatorial semi-major axis.
   real(R8P), intent(in) :: b       !< Polar semi-minor axis.
   real(R8P), intent(in) :: phi_abs !< Magnitude of planetographic latitude [rad], in `[0, pi/2]`.
   real(R8P)             :: s       !< Cylindrical spin-axis radius.
   real(R8P)             :: cp, sp  !< Cosine and sine of `phi_abs`.

   cp = cos(phi_abs)
   sp = sin(phi_abs)
   s  = (a * a) * abs(cp) / sqrt((a * cp)**2 + (b * sp)**2)
   endfunction snyder_axis_distance

   pure function snyder_meridional_curvature(a, b, phi_abs) result(rm)
   !< Meridional radius of curvature `R_M(|phi_pg|) = (a b)^2 / ((a cos phi)^2 + (b sin phi)^2)^(3/2)`.
   real(R8P), intent(in) :: a       !< Equatorial semi-major axis.
   real(R8P), intent(in) :: b       !< Polar semi-minor axis.
   real(R8P), intent(in) :: phi_abs !< Magnitude of planetographic latitude [rad].
   real(R8P)             :: rm      !< Meridional curvature radius.
   real(R8P)             :: cp, sp  !< Cosine and sine of `phi_abs`.

   cp = cos(phi_abs)
   sp = sin(phi_abs)
   rm = ((a * b)**2) / (((a * cp)**2 + (b * sp)**2)**1.5_R8P)
   endfunction snyder_meridional_curvature

   pure function snyder_stereographic_radius(a, b, phi_abs) result(rho_st)
   !< Exact Snyder conformal polar stereographic radius `rho_st(|phi_pg|)` normalized to `m_map(pi/2) = 1`.
   real(R8P), intent(in) :: a       !< Equatorial semi-major axis.
   real(R8P), intent(in) :: b       !< Polar semi-minor axis.
   real(R8P), intent(in) :: phi_abs !< Magnitude of planetographic latitude [rad], in `[0, pi/2]`.
   real(R8P)             :: rho_st  !< Stereographic distance from the pole.
   real(R8P)             :: e, pref, sp, half_tan, ecc_fac

   e = snyder_eccentricity(a=a, b=b)
   if (e > 0._R8P) then
      pref = (2._R8P * a / sqrt(1._R8P - e * e)) * (((1._R8P - e) / (1._R8P + e))**(0.5_R8P * e))
      sp = sin(min(phi_abs, 0.5_R8P * PI))
      ecc_fac = (((1._R8P + e * sp) / (1._R8P - e * sp))**(0.5_R8P * e))
   else
      pref = 2._R8P * a
      ecc_fac = 1._R8P
   endif
   half_tan = tan(max(0._R8P, 0.25_R8P * PI - 0.5_R8P * min(phi_abs, 0.5_R8P * PI)))
   rho_st = pref * half_tan * ecc_fac
   endfunction snyder_stereographic_radius

   pure function snyder_conformal_factor(a, b, phi_abs) result(m_map)
   !< Exact conformal map factor `m_map(|phi_pg|) = rho_st / s` (`= 1` at the pole).
   real(R8P), intent(in) :: a       !< Equatorial semi-major axis.
   real(R8P), intent(in) :: b       !< Polar semi-minor axis.
   real(R8P), intent(in) :: phi_abs !< Magnitude of planetographic latitude [rad].
   real(R8P)             :: m_map   !< Conformal scale factor.
   real(R8P)             :: s, rho_st, colat

   colat = 0.5_R8P * PI - min(phi_abs, 0.5_R8P * PI)
   if (colat <= 1.e-8_R8P) then
      ! Exact second-order Taylor series near the pole: m_map = 1 + (r / a_p)^2 / 4, a_p = a^2 / b
      m_map = 1._R8P + 0.25_R8P * (colat**2)
   else
      rho_st = snyder_stereographic_radius(a=a, b=b, phi_abs=phi_abs)
      s      = snyder_axis_distance(a=a, b=b, phi_abs=phi_abs)
      m_map  = rho_st / s
   endif
   endfunction snyder_conformal_factor

   pure function snyder_phi_abs_of_radius(a, b, r) result(phi_abs)
   !< Invert `rho_st(|phi_pg|) = r` to double-precision machine accuracy by fixed-point / damped iteration.
   real(R8P), intent(in) :: a       !< Equatorial semi-major axis.
   real(R8P), intent(in) :: b       !< Polar semi-minor axis.
   real(R8P), intent(in) :: r       !< Stereographic radius `>= 0`.
   real(R8P)             :: phi_abs !< Magnitude of planetographic latitude [rad].
   real(R8P)             :: e, pref, t, sp, ef
   integer(I4P)          :: it

   if (r <= 0._R8P) then
      phi_abs = 0.5_R8P * PI
      return
   endif
   e = snyder_eccentricity(a=a, b=b)
   if (e > 0._R8P) then
      pref = (2._R8P * a / sqrt(1._R8P - e * e)) * (((1._R8P - e) / (1._R8P + e))**(0.5_R8P * e))
   else
      pref = 2._R8P * a
   endif
   t = r / pref
   phi_abs = 0.5_R8P * PI - 2._R8P * atan(t)
   if (e > 0._R8P) then
      do it=1, 18
         sp = sin(phi_abs)
         ef = (((1._R8P + e * sp) / (1._R8P - e * sp))**(0.5_R8P * e))
         phi_abs = 0.5_R8P * PI - 2._R8P * atan(t / ef)
      enddo
   endif
   endfunction snyder_phi_abs_of_radius

   pure subroutine build_conformal_chebyshev(a, b, phi_min_deg, r_max, inv_rmax2, m_max, cm, cdm, cs)
   !< Build degree-14 DCT-I Chebyshev coefficients of `m_map`, `(1/r) dm_map/dr`, and `sin|phi_pg|` on `[0, r_max]`.
   real(R8P), intent(in)  :: a                   !< Equatorial semi-major axis.
   real(R8P), intent(in)  :: b                   !< Polar semi-minor axis.
   real(R8P), intent(in)  :: phi_min_deg         !< Minimum `|phi_pg|` covered by the polar chart [deg].
   real(R8P), intent(out) :: r_max               !< Maximum stereographic radius `rho_st(phi_min)`.
   real(R8P), intent(out) :: inv_rmax2           !< `1 / r_max^2`.
   real(R8P), intent(out) :: m_max               !< Maximum conformal factor `m_map(r_max)` for CFL bound.
   real(R8P), intent(out) :: cm(PLANETARY_NCOEF) !< Chebyshev coefficients of `m_map`.
   real(R8P), intent(out) :: cdm(PLANETARY_NCOEF)!< Chebyshev coefficients of `(1/r) dm_map/dr`.
   real(R8P), intent(out) :: cs(PLANETARY_NCOEF) !< Chebyshev coefficients of `sin|phi_pg|`.
   real(R8P)              :: phi_min_rad, u_j, xi_j, r_j, phi_j, one_minus_sin, pole_dm
   real(R8P)              :: vm(PLANETARY_NCOEF), vdm(PLANETARY_NCOEF), vs(PLANETARY_NCOEF), w(PLANETARY_NCOEF)
   real(R8P)              :: c_ang
   integer(I4P)           :: j, k

   phi_min_rad = phi_min_deg * PI / 180._R8P
   r_max       = snyder_stereographic_radius(a=a, b=b, phi_abs=phi_min_rad)
   inv_rmax2   = 1._R8P / (r_max * r_max)
   m_max       = snyder_conformal_factor(a=a, b=b, phi_abs=phi_min_rad)
   pole_dm     = (b * b) / (2._R8P * (a**4))

   do j=0, PLANETARY_CHEB_DEG
      u_j   = cos(PI * real(j, R8P) / real(PLANETARY_CHEB_DEG, R8P))
      xi_j  = max(0._R8P, 0.5_R8P * (u_j + 1._R8P))
      r_j   = r_max * sqrt(xi_j)
      phi_j = snyder_phi_abs_of_radius(a=a, b=b, r=r_j)
      vm(j+1) = snyder_conformal_factor(a=a, b=b, phi_abs=phi_j)
      vs(j+1) = sin(phi_j)
      if (xi_j <= 1.e-14_R8P) then
         vdm(j+1) = pole_dm
      else
         ! Cancellation-free 1 - sin(phi) = 2 sin^2(pi/4 - phi/2)
         one_minus_sin = 2._R8P * (sin(0.25_R8P * PI - 0.5_R8P * phi_j)**2)
         vdm(j+1) = vm(j+1) * one_minus_sin / (r_j * r_j)
      endif
      w(j+1) = 1._R8P
   enddo
   w(1)                  = 0.5_R8P
   w(PLANETARY_NCOEF)    = 0.5_R8P

   do k=0, PLANETARY_CHEB_DEG
      cm(k+1)  = 0._R8P
      cdm(k+1) = 0._R8P
      cs(k+1)  = 0._R8P
      do j=0, PLANETARY_CHEB_DEG
         c_ang    = cos(PI * real(k * j, R8P) / real(PLANETARY_CHEB_DEG, R8P))
         cm(k+1)  = cm(k+1)  + w(j+1) * vm(j+1)  * c_ang
         cdm(k+1) = cdm(k+1) + w(j+1) * vdm(j+1) * c_ang
         cs(k+1)  = cs(k+1)  + w(j+1) * vs(j+1)  * c_ang
      enddo
      cm(k+1)  = (2._R8P / real(PLANETARY_CHEB_DEG, R8P)) * cm(k+1)
      cdm(k+1) = (2._R8P / real(PLANETARY_CHEB_DEG, R8P)) * cdm(k+1)
      cs(k+1)  = (2._R8P / real(PLANETARY_CHEB_DEG, R8P)) * cs(k+1)
   enddo
   cm(1)               = 0.5_R8P * cm(1)
   cdm(1)              = 0.5_R8P * cdm(1)
   cs(1)               = 0.5_R8P * cs(1)
   cm(PLANETARY_NCOEF) = 0.5_R8P * cm(PLANETARY_NCOEF)
   cdm(PLANETARY_NCOEF)= 0.5_R8P * cdm(PLANETARY_NCOEF)
   cs(PLANETARY_NCOEF) = 0.5_R8P * cs(PLANETARY_NCOEF)
   endsubroutine build_conformal_chebyshev

   pure function planetary_clenshaw(u, c) result(val)
   !< Evaluate degree-14 Chebyshev series `sum_{k=0}^{14} c(k+1) T_k(u)` by Clenshaw recurrence (device-safe scalar return).
   real(R8P), intent(in) :: u                  !< Normalized coordinate in `[-1, 1]`.
   real(R8P), intent(in) :: c(PLANETARY_NCOEF) !< Chebyshev coefficients `1..15`.
   real(R8P)             :: val                !< Evaluated value.
   real(R8P)             :: b0, b1, b2, two_u
   integer(I4P)          :: k
   !$acc routine seq
   !$omp declare target

   two_u = 2._R8P * u
   b1 = 0._R8P
   b2 = 0._R8P
   do k=PLANETARY_NCOEF, 2, -1
      b0 = c(k) + two_u * b1 - b2
      b2 = b1
      b1 = b0
   enddo
   val = c(1) + u * b1 - b2
   endfunction planetary_clenshaw

   pure function planetary_clenshaw_deep(u, c) result(val)
   !< Evaluate `sum_{k=0}^{64} c(k+1) T_k(u)` for `u in [-1, 1]` by Clenshaw recurrence (`PLANETARY_DEEP_NCOEF`).
   real(R8P), intent(in) :: u                       !< Normalized radial coordinate `2 (r/r_max)^2 - 1`.
   real(R8P), intent(in) :: c(PLANETARY_DEEP_NCOEF) !< Chebyshev coefficients `1..65`.
   real(R8P)             :: val                     !< Evaluated value.
   real(R8P)             :: b0, b1, b2, two_u
   integer(I4P)          :: k
   !$acc routine seq
   !$omp declare target

   two_u = 2._R8P * u
   b1 = 0._R8P
   b2 = 0._R8P
   do k=PLANETARY_DEEP_NCOEF, 2, -1
      b0 = c(k) + two_u * b1 - b2
      b2 = b1
      b1 = b0
   enddo
   val = c(1) + u * b1 - b2
   endfunction planetary_clenshaw_deep

   pure subroutine planetary_metric_point(x, y, x0, y0, inv_rmax2, two_omega_sgn, is_conformal, cm, cdm, cs, &
                                          m_map, mx, my, f_cor)
   !< Return conformal map factor `m_map`, gradient `(mx, my) = grad m_map`, and signed Coriolis `f_cor` at `(x, y)`.
   real(R8P), intent(in)  :: x, y                !< Cell or face coordinates (scalar temporaries).
   real(R8P), intent(in)  :: x0, y0              !< Stereographic pole coordinates.
   real(R8P), intent(in)  :: inv_rmax2           !< `1 / r_max^2`.
   real(R8P), intent(in)  :: two_omega_sgn       !< Signed `+-2 * omega_frame` (conformal) or constant `f_0` (`f-plane`).
   logical,   intent(in)  :: is_conformal        !< True for Snyder conformal metric, false for `f-plane`.
   real(R8P), intent(in)  :: cm(PLANETARY_NCOEF) !< Chebyshev coefficients of `m_map`.
   real(R8P), intent(in)  :: cdm(PLANETARY_NCOEF)!< Chebyshev coefficients of `(1/r) dm_map/dr`.
   real(R8P), intent(in)  :: cs(PLANETARY_NCOEF) !< Chebyshev coefficients of `sin|phi_pg|`.
   real(R8P), intent(out) :: m_map               !< Conformal scale factor.
   real(R8P), intent(out) :: mx, my              !< Partial derivatives `dm_map/dx`, `dm_map/dy`.
   real(R8P), intent(out) :: f_cor               !< Local signed Coriolis frequency.
   real(R8P)              :: dx, dy, u, dm_r
   !$acc routine seq
   !$omp declare target

   if (is_conformal) then
      dx    = x - x0
      dy    = y - y0
      u     = min(1._R8P, max(-1._R8P, 2._R8P * (dx * dx + dy * dy) * inv_rmax2 - 1._R8P))
      m_map = planetary_clenshaw(u=u, c=cm)
      dm_r  = planetary_clenshaw(u=u, c=cdm)
      mx    = dx * dm_r
      my    = dy * dm_r
      f_cor = two_omega_sgn * planetary_clenshaw(u=u, c=cs)
   else
      m_map = 1._R8P
      mx    = 0._R8P
      my    = 0._R8P
      f_cor = two_omega_sgn
   endif
   endsubroutine planetary_metric_point

   pure subroutine planetary_cayley_pair(ru_in, rv_in, alpha, ru_out, rv_out)
   !< Exact 2x2 orthogonal Cayley rotation of horizontal momentum `(ru, rv)` by `alpha = 0.5 * f_cor * dt_sub`,
   !< evaluated in cancellation-free incremental form `u + (s v - d u)` (`d = 2 alpha^2 / (1 + alpha^2)`).
   real(R8P), intent(in)  :: ru_in, rv_in   !< Input horizontal momentum components.
   real(R8P), intent(in)  :: alpha          !< Half rotation angle `0.5 * f_cor * dt_sub`.
   real(R8P), intent(out) :: ru_out, rv_out !< Rotated horizontal momentum components (`ru_out^2 + rv_out^2 == ru_in^2 + rv_in^2`).
   real(R8P)              :: a2, inv, d, s
   !$acc routine seq
   !$omp declare target

   a2     = alpha * alpha
   inv    = 1._R8P / (1._R8P + a2)
   d      = 2._R8P * a2 * inv
   s      = 2._R8P * alpha * inv
   ru_out = ru_in + (s * rv_in - d * ru_in)
   rv_out = rv_in - (s * ru_in + d * rv_in)
   endsubroutine planetary_cayley_pair

   pure subroutine build_deep_jet_chebyshev(a, b, r_max, hemisphere_sign, two_omega_sgn, is_conformal, g_reduced, &
                                            u_deep, lat_deg, fwhm_deg, delta_omega_deep, chb, cdhb)
   !< Precompute degree-64 Chebyshev expansions of the 1.5-layer equivalent deep-jet basal topography `h_B(r)` and
   !< its exact analytical radial derivative `(1/r) dh_B/dr` on `[0, r_max]` by 4097-node Simpson quadrature of
   !< `g' m_map dh_B/dr = f_cor v_theta,deep + (sin|phi_pg| / s) v_theta,deep^2` (issue #186, 1.2 & 1.3).
   real(R8P), intent(in)  :: a, b                             !< Oblate semi-axes (`conformal`).
   real(R8P), intent(in)  :: r_max                            !< Chart outer stereographic radius.
   real(R8P), intent(in)  :: hemisphere_sign                  !< `+1` (`north`) or `-1` (`south`).
   real(R8P), intent(in)  :: two_omega_sgn                    !< Signed `+-2 * omega_frame` (`conformal`) or `f_0` (`f-plane`).
   logical,   intent(in)  :: is_conformal                     !< Conformal vs `f-plane`.
   real(R8P), intent(in)  :: g_reduced                        !< Reduced gravity `g' > 0`.
   real(R8P), intent(in)  :: u_deep                           !< Peak eastward deep-jet speed.
   real(R8P), intent(in)  :: lat_deg                          !< Deep-jet center `|phi_pg|` [deg] (`conformal`) or radius (`f-plane`).
   real(R8P), intent(in)  :: fwhm_deg                         !< Deep-jet FWHM in `|phi_pg|` [deg] (`conformal`) or width (`f-plane`).
   real(R8P), intent(in)  :: delta_omega_deep                 !< Solid-body deep angular-rate offset `omega_deep - omega_frame`.
   real(R8P), intent(out) :: chb(PLANETARY_DEEP_NCOEF)        !< Chebyshev coefficients of `h_B(r)`.
   real(R8P), intent(out) :: cdhb(PLANETARY_DEEP_NCOEF)       !< Exact Chebyshev derivative coefficients of `(1/r) dh_B/dr`.
   integer(I4P), parameter :: NQ = 4097_I4P                   !< Fine meridional quadrature nodes (`4096` intervals, even).
   real(R8P)              :: dr, rq, hq(NQ), dhq_r(NQ)
   real(R8P)              :: vhb(PLANETARY_DEEP_NCOEF), w(PLANETARY_DEEP_NCOEF), d_u(PLANETARY_DEEP_NCOEF)
   real(R8P)              :: u_j, xi_j, r_j, c_ang, f0, f1, f2, pos_f, scale_du
   integer(I4P)           :: i, j, k, idx

   dr = r_max / real(NQ - 1_I4P, R8P)
   do i=1, NQ
      rq = real(i - 1_I4P, R8P) * dr
      dhq_r(i) = deep_dhb_over_r(rq)
   enddo
   hq(1) = 0._R8P
   do i=2, NQ
      f0 = real(i - 2_I4P, R8P) * dr * dhq_r(i-1)
      f2 = real(i - 1_I4P, R8P) * dr * dhq_r(i)
      f1 = (real(i - 2_I4P, R8P) + 0.5_R8P) * dr * deep_dhb_over_r((real(i - 2_I4P, R8P) + 0.5_R8P) * dr)
      hq(i) = hq(i-1) + (dr / 6._R8P) * (f0 + 4._R8P * f1 + f2)
   enddo

   do j=0, PLANETARY_DEEP_DEG
      u_j      = cos(PI * real(j, R8P) / real(PLANETARY_DEEP_DEG, R8P))
      xi_j     = max(0._R8P, 0.5_R8P * (u_j + 1._R8P))
      r_j      = r_max * sqrt(xi_j)
      pos_f    = min(real(NQ - 1_I4P, R8P), max(0._R8P, r_j / dr))
      idx      = min(NQ - 1_I4P, int(pos_f, I4P) + 1_I4P)
      vhb(j+1) = hq(idx) + (pos_f - real(idx - 1_I4P, R8P)) * (hq(idx+1) - hq(idx))
      w(j+1)   = 1._R8P
   enddo
   w(1)                    = 0.5_R8P
   w(PLANETARY_DEEP_NCOEF) = 0.5_R8P

   do k=0, PLANETARY_DEEP_DEG
      chb(k+1) = 0._R8P
      do j=0, PLANETARY_DEEP_DEG
         c_ang    = cos(PI * real(k * j, R8P) / real(PLANETARY_DEEP_DEG, R8P))
         chb(k+1) = chb(k+1) + w(j+1) * vhb(j+1) * c_ang
      enddo
      chb(k+1) = (2._R8P / real(PLANETARY_DEEP_DEG, R8P)) * chb(k+1)
   enddo
   chb(1)                    = 0.5_R8P * chb(1)
   chb(PLANETARY_DEEP_NCOEF) = 0.5_R8P * chb(PLANETARY_DEEP_NCOEF)

   ! Exact Chebyshev derivative recurrence `dh_B / du`, scaled by `(1/r) du/dr = 4 / r_max^2`
   d_u(PLANETARY_DEEP_NCOEF)     = 0._R8P
   d_u(PLANETARY_DEEP_NCOEF - 1) = 2._R8P * real(PLANETARY_DEEP_DEG, R8P) * chb(PLANETARY_DEEP_NCOEF)
   do k=PLANETARY_DEEP_DEG - 2_I4P, 1_I4P, -1_I4P
      d_u(k+1) = d_u(k+3) + 2._R8P * real(k + 1_I4P, R8P) * chb(k+2)
   enddo
   d_u(1)   = 0.5_R8P * (d_u(3) + 2._R8P * chb(2))
   scale_du = 4._R8P / (r_max * r_max)
   cdhb     = scale_du * d_u
   contains
      pure function deep_dhb_over_r(r_loc) result(val)
      !< Evaluate `(1 / r) dh_B / dr` smoothly up to `r = 0`.
      real(R8P), intent(in) :: r_loc
      real(R8P)             :: val, phi_abs, phi_deg, m_loc, s_loc, f_loc, u_e, v_th, arg

      if (is_conformal) then
         phi_abs = snyder_phi_abs_of_radius(a=a, b=b, r=r_loc)
         phi_deg = phi_abs * 180._R8P / PI
         m_loc   = snyder_conformal_factor(a=a, b=b, phi_abs=phi_abs)
         s_loc   = snyder_axis_distance(a=a, b=b, phi_abs=phi_abs)
         f_loc   = two_omega_sgn * sin(phi_abs)
         u_e     = delta_omega_deep * s_loc
         if (u_deep /= 0._R8P) then
            arg = (phi_deg - abs(lat_deg)) / fwhm_deg
            u_e = u_e + u_deep * exp(-4._R8P * log(2._R8P) * arg * arg)
         endif
         v_th = hemisphere_sign * u_e
         if (r_loc <= 1.e-12_R8P * a) then
            val = (two_omega_sgn * hemisphere_sign * delta_omega_deep + delta_omega_deep * delta_omega_deep) / g_reduced
         else
            val = (f_loc * v_th + (m_loc * sin(phi_abs) / r_loc) * (v_th * v_th)) / (g_reduced * m_loc * r_loc)
         endif
      else
         u_e = delta_omega_deep * r_loc
         if (u_deep /= 0._R8P) then
            arg = (r_loc - lat_deg) / fwhm_deg
            u_e = u_e + u_deep * exp(-4._R8P * log(2._R8P) * arg * arg)
         endif
         v_th = hemisphere_sign * u_e
         if (r_loc <= 1.e-12_R8P * max(fwhm_deg, 1._R8P)) then
            val = (two_omega_sgn * hemisphere_sign * delta_omega_deep + delta_omega_deep * delta_omega_deep) / g_reduced
         else
            val = (two_omega_sgn * v_th + (v_th * v_th) / r_loc) / (g_reduced * r_loc)
         endif
      endif
      endfunction deep_dhb_over_r
   endsubroutine build_deep_jet_chebyshev

   pure subroutine build_polar_jet_table(is_rostami, a, b, r_max, hemisphere_sign, two_omega_sgn, is_conformal, &
                                         g_reduced, delta_omega_wind, delta_omega_deep, u_deep_gauss,           &
                                         deep_lat_deg, deep_fwhm_deg, h0, href_ell, href_lat_deg, jet_u0,       &
                                         jet_lat_deg, jet_fwhm_m, include_pv, npv_u0, npv_alpha, npv_beta,      &
                                         npv_decay_m, npv_core_m, r_jet_out, m_jet_out, h_tab, dh_dr_tab,       &
                                         vth_tab, dvth_dr_tab, absvort_tab, h_min_out)
   !< Integrate 1.5-layer nonlinear cyclogeostrophic balance on `POLAR_JET_NQ = 4097` radial nodes `[0, r_max]` (#186, 1.3):
   !<   `g' m_map dH/dr = f_cor (v_theta - v_theta,deep) + (sin|phi_pg| / s) (v_theta^2 - v_theta,deep^2)`.
   logical,   intent(in)  :: is_rostami                  !< True for Rostami et al. (2017) planar non-dim benchmark.
   real(R8P), intent(in)  :: a, b                        !< Oblate semi-axes (`conformal`).
   real(R8P), intent(in)  :: r_max                       !< Outer radial extent of table (`> 0`).
   real(R8P), intent(in)  :: hemisphere_sign             !< `+1` (`north`) or `-1` (`south`).
   real(R8P), intent(in)  :: two_omega_sgn               !< Signed `+-2 * omega_frame` (`conformal`) or `f_0` (`f-plane`).
   logical,   intent(in)  :: is_conformal                !< Conformal vs `f-plane`.
   real(R8P), intent(in)  :: g_reduced                   !< Reduced gravity `g' > 0`.
   real(R8P), intent(in)  :: delta_omega_wind            !< `omega_wind_ref - omega_frame` frame translation of jet winds.
   real(R8P), intent(in)  :: delta_omega_deep            !< `omega_deep - omega_frame` solid-body deep rotation offset.
   real(R8P), intent(in)  :: u_deep_gauss                !< `[planetary] deep_jet_velocity`.
   real(R8P), intent(in)  :: deep_lat_deg, deep_fwhm_deg !< `[planetary] deep_jet_lat_deg, deep_jet_fwhm_deg`.
   real(R8P), intent(in)  :: h0                          !< Reference thickness `H_ref > 0`.
   real(R8P), intent(in)  :: href_ell                    !< Anchor meridional arc distance (`< 0`: use `href_lat_deg` or jet core).
   real(R8P), intent(in)  :: href_lat_deg                !< Anchor `|phi_pg|` [deg] (`<= 0`: default to jet core / outer edge).
   real(R8P), intent(in)  :: jet_u0                      !< Peak eastward jet velocity in `omega_wind_ref`.
   real(R8P), intent(in)  :: jet_lat_deg                 !< Jet center `|phi_pg|` [deg] (`conformal`) or radius (`f-plane`).
   real(R8P), intent(in)  :: jet_fwhm_m                  !< Jet FWHM in meridional arc length (`> 0`).
   logical,   intent(in)  :: include_pv                  !< Superpose central polar cyclone (`NPV` / `SPV`).
   real(R8P), intent(in)  :: npv_u0, npv_alpha, npv_beta !< Polar cyclone peak speed and shape exponents.
   real(R8P), intent(in)  :: npv_decay_m, npv_core_m     !< Polar cyclone decay length and `C^2` polar core radius.
   real(R8P), intent(out) :: r_jet_out, m_jet_out        !< Stereographic radius and map factor at jet core.
   real(R8P), intent(out) :: h_tab(POLAR_JET_NQ)         !< Balanced thickness `H(r_i)`.
   real(R8P), intent(out) :: dh_dr_tab(POLAR_JET_NQ)     !< Exact radial derivative `dH/dr(r_i)`.
   real(R8P), intent(out) :: vth_tab(POLAR_JET_NQ)       !< Azimuthal velocity `v_theta(r_i)`.
   real(R8P), intent(out) :: dvth_dr_tab(POLAR_JET_NQ)   !< Radial derivative `dv_theta/dr(r_i)`.
   real(R8P), intent(out) :: absvort_tab(POLAR_JET_NQ)   !< Background absolute vorticity `f_cor + zeta_rel` at `r_i`.
   real(R8P), intent(out) :: h_min_out                   !< Minimum thickness on `[0, r_max]`.
   real(R8P)              :: dr, r_i, r_mid, ell_tab(POLAR_JET_NQ), inv_m(POLAR_JET_NQ)
   real(R8P)              :: ell_jet, sig_jet, c_gw, l_def, r_ref, h_at_ref
   real(R8P)              :: pv_a1, pv_a3, pv_a5, pv_lc, pv_norm
   real(R8P)              :: phi_loc, m_loc, s_loc, f_loc, ell_mid, v_mid, vd_mid, dh_mid
   integer(I4P)           :: i

   dr    = r_max / real(POLAR_JET_NQ - 1_I4P, R8P)
   c_gw  = sqrt(g_reduced * h0)
   l_def = c_gw / max(abs(two_omega_sgn), 1.e-30_R8P)

   ! 1. Meridional arc distance ell(r) = int_0^r dr' / m_map(r') via 4097-node Simpson quadrature
   do i=1, POLAR_JET_NQ
      r_i = real(i - 1_I4P, R8P) * dr
      if (is_conformal) then
         phi_loc  = snyder_phi_abs_of_radius(a=a, b=b, r=r_i)
         inv_m(i) = 1._R8P / snyder_conformal_factor(a=a, b=b, phi_abs=phi_loc)
      else
         inv_m(i) = 1._R8P
      endif
   enddo
   ell_tab(1) = 0._R8P
   do i=2, POLAR_JET_NQ
      r_mid = (real(i - 2_I4P, R8P) + 0.5_R8P) * dr
      if (is_conformal) then
         phi_loc = snyder_phi_abs_of_radius(a=a, b=b, r=r_mid)
         m_loc   = 1._R8P / snyder_conformal_factor(a=a, b=b, phi_abs=phi_loc)
      else
         m_loc = 1._R8P
      endif
      ell_tab(i) = ell_tab(i-1) + (dr / 6._R8P) * (inv_m(i-1) + 4._R8P * m_loc + inv_m(i))
   enddo

   if (is_rostami) then
      r_jet_out = 3.37_R8P * l_def
      m_jet_out = 1._R8P
      ell_jet   = r_jet_out
      sig_jet   = l_def / sqrt(6._R8P)
   elseif (is_conformal) then
      phi_loc   = abs(jet_lat_deg) * PI / 180._R8P
      r_jet_out = snyder_stereographic_radius(a=a, b=b, phi_abs=phi_loc)
      m_jet_out = snyder_conformal_factor(a=a, b=b, phi_abs=phi_loc)
      ell_jet   = hermite_lookup(r_query=r_jet_out, dr_step=dr, y_arr=ell_tab, dy_arr=inv_m)
      sig_jet   = jet_fwhm_m / (2._R8P * sqrt(2._R8P * log(2._R8P)))
   else
      r_jet_out = jet_lat_deg
      m_jet_out = 1._R8P
      ell_jet   = r_jet_out
      sig_jet   = jet_fwhm_m / (2._R8P * sqrt(2._R8P * log(2._R8P)))
   endif

   ! 2. Precompute C^2 odd-quintic polar core coefficients for the central cyclone when 0 < alpha < 1
   pv_a1   = 0._R8P ; pv_a3 = 0._R8P ; pv_a5 = 0._R8P ; pv_lc = 0._R8P
   pv_norm = 1._R8P
   if (include_pv .and. (is_rostami .or. npv_u0 /= 0._R8P)) then
      block
         real(R8P) :: alpha_loc, beta_loc, dec_loc, umax_loc, rp, xc, e_xc, uc, d1, d2
         if (is_rostami) then
            alpha_loc = 0.42_R8P
            beta_loc  = 1.30_R8P
            dec_loc   = l_def
            umax_loc  = 0.15_R8P * c_gw
            pv_lc     = 0.15_R8P * l_def
         else
            alpha_loc = npv_alpha
            beta_loc  = npv_beta
            dec_loc   = npv_decay_m
            umax_loc  = npv_u0
            pv_lc     = npv_core_m
         endif
         rp      = (alpha_loc / beta_loc)**(1._R8P / beta_loc)
         pv_norm = (rp**alpha_loc) * exp(-(rp**beta_loc))
         if (pv_lc > 0._R8P) then
            xc   = pv_lc / dec_loc
            e_xc = exp(-(xc**beta_loc))
            uc   = umax_loc * (xc**alpha_loc) * e_xc / pv_norm
            d1   = uc * (alpha_loc - beta_loc * (xc**beta_loc))
            d2   = uc * ((alpha_loc - beta_loc * (xc**beta_loc))**2 - alpha_loc - &
                         beta_loc * (beta_loc - 1._R8P) * (xc**beta_loc))
            pv_a5 = 0.125_R8P * (d2 - 3._R8P * (d1 - uc))
            pv_a3 = 0.5_R8P * (d1 - uc) - 2._R8P * pv_a5
            pv_a1 = uc - pv_a3 - pv_a5
         endif
      endblock
   endif

   ! 3. Evaluate v_theta(r_i) and exact balance RHS dH/dr(r_i), then integrate H(r_i) by Simpson quadrature
   do i=1, POLAR_JET_NQ
      r_i = real(i - 1_I4P, R8P) * dr
      call jet_point_state(r_loc=r_i, ell_loc=ell_tab(i), v_th=vth_tab(i), vd_th=vd_mid, dh_dr=dh_dr_tab(i), f_out=f_loc)
   enddo
   h_tab(1) = 0._R8P
   do i=2, POLAR_JET_NQ
      r_mid   = (real(i - 2_I4P, R8P) + 0.5_R8P) * dr
      ell_mid = hermite_lookup(r_query=r_mid, dr_step=dr, y_arr=ell_tab, dy_arr=inv_m)
      call jet_point_state(r_loc=r_mid, ell_loc=ell_mid, v_th=v_mid, vd_th=vd_mid, dh_dr=dh_mid, f_out=f_loc)
      h_tab(i) = h_tab(i-1) + (dr / 6._R8P) * (dh_dr_tab(i-1) + 4._R8P * dh_mid + dh_dr_tab(i))
   enddo

   ! 4. Anchor H(r_ref) = h0
   if (href_ell >= 0._R8P) then
      r_ref = invert_monotone_table(y_target=href_ell, dr_step=dr, y_arr=ell_tab)
   elseif (href_lat_deg > 0._R8P .and. is_conformal) then
      r_ref = snyder_stereographic_radius(a=a, b=b, phi_abs=abs(href_lat_deg) * PI / 180._R8P)
   elseif (is_rostami) then
      r_ref = min(r_max, 6._R8P * l_def)
   else
      r_ref = r_jet_out
   endif
   h_at_ref  = hermite_lookup(r_query=min(r_max, max(0._R8P, r_ref)), dr_step=dr, y_arr=h_tab, dy_arr=dh_dr_tab)
   h_tab     = h0 + (h_tab - h_at_ref)
   h_min_out = minval(h_tab)

   ! 5. Radial velocity derivative dv_theta/dr and exact background absolute vorticity f_cor + zeta_rel
   dvth_dr_tab(1) = (-3._R8P * vth_tab(1) + 4._R8P * vth_tab(2) - vth_tab(3)) / (2._R8P * dr)
   dvth_dr_tab(2) = (vth_tab(3) - vth_tab(1)) / (2._R8P * dr)
   do i=3, POLAR_JET_NQ - 2_I4P
      dvth_dr_tab(i) = (-vth_tab(i+2) + 8._R8P * vth_tab(i+1) - 8._R8P * vth_tab(i-1) + vth_tab(i-2)) / (12._R8P * dr)
   enddo
   dvth_dr_tab(POLAR_JET_NQ - 1) = (vth_tab(POLAR_JET_NQ) - vth_tab(POLAR_JET_NQ - 2)) / (2._R8P * dr)
   dvth_dr_tab(POLAR_JET_NQ)     = (3._R8P * vth_tab(POLAR_JET_NQ) - 4._R8P * vth_tab(POLAR_JET_NQ - 1) + &
                                    vth_tab(POLAR_JET_NQ - 2)) / (2._R8P * dr)

   do i=1, POLAR_JET_NQ
      r_i = real(i - 1_I4P, R8P) * dr
      if (is_conformal) then
         phi_loc = snyder_phi_abs_of_radius(a=a, b=b, r=r_i)
         m_loc   = snyder_conformal_factor(a=a, b=b, phi_abs=phi_loc)
         s_loc   = snyder_axis_distance(a=a, b=b, phi_abs=phi_loc)
         f_loc   = two_omega_sgn * sin(phi_loc)
         if (i == 1_I4P .or. s_loc <= 1.e-12_R8P * a) then
            absvort_tab(i) = f_loc + 2._R8P * dvth_dr_tab(1)
         else
            absvort_tab(i) = f_loc + m_loc * dvth_dr_tab(i) + (sin(phi_loc) / s_loc) * vth_tab(i)
         endif
      else
         f_loc = two_omega_sgn
         if (i == 1_I4P .or. r_i <= 1.e-12_R8P * max(r_max, 1._R8P)) then
            absvort_tab(i) = f_loc + 2._R8P * dvth_dr_tab(1)
         else
            absvort_tab(i) = f_loc + dvth_dr_tab(i) + vth_tab(i) / r_i
         endif
      endif
   enddo
   contains
      pure subroutine jet_point_state(r_loc, ell_loc, v_th, vd_th, dh_dr, f_out)
      !< Evaluate weather-layer `v_theta`, deep `v_theta,deep`, and balance `dH/dr` at `(r_loc, ell_loc)`.
      real(R8P), intent(in)  :: r_loc, ell_loc
      real(R8P), intent(out) :: v_th, vd_th, dh_dr, f_out
      real(R8P)              :: phi_abs, phi_deg, m_p, s_p, u_e, ud_e, u_pv, xi, rnd, arg_d

      if (is_conformal) then
         phi_abs = snyder_phi_abs_of_radius(a=a, b=b, r=r_loc)
         phi_deg = phi_abs * 180._R8P / PI
         m_p     = snyder_conformal_factor(a=a, b=b, phi_abs=phi_abs)
         s_p     = snyder_axis_distance(a=a, b=b, phi_abs=phi_abs)
         f_out   = two_omega_sgn * sin(phi_abs)
      else
         phi_abs = 0.5_R8P * PI
         phi_deg = r_loc
         m_p     = 1._R8P
         s_p     = r_loc
         f_out   = two_omega_sgn
      endif

      if (is_rostami) then
         u_e = 0.08_R8P * c_gw * exp(-0.5_R8P * ((ell_loc - ell_jet) / sig_jet)**2)
      else
         u_e = jet_u0 * exp(-0.5_R8P * ((ell_loc - ell_jet) / sig_jet)**2)
      endif
      if (include_pv .and. (is_rostami .or. npv_u0 /= 0._R8P)) then
         if (pv_lc > 0._R8P .and. ell_loc < pv_lc) then
            xi   = ell_loc / pv_lc
            u_pv = xi * (pv_a1 + (xi * xi) * (pv_a3 + (xi * xi) * pv_a5))
         else
            if (is_rostami) then
               rnd  = max(ell_loc, 0._R8P) / l_def
               u_pv = (0.15_R8P * c_gw) * (rnd**0.42_R8P) * exp(-(rnd**1.30_R8P)) / pv_norm
            else
               rnd  = max(ell_loc, 0._R8P) / npv_decay_m
               u_pv = npv_u0 * (rnd**npv_alpha) * exp(-(rnd**npv_beta)) / pv_norm
            endif
         endif
         u_e = u_e + u_pv
      endif
      u_e  = u_e + delta_omega_wind * s_p
      v_th = hemisphere_sign * u_e

      ud_e = delta_omega_deep * s_p
      if (u_deep_gauss /= 0._R8P) then
         arg_d = (phi_deg - merge(abs(deep_lat_deg), deep_lat_deg, is_conformal)) / deep_fwhm_deg
         ud_e  = ud_e + u_deep_gauss * exp(-4._R8P * log(2._R8P) * arg_d * arg_d)
      endif
      vd_th = hemisphere_sign * ud_e

      if (s_p <= 1.e-12_R8P * max(r_max, 1._R8P)) then
         dh_dr = 0._R8P
      else
         dh_dr = (f_out * (v_th - vd_th) + (sin(phi_abs) / s_p) * (v_th * v_th - vd_th * vd_th)) / (g_reduced * m_p)
      endif
      endsubroutine jet_point_state

      pure function hermite_lookup(r_query, dr_step, y_arr, dy_arr) result(val)
      !< Cubic Hermite lookup on uniform `[0, r_max]` grid `POLAR_JET_NQ`.
      real(R8P), intent(in) :: r_query, dr_step
      real(R8P), intent(in) :: y_arr(POLAR_JET_NQ), dy_arr(POLAR_JET_NQ)
      real(R8P)             :: val, pos, t, h00, h10, h01, h11
      integer(I4P)          :: idx

      pos = min(real(POLAR_JET_NQ - 1_I4P, R8P), max(0._R8P, r_query / dr_step))
      idx = min(POLAR_JET_NQ - 1_I4P, int(pos, I4P) + 1_I4P)
      t   = pos - real(idx - 1_I4P, R8P)
      h00 = (1._R8P + 2._R8P * t) * ((1._R8P - t)**2)
      h10 = t * ((1._R8P - t)**2)
      h01 = (t * t) * (3._R8P - 2._R8P * t)
      h11 = (t * t) * (t - 1._R8P)
      val = h00 * y_arr(idx) + h10 * dr_step * dy_arr(idx) + h01 * y_arr(idx+1) + h11 * dr_step * dy_arr(idx+1)
      endfunction hermite_lookup

      pure function invert_monotone_table(y_target, dr_step, y_arr) result(r_val)
      !< Invert strictly increasing table `y_arr(1..POLAR_JET_NQ)` on `[0, r_max]`.
      real(R8P), intent(in) :: y_target, dr_step, y_arr(POLAR_JET_NQ)
      real(R8P)             :: r_val, frac
      integer(I4P)          :: lo, hi, mid

      if (y_target <= y_arr(1)) then
         r_val = 0._R8P
         return
      elseif (y_target >= y_arr(POLAR_JET_NQ)) then
         r_val = real(POLAR_JET_NQ - 1_I4P, R8P) * dr_step
         return
      endif
      lo = 1_I4P
      hi = POLAR_JET_NQ
      do while (hi - lo > 1_I4P)
         mid = (lo + hi) / 2_I4P
         if (y_arr(mid) <= y_target) then
            lo = mid
         else
            hi = mid
         endif
      enddo
      frac  = (y_target - y_arr(lo)) / max(y_arr(hi) - y_arr(lo), tiny(1._R8P))
      r_val = (real(lo - 1_I4P, R8P) + frac) * dr_step
      endfunction invert_monotone_table
   endsubroutine build_polar_jet_table

   pure subroutine eval_polar_jet_point(x, y, x0, y0, r_max, inv_rmax2, is_conformal, cm, cdm, cs, &
                                        h_tab, dh_dr_tab, vth_tab, dvth_dr_tab, absvort_tab,       &
                                        pert_m, pert_amp, r_pert, m_pert, w_pert, h_out, u_out,    &
                                        v_out, hq_out, r_sponge, pert_m_max)
   !< Evaluate balanced polar-jet state `(H, u, v)` and conservative PV density `HQ = f_cor + zeta` at `(x, y)` (#186, 1.3),
   !< optionally superposing an exact non-divergent streamfunction single-mode (`pert_m`) or broad-spectrum (`pert_m..pert_m_max`)
   !< seed `delta u = m_map (-dpsi/dy, +dpsi/dx)` (#186, G2).
   real(R8P),    intent(in)           :: x, y, x0, y0, r_max, inv_rmax2
   logical,      intent(in)           :: is_conformal
   real(R8P),    intent(in)           :: cm(PLANETARY_NCOEF), cdm(PLANETARY_NCOEF), cs(PLANETARY_NCOEF)
   real(R8P),    intent(in)           :: h_tab(POLAR_JET_NQ), dh_dr_tab(POLAR_JET_NQ)
   real(R8P),    intent(in)           :: vth_tab(POLAR_JET_NQ), dvth_dr_tab(POLAR_JET_NQ), absvort_tab(POLAR_JET_NQ)
   integer(I4P), intent(in)           :: pert_m
   real(R8P),    intent(in)           :: pert_amp, r_pert, m_pert, w_pert
   real(R8P),    intent(out)          :: h_out, u_out, v_out, hq_out
   real(R8P),    intent(in), optional :: r_sponge
   integer(I4P), intent(in), optional :: pert_m_max
   real(R8P)                          :: dx, dy, r2, r, dr, pos, t, h00, h10, h01, h11, vth, absv
   real(R8P)                          :: mc, mxc, myc, fc, ct, st, rc2, g_env, dg_dr, d2g_dr2
   real(R8P)                          :: a_psi, cm_th, sm_th, c_next, dpsi_dx, dpsi_dy, lap_psi
   real(R8P)                          :: r_sp, r_a, dr_t, xi_t, chi, dchi, d2chi, g_raw, dg_raw
   real(R8P)                          :: amp_mode, phi_m, c_phi, s_phi, cm_ph, sm_ph
   integer(I4P)                       :: idx, km, m_hi, m_lo

   dx = x - x0
   dy = y - y0
   r2 = dx * dx + dy * dy
   r  = sqrt(r2)
   dr = r_max / real(POLAR_JET_NQ - 1_I4P, R8P)

   pos = min(real(POLAR_JET_NQ - 1_I4P, R8P), max(0._R8P, r / dr))
   idx = min(POLAR_JET_NQ - 1_I4P, int(pos, I4P) + 1_I4P)
   t   = pos - real(idx - 1_I4P, R8P)
   h00 = (1._R8P + 2._R8P * t) * ((1._R8P - t)**2)
   h10 = t * ((1._R8P - t)**2)
   h01 = (t * t) * (3._R8P - 2._R8P * t)
   h11 = (t * t) * (t - 1._R8P)

   h_out = h00 * h_tab(idx)   + h10 * dr * dh_dr_tab(idx)   + h01 * h_tab(idx+1)   + h11 * dr * dh_dr_tab(idx+1)
   vth   = h00 * vth_tab(idx) + h10 * dr * dvth_dr_tab(idx) + h01 * vth_tab(idx+1) + h11 * dr * dvth_dr_tab(idx+1)
   absv  = (1._R8P - t) * absvort_tab(idx) + t * absvort_tab(idx+1)

   if (r > 1.e-14_R8P * r_max) then
      ct    = dx / r
      st    = dy / r
      u_out = -vth * st
      v_out =  vth * ct
   else
      ct    = 1._R8P
      st    = 0._R8P
      u_out = 0._R8P
      v_out = 0._R8P
   endif
   hq_out = absv

   r_sp = 0._R8P  ; if (present(r_sponge))   r_sp = r_sponge
   m_hi = 0_I4P   ; if (present(pert_m_max)) m_hi = pert_m_max
   if ((pert_m >= 1_I4P .or. m_hi >= 1_I4P) .and. pert_amp /= 0._R8P .and. &
       r > 1.e-12_R8P * w_pert .and. (r_sp <= 0._R8P .or. r < r_sp)) then
      call planetary_metric_point(x=x, y=y, x0=x0, y0=y0, inv_rmax2=inv_rmax2, two_omega_sgn=0._R8P, &
                                  is_conformal=is_conformal, cm=cm, cdm=cdm, cs=cs, m_map=mc, mx=mxc, my=myc, f_cor=fc)
      rc2   = (0.15_R8P * w_pert)**2
      g_env = (r2 / (r2 + rc2)) * exp(-((r - r_pert) / w_pert)**2)
      dg_dr = g_env * (2._R8P * r * rc2 / (r2 * (r2 + rc2)) - 2._R8P * (r - r_pert) / (w_pert * w_pert))
      d2g_dr2 = dg_dr * (2._R8P * r * rc2 / (r2 * (r2 + rc2)) - 2._R8P * (r - r_pert) / (w_pert * w_pert)) + &
                g_env * (2._R8P * rc2 * (rc2 - 3._R8P * r2) / ((r2 * (r2 + rc2))**2) - 2._R8P / (w_pert * w_pert))
      if (r_sp > 0._R8P) then
         r_a = 0.85_R8P * r_sp
         if (r > r_a) then
            dr_t    = r_sp - r_a
            xi_t    = (r - r_a) / dr_t
            chi     = 1._R8P - (xi_t**3) * (10._R8P - 15._R8P * xi_t + 6._R8P * xi_t * xi_t)
            dchi    = -(30._R8P * (xi_t * xi_t) * ((1._R8P - xi_t)**2)) / dr_t
            d2chi   = -(60._R8P * xi_t * (1._R8P - 3._R8P * xi_t + 2._R8P * xi_t * xi_t)) / (dr_t * dr_t)
            g_raw   = g_env
            dg_raw  = dg_dr
            g_env   = g_raw * chi
            dg_dr   = dg_raw * chi + g_raw * dchi
            d2g_dr2 = d2g_dr2 * chi + 2._R8P * dg_raw * dchi + g_raw * d2chi
         endif
      endif
      ! Exact complex-power recurrence (cos(m theta), sin(m theta)) from (ct, st) = (dx/r, dy/r):
      ! zero atan2(y, x) calls, and bit-for-bit invariant under (dx, dy) -> (-dx, -dy) for single even m.
      if (m_hi <= 0_I4P) then
         a_psi = pert_amp / max(m_pert * real(pert_m, R8P) / max(r_pert, 1.e-12_R8P * w_pert), &
                                m_pert * sqrt(2._R8P / exp(1._R8P)) / w_pert)
         cm_th = 1._R8P
         sm_th = 0._R8P
         do km=1, pert_m
            c_next = cm_th * ct - sm_th * st
            sm_th  = sm_th * ct + cm_th * st
            cm_th  = c_next
         enddo
         dpsi_dx = a_psi * (dg_dr * ct * cm_th + g_env * (real(pert_m, R8P) / r) * st * sm_th)
         dpsi_dy = a_psi * (dg_dr * st * cm_th - g_env * (real(pert_m, R8P) / r) * ct * sm_th)
         u_out   = u_out - mc * dpsi_dy
         v_out   = v_out + mc * dpsi_dx
         lap_psi = a_psi * (d2g_dr2 + dg_dr / r - (real(pert_m * pert_m, R8P) / r2) * g_env) * cm_th
         hq_out  = hq_out + (mc * mc) * lap_psi
      else
         m_lo     = max(1_I4P, pert_m)
         amp_mode = pert_amp / sqrt(real(max(1_I4P, m_hi - m_lo + 1_I4P), R8P))
         cm_th    = 1._R8P
         sm_th    = 0._R8P
         do km=1, m_hi
            c_next = cm_th * ct - sm_th * st
            sm_th  = sm_th * ct + cm_th * st
            cm_th  = c_next
            if (km < m_lo) cycle
            phi_m   = real(mod(km * km * 137_I4P + 53_I4P * km, 360_I4P), R8P) * (PI / 180._R8P)
            c_phi   = cos(phi_m)
            s_phi   = sin(phi_m)
            cm_ph   = cm_th * c_phi - sm_th * s_phi
            sm_ph   = sm_th * c_phi + cm_th * s_phi
            a_psi   = amp_mode / max(m_pert * real(km, R8P) / max(r_pert, 1.e-12_R8P * w_pert), &
                                     m_pert * sqrt(2._R8P / exp(1._R8P)) / w_pert)
            dpsi_dx = a_psi * (dg_dr * ct * cm_ph + g_env * (real(km, R8P) / r) * st * sm_ph)
            dpsi_dy = a_psi * (dg_dr * st * cm_ph - g_env * (real(km, R8P) / r) * ct * sm_ph)
            u_out   = u_out - mc * dpsi_dy
            v_out   = v_out + mc * dpsi_dx
            lap_psi = a_psi * (d2g_dr2 + dg_dr / r - (real(km * km, R8P) / r2) * g_env) * cm_ph
            hq_out  = hq_out + (mc * mc) * lap_psi
         enddo
      endif
   endif
   endsubroutine eval_polar_jet_point

   pure function planetary_clenshaw_sponge(u, c) result(val)
   !< Evaluate `sum_{k=0}^{32} c(k+1) T_k(u)` for `u in [-1, 1]` by Clenshaw recurrence (`PLANETARY_SPONGE_NCOEF`).
   real(R8P), intent(in) :: u                         !< Normalized coordinate `2 (r^2 - r_in^2)/(r_max^2 - r_in^2) - 1`.
   real(R8P), intent(in) :: c(PLANETARY_SPONGE_NCOEF) !< Chebyshev coefficients `1..33`.
   real(R8P)             :: val                       !< Evaluated value.
   real(R8P)             :: b0, b1, b2, two_u
   integer(I4P)          :: k
   !$acc routine seq
   !$omp declare target

   two_u = 2._R8P * u
   b1 = 0._R8P
   b2 = 0._R8P
   do k=PLANETARY_SPONGE_NCOEF, 2, -1
      b0 = c(k) + two_u * b1 - b2
      b2 = b1
      b1 = b0
   enddo
   val = c(1) + u * b1 - b2
   endfunction planetary_clenshaw_sponge

   pure subroutine build_sponge_chebyshev(h_nodes, om_nodes, hq_nodes, ch_sp, com_sp, chq_sp)
   !< Compute degree-32 DCT-I Chebyshev coefficients `(ch_sp, com_sp, chq_sp)` from Lobatto node samples on `[r_in^2, r_max^2]`.
   real(R8P), intent(in)  :: h_nodes(PLANETARY_SPONGE_NCOEF)  !< Equilibrium thickness `H_eq` at Lobatto nodes `j = 0..32`.
   real(R8P), intent(in)  :: om_nodes(PLANETARY_SPONGE_NCOEF) !< Equilibrium angular rate `v_theta,eq / r` at Lobatto nodes.
   real(R8P), intent(in)  :: hq_nodes(PLANETARY_SPONGE_NCOEF) !< Equilibrium scalar density `(H s_1)_eq` at Lobatto nodes.
   real(R8P), intent(out) :: ch_sp(PLANETARY_SPONGE_NCOEF)    !< Chebyshev coefficients of `H_eq`.
   real(R8P), intent(out) :: com_sp(PLANETARY_SPONGE_NCOEF)   !< Chebyshev coefficients of `v_theta,eq / r`.
   real(R8P), intent(out) :: chq_sp(PLANETARY_SPONGE_NCOEF)   !< Chebyshev coefficients of `(H s_1)_eq`.
   real(R8P)              :: w(PLANETARY_SPONGE_NCOEF), c_ang
   integer(I4P)           :: j, k

   w = 1._R8P
   w(1)                      = 0.5_R8P
   w(PLANETARY_SPONGE_NCOEF) = 0.5_R8P
   do k=0, PLANETARY_SPONGE_DEG
      ch_sp(k+1)  = 0._R8P
      com_sp(k+1) = 0._R8P
      chq_sp(k+1) = 0._R8P
      do j=0, PLANETARY_SPONGE_DEG
         c_ang       = cos(PI * real(k * j, R8P) / real(PLANETARY_SPONGE_DEG, R8P))
         ch_sp(k+1)  = ch_sp(k+1)  + w(j+1) * h_nodes(j+1)  * c_ang
         com_sp(k+1) = com_sp(k+1) + w(j+1) * om_nodes(j+1) * c_ang
         chq_sp(k+1) = chq_sp(k+1) + w(j+1) * hq_nodes(j+1) * c_ang
      enddo
      ch_sp(k+1)  = (2._R8P / real(PLANETARY_SPONGE_DEG, R8P)) * ch_sp(k+1)
      com_sp(k+1) = (2._R8P / real(PLANETARY_SPONGE_DEG, R8P)) * com_sp(k+1)
      chq_sp(k+1) = (2._R8P / real(PLANETARY_SPONGE_DEG, R8P)) * chq_sp(k+1)
   enddo
   ch_sp(1)                       = 0.5_R8P * ch_sp(1)
   com_sp(1)                      = 0.5_R8P * com_sp(1)
   chq_sp(1)                      = 0.5_R8P * chq_sp(1)
   ch_sp(PLANETARY_SPONGE_NCOEF)  = 0.5_R8P * ch_sp(PLANETARY_SPONGE_NCOEF)
   com_sp(PLANETARY_SPONGE_NCOEF) = 0.5_R8P * com_sp(PLANETARY_SPONGE_NCOEF)
   chq_sp(PLANETARY_SPONGE_NCOEF) = 0.5_R8P * chq_sp(PLANETARY_SPONGE_NCOEF)
   endsubroutine build_sponge_chebyshev

   pure subroutine planetary_sponge_point(x, y, x0, y0, r_in2, inv_span2, ch_sp, com_sp, chq_sp, h_eq, ru_eq, rv_eq, hq_eq)
   !< Evaluate exact axisymmetric equilibrium `(H_eq, (Hu)_eq, (Hv)_eq, (H s_1)_eq)` in the outer sponge collar `r >= R_sponge`
   !< with zero `sqrt` and exact `0-ULP` `C_4`/`C_2` rotational symmetry (#186, G1).
   real(R8P), intent(in)  :: x, y, x0, y0, r_in2, inv_span2
   real(R8P), intent(in)  :: ch_sp(PLANETARY_SPONGE_NCOEF)
   real(R8P), intent(in)  :: com_sp(PLANETARY_SPONGE_NCOEF)
   real(R8P), intent(in)  :: chq_sp(PLANETARY_SPONGE_NCOEF)
   real(R8P), intent(out) :: h_eq, ru_eq, rv_eq, hq_eq
   real(R8P)              :: dx, dy, r2, u, om_eq
   !$acc routine seq
   !$omp declare target

   dx    = x - x0
   dy    = y - y0
   r2    = dx * dx + dy * dy
   u     = min(1._R8P, max(-1._R8P, 2._R8P * (r2 - r_in2) * inv_span2 - 1._R8P))
   h_eq  = planetary_clenshaw_sponge(u=u, c=ch_sp)
   om_eq = planetary_clenshaw_sponge(u=u, c=com_sp)
   ru_eq = -h_eq * om_eq * dy
   rv_eq =  h_eq * om_eq * dx
   hq_eq = planetary_clenshaw_sponge(u=u, c=chq_sp)
   endsubroutine planetary_sponge_point

   pure subroutine planetary_topo_point(x, y, x0, y0, inv_rmax2, topo_amp, topo_rad, topo_wid, has_deep_cheb, &
                                        chb, cdhb, hb, hbx, hby)
   !< Return axisymmetric basal topography `hb(x, y)` and Cartesian gradient `(hbx, hby) = grad h_B` (issue #186, 1.2).
   real(R8P), intent(in)  :: x, y                 !< Cell coordinates.
   real(R8P), intent(in)  :: x0, y0               !< Pole / symmetry center coordinates.
   real(R8P), intent(in)  :: inv_rmax2            !< `1 / r_max^2` (for deep-jet Chebyshev table).
   real(R8P), intent(in)  :: topo_amp             !< Analytic Gaussian bump/ring amplitude (0: off).
   real(R8P), intent(in)  :: topo_rad             !< Analytic ring radius (`0`: centered Gaussian bump).
   real(R8P), intent(in)  :: topo_wid             !< Analytic Gaussian width (`> 0` when `topo_amp /= 0`).
   logical,   intent(in)  :: has_deep_cheb             !< True when Chebyshev deep-jet `chb, cdhb` are active.
   real(R8P), intent(in)  :: chb(PLANETARY_DEEP_NCOEF) !< Chebyshev coefficients of `h_B(r)`.
   real(R8P), intent(in)  :: cdhb(PLANETARY_DEEP_NCOEF)!< Chebyshev coefficients of `(1/r) dh_B/dr`.
   real(R8P), intent(out) :: hb, hbx, hby              !< Basal elevation and partial derivatives.
   real(R8P)              :: dx, dy, r2, r, inv_w2, ex, dhb_r, u
   !$acc routine seq
   !$omp declare target

   dx  = x - x0
   dy  = y - y0
   r2  = dx * dx + dy * dy
   hb  = 0._R8P
   hbx = 0._R8P
   hby = 0._R8P
   if (topo_amp /= 0._R8P) then
      inv_w2 = 1._R8P / (topo_wid * topo_wid)
      if (topo_rad == 0._R8P) then
         ex    = exp(-r2 * inv_w2)
         hb    = topo_amp * ex
         dhb_r = -2._R8P * topo_amp * inv_w2 * ex
         hbx   = dx * dhb_r
         hby   = dy * dhb_r
      else
         r  = sqrt(r2)
         ex = exp(-((r - topo_rad)**2) * inv_w2)
         hb = topo_amp * ex
         if (r > 1.e-14_R8P * topo_wid) then
            dhb_r = -2._R8P * topo_amp * (r - topo_rad) * inv_w2 * ex / r
            hbx   = dx * dhb_r
            hby   = dy * dhb_r
         endif
      endif
   endif
   if (has_deep_cheb) then
      u     = min(1._R8P, max(-1._R8P, 2._R8P * r2 * inv_rmax2 - 1._R8P))
      hb    = hb + planetary_clenshaw_deep(u=u, c=chb)
      dhb_r = planetary_clenshaw_deep(u=u, c=cdhb)
      hbx   = hbx + dx * dhb_r
      hby   = hby + dy * dhb_r
   endif
   endsubroutine planetary_topo_point

   pure function inert_scalar_flux_1d(S, eps, sigma, s_sten, mass_flux) result(f_scalar)
   !< Reconstruct specific passive scalar `s_sten(1-S:S)` at face `1/2` with SETH's mirror-symmetric WENO-(2S-1) kernel
   !< and return the conservative upwind scalar flux `mass_flux * s_upwind` (issue #186, 1.2).
   !< Takes fixed-size `s_sten(1-S_MAX:S_MAX)` so device callers never form an array section.
   integer(I4P), intent(in) :: S                     !< WENO half-stencil width (`1..5`).
   real(R8P),    intent(in) :: eps                   !< WENO smoothness regularizer.
   real(R8P),    intent(in) :: sigma                 !< Scale-invariant switch (`0`: Jiang-Shu, `1`: SI).
   real(R8P),    intent(in) :: s_sten(1-S_MAX:S_MAX) !< Specific scalar stencil `m = 1-S .. S` around the face.
   real(R8P),    intent(in) :: mass_flux             !< Face mass flux `F^rho` (already positivity-blended, pre-`1/m_map`).
   real(R8P)                :: f_scalar              !< Upwind conservative scalar flux `F^{rho s}`.
   real(R8P)                :: vp1(0:1),  vm1(0:1)
   real(R8P)                :: vp2(-1:2), vm2(-1:2)
   real(R8P)                :: vp3(-2:3), vm3(-2:3)
   real(R8P)                :: vp4(-3:4), vm4(-3:4)
   real(R8P)                :: vp5(-4:5), vm5(-4:5)
   real(R8P)                :: mu, rmu, sL, sR
   integer(I4P)             :: ip, m
   !$acc routine seq
   !$omp declare target

   rmu = 1._R8P
   if (sigma /= 0._R8P) then
      mu = 0._R8P
      do ip=1, S
         mu = mu + (abs(s_sten(ip)) + abs(s_sten(1_I4P - ip)))
      enddo
      mu  = max(mu / real(2_I4P * S, R8P), tiny(1._R8P))
      rmu = sigma / mu + (1._R8P - sigma)
   endif
   sL = s_sten(0)
   sR = s_sten(1)
   select case(S)
   case(1_I4P)
      vp1(0) = s_sten(0) ; vp1(1) = 0._R8P
      vm1(0) = 0._R8P    ; vm1(1) = s_sten(1)
      call seth_weno1_js(vp=vp1, vm=vm1, eps=eps, rmu=rmu, rp=sL, rm=sR)
   case(2_I4P)
      do m=-1, 1
         vp2(m) = s_sten(m)
      enddo
      vp2(2)  = 0._R8P
      vm2(-1) = 0._R8P
      do m=0, 2
         vm2(m) = s_sten(m)
      enddo
      call seth_weno3_js(vp=vp2, vm=vm2, eps=eps, rmu=rmu, rp=sL, rm=sR)
   case(3_I4P)
      do m=-2, 2
         vp3(m) = s_sten(m)
      enddo
      vp3(3)  = 0._R8P
      vm3(-2) = 0._R8P
      do m=-1, 3
         vm3(m) = s_sten(m)
      enddo
      call seth_weno5_js(vp=vp3, vm=vm3, eps=eps, rmu=rmu, rp=sL, rm=sR)
   case(4_I4P)
      do m=-3, 3
         vp4(m) = s_sten(m)
      enddo
      vp4(4)  = 0._R8P
      vm4(-3) = 0._R8P
      do m=-2, 4
         vm4(m) = s_sten(m)
      enddo
      call seth_weno7_js(vp=vp4, vm=vm4, eps=eps, rmu=rmu, rp=sL, rm=sR)
   case(5_I4P)
      do m=-4, 4
         vp5(m) = s_sten(m)
      enddo
      vp5(5)  = 0._R8P
      vm5(-4) = 0._R8P
      do m=-3, 5
         vm5(m) = s_sten(m)
      enddo
      call seth_weno9_js(vp=vp5, vm=vm5, eps=eps, rmu=rmu, rp=sL, rm=sR)
   endselect
   if (mass_flux > 0._R8P) then
      f_scalar = mass_flux * sL
   elseif (mass_flux < 0._R8P) then
      f_scalar = mass_flux * sR
   else
      f_scalar = 0._R8P
   endif
   endfunction inert_scalar_flux_1d
endmodule adam_flume_planetary_library
