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
public :: planetary_clenshaw
public :: planetary_metric_point
public :: planetary_topo_point
public :: planetary_cayley_pair
public :: inert_scalar_flux_1d

integer(I4P),     parameter :: PLANETARY_CHEB_DEG  = 14_I4P       !< Chebyshev polynomial degree in `u = 2 (r/r_max)^2 - 1`.
integer(I4P),     parameter :: PLANETARY_NCOEF     = 15_I4P       !< Number of Chebyshev coefficients (`PLANETARY_CHEB_DEG + 1`).
integer(I4P),     parameter :: PLANETARY_DEEP_DEG  = 64_I4P       !< Chebyshev degree for localized 1.5-layer deep-jet `h_B(r)`.
integer(I4P),     parameter :: PLANETARY_DEEP_NCOEF = 65_I4P      !< Number of deep-jet Chebyshev coefficients (`PLANETARY_DEEP_DEG + 1`).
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
                                            u_deep, lat_deg, fwhm_deg, chb, cdhb)
   !< Precompute degree-64 Chebyshev expansions of the 1.5-layer equivalent deep-jet basal topography `h_B(r)` and
   !< its exact analytical radial derivative `(1/r) dh_B/dr` on `[0, r_max]` by 4097-node Simpson quadrature of
   !< `g' m_map dh_B/dr = f_cor v_theta,deep + (sin|phi_pg| / s) v_theta,deep^2` (issue #186, 1.2).
   real(R8P), intent(in)  :: a, b                             !< Oblate semi-axes (`conformal`).
   real(R8P), intent(in)  :: r_max                            !< Chart outer stereographic radius.
   real(R8P), intent(in)  :: hemisphere_sign                  !< `+1` (`north`) or `-1` (`south`).
   real(R8P), intent(in)  :: two_omega_sgn                    !< Signed `+-2 * omega_frame` (`conformal`) or `f_0` (`f-plane`).
   logical,   intent(in)  :: is_conformal                     !< Conformal vs `f-plane`.
   real(R8P), intent(in)  :: g_reduced                        !< Reduced gravity `g' > 0`.
   real(R8P), intent(in)  :: u_deep                           !< Peak eastward deep-jet speed.
   real(R8P), intent(in)  :: lat_deg                          !< Deep-jet center `|phi_pg|` [deg] (`conformal`) or radius (`f-plane`).
   real(R8P), intent(in)  :: fwhm_deg                         !< Deep-jet FWHM in `|phi_pg|` [deg] (`conformal`) or width (`f-plane`).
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
      real(R8P)             :: val, phi_abs, phi_deg, m_loc, f_loc, v_th, arg

      if (is_conformal) then
         phi_abs = snyder_phi_abs_of_radius(a=a, b=b, r=r_loc)
         phi_deg = phi_abs * 180._R8P / PI
         m_loc   = snyder_conformal_factor(a=a, b=b, phi_abs=phi_abs)
         f_loc   = two_omega_sgn * sin(phi_abs)
         arg     = (phi_deg - abs(lat_deg)) / fwhm_deg
         v_th    = hemisphere_sign * u_deep * exp(-4._R8P * log(2._R8P) * arg * arg)
         if (r_loc <= 1.e-12_R8P * a) then
            val = 0._R8P
         else
            val = (f_loc * v_th + (m_loc * sin(phi_abs) / r_loc) * (v_th * v_th)) / (g_reduced * m_loc * r_loc)
         endif
      else
         arg  = (r_loc - lat_deg) / fwhm_deg
         v_th = hemisphere_sign * u_deep * exp(-4._R8P * log(2._R8P) * arg * arg)
         if (r_loc <= 1.e-12_R8P * max(fwhm_deg, 1._R8P)) then
            val = 0._R8P
         else
            val = (two_omega_sgn * v_th + (v_th * v_th) / r_loc) / (g_reduced * r_loc)
         endif
      endif
      endfunction deep_dhb_over_r
   endsubroutine build_deep_jet_chebyshev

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
