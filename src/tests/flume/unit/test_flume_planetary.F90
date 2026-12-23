!< Unit test of the FLUME oblate conformal polar stereographic metric and Cayley Coriolis integrator (issue #186, 1.1).
program test_flume_planetary
!< Unit test of the FLUME oblate conformal polar stereographic metric and Cayley Coriolis integrator (issue #186, 1.1).
!<
!< Verifies on Saturn's IAU 1-bar ellipsoid (`a = 60,268 km`, `b = 54,364 km`, `T_int = 38,018 s`):
!< 1. `planetary_metric_point` reproduces exact Snyder `m_map(r)`, `sin|phi_pg|(r)`, and `(1/r) dm_map/dr` across 2000
!<    latitudes in `[45 deg, 90 deg]` (pole `r = 0` included) to relative error `<= 1e-12`;
!< 2. Gradient-wind curvature identity `m_map / r - dm_map / dr == sin|phi_pg| / s` holds to `<= 1e-12` across `[45, 89.9] deg`;
!< 3. 20-rotation Strang-Cayley inertial oscillation (`dt` with 100 steps/period) holds kinetic energy `|u|^2 + |v|^2`
!<    to relative drift `<= 1e-13` and oscillation period `2 pi / f_0` phase error `<= 1e-4`.

use :: adam_flume_planetary_library, only : build_conformal_chebyshev, PLANETARY_NCOEF, planetary_cayley_pair, &
                                            planetary_metric_point, snyder_axis_distance,                      &
                                            snyder_conformal_factor, snyder_stereographic_radius
use :: penf,                         only : I4P, R8P

implicit none

real(R8P),    parameter :: A_SAT     = 60268000._R8P
real(R8P),    parameter :: B_SAT     = 54364000._R8P
real(R8P),    parameter :: T_INT     = 38018._R8P
real(R8P),    parameter :: PI        = acos(-1._R8P)
real(R8P),    parameter :: OMEGA_INT = 2._R8P * PI / T_INT
integer(I4P), parameter :: NPTS      = 2000_I4P
integer(I4P), parameter :: NROT      = 20_I4P
integer(I4P), parameter :: STEPS_ROT = 100_I4P

real(R8P)    :: r_max, inv_rmax2, m_max
real(R8P)    :: cm(PLANETARY_NCOEF), cdm(PLANETARY_NCOEF), cs(PLANETARY_NCOEF)
real(R8P)    :: phi, r, x, y, m_ex, s_ex, dm_ex, m_ev, mx, my, f_ev, s_axis
real(R8P)    :: err_m, err_s, err_dm, err_curv, lhs_curv, rhs_curv
real(R8P)    :: ru, rv, ru_tmp, rv_tmp, ke0, ke_drift_max, dt, alpha, phase_err, ang
integer(I4P) :: i, nsteps
logical      :: ok

ok = .true.
call build_conformal_chebyshev(a=A_SAT, b=B_SAT, phi_min_deg=35._R8P, r_max=r_max, inv_rmax2=inv_rmax2, &
                               m_max=m_max, cm=cm, cdm=cdm, cs=cs)

err_m    = 0._R8P
err_s    = 0._R8P
err_dm   = 0._R8P
err_curv = 0._R8P

do i=0, NPTS
   phi  = (45._R8P + 45._R8P * real(i, R8P) / real(NPTS, R8P)) * PI / 180._R8P
   r    = snyder_stereographic_radius(a=A_SAT, b=B_SAT, phi_abs=phi)
   ang  = 0.37_R8P * real(i, R8P)
   x    = r * cos(ang)
   y    = r * sin(ang)
   m_ex = snyder_conformal_factor(a=A_SAT, b=B_SAT, phi_abs=phi)
   s_ex = sin(phi)
   if (r <= 1.e-3_R8P) then
      dm_ex = (B_SAT * B_SAT) / (2._R8P * (A_SAT**4))
   else
      dm_ex = m_ex * (2._R8P * (sin(0.25_R8P * PI - 0.5_R8P * phi)**2)) / (r * r)
   endif

   call planetary_metric_point(x=x, y=y, x0=0._R8P, y0=0._R8P, inv_rmax2=inv_rmax2,           &
                               two_omega_sgn=2._R8P * OMEGA_INT, is_conformal=.true.,         &
                               cm=cm, cdm=cdm, cs=cs, m_map=m_ev, mx=mx, my=my, f_cor=f_ev)

   err_m = max(err_m, abs(m_ev - m_ex) / m_ex)
   err_s = max(err_s, abs(f_ev / (2._R8P * OMEGA_INT) - s_ex) / s_ex)
   if (r > 1._R8P) then
      err_dm = max(err_dm, abs(hypot(mx, my) / r - dm_ex) / dm_ex)
      s_axis   = snyder_axis_distance(a=A_SAT, b=B_SAT, phi_abs=phi)
      lhs_curv = m_ev / r - hypot(mx, my)
      rhs_curv = s_ex / s_axis
      err_curv = max(err_curv, abs(lhs_curv - rhs_curv) / rhs_curv)
   else
      ! Exact pole r = 0 check: zero gradient, m_map = 1, sin(phi) = 1
      err_dm = max(err_dm, hypot(mx, my))
   endif
enddo

! 20-rotation Strang two-half-step Cayley inertial oscillation test
dt    = (2._R8P * PI / (2._R8P * OMEGA_INT)) / real(STEPS_ROT, R8P)
alpha = 0.5_R8P * (2._R8P * OMEGA_INT) * (0.5_R8P * dt)
ru    = 104._R8P
rv    = -21.55_R8P
ke0   = ru * ru + rv * rv
ke_drift_max = 0._R8P
nsteps = NROT * STEPS_ROT
do i=1, nsteps
   call planetary_cayley_pair(ru_in=ru, rv_in=rv, alpha=alpha, ru_out=ru_tmp, rv_out=rv_tmp)
   call planetary_cayley_pair(ru_in=ru_tmp, rv_in=rv_tmp, alpha=alpha, ru_out=ru, rv_out=rv)
   ke_drift_max = max(ke_drift_max, abs((ru * ru + rv * rv) - ke0) / ke0)
enddo
! After integer NROT periods of 2*pi/f_0, exact state returns to (104.0, -21.55)
phase_err = hypot(ru - 104._R8P, rv - (-21.55_R8P)) / sqrt(ke0) / (2._R8P * PI * real(NROT, R8P))

print '(A,ES11.3)', 'max rel err m_map (>=45 deg):      ', err_m
print '(A,ES11.3)', 'max rel err sin|phi| (>=45 deg):   ', err_s
print '(A,ES11.3)', 'max rel err (1/r)dm/dr (>=45 deg): ', err_dm
print '(A,ES11.3)', 'max rel err curvature id:          ', err_curv
print '(A,ES11.3)', '20-rot Cayley KE max rel drift:    ', ke_drift_max
print '(A,ES11.3)', '20-rot Cayley relative period err: ', phase_err

ok = ok .and. (err_m <= 1.e-12_R8P) .and. (err_s <= 1.e-12_R8P) .and. (err_dm <= 1.e-12_R8P)
ok = ok .and. (err_curv <= 1.e-12_R8P) .and. (ke_drift_max <= 1.e-13_R8P) .and. (phase_err <= 1.e-4_R8P)
if (.not.ok) error stop 'test_flume_planetary: FAIL'
print '(A)', 'test_flume_planetary: PASS'
endprogram test_flume_planetary
