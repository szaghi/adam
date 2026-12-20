!< FLUME, the isothermal no-slip wall of the sharp closure against plane Couette flow (issue #178 6.1, the library).
program test_flume_silw_ns
!< FLUME, the isothermal no-slip wall of the sharp closure against plane Couette flow (issue #178 6.1, the library).
!<
!< Plane Couette flow of a calorically perfect gas with constant viscosity and conductivity is an exact steady solution of
!< the compressible Navier-Stokes equations with two isothermal no-slip walls and no source: between the static wall
!< y = 0 (temperature T0) and the wall y = L moving at U (temperature T1), the pressure is constant, the velocity linear,
!< u = U y / L, and the temperature carries the viscous heating, T = T0 + (T1 - T0) y / L + mu U^2 / (2 kappa L^2)
!< y (L - y); the density is p / (R T). `ns_isothermal_wall` is given the exact value and derivatives at the static wall
!< (the solid below it: x^ = -y, the flow along y^ = x) and must return:
!< - U*(0), U*(1), U*(2) equal to the exact ones within 1e-11 (every relation it solves holds for this flow, and the
!<   blends mix equal values), for a convection-dominated and a diffusion-dominated spacing;
!< - ghost values that converge to the exact extension at third order (the density is not a polynomial): the finest-pair
!<   order of the relative error at d = h, h/2, h/4 at least 2.9;
!< - a density that keeps the acoustic family from the extrapolation, l_+ . (U*(0) - U_ext) = 0 within 1e-14, for an
!<   extrapolated state off the wall's velocity and temperature;
!< - the blend's limits: with an error in the extrapolated normal gradient along the incoming acoustic family, U*(1)
!<   ignores it where convection dominates (the inverse Lax-Wendroff value) and follows it where diffusion dominates;
!< - `ok = .false.` for a non-positive extrapolated density and for a zero viscosity;
!< - the adiabatic wall (`ns_adiabatic_wall`, #178 6.2) on plane Couette flow with the static wall adiabatic (T = T1 +
!<   mu U^2 / (2 kappa) (1 - y^2 / L^2)): exact U*(0..2) with T_x^ = 0 exactly, third-order ghost values, and rho*, T*
!<   keeping the acoustic and the entropy families for an off-wall extrapolated state.
!< Exit status 0 when every check passes.
use :: adam_flume_silw_ns_library, only : ns_isothermal_wall, ns_adiabatic_wall, ns_ghost_primitive, HXX
use :: penf,                       only : I4P, R8P

implicit none

real(R8P), parameter :: GAMMA = 1.4_R8P, RGAS = 287._R8P !< Gas.
real(R8P), parameter :: P0 = 1.e5_R8P                     !< Pressure.
real(R8P), parameter :: T0 = 300._R8P, T1 = 350._R8P      !< Wall temperatures.
real(R8P), parameter :: U = 100._R8P, L = 1.e-3_R8P       !< Moving wall's speed, gap.
real(R8P), parameter :: MU = 1.8e-5_R8P, KAPPA = 0.025_R8P !< Viscosity, conductivity.
integer(I4P)         :: failed = 0                        !< Failed checks.
real(R8P)            :: ue(5), g(5,3), hs(5,6), u0(5), u1(5), u2(5), ug(5), ex(5), err(3), w(5)
real(R8P)            :: zero3(3), h, rel, order, c, lp(5)
logical              :: ok
integer(I4P)         :: k

zero3 = 0._R8P
call exact_wall(ue, g, hs)
! exactness, a convection-dominated (h large) and a diffusion-dominated (h small) spacing
do k=1, 2
   h = merge(1.e-1_R8P * L, 1.e-6_R8P * L, k == 1)
   call ns_isothermal_wall(GAMMA, RGAS, MU, KAPPA, h, ue, g, hs, zero3, zero3, T0, 0._R8P, u0, u1, u2, ok)
   call check(ok, 'admissible wall state')
   rel = max(maxval(abs(u0 - ue) / scale5()), maxval(abs(u1 - g(:,1)) / scale5() * L), &
             maxval(abs(u2 - hs(:,HXX)) / scale5() * L**2))
   print '(A,ES10.3)', '  exact Couette data, h/L = '//merge('1e-1', '1e-6', k == 1)//': largest relative error ', rel
   call check(rel <= 1.e-11_R8P, 'U*(0..2) exact')
enddo
! the ghost value converges at third order
h = 1.e-2_R8P * L
call ns_isothermal_wall(GAMMA, RGAS, MU, KAPPA, h, ue, g, hs, zero3, zero3, T0, 0._R8P, u0, u1, u2, ok)
do k=1, 3
   call ns_ghost_primitive(u0, u1, u2, h / 2._R8P**(k-1), ug, ok)
   call exact_at(-h / 2._R8P**(k-1), ex)
   err(k) = maxval(abs(ug - ex) / scale5())
enddo
order = log(err(2) / err(3)) / log(2._R8P)
print '(A,3ES10.3,A,F6.2)', '  ghost errors at d = h, h/2, h/4: ', err, ', order ', order
call check(order >= 2.9_R8P, 'third-order ghost values')
! the acoustic family from the extrapolation, for an extrapolated state off the wall's velocity and temperature
w = ue ; w(2) = 3._R8P ; w(5) = 1.05_R8P * T0
call ns_isothermal_wall(GAMMA, RGAS, MU, KAPPA, h, w, g, hs, zero3, zero3, T0, 0._R8P, u0, u1, u2, ok)
c = sqrt(GAMMA * RGAS * w(5))
lp = 0._R8P ; lp(1) = RGAS * w(5) / (w(1) * c) ; lp(2) = 1._R8P ; lp(5) = RGAS / c
rel = abs(dot_product(lp, u0 - w)) / (abs(dot_product(lp, w)) + 1._R8P)
print '(A,ES10.3)', '  acoustic family l_+ . (U*(0) - U_ext): ', rel
call check(ok .and. rel <= 1.e-14_R8P, 'rho* keeps the outgoing acoustic family')
! the blend's limits: an error in the extrapolated gradient along the incoming acoustic family (r_- = (rho, -c, 0, 0,
! (gamma - 1) T), which the outgoing families do not see), half the density gradient
w = g(:,1)
c = sqrt(GAMMA * RGAS * T0)
g(1,1) = w(1) + 0.5_R8P * w(1) ; g(2,1) = w(2) - 0.5_R8P * w(1) / ue(1) * c
g(5,1) = w(5) + 0.5_R8P * w(1) / ue(1) * (GAMMA - 1._R8P) * T0
call ns_isothermal_wall(GAMMA, RGAS, 1.e-12_R8P, 1.e-12_R8P, 1.e-1_R8P * L, ue, g, hs, zero3, zero3, T0, 0._R8P, &
                        u0, u1, u2, ok)
rel = abs(u1(1) - w(1)) / abs(w(1))
print '(A,ES10.3)', '  convection-dominated: change of rho_x^ from a 50 % incoming-family error ', rel
call check(ok .and. rel < 1.e-6_R8P, 'the inverse Lax-Wendroff value where convection dominates')
call ns_isothermal_wall(GAMMA, RGAS, MU, KAPPA, 1.e-9_R8P * L, ue, g, hs, zero3, zero3, T0, 0._R8P, u0, u1, u2, ok)
rel = abs(u1(1) - g(1,1)) / abs(g(1,1))
print '(A,ES10.3)', '  diffusion-dominated: distance of rho_x^ from the extrapolated one ', rel
call check(ok .and. rel < 1.e-6_R8P, 'the extrapolated value where diffusion dominates')
g(:,1) = w
! inadmissible inputs
w = ue ; w(1) = -1._R8P
call ns_isothermal_wall(GAMMA, RGAS, MU, KAPPA, h, w, g, hs, zero3, zero3, T0, 0._R8P, u0, u1, u2, ok)
call check(.not.ok, 'a negative extrapolated density is refused')
call ns_isothermal_wall(GAMMA, RGAS, 0._R8P, KAPPA, h, ue, g, hs, zero3, zero3, T0, 0._R8P, u0, u1, u2, ok)
call check(.not.ok, 'a zero viscosity is refused')

! the adiabatic wall (#178 6.2): plane Couette flow with the static wall adiabatic and the moving one at T1,
! T = T1 + mu U^2 / (2 kappa) (1 - y^2 / L^2)
call exact_wall_ad(ue, g, hs)
do k=1, 2
   h = merge(1.e-1_R8P * L, 1.e-6_R8P * L, k == 1)
   call ns_adiabatic_wall(GAMMA, RGAS, MU, KAPPA, h, ue, g, hs, zero3, zero3, u0, u1, u2, ok)
   call check(ok, 'adiabatic: admissible wall state')
   rel = max(maxval(abs(u0 - ue) / scale5()), maxval(abs(u1 - g(:,1)) / scale5() * L), &
             maxval(abs(u2 - hs(:,HXX)) / scale5() * L**2))
   print '(A,ES10.3)', '  adiabatic, exact Couette data, h/L = '//merge('1e-1', '1e-6', k == 1)//': largest relative error ', rel
   call check(rel <= 1.e-11_R8P .and. u1(5) == 0._R8P, 'adiabatic: U*(0..2) exact, T_x^ = 0 exactly')
enddo
h = 1.e-2_R8P * L
call ns_adiabatic_wall(GAMMA, RGAS, MU, KAPPA, h, ue, g, hs, zero3, zero3, u0, u1, u2, ok)
do k=1, 3
   call ns_ghost_primitive(u0, u1, u2, h / 2._R8P**(k-1), ug, ok)
   call exact_at_ad(-h / 2._R8P**(k-1), ex)
   err(k) = maxval(abs(ug - ex) / scale5())
enddo
order = log(err(2) / err(3)) / log(2._R8P)
print '(A,3ES10.3,A,F6.2)', '  adiabatic ghost errors at d = h, h/2, h/4: ', err, ', order ', order
call check(order >= 2.9_R8P, 'adiabatic: third-order ghost values')
! both families from the extrapolation, for an extrapolated state off the wall's velocity
w = ue ; w(2) = 3._R8P
call ns_adiabatic_wall(GAMMA, RGAS, MU, KAPPA, h, w, g, hs, zero3, zero3, u0, u1, u2, ok)
c = sqrt(GAMMA * RGAS * w(5))
lp = 0._R8P ; lp(1) = RGAS * w(5) / (w(1) * c) ; lp(2) = 1._R8P ; lp(5) = RGAS / c
rel = abs(dot_product(lp, u0 - w)) / (abs(dot_product(lp, w)) + 1._R8P)
lp = 0._R8P ; lp(1) = -(GAMMA - 1._R8P) * w(5) / w(1) ; lp(5) = 1._R8P
rel = max(rel, abs(dot_product(lp, u0 - w)) / w(5))
print '(A,ES10.3)', '  adiabatic: l_+ and l_s . (U*(0) - U_ext) ', rel
call check(ok .and. rel <= 1.e-14_R8P, 'adiabatic: rho* and T* keep the acoustic and entropy families')

if (failed > 0) then
   print '(A,I0,A)', 'test_flume_silw_ns: ', failed, ' check(s) FAILED'
   error stop 1
endif
print '(A)', 'test_flume_silw_ns: all checks PASSED'

contains
   pure function temperature(y) result(t)
   !< T(y) of the Couette flow.
   real(R8P), intent(in) :: y !< Distance from the static wall.
   real(R8P)             :: t !< Temperature.

   t = T0 + (T1 - T0) * y / L + MU * U**2 / (2._R8P * KAPPA * L**2) * y * (L - y)
   endfunction temperature

   subroutine exact_at(y, q)
   !< The exact primitive state in the wall's frame at y (x^ = -y): (rho, u^ = -v = 0, v^ = u, w^ = 0, T).
   real(R8P), intent(in)  :: y    !< Distance from the static wall (negative in the solid).
   real(R8P), intent(out) :: q(5) !< State.

   q(5) = temperature(y)
   q(1) = P0 / (RGAS * q(5))
   q(2) = 0._R8P ; q(3) = U * y / L ; q(4) = 0._R8P
   endsubroutine exact_at

   subroutine exact_wall(q, g, hs)
   !< The exact value, gradient and second derivatives at the static wall in the wall's frame (d/dx^ = -d/dy, no
   !< dependence on y^ = x and z^ = z).
   real(R8P), intent(out) :: q(5), g(5,3), hs(5,6) !< Value, gradient, second derivatives.
   real(R8P)              :: t, ty, tyy            !< T and its y derivatives at the wall.

   call exact_at(0._R8P, q)
   t = T0
   ty = (T1 - T0) / L + MU * U**2 / (2._R8P * KAPPA * L)
   tyy = -MU * U**2 / (KAPPA * L**2)
   g = 0._R8P ; hs = 0._R8P
   g(1,1) = P0 * ty / (RGAS * t**2)                 ! rho_x^ = -rho_y = p T_y / (R T^2)
   g(3,1) = -U / L                                  ! v^_x^ = -u_y
   g(5,1) = -ty                                     ! T_x^ = -T_y
   hs(1,HXX) = P0 * (2._R8P * ty**2 / t**3 - tyy / t**2) / RGAS
   hs(5,HXX) = tyy
   endsubroutine exact_wall

   subroutine exact_at_ad(y, q)
   !< The adiabatic case's exact state in the wall's frame at y: T = T1 + mu U^2 / (2 kappa) (1 - y^2 / L^2).
   real(R8P), intent(in)  :: y    !< Distance from the static wall.
   real(R8P), intent(out) :: q(5) !< State.

   q(5) = T1 + MU * U**2 / (2._R8P * KAPPA) * (1._R8P - (y / L)**2)
   q(1) = P0 / (RGAS * q(5))
   q(2) = 0._R8P ; q(3) = U * y / L ; q(4) = 0._R8P
   endsubroutine exact_at_ad

   subroutine exact_wall_ad(q, g, hs)
   !< The adiabatic case's exact value, gradient and second derivatives at the static wall (T_y = 0 there).
   real(R8P), intent(out) :: q(5), g(5,3), hs(5,6) !< Value, gradient, second derivatives.
   real(R8P)              :: t, tyy                !< T and its second y derivative at the wall.

   call exact_at_ad(0._R8P, q)
   t = q(5)
   tyy = -MU * U**2 / (KAPPA * L**2)
   g = 0._R8P ; hs = 0._R8P
   g(3,1) = -U / L
   hs(1,HXX) = -P0 * tyy / (RGAS * t**2) ! rho_yy = -p T_yy / (R T^2) where T_y = 0
   hs(5,HXX) = tyy
   endsubroutine exact_wall_ad

   pure function scale5() result(s)
   !< The scales of the relative errors: rho, U, U, U, T.
   real(R8P) :: s(5) !< Scales.

   s(1) = P0 / (RGAS * T0) ; s(2) = U ; s(3) = U ; s(4) = U ; s(5) = T0
   endfunction scale5

   subroutine check(cond, what)
   !< Count a failed check.
   logical,      intent(in) :: cond !< Passed.
   character(*), intent(in) :: what !< Description.

   if (cond) then
      print '(A)', '  PASS '//what
   else
      print '(A)', '  FAIL '//what
      failed = failed + 1
   endif
   endsubroutine check
endprogram test_flume_silw_ns
