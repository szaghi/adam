!< FLUME, the isothermal no-slip wall of the sharp immersed-boundary closure: the wall state and its normal derivatives
!< (#178 6.1, the library; not wired to the fill yet).
module adam_flume_silw_ns_library
!< FLUME, the isothermal no-slip wall of the sharp immersed-boundary closure: the wall state and its normal derivatives
!< (#178 6.1, the library; not wired to the fill yet).
!<
!< The inverse Lax-Wendroff treatment of an isothermal no-slip wall of Liu, Jiang, Shu, Zhang and Zhang (2023, J. Comput.
!< Phys. 473, 111752, section 3, eqs. 3.11-3.18; #64 section 4.7), generalised to three dimensions and to dimensional
!< variables: the gas p = rho R T, c^2 = gamma R T, constant viscosity mu and conductivity kappa (the paper's 1/Re and
!< gamma/(Pr Re) are mu and kappa / c_v). In the frame of the wall (x^ along the normal n into the solid, y^ = t1,
!< z^ = t2) the primitive state is U^ = (rho, u^, v^, w^, T); the ghost value at the signed distance d from the wall's
!< foot P_a along x^ is the second-degree Taylor polynomial U*(0) + d U*(1) + d^2/2 U*(2) (third order).
!<
!< - **U*(0)**: the wall's velocity and temperature; the density from the one acoustic family that reaches the wall from
!<   the fluid (eigenvalue u^ + c), l_+ . U*(0) = l_+ . U_ext with l_+ = (R T/(rho c), 1, 0, 0, R/c) frozen at the
!<   extrapolated wall state: rho* = rho_e (2 T_e - T_b + c_e (u^_e - u^_b) / R) / T_e (the paper's eq. 3.16 for R = 1;
!<   the tangential velocities do not enter the acoustic family, so three dimensions add nothing).
!< - **U*(1)**: the normal momentum equation at the wall, R (T_b rho_x^ + rho* T_x^) = -rho* Du^_b/Dt
!<   + mu (4/3 u^_x^x^ + u^_y^y^ + u^_z^z^ + 1/3 v^_x^y^ + 1/3 w^_x^z^), with the four other families (u^ + c, the
!<   entropy u^, the two shears u^) from the extrapolation, l_j . U_ilw = l_j . U_ext,x^; then the blend of Lu et al.
!<   (2016) as the paper's eq. 3.17, U*(1) = w U_ilw + (1 - w) U_ext,x^, w = c^2 h^2 / (c^2 h^2 + 9 eps^2),
!<   eps = max(4 mu/(3 rho), mu/rho, kappa/(rho c_v)): the inverse Lax-Wendroff value where convection dominates.
!< - **U*(2)**: the density extrapolated (continuity has no diffusion); the velocities and the temperature from the
!<   momentum and energy equations solved for their second normal derivatives, then each blended the other way, the
!<   paper's eq. 3.18: U_j*(2) = w_j U_ext,x^x^ + (1 - w_j) U_ilw, eps_j = (0, 4 mu/(3 rho), mu/rho, mu/rho,
!<   kappa/(rho c_v)): the inverse Lax-Wendroff value where diffusion dominates.
!<
!< The extrapolated data (`ue`, the value, `g`, the gradient, `hs`, the second derivatives, all of U^ in the wall's frame
!< at P_a) come from the cloud fit; the tangential derivatives the equations need are taken from them (the paper's choice,
!< "obtained by extrapolation"). Every routine is pure and device-callable (`!$acc routine seq`).
use :: adam_flume_silw_euler_library, only : solve5
use :: penf,                          only : I4P, R8P

implicit none
private
public :: ns_isothermal_wall
public :: ns_adiabatic_wall
public :: ns_ghost_primitive
public :: HXX, HYY, HZZ, HXY, HXZ, HYZ

integer(I4P), parameter :: HXX = 1_I4P !< Second derivative slots of `hs(:, 6)`: x^x^.
integer(I4P), parameter :: HYY = 2_I4P !< y^y^.
integer(I4P), parameter :: HZZ = 3_I4P !< z^z^.
integer(I4P), parameter :: HXY = 4_I4P !< x^y^.
integer(I4P), parameter :: HXZ = 5_I4P !< x^z^.
integer(I4P), parameter :: HYZ = 6_I4P !< y^z^.

contains
   pure subroutine ns_isothermal_wall(gamma, rgas, mu, kappa, h, ue, g, hs, ub, dubdt, tb, dtbdt, u0, u1, u2, ok)
   !< U*(0), U*(1) = dU^/dx^ and U*(2) = d^2U^/dx^^2 at an isothermal no-slip wall, primitive U^ = (rho, u^, v^, w^, T)
   !< in the wall's frame (see the module header). `ub(3)` and `dubdt(3)` are the wall's velocity and its material
   !< derivative in that frame, `tb` and `dtbdt` its temperature and the temperature's (zero for a static wall); `h` the
   !< spacing of the blend. `ok = .false.` when the extrapolated wall state or the result has no positive density or
   !< temperature, the system is singular, or mu or kappa is not positive (the second derivatives divide by them).
   !$acc routine seq
   real(R8P), intent(in)  :: gamma             !< Specific heats ratio.
   real(R8P), intent(in)  :: rgas              !< Gas constant.
   real(R8P), intent(in)  :: mu                !< Dynamic viscosity.
   real(R8P), intent(in)  :: kappa             !< Thermal conductivity.
   real(R8P), intent(in)  :: h                 !< Spacing of the blend.
   real(R8P), intent(in)  :: ue(5)             !< Extrapolated U^ at the wall.
   real(R8P), intent(in)  :: g(5,3)            !< Its extrapolated gradient (x^, y^, z^).
   real(R8P), intent(in)  :: hs(5,6)           !< Its extrapolated second derivatives (HXX .. HYZ).
   real(R8P), intent(in)  :: ub(3)             !< Wall velocity (x^, y^, z^).
   real(R8P), intent(in)  :: dubdt(3)          !< Its material derivative.
   real(R8P), intent(in)  :: tb                !< Wall temperature.
   real(R8P), intent(in)  :: dtbdt             !< Its material derivative.
   real(R8P), intent(out) :: u0(5), u1(5), u2(5) !< U*(0), U*(1), U*(2).
   logical,   intent(out) :: ok                !< The wall state is admissible.
   real(R8P)              :: cv, ce, c, rho, eps, w, ch !< c_v, sound speeds, density, diffusion, blend weight, c h.
   real(R8P)              :: el(5,5), m(5,5), r(5), uilw(5) !< Families, system, right-hand side, ILW values.
   real(R8P)              :: px, py, pz, ux, vy, wz, dv, phi !< Pressure gradient, divergence parts, dissipation.
   real(R8P)              :: epsj(5)           !< Diffusion of each variable.
   integer(I4P)           :: j                 !< Counter.

   u0 = 0._R8P ; u1 = 0._R8P ; u2 = 0._R8P
   cv = rgas / (gamma - 1._R8P)
   ok = ue(1) > 0._R8P .and. ue(5) > 0._R8P .and. tb > 0._R8P .and. mu > 0._R8P .and. kappa > 0._R8P
   if (.not.ok) return
   ! U*(0): the wall's velocity and temperature, the density from the acoustic family u^ + c (eq. 3.16)
   ce = sqrt(gamma * rgas * ue(5))
   u0(1) = ue(1) * (2._R8P * ue(5) - tb + ce * (ue(2) - ub(1)) / rgas) / ue(5)
   u0(2) = ub(1) ; u0(3) = ub(2) ; u0(4) = ub(3) ; u0(5) = tb
   ok = u0(1) > 0._R8P
   if (.not.ok) return
   rho = u0(1)
   c = sqrt(gamma * rgas * tb)
   ! the left eigenvectors of A(U^) along x^ frozen at the extrapolated state: l_- (the family set by the wall), l_+,
   ! the entropy family and the two shears; rows of el, the first one replaced by the normal momentum equation
   call primitive_families(gamma, rgas, ue, ce, el)
   ! U*(1), the inverse Lax-Wendroff part: normal momentum, R (T_b rho_x + rho* T_x) = -rho* Du_b/Dt + mu (...)
   m = 0._R8P
   m(1,1) = rgas * tb ; m(1,5) = rgas * rho
   r(1) = -rho * dubdt(1) + mu * (4._R8P / 3._R8P * hs(2,HXX) + hs(2,HYY) + hs(2,HZZ) + (hs(3,HXY) + hs(4,HXZ)) / 3._R8P)
   do j=2, 5
      m(j,:) = el(j,:)
      r(j) = el(j,1) * g(1,1) + el(j,2) * g(2,1) + el(j,3) * g(3,1) + el(j,4) * g(4,1) + el(j,5) * g(5,1)
   enddo
   call solve5(m, r, uilw, ok)
   if (.not.ok) return
   ! the blend (eq. 3.17): the inverse Lax-Wendroff value where convection dominates
   eps = max(4._R8P * mu / (3._R8P * rho), mu / rho, kappa / (rho * cv))
   ch = (c * h)**2
   w = ch / (ch + 9._R8P * eps**2)
   u1 = w * uilw + (1._R8P - w) * g(:,1)
   ! U*(2): the momentum and energy equations for the second normal derivatives (the first ones from U*(1), the
   ! tangential ones extrapolated); the density extrapolated
   px = rgas * (tb * u1(1) + rho * u1(5))
   py = rgas * (tb * g(1,2) + rho * g(5,2))
   pz = rgas * (tb * g(1,3) + rho * g(5,3))
   uilw(1) = hs(1,HXX)
   uilw(2) = 3._R8P * rho / (4._R8P * mu) * (dubdt(1) + px / rho &
             - mu / rho * (hs(2,HYY) + hs(2,HZZ) + (hs(3,HXY) + hs(4,HXZ)) / 3._R8P))
   uilw(3) = rho / mu * (dubdt(2) + py / rho &
             - mu / rho * (4._R8P / 3._R8P * hs(3,HYY) + hs(3,HZZ) + (hs(2,HXY) + hs(4,HYZ)) / 3._R8P))
   uilw(4) = rho / mu * (dubdt(3) + pz / rho &
             - mu / rho * (hs(4,HYY) + 4._R8P / 3._R8P * hs(4,HZZ) + (hs(2,HXZ) + hs(3,HYZ)) / 3._R8P))
   ux = u1(2) ; vy = g(3,2) ; wz = g(4,3) ; dv = ux + vy + wz
   ! the viscous dissipation Phi = mu (2 (u_x^2 + v_y^2 + w_z^2) + (v_x + u_y)^2 + (w_x + u_z)^2 + (w_y + v_z)^2
   ! - 2/3 div^2), the normal derivatives from U*(1)
   phi = mu * (2._R8P * (ux**2 + vy**2 + wz**2) + (u1(3) + g(2,2))**2 + (u1(4) + g(2,3))**2 + (g(4,2) + g(3,3))**2 &
               - 2._R8P / 3._R8P * dv**2)
   uilw(5) = rho * cv / kappa * (dtbdt + (gamma - 1._R8P) * tb * dv - kappa / (rho * cv) * (hs(5,HYY) + hs(5,HZZ)) &
                                 - phi / (rho * cv))
   ! the blend (eq. 3.18): the inverse Lax-Wendroff value where diffusion dominates
   epsj(1) = 0._R8P ; epsj(2) = 4._R8P * mu / (3._R8P * rho) ; epsj(3) = mu / rho ; epsj(4) = mu / rho
   epsj(5) = kappa / (rho * cv)
   do j=1, 5
      w = ch / (ch + 9._R8P * epsj(j)**2)
      u2(j) = w * hs(j,HXX) + (1._R8P - w) * uilw(j)
   enddo
   endsubroutine ns_isothermal_wall

   pure subroutine ns_adiabatic_wall(gamma, rgas, mu, kappa, h, ue, g, hs, ub, dubdt, u0, u1, u2, ok)
   !< U*(0), U*(1), U*(2) at an adiabatic no-slip wall (#178 6.2, a derivation: no published inverse Lax-Wendroff
   !< procedure; #64 section 4.7), the isothermal wall's arguments without the wall temperature:
   !< - U*(0): the wall's velocity; rho* and T* from the acoustic family u^ + c and the entropy family (both reach the
   !<   wall from the fluid), l . (U*(0) - U_ext) = 0 frozen at the extrapolated state: rho* = rho_e (1 + (u^_e -
   !<   u^_b) / c_e), T* = T_e + (gamma - 1) T_e (u^_e - u^_b) / c_e;
   !< - U*(1): T_x^ = 0 (the boundary condition), the normal momentum equation R T* rho_x^ = -rho* Du^_b/Dt + mu (...),
   !<   the family u^ + c and the two shears from the extrapolation; blended with the extrapolation as the isothermal
   !<   wall's (eq. 3.17), T_x^ = 0 kept;
   !< - U*(2): as the isothermal wall's, but the temperature extrapolated: its energy equation needs DT/Dt at the wall,
   !<   unknown when T is free (the odd T_x^x^x^ the equation would give is beyond the second-degree polynomial).
   !$acc routine seq
   real(R8P), intent(in)  :: gamma             !< Specific heats ratio.
   real(R8P), intent(in)  :: rgas              !< Gas constant.
   real(R8P), intent(in)  :: mu                !< Dynamic viscosity.
   real(R8P), intent(in)  :: kappa             !< Thermal conductivity.
   real(R8P), intent(in)  :: h                 !< Spacing of the blend.
   real(R8P), intent(in)  :: ue(5)             !< Extrapolated U^ at the wall.
   real(R8P), intent(in)  :: g(5,3)            !< Its extrapolated gradient (x^, y^, z^).
   real(R8P), intent(in)  :: hs(5,6)           !< Its extrapolated second derivatives (HXX .. HYZ).
   real(R8P), intent(in)  :: ub(3)             !< Wall velocity (x^, y^, z^).
   real(R8P), intent(in)  :: dubdt(3)          !< Its material derivative.
   real(R8P), intent(out) :: u0(5), u1(5), u2(5) !< U*(0), U*(1), U*(2).
   logical,   intent(out) :: ok                !< The wall state is admissible.
   real(R8P)              :: cv, ce, c, rho, eps, w, ch, du !< c_v, sound speeds, density, diffusion, blend, c h, u jump.
   real(R8P)              :: el(5,5), m(5,5), r(5), uilw(5) !< Families, system, right-hand side, ILW values.
   real(R8P)              :: px, py, pz        !< Pressure gradient.
   real(R8P)              :: epsj(5)           !< Diffusion of each variable.
   integer(I4P)           :: j                 !< Counter.

   u0 = 0._R8P ; u1 = 0._R8P ; u2 = 0._R8P
   cv = rgas / (gamma - 1._R8P)
   ok = ue(1) > 0._R8P .and. ue(5) > 0._R8P .and. mu > 0._R8P .and. kappa > 0._R8P
   if (.not.ok) return
   ! U*(0): the wall's velocity; rho and T from the acoustic family u^ + c and the entropy family
   ce = sqrt(gamma * rgas * ue(5))
   du = ue(2) - ub(1)
   u0(1) = ue(1) * (1._R8P + du / ce)
   u0(2) = ub(1) ; u0(3) = ub(2) ; u0(4) = ub(3)
   u0(5) = ue(5) * (1._R8P + (gamma - 1._R8P) * du / ce)
   ok = u0(1) > 0._R8P .and. u0(5) > 0._R8P
   if (.not.ok) return
   rho = u0(1)
   c = sqrt(gamma * rgas * u0(5))
   call primitive_families(gamma, rgas, ue, ce, el)
   ! U*(1): T_x = 0; the normal momentum equation, R T* rho_x = -rho* Du_b/Dt + mu (...); the families u^ + c, v^, w^
   m = 0._R8P ; r = 0._R8P
   m(1,5) = 1._R8P ! T_x = 0
   m(2,1) = rgas * u0(5)
   r(2) = -rho * dubdt(1) + mu * (4._R8P / 3._R8P * hs(2,HXX) + hs(2,HYY) + hs(2,HZZ) + (hs(3,HXY) + hs(4,HXZ)) / 3._R8P)
   m(3,:) = el(2,:) ; m(4,:) = el(4,:) ; m(5,:) = el(5,:)
   do j=3, 5
      r(j) = m(j,1) * g(1,1) + m(j,2) * g(2,1) + m(j,3) * g(3,1) + m(j,4) * g(4,1) + m(j,5) * g(5,1)
   enddo
   call solve5(m, r, uilw, ok)
   if (.not.ok) return
   eps = max(4._R8P * mu / (3._R8P * rho), mu / rho, kappa / (rho * cv))
   ch = (c * h)**2
   w = ch / (ch + 9._R8P * eps**2)
   u1 = w * uilw + (1._R8P - w) * g(:,1)
   u1(5) = 0._R8P ! the boundary condition, exactly
   ! U*(2): the momentum equations (as the isothermal wall's); the density and the temperature extrapolated
   px = rgas * (u0(5) * u1(1) + rho * u1(5))
   py = rgas * (u0(5) * g(1,2) + rho * g(5,2))
   pz = rgas * (u0(5) * g(1,3) + rho * g(5,3))
   uilw(1) = hs(1,HXX)
   uilw(2) = 3._R8P * rho / (4._R8P * mu) * (dubdt(1) + px / rho &
             - mu / rho * (hs(2,HYY) + hs(2,HZZ) + (hs(3,HXY) + hs(4,HXZ)) / 3._R8P))
   uilw(3) = rho / mu * (dubdt(2) + py / rho &
             - mu / rho * (4._R8P / 3._R8P * hs(3,HYY) + hs(3,HZZ) + (hs(2,HXY) + hs(4,HYZ)) / 3._R8P))
   uilw(4) = rho / mu * (dubdt(3) + pz / rho &
             - mu / rho * (hs(4,HYY) + 4._R8P / 3._R8P * hs(4,HZZ) + (hs(2,HXZ) + hs(3,HYZ)) / 3._R8P))
   uilw(5) = hs(5,HXX)
   epsj(1) = 0._R8P ; epsj(2) = 4._R8P * mu / (3._R8P * rho) ; epsj(3) = mu / rho ; epsj(4) = mu / rho
   epsj(5) = 0._R8P
   do j=1, 5
      w = ch / (ch + 9._R8P * epsj(j)**2)
      u2(j) = w * hs(j,HXX) + (1._R8P - w) * uilw(j)
   enddo
   endsubroutine ns_adiabatic_wall

   pure subroutine ns_ghost_primitive(u0, u1, u2, d, ug, ok)
   !< The ghost value at the signed distance d along x^ from the wall's foot, U*(0) + d U*(1) + d^2/2 U*(2); `ok` when
   !< its density and temperature are positive (otherwise the caller takes U*(0)).
   !$acc routine seq
   real(R8P), intent(in)  :: u0(5), u1(5), u2(5) !< U*(0), U*(1), U*(2).
   real(R8P), intent(in)  :: d                   !< Signed distance (into the solid positive).
   real(R8P), intent(out) :: ug(5)               !< Ghost value.
   logical,   intent(out) :: ok                  !< Admissible.

   ug = u0 + d * u1 + 0.5_R8P * d**2 * u2
   ok = ug(1) > 0._R8P .and. ug(5) > 0._R8P
   endsubroutine ns_ghost_primitive

   pure subroutine primitive_families(gamma, rgas, u, c, el)
   !< Left eigenvectors of the primitive system U^_t + A U^_x^ along x^ (rows: u^ - c, u^ + c, the entropy u^, the shears
   !< v^ and w^), at the state u with sound speed c: l_-+ = (-+R T/(rho c), 1, 0, 0, -+R/c), l_s = (-(gamma - 1) T/rho,
   !< 0, 0, 0, 1), l_v = e_3, l_w = e_4.
   !$acc routine seq
   real(R8P), intent(in)  :: gamma   !< Specific heats ratio.
   real(R8P), intent(in)  :: rgas    !< Gas constant.
   real(R8P), intent(in)  :: u(5)    !< State (rho, u^, v^, w^, T).
   real(R8P), intent(in)  :: c       !< Sound speed.
   real(R8P), intent(out) :: el(5,5) !< Rows.

   el = 0._R8P
   el(1,1) = -rgas * u(5) / (u(1) * c) ; el(1,2) = 1._R8P ; el(1,5) = -rgas / c
   el(2,1) =  rgas * u(5) / (u(1) * c) ; el(2,2) = 1._R8P ; el(2,5) =  rgas / c
   el(3,1) = -(gamma - 1._R8P) * u(5) / u(1) ; el(3,5) = 1._R8P
   el(4,3) = 1._R8P
   el(5,4) = 1._R8P
   endsubroutine primitive_families
endmodule adam_flume_silw_ns_library
