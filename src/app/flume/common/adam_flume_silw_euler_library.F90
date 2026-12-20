!< FLUME, the Euler slip wall of the sharp immersed-boundary closure: the wall state and its normal derivative (#178 3.1).
module adam_flume_silw_euler_library
!< FLUME, the Euler slip wall of the sharp immersed-boundary closure: the wall state and its normal derivative (#178 3.1).
!<
!< The new simplified inverse Lax-Wendroff closure (Liu et al. 2024; #64 section 4.2) at a static Euler slip wall, in the
!< frame of the wall: x^ along the normal n into the solid, t1, t2 tangent, the rotated conservative state
!< U^ = (rho, m.n, m.t1, m.t2, E). At the wall u.n = 0, so the eigenvalues in x^ are (-a, 0, 0, 0, +a): the family of -a
!< runs into the fluid and needs the one boundary condition (m.n = 0); the other four (the zero-speed families and +a,
!< towards the wall) come from the fluid, through the extrapolated characteristic values V_j = l_j . U^ (the left
!< eigenvectors frozen at the extrapolated wall state).
!<
!< - **Point value** U*(0): (m.n) = 0 and l_j . U*(0) = V_j,ext, j = 2..5.
!< - **Normal derivative** U*(1) = dU^/dx^ (the only inverse Lax-Wendroff step): the normal momentum equation at a static
!<   wall, a_2(U*(0)) . U*(1) = Res_2 = -d/dt1 (m.n m.t1 / rho) - d/dt2 (m.n m.t2 / rho) (the tangential derivatives of
!<   the fitted products along the straight tangent lines: the wall curvature enters through them, kappa is never formed),
!<   with a_2 the row of the flux Jacobian of the normal momentum flux; and l_j . U*(1) = dV_j/dx^,ext, j = 2..5.
!< The caller turns dU/dx^ into the derivative along s (into the fluid): d/ds = -d/dx^.
!<
!< Every routine is pure and device-callable (`!$acc routine seq`).
use :: adam_ib_silw_library, only : hermite_fill, mr_weno_extrapolate, teno_discontinuity, SILW_EXTRAP_LINEAR, &
                                    SILW_EXTRAP_HYBRID
use :: penf,                 only : I4P, R8P

implicit none
private
public :: euler_wall_state
public :: silw_characteristic
public :: silw_euler_finish
public :: silw_linear
public :: silw_switch
public :: silw_wall_close
public :: silw_euler_ghost
public :: silw_node_accumulate
public :: wave_speed
public :: SPEED_CAP

real(R8P), parameter :: SPEED_CAP = 2._R8P !< A ghost's |u| + c is at most SPEED_CAP times the largest of its cloud.
real(R8P), parameter, public :: STEEP_RATIO = 4._R8P !< `hybrid` takes the nonlinear weights also where the density or the
                                                   !< pressure samples of a ghost point span more than this ratio
                                                   !< (issue #178 3.5, the owner's option (a): a steep near-vacuum
                                                   !< expansion is smooth to the TENO indicator, and its linear
                                                   !< extrapolation ran the Mach 3 cylinder's start to 8.5; the
                                                   !< vortex's samples span 2.5 at N 64).
public :: left_eigenvectors
public :: rotate_to_wall
public :: rotate_from_wall
public :: solve5

contains
   pure subroutine rotate_to_wall(q, n, t1, t2, u)
   !< Rotated state U^ = (rho, m.n, m.t1, m.t2, E) of the conservative q = (rho, m, E).
   !$acc routine seq
   real(R8P), intent(in)  :: q(5)              !< Conservative state.
   real(R8P), intent(in)  :: n(3), t1(3), t2(3) !< Wall frame.
   real(R8P), intent(out) :: u(5)              !< Rotated state.

   u(1) = q(1)
   u(2) = q(2) * n(1)  + q(3) * n(2)  + q(4) * n(3)
   u(3) = q(2) * t1(1) + q(3) * t1(2) + q(4) * t1(3)
   u(4) = q(2) * t2(1) + q(3) * t2(2) + q(4) * t2(3)
   u(5) = q(5)
   endsubroutine rotate_to_wall

   pure subroutine rotate_from_wall(u, n, t1, t2, q)
   !< Conservative state of the rotated U^.
   !$acc routine seq
   real(R8P), intent(in)  :: u(5)              !< Rotated state.
   real(R8P), intent(in)  :: n(3), t1(3), t2(3) !< Wall frame.
   real(R8P), intent(out) :: q(5)              !< Conservative state.

   q(1) = u(1)
   q(2) = u(2) * n(1) + u(3) * t1(1) + u(4) * t2(1)
   q(3) = u(2) * n(2) + u(3) * t1(2) + u(4) * t2(2)
   q(4) = u(2) * n(3) + u(3) * t1(3) + u(4) * t2(3)
   q(5) = u(5)
   endsubroutine rotate_from_wall

   pure subroutine left_eigenvectors(gamma, u, el, ok)
   !< Left eigenvectors of the Euler flux Jacobian along x^ at the rotated state u, rows l_1..l_5 for the eigenvalues
   !< (u_n - a, u_n, u_n, u_n, u_n + a) (FLUME's convention, adam_flume_euler_library, with d = x^, t1, t2 the axes).
   !< `ok = .false.` (and el = 0) when u has no sound speed (non-positive density or pressure).
   !$acc routine seq
   real(R8P), intent(in)  :: gamma    !< Specific heats ratio.
   real(R8P), intent(in)  :: u(5)     !< Rotated state.
   real(R8P), intent(out) :: el(5,5)  !< Rows l_k.
   logical,   intent(out) :: ok       !< u is admissible.
   real(R8P)              :: v(3), a2, a, b1, b2, p !< Velocity, sound speed, coefficients, pressure.

   el = 0._R8P
   ok = u(1) > 0._R8P
   if (.not.ok) return
   v = u(2:4) / u(1)
   p = (gamma - 1._R8P) * (u(5) - 0.5_R8P * u(1) * (v(1)**2 + v(2)**2 + v(3)**2))
   ok = p > 0._R8P
   if (.not.ok) return
   a2 = gamma * p / u(1)
   a = sqrt(a2)
   b2 = (gamma - 1._R8P) / a2
   b1 = 0.5_R8P * b2 * (v(1)**2 + v(2)**2 + v(3)**2)
   ! element by element: a variable array constructor is allocated on the device heap by flang (issue #157 lint)
   el(1,1) = 0.5_R8P * (b1 + v(1) / a) ; el(1,2) = 0.5_R8P * (-b2 * v(1) - 1._R8P / a)
   el(1,3) = -0.5_R8P * b2 * v(2)      ; el(1,4) = -0.5_R8P * b2 * v(3) ; el(1,5) = 0.5_R8P * b2
   el(2,1) = 1._R8P - b1 ; el(2,2) = b2 * v(1) ; el(2,3) = b2 * v(2) ; el(2,4) = b2 * v(3) ; el(2,5) = -b2
   el(3,1) = -v(2) ; el(3,3) = 1._R8P
   el(4,1) = -v(3) ; el(4,4) = 1._R8P
   el(5,1) = 0.5_R8P * (b1 - v(1) / a) ; el(5,2) = 0.5_R8P * (-b2 * v(1) + 1._R8P / a)
   el(5,3) = -0.5_R8P * b2 * v(2)      ; el(5,4) = -0.5_R8P * b2 * v(3) ; el(5,5) = 0.5_R8P * b2
   endsubroutine left_eigenvectors

   pure subroutine euler_wall_state(gamma, el, v_ext, dv_ext, res2, u0, u1, ok)
   !< The wall state U*(0) and its normal derivative U*(1) = dU^/dx^ of a static slip wall.
   !<
   !< `el` are the left eigenvectors frozen at the extrapolated wall state (`left_eigenvectors`), `v_ext`, `dv_ext` the
   !< extrapolated characteristic values l_j . U^ and their x^ derivatives at the wall, `res2` the right-hand side of the
   !< normal momentum equation. `ok = .false.` when a system is singular or the wall state has no positive density.
   !$acc routine seq
   real(R8P), intent(in)  :: gamma      !< Specific heats ratio.
   real(R8P), intent(in)  :: el(5,5)    !< Left eigenvectors at the extrapolated wall state.
   real(R8P), intent(in)  :: v_ext(5)   !< Extrapolated characteristic values at the wall.
   real(R8P), intent(in)  :: dv_ext(5)  !< Their derivatives along x^.
   real(R8P), intent(in)  :: res2       !< -d/dt1 (m.n m.t1/rho) - d/dt2 (m.n m.t2/rho) at the wall.
   real(R8P), intent(out) :: u0(5)      !< Wall state U*(0).
   real(R8P), intent(out) :: u1(5)      !< Normal derivative U*(1) = dU^/dx^.
   logical,   intent(out) :: ok         !< The systems were solved.
   real(R8P)              :: m(5,5), r(5), v2 !< System, right-hand side, |v|^2.

   u1 = 0._R8P
   ! U*(0): m.n = 0, then the four families that reach the wall from the fluid
   m(1,:) = 0._R8P ; m(1,2) = 1._R8P ; r(1) = 0._R8P
   m(2:5,:) = el(2:5,:) ; r(2:5) = v_ext(2:5)
   call solve5(m, r, u0, ok)
   if (.not.ok) return
   ok = u0(1) > 0._R8P
   if (.not.ok) return
   ! U*(1): the normal momentum equation at the wall (u.n = 0), a_2 = d(m_n^2/rho + p)/dU^ at U*(0)
   v2 = (u0(2)**2 + u0(3)**2 + u0(4)**2) / u0(1)**2
   m(1,1) = 0.5_R8P * (gamma - 1._R8P) * v2 - (u0(2) / u0(1))**2
   m(1,2) = 2._R8P * u0(2) / u0(1) - (gamma - 1._R8P) * u0(2) / u0(1)
   m(1,3) = -(gamma - 1._R8P) * u0(3) / u0(1)
   m(1,4) = -(gamma - 1._R8P) * u0(4) / u0(1)
   m(1,5) = gamma - 1._R8P
   r(1) = res2
   m(2:5,:) = el(2:5,:) ; r(2:5) = dv_ext(2:5)
   call solve5(m, r, u1, ok)
   endsubroutine euler_wall_state

   pure subroutine silw_euler_ghost(gamma, n, t1, t2, h, a, d, m, qn, w, mode, qg, theta, ok, switched)
   !< The ghost value of one ghost point of a static slip wall (issue #178 3.1; #64 sections 4.2-4.5), from its cloud.
   !<
   !< `qn(5, m)` are the conservative states of the m cloud nodes, `w(11, m)` their weights (the functionals of
   !< `adam_ib_points_object`: P_0..P_4, Q0, d/dt1, d/dt2, A_1..A_3), `h` the spacing of the extrapolation samples, `a` the
   !< auxiliary spacing alpha delta, `d` the ghost point's distance from the wall. In the wall frame:
   !< 1. the samples U^(P_j), the degree-0 value, the auxiliary values, the tangential derivatives of m.n m.t / rho;
   !< 2. the extrapolated wall state (MR-WENO per component), the left eigenvectors frozen there, the characteristic
   !<    samples and their MR-WENO value and slope at the wall; the weights per `mode`: SILW_EXTRAP_LINEAR the linear
   !<    ones, SILW_EXTRAP_MR_WENO the nonlinear ones, SILW_EXTRAP_HYBRID the linear ones unless the TENO discontinuity
   !<    indicator flags the samples of density or total energy (`switched`), then the nonlinear ones (issue #178 3.5,
   !<    D11: the linear weights are 5th order on smooth walls but blow up at a bow shock, the nonlinear ones are first
   !<    order on smooth walls with strong gradients);
   !< 3. the wall state U*(0) and its normal derivative from the slip condition and the normal momentum equation;
   !< 4. per component the degree-4 Hermite polynomial through U*(0), dU/ds(0) and the auxiliary values, at s = -d; a
   !<    convex blend towards U*(0) (`theta`, 1 when not needed) where density or pressure would fall below 0.1 of the
   !<    wall's, or the wave speed |u| + c rise above SPEED_CAP times the largest of the cloud (issue #178 R-4: the limiter's
   !<    Lax-Friedrichs backbone beside a ghost reads its speed, which the fluid's time step does not count; at the Mach 3
   !<    cylinder's rear wall the extrapolated density fell to 1e-6 at finite pressure, |u| + c 20x the flow's); rotated
   !<    back. Where U*(0) itself is faster than the bound, the ghost is the cloud mean with m.n = 0 (`ok = .false.`).
   !< `ok = .false.`: the extrapolated wall state is inadmissible, the ghost value is the degree-0 state with m.n = 0; where
   !< that one is inadmissible too (a degree-4 fit across a shock), the mean of the cloud's states with m.n = 0 (a convex
   !< combination of fluid states: zeroing m.n at a fixed energy only raises the pressure). A non-finite Hermite value
   !< takes the wall state U*(0) (issue #178 3.3: the Mach 3 cylinder went non-finite at t 0.71 without these guards).
   !<
   !< The two parts are `silw_node_accumulate` (one cloud node's contribution to the samples, called per node in the
   !< cloud's order) and `silw_euler_finish` (the rest, from the accumulated sums): the device fill (#178 4.1) accumulates
   !< straight from the field and the gathered buffer, with no per-thread copy of the cloud.
   !$acc routine seq
   real(R8P),    intent(in)  :: gamma              !< Specific heats ratio.
   real(R8P),    intent(in)  :: n(3), t1(3), t2(3) !< Wall frame (n into the solid).
   real(R8P),    intent(in)  :: h                  !< Spacing of the samples P_j.
   real(R8P),    intent(in)  :: a                  !< Auxiliary spacing alpha delta.
   real(R8P),    intent(in)  :: d                  !< Distance of the ghost point from the wall.
   integer(I4P), intent(in)  :: m                  !< Cloud nodes.
   real(R8P),    intent(in)  :: qn(5,m)            !< Cloud states (conservative).
   real(R8P),    intent(in)  :: w(11,m)            !< Cloud weights.
   integer(I4P), intent(in)  :: mode               !< Extrapolation weights: SILW_EXTRAP_{LINEAR,MR_WENO,HYBRID}.
   real(R8P),    intent(out) :: qg(5)              !< Ghost state (conservative).
   real(R8P),    intent(out) :: theta              !< Positivity blend factor.
   logical,      intent(out) :: ok                 !< The closure applied (not the fallback).
   logical,      intent(out) :: switched           !< `mode` hybrid and the indicator fired: the nonlinear weights.
   real(R8P)                 :: s(5,0:4), u_q0(5), ua(5,3), dt1, dt2 !< Samples, degree-0, auxiliary values, derivatives.
   real(R8P)                 :: ubar(5)            !< Sum of the cloud's rotated states.
   real(R8P)                 :: s_cap              !< Largest wave speed of the cloud.
   integer(I4P)              :: c                  !< Counter.

   s = 0._R8P ; u_q0 = 0._R8P ; ua = 0._R8P ; dt1 = 0._R8P ; dt2 = 0._R8P ; ubar = 0._R8P ; s_cap = 0._R8P
   do c=1, m
      call silw_node_accumulate(gamma=gamma, n=n, t1=t1, t2=t2, qn=qn(:,c), w=w(:,c), s=s, u_q0=u_q0, ua=ua, dt1=dt1, &
                                dt2=dt2, ubar=ubar, s_cap=s_cap)
   enddo
   call silw_euler_finish(gamma=gamma, n=n, t1=t1, t2=t2, h=h, a=a, d=d, m=m, s=s, u_q0=u_q0, ua=ua, dt1=dt1, dt2=dt2, &
                          ubar=ubar, s_cap=s_cap, mode=mode, qg=qg, theta=theta, ok=ok, switched=switched)
   endsubroutine silw_euler_ghost

   pure subroutine silw_node_accumulate(gamma, n, t1, t2, qn, w, s, u_q0, ua, dt1, dt2, ubar, s_cap)
   !< Add one cloud node to the sums of `silw_euler_ghost` (issue #178 4.1): its state rotated to the wall frame, weighted
   !< by its 11 functionals, into the samples P_0..P_4, the degree-0 value, the auxiliary values and the tangential
   !< derivatives; into the sum of the rotated states and the largest wave speed. The sums start at zero; the nodes are
   !< added in the cloud's order (the CPU's result bit for bit).
   !$acc routine seq
   real(R8P), intent(in)    :: gamma              !< Specific heats ratio.
   real(R8P), intent(in)    :: n(3), t1(3), t2(3) !< Wall frame (n into the solid).
   real(R8P), intent(in)    :: qn(5)              !< The node's state (conservative).
   real(R8P), intent(in)    :: w(11)              !< The node's weights.
   real(R8P), intent(inout) :: s(5,0:4)           !< Samples U^(P_j).
   real(R8P), intent(inout) :: u_q0(5)            !< Degree-0 value.
   real(R8P), intent(inout) :: ua(5,3)            !< Auxiliary values.
   real(R8P), intent(inout) :: dt1, dt2           !< Tangential derivatives of m.n m.t / rho.
   real(R8P), intent(inout) :: ubar(5)            !< Sum of the rotated states.
   real(R8P), intent(inout) :: s_cap              !< Largest wave speed.
   real(R8P)                :: un(5)              !< Rotated state.
   integer(I4P)             :: j                  !< Counter.

   call rotate_to_wall(q=qn, n=n, t1=t1, t2=t2, u=un)
   ubar = ubar + un
   s_cap = max(s_cap, wave_speed(gamma, un))
   do j=0, 4
      s(:,j) = s(:,j) + w(1+j) * un
   enddo
   u_q0 = u_q0 + w(6) * un
   do j=1, 3
      ua(:,j) = ua(:,j) + w(8+j) * un
   enddo
   dt1 = dt1 + w(7) * un(2) * un(3) / un(1)
   dt2 = dt2 + w(8) * un(2) * un(4) / un(1)
   endsubroutine silw_node_accumulate

   pure subroutine silw_euler_finish(gamma, n, t1, t2, h, a, d, m, s, u_q0, ua, dt1, dt2, ubar, s_cap, mode, qg, theta, ok, &
                                     switched)
   !< The ghost value of `silw_euler_ghost` from the sums of its cloud (`silw_node_accumulate`; issue #178 4.1).
   !$acc routine seq
   real(R8P),    intent(in)  :: gamma              !< Specific heats ratio.
   real(R8P),    intent(in)  :: n(3), t1(3), t2(3) !< Wall frame (n into the solid).
   real(R8P),    intent(in)  :: h                  !< Spacing of the samples P_j.
   real(R8P),    intent(in)  :: a                  !< Auxiliary spacing alpha delta.
   real(R8P),    intent(in)  :: d                  !< Distance of the ghost point from the wall.
   integer(I4P), intent(in)  :: m                  !< Cloud nodes.
   real(R8P),    intent(in)  :: s(5,0:4)           !< Samples U^(P_j).
   real(R8P),    intent(in)  :: u_q0(5)            !< Degree-0 value.
   real(R8P),    intent(in)  :: ua(5,3)            !< Auxiliary values.
   real(R8P),    intent(in)  :: dt1, dt2           !< Tangential derivatives of m.n m.t / rho.
   real(R8P),    intent(in)  :: ubar(5)            !< Sum of the cloud's rotated states.
   real(R8P),    intent(in)  :: s_cap              !< Largest wave speed of the cloud.
   integer(I4P), intent(in)  :: mode               !< Extrapolation weights: SILW_EXTRAP_{LINEAR,MR_WENO,HYBRID}.
   real(R8P),    intent(out) :: qg(5)              !< Ghost state (conservative).
   real(R8P),    intent(out) :: theta              !< Positivity blend factor.
   logical,      intent(out) :: ok                 !< The closure applied (not the fallback).
   logical,      intent(out) :: switched           !< `mode` hybrid and the indicator fired: the nonlinear weights.
   real(R8P)                 :: u_ext(5), slope, el(5,5), elk(5), v_ext(5), dv_ext(5) !< Wall extrapolations, rows.
   logical                   :: linear             !< The linear weights for this ghost point.
   real(R8P)                 :: vk(0:4)            !< Contiguous copy of a row of s: the callee's explicit-shape dummy took
                                                   !< the strided row through a copy-in temporary (local memory in device
                                                   !< code).
   integer(I4P)              :: k                  !< Counter.

   ! the device fill runs these parts in separate kernels, a component per thread (#178 night i178-finish-ncu)
   switched = silw_switch(gamma=gamma, s=s, mode=mode)
   linear = silw_linear(mode=mode, switched=switched)
   do k=1, 5
      vk = s(k,:)
      call mr_weno_extrapolate(v=vk, q0=u_q0(k), value=u_ext(k), slope=slope, linear=linear)
   enddo
   call left_eigenvectors(gamma=gamma, u=u_ext, el=el, ok=ok)
   if (ok) then
      do k=1, 5
         elk = el(k,:)
         call silw_characteristic(elk=elk, s=s, u_q0=u_q0, h=h, linear=linear, v_ext=v_ext(k), dv_ext=dv_ext(k))
      enddo
   endif
   call silw_wall_close(gamma=gamma, n=n, t1=t1, t2=t2, a=a, d=d, m=m, el=el, v_ext=v_ext, dv_ext=dv_ext, u_q0=u_q0, &
                        ua=ua, dt1=dt1, dt2=dt2, ubar=ubar, s_cap=s_cap, qg=qg, theta=theta, ok=ok)
   endsubroutine silw_euler_finish

   pure function silw_switch(gamma, s, mode) result(switched)
   !< `mode` hybrid and the samples of the density or the total energy flagged by the TENO indicator, or steep
   !< (`steep`): the ghost point takes the nonlinear weights (`silw_euler_finish`).
   !$acc routine seq
   real(R8P),    intent(in) :: gamma    !< Specific heats ratio.
   real(R8P),    intent(in) :: s(5,0:4) !< Samples U^(P_j).
   integer(I4P), intent(in) :: mode     !< Extrapolation weights: SILW_EXTRAP_{LINEAR,MR_WENO,HYBRID}.
   logical                  :: switched !< The indicator fired.
   real(R8P)                :: vk(0:4)  !< Contiguous copy of a row of s.

   switched = .false.
   if (mode == SILW_EXTRAP_HYBRID) then
      vk = s(1,:)
      switched = teno_discontinuity(vk)
      vk = s(5,:)
      switched = switched .or. teno_discontinuity(vk)
      switched = switched .or. steep(gamma, s)
   endif
   endfunction silw_switch

   pure function silw_linear(mode, switched) result(linear)
   !< The ghost point takes the linear extrapolation weights.
   !$acc routine seq
   integer(I4P), intent(in) :: mode     !< Extrapolation weights: SILW_EXTRAP_{LINEAR,MR_WENO,HYBRID}.
   logical,      intent(in) :: switched !< `silw_switch`.
   logical                  :: linear   !< The linear weights.

   linear = mode == SILW_EXTRAP_LINEAR .or. (mode == SILW_EXTRAP_HYBRID .and. .not.switched)
   endfunction silw_linear

   pure subroutine silw_characteristic(elk, s, u_q0, h, linear, v_ext, dv_ext)
   !< One characteristic value at the wall and its x^ derivative (x^ = -s, sigma = s / h): the samples projected on the
   !< left eigenvector `elk` (a row of `left_eigenvectors` at the extrapolated wall state), extrapolated.
   !$acc routine seq
   real(R8P), intent(in)  :: elk(5)    !< Left eigenvector.
   real(R8P), intent(in)  :: s(5,0:4)  !< Samples U^(P_j).
   real(R8P), intent(in)  :: u_q0(5)   !< Degree-0 value.
   real(R8P), intent(in)  :: h         !< Spacing of the samples P_j.
   logical,   intent(in)  :: linear    !< The linear weights.
   real(R8P), intent(out) :: v_ext     !< Characteristic value at the wall.
   real(R8P), intent(out) :: dv_ext    !< Its derivative along x^.
   real(R8P)              :: vs(0:4), vq0, slope !< Projected samples, degree-0 value, slope.
   integer(I4P)           :: j         !< Counter.

   do j=0, 4
      vs(j) = dot_product(elk, s(:,j))
   enddo
   vq0 = dot_product(elk, u_q0)
   call mr_weno_extrapolate(v=vs, q0=vq0, value=v_ext, slope=slope, linear=linear)
   dv_ext = -slope / h
   endsubroutine silw_characteristic

   pure subroutine silw_wall_close(gamma, n, t1, t2, a, d, m, el, v_ext, dv_ext, u_q0, ua, dt1, dt2, ubar, s_cap, qg, &
                                   theta, ok)
   !< The ghost value of `silw_euler_finish` from the characteristic values at the wall: the wall state and its normal
   !< derivative (`euler_wall_state`), the Hermite fill with its positivity and wave-speed blend, the fallbacks. `ok` on
   !< entry: the left eigenvectors `el` exist (`left_eigenvectors`), `v_ext`, `dv_ext` are set; on exit: the closure
   !< applied (not the fallback).
   !$acc routine seq
   real(R8P),    intent(in)    :: gamma              !< Specific heats ratio.
   real(R8P),    intent(in)    :: n(3), t1(3), t2(3) !< Wall frame (n into the solid).
   real(R8P),    intent(in)    :: a                  !< Auxiliary spacing alpha delta.
   real(R8P),    intent(in)    :: d                  !< Distance of the ghost point from the wall.
   integer(I4P), intent(in)    :: m                  !< Cloud nodes.
   real(R8P),    intent(in)    :: el(5,5)            !< Left eigenvectors at the extrapolated wall state.
   real(R8P),    intent(in)    :: v_ext(5)           !< Characteristic values at the wall.
   real(R8P),    intent(in)    :: dv_ext(5)          !< Their derivatives along x^.
   real(R8P),    intent(in)    :: u_q0(5)            !< Degree-0 value.
   real(R8P),    intent(in)    :: ua(5,3)            !< Auxiliary values.
   real(R8P),    intent(in)    :: dt1, dt2           !< Tangential derivatives of m.n m.t / rho.
   real(R8P),    intent(in)    :: ubar(5)            !< Sum of the cloud's rotated states.
   real(R8P),    intent(in)    :: s_cap              !< Largest wave speed of the cloud.
   real(R8P),    intent(out)   :: qg(5)              !< Ghost state (conservative).
   real(R8P),    intent(out)   :: theta              !< Positivity blend factor.
   logical,      intent(inout) :: ok                 !< In: the eigenvectors exist; out: the closure applied.
   real(R8P)                   :: u0(5), u1(5), ug(5), qb(5), gm1, p_wall
   real(R8P)                   :: cap                !< Bound of the ghost's wave speed.
   real(R8P)                   :: qak(3)             !< Contiguous copy of a row of ua (see `silw_euler_finish`).
   integer(I4P)                :: k, it              !< Counters.

   gm1 = gamma - 1._R8P
   if (ok) call euler_wall_state(gamma=gamma, el=el, v_ext=v_ext, dv_ext=dv_ext, res2=-(dt1 + dt2), u0=u0, u1=u1, ok=ok)
   cap = SPEED_CAP * s_cap
   if (ok) then
      p_wall = gm1 * (u0(5) - 0.5_R8P * (u0(2)**2 + u0(3)**2 + u0(4)**2) / u0(1))
      ok = p_wall > 0._R8P
   endif
   if (ok) ok = wave_speed(gamma, u0) <= cap ! a wall state faster than the bound: the fallback (#178 R-4)
   theta = 1._R8P
   if (.not.ok) then
      ug = u_q0 ; ug(2) = 0._R8P
      p_wall = -1._R8P ! the pressure of the degree-0 state (no internal procedure: device code)
      if (ug(1) > 0._R8P) p_wall = gm1 * (ug(5) - 0.5_R8P * (ug(3)**2 + ug(4)**2) / ug(1))
      if (p_wall > 0._R8P) then ! the degree-0 state faster than the bound: the cloud mean too (#178 R-4)
         if (wave_speed(gamma, ug) > cap) p_wall = -1._R8P
      endif
      if (.not.(p_wall > 0._R8P)) then
         ug = ubar / real(max(m, 1_I4P), R8P) ; ug(2) = 0._R8P
      endif
   else
      do k=1, 5 ! d/ds = -d/dx^
         qak = ua(k,:)
         ug(k) = hermite_fill(q0=u0(k), q1=-u1(k), qa=qak, a=a, d=d)
      enddo
      if (ug(1) < 0.1_R8P * u0(1)) theta = min(theta, 0.9_R8P * u0(1) / (u0(1) - ug(1)))
      do it=1, 40
         qb = theta * ug + (1._R8P - theta) * u0
         if (gm1 * (qb(5) - 0.5_R8P * (qb(2)**2 + qb(3)**2 + qb(4)**2) / qb(1)) >= 0.1_R8P * p_wall) then
            if (wave_speed(gamma, qb) <= cap) exit
         endif
         theta = 0.5_R8P * theta
      enddo
      if (it > 40) theta = 0._R8P
      ug = theta * ug + (1._R8P - theta) * u0
      if (.not.all(ug == ug)) then ! a non-finite Hermite value (0 * NaN is NaN): the wall state
         theta = 0._R8P ; ug = u0
      endif
   endif
   call rotate_from_wall(u=ug, n=n, t1=t1, t2=t2, q=qg)
   endsubroutine silw_wall_close

   pure function steep(gamma, s) result(yes)
   !< The density or the pressure of the five samples s(:, 0:4) (rotated conservative states) spans more than
   !< STEEP_RATIO, or a sample is not admissible (issue #178 3.5): a steep expansion towards vacuum, where the linear
   !< extrapolation is not safe though the TENO indicator calls the data smooth.
   !$acc routine seq
   real(R8P), intent(in) :: gamma  !< Specific heats ratio.
   real(R8P), intent(in) :: s(5,0:4) !< Samples.
   logical               :: yes    !< Steep.
   real(R8P)             :: rmin, rmax, pmin, pmax, p !< Extrema, pressure.
   integer(I4P)          :: j      !< Counter.

   yes = .false.
   rmin = huge(1._R8P) ; rmax = -huge(1._R8P) ; pmin = huge(1._R8P) ; pmax = -huge(1._R8P)
   do j=0, 4
      p = (gamma - 1._R8P) * (s(5,j) - 0.5_R8P * (s(2,j)**2 + s(3,j)**2 + s(4,j)**2) / s(1,j))
      if (.not.(s(1,j) > 0._R8P .and. p > 0._R8P)) then
         yes = .true. ; return
      endif
      rmin = min(rmin, s(1,j)) ; rmax = max(rmax, s(1,j)) ; pmin = min(pmin, p) ; pmax = max(pmax, p)
   enddo
   yes = rmax > STEEP_RATIO * rmin .or. pmax > STEEP_RATIO * pmin
   endfunction steep

   pure function wave_speed(gamma, q) result(s)
   !< The largest wave speed |u| + c of a conservative (or rotated) state; |u| alone when the pressure is not positive.
   !$acc routine seq
   real(R8P), intent(in) :: gamma !< Specific heats ratio.
   real(R8P), intent(in) :: q(5)  !< State (rho, m, E), any frame.
   real(R8P)             :: s     !< |u| + c.
   real(R8P)             :: m2, p !< |m|^2, pressure.

   m2 = q(2)**2 + q(3)**2 + q(4)**2
   p = (gamma - 1._R8P) * (q(5) - 0.5_R8P * m2 / q(1))
   s = sqrt(m2) / q(1) + sqrt(max(gamma * p / q(1), 0._R8P))
   endfunction wave_speed

   pure subroutine solve5(a, b, x, ok)
   !< Solve the 5 x 5 system a x = b by Gaussian elimination with partial pivoting; ok = .false. on a zero pivot.
   !$acc routine seq
   real(R8P), intent(in)  :: a(5,5) !< Matrix.
   real(R8P), intent(in)  :: b(5)   !< Right-hand side.
   real(R8P), intent(out) :: x(5)   !< Solution.
   logical,   intent(out) :: ok     !< Solved.
   real(R8P)              :: m(5,6), f, row(6) !< Augmented matrix, factor, swap row.
   integer(I4P)           :: i, j, k, piv      !< Counters, pivot row.

   m(:,1:5) = a
   m(:,6) = b
   ok = .true.
   do k=1, 5
      piv = k
      do i=k+1, 5
         if (abs(m(i,k)) > abs(m(piv,k))) piv = i
      enddo
      if (.not.(abs(m(piv,k)) > 0._R8P)) then
         ok = .false.
         x = 0._R8P
         return
      endif
      if (piv /= k) then
         row = m(k,:) ; m(k,:) = m(piv,:) ; m(piv,:) = row
      endif
      do i=k+1, 5
         f = m(i,k) / m(k,k)
         do j=k, 6
            m(i,j) = m(i,j) - f * m(k,j)
         enddo
      enddo
   enddo
   do k=5, 1, -1
      x(k) = m(k,6)
      do j=k+1, 5
         x(k) = x(k) - m(k,j) * x(j)
      enddo
      x(k) = x(k) / m(k,k)
   enddo
   endsubroutine solve5
endmodule adam_flume_silw_euler_library
