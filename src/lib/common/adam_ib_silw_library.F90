!< ADAM, the one-dimensional pieces of the sharp immersed-boundary closure along the wall normal (issue #178, phase 3).
module adam_ib_silw_library
!< ADAM, the one-dimensional pieces of the sharp immersed-boundary closure along the wall normal (issue #178, phase 3).
!<
!< The new simplified inverse Lax-Wendroff closure (SILW, Liu, Li, Cheng, Jiang, Shu, Zhang 2024; #64 section 4.2) fills a
!< ghost point along the wall normal through its foot point P_a. With s the distance from P_a into the fluid (s = 0 on the
!< wall, s < 0 in the solid), the ghost value at s = -d is q(-d), q the degree-4 polynomial with
!< - q(0) and q'(0) from the wall (the boundary condition and the ILW normal derivative: k_d = 2 PDE-derived terms);
!< - q(s_k) = the interior polynomial's value at the auxiliary points s_k = k a, a = alpha delta, k = 1, 2, 3
!<   (Liu et al. 2024, Algorithm 2: interpolation to the auxiliary points, then extrapolation through them).
!< Everything here is pure, device-callable and free of lengths: the polynomial is written in sigma = s / a.
use :: penf, only : I4P, R8P
use :: seth, only : seth_sensor_teno_5, SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_1D

implicit none
private
public :: hermite_fill
public :: mr_weno_extrapolate
public :: teno_discontinuity
public :: SILW_EXTRAP_LINEAR, SILW_EXTRAP_MR_WENO, SILW_EXTRAP_HYBRID

integer(I4P), parameter :: SILW_EXTRAP_LINEAR  = 1_I4P !< The linear weights everywhere (the degree-4 interpolant).
integer(I4P), parameter :: SILW_EXTRAP_MR_WENO = 2_I4P !< The MR-WENO weights of Lu et al. 2021 everywhere.
integer(I4P), parameter :: SILW_EXTRAP_HYBRID  = 3_I4P !< The linear weights unless `teno_discontinuity` flags the
                                                       !< samples of the ghost point, then the MR-WENO ones (#178 3.5).

real(R8P), parameter :: MR_D(0:4) = [1._R8P/15._R8P, 2._R8P/15._R8P, 1._R8P/5._R8P, 4._R8P/15._R8P, 1._R8P/3._R8P] !< Linear
                                                                                                             !< weights.
real(R8P), parameter :: MR_C0  = 0.1_R8P  !< beta_0 = MR_C0 beta_1 (Lu et al. 2021).
real(R8P), parameter :: MR_EPS = 1.e-4_R8P !< Regularisation of the nonlinear weights, on data scaled to unit size.

contains
   pure function hermite_fill(q0, q1, qa, a, d) result(qg)
   !< The ghost value q(-d) of the degree-4 polynomial with q(0) = q0, q'(0) = q1 and q(k a) = qa(k), k = 1, 2, 3.
   !<
   !< In sigma = s / a: q = q0 + q1 a sigma + c2 sigma^2 + c3 sigma^3 + c4 sigma^4, the c_m from the 3 x 3 system
   !< sum_m c_m k^m = r_k = qa(k) - q0 - q1 a k (m = 2, 3, 4), whose matrix [k^m] has the exact inverse
   !< [[3, -3/4, 1/9], [-5/2, 1, -1/6], [1/2, -1/4, 1/18]].
   !$acc routine seq
   real(R8P), intent(in) :: q0    !< Value on the wall.
   real(R8P), intent(in) :: q1    !< Normal derivative on the wall (d/ds, s into the fluid).
   real(R8P), intent(in) :: qa(3) !< Values at the auxiliary points s = a, 2a, 3a.
   real(R8P), intent(in) :: a     !< Auxiliary spacing alpha delta.
   real(R8P), intent(in) :: d     !< Distance of the ghost point from the wall (into the solid).
   real(R8P)             :: qg    !< Ghost value q(-d).
   real(R8P)             :: r(3), c2, c3, c4, sg !< Right-hand side, coefficients, ghost sigma.

   r(1) = qa(1) - q0 - q1 * a
   r(2) = qa(2) - q0 - 2._R8P * q1 * a
   r(3) = qa(3) - q0 - 3._R8P * q1 * a
   c2 = 3._R8P * r(1) - 0.75_R8P * r(2) + r(3) / 9._R8P
   c3 = -2.5_R8P * r(1) + r(2) - r(3) / 6._R8P
   c4 = 0.5_R8P * r(1) - 0.25_R8P * r(2) + r(3) / 18._R8P
   sg = -d / a
   qg = q0 + q1 * a * sg + sg * sg * (c2 + sg * (c3 + sg * c4))
   endfunction hermite_fill

   pure subroutine mr_weno_extrapolate(v, q0, value, slope, linear)
   !< The multi-resolution WENO extrapolation of Lu, Shu, Tan, Zhang 2021 (eqs. 2.11-2.15) to the wall, in the unit
   !< variable sigma = s / h: `v(k)` is the value at sigma = k (k = 0..4, sigma = 0 the wall, the interior along the
   !< normal), `q0` the degree-0 value (the mean of the nearest fluid cells). Returns p(0) and dp/dsigma(0) of
   !< p = sum_r omega_r p_r, the hierarchy p_0 = q0, p_r = (sum_{m<=r} d_m q_r - sum_{m<r} d_m p_m) / d_r, q_r the
   !< interpolant through sigma = 0..r (r >= 1). Smooth data: the linear weights, p = q_4 (p(0) = v(0), the slope 4th
   !< order); a jump in the stencil: omega_0 -> 1, p -> q0.
   !<
   !< Unlike the paper the smoothness indicators, distances and tau are evaluated on the data divided by their largest
   !< magnitude (and in the unit variable): the weights do not change when the data or the spacing are scaled (#49;
   !< the published epsilon is absolute, issue #178 night log). Checked against
   !< src/tests/flume/unit/silw/mr_weno_extrap.py (norm "reference" on the scaled data). `linear`: the linear weights
   !< (p = q_4 exactly): the published nonlinear weights pick the degree-0 member on smooth walls with strong gradients
   !< (the supersonic vortex up to 256 cells per side: the ghost values first order; linear: order 5.2,
   !< test_flume_silw_euler).
   !$acc routine seq
   real(R8P), intent(in)  :: v(0:4) !< Values at sigma = 0..4.
   real(R8P), intent(in)  :: q0     !< Degree-0 value.
   real(R8P), intent(out) :: value  !< p(0).
   real(R8P), intent(out) :: slope  !< dp/dsigma at 0.
   logical,   intent(in)  :: linear !< The linear weights (p = q_4, the degree-4 interpolant), no smoothness test.
   real(R8P)              :: q(0:4,0:4), p(0:4,0:4) !< Coefficients (power, polynomial) of q_r, p_r.
   real(R8P)              :: beta(0:4), dist(4), tau, alpha(0:4), w(0:4), sc, vs(0:4), q0s, acc(0:4), dq(0:4), dsum
   real(R8P)              :: cr(0:4) !< An interpolant's or a derivative's coefficients: every array argument and result
                                     !< is a local array (array-valued function results, an argument that is also the
                                     !< result's target and an array expression as an argument were device heap
                                     !< temporaries under nvfortran 26.9 for the A30, malloc and free per call: #178
                                     !< night i178-finish-ncu, Nsight Compute).
   integer(I4P)           :: r, m, l, k !< Counters.

   sc = max(abs(q0), maxval(abs(v)))
   if (.not.(sc > 0._R8P)) then
      value = 0._R8P ; slope = 0._R8P
      return
   endif
   vs = v / sc ; q0s = q0 / sc
   if (linear) then ! p(0) and p'(0) only: the same operations on the two coefficients they read (bit for bit)
      call linear_extrapolate(vs=vs, q0s=q0s, value=value, slope=slope)
      value = sc * value
      slope = sc * slope
      return
   endif
   ! interpolants q_r through sigma = 0..r of vs, monomial coefficients
   q = 0._R8P
   q(0,0) = q0s
   do r=1, 4
      call interpolant(f=vs, deg=r, c=cr)
      q(:,r) = cr
   enddo
   ! hierarchy p_r
   p(:,0) = q(:,0)
   dsum = MR_D(0)
   do r=1, 4
      dsum = dsum + MR_D(r)
      acc = dsum * q(:,r)
      do m=0, r-1
         acc = acc - MR_D(m) * p(:,m)
      enddo
      p(:,r) = acc / MR_D(r)
   enddo
   ! smoothness indicators of q_r on (-1, 1)
   beta = 0._R8P
   do r=1, 4
      dq = q(:,r)
      do l=1, r
         call derivative(c=dq, dc=cr)
         dq = cr
         beta(r) = beta(r) + integral_square(dq, r - l)
      enddo
   enddo
   beta(0) = MR_C0 * beta(1)
   do l=1, 4
      dq = q(:,0) - q(:,l)
      dist(l) = sqrt(integral_square(dq, l))
   enddo
   tau = 0._R8P
   do l=1, 3
      tau = max(tau, abs(beta(l) - beta(4)))
   enddo
   tau = tau + maxval(dist)**3
   do k=0, 4
      alpha(k) = MR_D(k) * (1._R8P + (tau / (MR_EPS + beta(k)))**4)
   enddo
   w = alpha / sum(alpha)
   acc = 0._R8P
   do k=0, 4
      acc = acc + w(k) * p(:,k)
   enddo
   value = sc * acc(0)
   slope = sc * acc(1)
   endsubroutine mr_weno_extrapolate

   pure subroutine linear_extrapolate(vs, q0s, value, slope)
   !< `mr_weno_extrapolate` with the linear weights (the published weights are pre-asymptotic on strong smooth gradients,
   !< issue #178 3.1), on the scaled data: p = sum_r d_r p_r = q_4. The coefficients 0 and 1 of every q_r, p_r and of
   !< their sum depend on no other coefficient (the Newton basis grows from the lower powers), so only those two are
   !< formed, by the operations of the full hierarchy in its order: the result is the full hierarchy's bit for bit
   !< (test_ib_silw checks it), at a fraction of its cost (the device finish of the sharp closure, #178 night
   !< i178-finish-ncu: 10 calls per ghost point, the smoothness indicators unused).
   !$acc routine seq
   real(R8P), intent(in)  :: vs(0:4)   !< Scaled values at sigma = 0..4.
   real(R8P), intent(in)  :: q0s       !< Scaled degree-0 value.
   real(R8P), intent(out) :: value     !< p(0) (scaled).
   real(R8P), intent(out) :: slope     !< dp/dsigma at 0 (scaled).
   real(R8P)              :: q0c(0:4), q1c(0:4), p0(0:4), p1(0:4) !< Coefficients 0 and 1 of q_r and p_r.
   real(R8P)              :: dd(0:4), b0, b1, a0, a1, dsum       !< Divided differences, basis, accumulators.
   integer(I4P)           :: r, i, j, m                         !< Counters.

   q0c(0) = q0s ; q1c(0) = 0._R8P
   do r=1, 4 ! interpolant(vs, r), its coefficients 0 and 1
      dd = vs
      do j=1, r
         do i=r, j, -1
            dd(i) = (dd(i) - dd(i-1)) / real(j, R8P)
         enddo
      enddo
      a0 = 0._R8P ; a1 = 0._R8P
      b0 = 1._R8P ; b1 = 0._R8P
      do j=0, r
         a0 = a0 + dd(j) * b0
         a1 = a1 + dd(j) * b1
         b1 = b0 - real(j, R8P) * b1
         b0 = -real(j, R8P) * b0
      enddo
      q0c(r) = a0 ; q1c(r) = a1
   enddo
   p0(0) = q0c(0) ; p1(0) = q1c(0)
   dsum = MR_D(0)
   do r=1, 4
      dsum = dsum + MR_D(r)
      a0 = dsum * q0c(r) ; a1 = dsum * q1c(r)
      do m=0, r-1
         a0 = a0 - MR_D(m) * p0(m)
         a1 = a1 - MR_D(m) * p1(m)
      enddo
      p0(r) = a0 / MR_D(r) ; p1(r) = a1 / MR_D(r)
   enddo
   a0 = 0._R8P ; a1 = 0._R8P
   do r=0, 4
      a0 = a0 + MR_D(r) * p0(r)
      a1 = a1 + MR_D(r) * p1(r)
   enddo
   value = a0
   slope = a1
   endsubroutine linear_extrapolate

   pure function teno_discontinuity(v) result(flag)
   !< The TENO-based discontinuity indicator of Fu (2019b; llm-wiki weno-teno, "TENO-based discontinuity indicator") on
   !< the five samples `v(k)`, sigma = k = 0..4 along the wall normal: `.true.` when a candidate is judged not smooth.
   !< SETH's `seth_sensor_teno_5` (#139: ADAM writes no indicator): WENO5's three candidates on the middle sample, Fu's
   !< C_T = 5e-4 and 1-D eps = 1e-4, on the samples divided by their largest magnitude (rmu), so the flag does not change
   !< with the units of the data (#49; the published eps is absolute). Unit sines: smooth below k = 1.03 per sample.
   !$acc routine seq
   real(R8P), intent(in) :: v(0:4) !< Samples at sigma = 0..4.
   logical               :: flag   !< A candidate is not smooth.
   real(R8P)             :: sc, s  !< Scale, smoothness.

   flag = .false.
   sc = maxval(abs(v))
   if (.not.(sc > 0._R8P)) return
   call seth_sensor_teno_5(v=v, rmu=1._R8P / sc, thr=SETH_SENSOR_TENO_CT, eps=SETH_SENSOR_TENO_EPS_1D, s=s)
   flag = s < 1._R8P
   endfunction teno_discontinuity

   pure subroutine interpolant(f, deg, c)
   !< Monomial coefficients of the interpolant through (k, f(k)), k = 0..deg (Newton form expanded).
   !$acc routine seq
   real(R8P),    intent(in)  :: f(0:4) !< Values.
   integer(I4P), intent(in)  :: deg    !< Degree.
   real(R8P),    intent(out) :: c(0:4) !< Coefficients.
   real(R8P)                 :: dd(0:4), basis(0:4) !< Divided differences, Newton basis.
   integer(I4P)              :: i, j   !< Counters.

   dd = f
   do j=1, deg
      do i=deg, j, -1
         dd(i) = (dd(i) - dd(i-1)) / real(j, R8P)
      enddo
   enddo
   c = 0._R8P
   basis = 0._R8P ; basis(0) = 1._R8P
   do j=0, deg
      c = c + dd(j) * basis
      ! basis *= (sigma - j)
      do i=4, 1, -1
         basis(i) = basis(i-1) - real(j, R8P) * basis(i)
      enddo
      basis(0) = -real(j, R8P) * basis(0)
   enddo
   endsubroutine interpolant

   pure subroutine derivative(c, dc)
   !< Coefficients of the derivative.
   !$acc routine seq
   real(R8P), intent(in)  :: c(0:4)  !< Coefficients.
   real(R8P), intent(out) :: dc(0:4) !< Derivative.
   integer(I4P)           :: i       !< Counter.

   dc = 0._R8P
   do i=1, 4
      dc(i-1) = real(i, R8P) * c(i)
   enddo
   endsubroutine derivative

   pure function integral_square(c, deg) result(s)
   !< Integral of the square of the polynomial over (-1, 1), of degree at most `deg`: its coefficients above `deg` are
   !< exact zeros (an interpolant's or a derivative's), whose terms would add exact zeros to a sum that is never -0, so
   !< they are left out (the same sum bit for bit, a third of the divisions: the device finish of the sharp closure,
   !< #178 night i178-finish-ncu).
   !$acc routine seq
   real(R8P),    intent(in) :: c(0:4) !< Coefficients.
   integer(I4P), intent(in) :: deg    !< Degree bound.
   real(R8P)                :: s      !< Integral.
   integer(I4P)             :: i, j   !< Counters.

   s = 0._R8P
   do j=0, deg
      do i=0, deg
         if (mod(i + j, 2) == 0) s = s + c(i) * c(j) * 2._R8P / real(i + j + 1, R8P)
      enddo
   enddo
   endfunction integral_square
endmodule adam_ib_silw_library
