!< ADAM, the one-dimensional pieces of the sharp closure: Hermite fill and MR-WENO extrapolation (issue #178 3.1).
program test_ib_silw
!< ADAM, the one-dimensional pieces of the sharp closure: Hermite fill and MR-WENO extrapolation (issue #178 3.1).
!<
!< 1. `hermite_fill` is exact on a quartic: q(-d) from q(0), q'(0) and q(a), q(2a), q(3a), to 1e-14 relative.
!< 2. `mr_weno_extrapolate` equals the checked Python reference (src/tests/flume/unit/silw/mr_weno_extrap.py, norm
!<    "reference", data of unit magnitude, q0 = v(0)) on a smooth, a jump and a linear stencil, to 1e-13.
!< 3. Orders on sin(1 + sigma h), h = 2^-3 .. 2^-8: the value at the wall is the datum (to 1e-14), the slope converges at
!<    order >= 3.8 (the paper's order 5 - m = 4 for the first derivative).
!< 4. A jump in the stencil: the result tends to the degree-0 value q0 (relative deviation <= 1e-3).
!< 5. Scaling the data by 2^k (k = -20, 20) scales value and slope by 2^k bit for bit (the weights are scale-free).
!< 6. The linear weights (`linear = .true.`, the two-coefficient path) equal the full hierarchy with the weights MR_D
!<    (the library's code before the #178 night i178-finish-ncu, kept here as `old_mr_weno`) bit for bit on 100000
!<    random stencils of mixed sign and scale.
!< 7. The nonlinear weights (the smoothness integrals bounded by the polynomials' degrees) equal `old_mr_weno` bit for
!<    bit on 100000 random stencils, 30 % of them with a jump.
!< Exit status 0 when every check passes, 1 otherwise.
use :: adam_ib_silw_library, only : hermite_fill, mr_weno_extrapolate
use :: penf,                 only : I4P, R8P

implicit none

integer(I4P) :: failed = 0 !< Failed checks.
real(R8P)    :: v(0:4), value, slope, value2, slope2, err, e(6), o, worst !< Data, results, errors.
real(R8P)    :: q0r, rnd(7)                                              !< Degree-0 value, random numbers.
integer(I4P) :: k, i       !< Counters.

! 1. Hermite fill on a quartic
err = abs(hermite_fill(q0=quartic(0._R8P), q1=dquartic(0._R8P), qa=[quartic(0.37_R8P), quartic(0.74_R8P), &
                       quartic(1.11_R8P)], a=0.37_R8P, d=0.21_R8P) - quartic(-0.21_R8P)) / abs(quartic(-0.21_R8P))
call check(err <= 1.e-14_R8P, 'hermite fill exact on a quartic (relative error)', err)
! 2. against the Python reference
worst = 0._R8P
call mr_weno_extrapolate(v=[1._R8P, 0.91_R8P, 0.79_R8P, 0.63_R8P, 0.45_R8P], q0=1._R8P, value=value, slope=slope, &
                         linear=.false.)
worst = max(worst, abs(value - 1.0000000000000002_R8P), abs(slope - (-0.00033210714951892214_R8P)))
call mr_weno_extrapolate(v=[1._R8P, 0.98_R8P, 0.97_R8P, 0.2_R8P, 0.18_R8P], q0=1._R8P, value=value, slope=slope, &
                         linear=.false.)
worst = max(worst, abs(value - 1._R8P), abs(slope - (-0.00010943027732719528_R8P)))
call mr_weno_extrapolate(v=[0.6_R8P, 0.7_R8P, 0.8_R8P, 0.9_R8P, 1._R8P], q0=0.6_R8P, value=value, slope=slope, &
                         linear=.false.)
worst = max(worst, abs(value - 0.5999999999999999_R8P), abs(slope - 0.09996991837019076_R8P))
call check(worst <= 1.e-13_R8P, 'MR-WENO equal to the Python reference on 3 stencils (largest difference)', worst)
! 3. orders on smooth data
do i=1, 6
   v = [(sin(1._R8P + k * 2._R8P**(-2-i)), k=0, 4)]
   call mr_weno_extrapolate(v=v, q0=v(0), value=value, slope=slope, &
                         linear=.false.)
   e(i) = abs(slope / 2._R8P**(-2-i) - cos(1._R8P))
   if (abs(value - v(0)) > 1.e-14_R8P * abs(v(0))) failed = failed + 1 ! the datum, to round-off
enddo
o = log(e(5) / e(6)) / log(2._R8P)
call check(o >= 3.8_R8P, 'MR-WENO slope order on sin (finest pair; value at the wall = the datum)', o)
! 4. a jump: towards q0
call mr_weno_extrapolate(v=[2._R8P, 2.01_R8P, 2.02_R8P, 3._R8P, 3.01_R8P], q0=2._R8P, value=value, slope=slope, &
                         linear=.false.)
err = abs(value - 2._R8P) / 2._R8P
call check(err <= 1.e-3_R8P, 'MR-WENO at a jump: deviation from q0 (relative)', err)
! 5. scale-free weights
v = [0.3_R8P, 0.41_R8P, 0.37_R8P, 0.52_R8P, 0.61_R8P]
call mr_weno_extrapolate(v=v, q0=0.32_R8P, value=value, slope=slope, &
                         linear=.false.)
worst = 0._R8P
do k=-20, 20, 40
   call mr_weno_extrapolate(v=v * 2._R8P**k, q0=0.32_R8P * 2._R8P**k, value=value2, slope=slope2, &
                            linear=.false.)
   if (value2 /= value * 2._R8P**k .or. slope2 /= slope * 2._R8P**k) worst = 1._R8P
enddo
call check(worst == 0._R8P, 'MR-WENO scales with the data bit for bit (2^-20, 2^20)', worst)
! 6. the linear path against the full hierarchy
worst = 0._R8P
call random_seed(put=[(178 + k, k=1, 64)])
do i=1, 100000
   call random_number(rnd)
   v = (rnd(1:5) - 0.5_R8P) * 10._R8P**(int(rnd(6) * 9._R8P) - 4)
   q0r = v(int(rnd(7) * 5._R8P))
   call mr_weno_extrapolate(v=v, q0=q0r, value=value, slope=slope, linear=.true.)
   call old_mr_weno(v=v, q0=q0r, value=value2, slope=slope2, linear=.true.)
   if (value /= value2 .or. slope /= slope2) worst = worst + 1._R8P
enddo
call check(worst == 0._R8P, 'MR-WENO linear path = full hierarchy bit for bit (differing stencils of 100000)', worst)
! 7. the nonlinear weights against the former code
worst = 0._R8P
do i=1, 100000
   call random_number(rnd)
   v = (rnd(1:5) - 0.5_R8P) * 10._R8P**(int(rnd(6) * 9._R8P) - 4)
   if (rnd(7) < 0.3_R8P) v(3:4) = v(3:4) + 10._R8P * abs(v(0))
   q0r = v(int(rnd(7) * 5._R8P))
   call mr_weno_extrapolate(v=v, q0=q0r, value=value, slope=slope, linear=.false.)
   call old_mr_weno(v=v, q0=q0r, value=value2, slope=slope2, linear=.false.)
   if (value /= value2 .or. slope /= slope2) worst = worst + 1._R8P
enddo
call check(worst == 0._R8P, 'MR-WENO nonlinear weights = former code bit for bit (differing stencils of 100000)', worst)

if (failed == 0) then
   print '(A)', 'test_ib_silw: all checks passed'
else
   print '(A,I0,A)', 'test_ib_silw: FAILED, ', failed, ' check(s)'
   stop 1
endif

contains
   subroutine check(ok, label, val)
   !< Print a check and count a failure.
   logical,      intent(in) :: ok    !< Outcome.
   character(*), intent(in) :: label !< What.
   real(R8P),    intent(in) :: val   !< Measured value.

   print '(A,ES10.3,A)', label//': ', val, merge(': PASS', ': FAIL', ok)
   if (.not.ok) failed = failed + 1
   endsubroutine check

   pure subroutine old_mr_weno(v, q0, value, slope, linear)
   !< `mr_weno_extrapolate` as it was at 924cf389 (the full hierarchy and indicators, every coefficient), with its
   !< helpers: the reference of checks 6 and 7.
   real(R8P), parameter   :: MR_D(0:4) = [1._R8P/15._R8P, 2._R8P/15._R8P, 1._R8P/5._R8P, 4._R8P/15._R8P, 1._R8P/3._R8P]
   real(R8P), parameter   :: MR_C0 = 0.1_R8P, MR_EPS = 1.e-4_R8P
   real(R8P), intent(in)  :: v(0:4) !< Values at sigma = 0..4.
   real(R8P), intent(in)  :: q0     !< Degree-0 value.
   real(R8P), intent(out) :: value  !< p(0).
   real(R8P), intent(out) :: slope  !< dp/dsigma at 0.
   logical,   intent(in)  :: linear !< The linear weights (p = q_4, the degree-4 interpolant), no smoothness test.
   real(R8P)              :: q(0:4,0:4), p(0:4,0:4) !< Coefficients (power, polynomial) of q_r, p_r.
   real(R8P)              :: beta(0:4), dist(4), tau, alpha(0:4), w(0:4), sc, vs(0:4), q0s, acc(0:4), dq(0:4), dsum
   integer(I4P)           :: r, m, l, k !< Counters.

   sc = max(abs(q0), maxval(abs(v)))
   if (.not.(sc > 0._R8P)) then
      value = 0._R8P ; slope = 0._R8P
      return
   endif
   vs = v / sc ; q0s = q0 / sc
   ! interpolants q_r through sigma = 0..r of vs, monomial coefficients
   q = 0._R8P
   q(0,0) = q0s
   do r=1, 4
      q(:,r) = old_interpolant(vs, r)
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
         dq = old_derivative(dq)
         beta(r) = beta(r) + old_integral_square(dq)
      enddo
   enddo
   beta(0) = MR_C0 * beta(1)
   do l=1, 4
      dist(l) = sqrt(old_integral_square(q(:,0) - q(:,l)))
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
   if (linear) w = MR_D ! the published weights are pre-asymptotic on strong smooth gradients (issue #178, 3.1)
   acc = 0._R8P
   do k=0, 4
      acc = acc + w(k) * p(:,k)
   enddo
   value = sc * acc(0)
   slope = sc * acc(1)
   endsubroutine old_mr_weno

   pure function old_interpolant(f, deg) result(c)
   !< Former helper.
   real(R8P),    intent(in) :: f(0:4) !< Values.
   integer(I4P), intent(in) :: deg    !< Degree.
   real(R8P)                :: c(0:4) !< Coefficients.
   real(R8P)                :: dd(0:4), basis(0:4) !< Divided differences, Newton basis.
   integer(I4P)             :: i, j  !< Counters.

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
   endfunction old_interpolant

   pure function old_derivative(c) result(dc)
   !< Former helper.
   real(R8P), intent(in) :: c(0:4)  !< Coefficients.
   real(R8P)             :: dc(0:4) !< Derivative.
   integer(I4P)          :: i       !< Counter.

   dc = 0._R8P
   do i=1, 4
      dc(i-1) = real(i, R8P) * c(i)
   enddo
   endfunction old_derivative

   pure function old_integral_square(c) result(s)
   !< Former helper.
   real(R8P), intent(in) :: c(0:4) !< Coefficients.
   real(R8P)             :: s      !< Integral.
   integer(I4P)          :: i, j   !< Counters.

   s = 0._R8P
   do j=0, 4
      do i=0, 4
         if (mod(i + j, 2) == 0) s = s + c(i) * c(j) * 2._R8P / real(i + j + 1, R8P)
      enddo
   enddo
   endfunction old_integral_square


   pure function quartic(s) result(q)
   !< A quartic.
   real(R8P), intent(in) :: s !< Abscissa.
   real(R8P)             :: q !< Value.

   q = 0.3_R8P - 1.2_R8P * s + 0.7_R8P * s**2 - 0.4_R8P * s**3 + 0.13_R8P * s**4
   endfunction quartic

   pure function dquartic(s) result(q)
   !< Its derivative.
   real(R8P), intent(in) :: s !< Abscissa.
   real(R8P)             :: q !< Value.

   q = -1.2_R8P + 1.4_R8P * s - 1.2_R8P * s**2 + 0.52_R8P * s**3
   endfunction dquartic
endprogram test_ib_silw
