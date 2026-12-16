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
!< Exit status 0 when every check passes, 1 otherwise.
use :: adam_ib_silw_library, only : hermite_fill, mr_weno_extrapolate
use :: penf,                 only : I4P, R8P

implicit none

integer(I4P) :: failed = 0 !< Failed checks.
real(R8P)    :: v(0:4), value, slope, value2, slope2, err, e(6), o, worst !< Data, results, errors.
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
