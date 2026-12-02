!< Unit test of the FLUME shock and smoothness sensor fields (issue #165).
program test_flume_sensor
!< Unit test of the FLUME shock and smoothness sensor fields (issue #165).
!<
!< **Why this test exists.** The study of #165 compares SETH's stencil sensors with the Ducros sensor on ADAM's flows
!< through the fields `compute_sensor_fields` writes: a stencil shifted by one cell, a face or a direction forgotten or a
!< normalisation left out would still give fields that look like sensors. This test recomputes the flags from the
!< definition, on analytic fields, with loops of its own that call SETH's sensors face by face.
!<
!< **What it pins**, on a 32 x 32 x 1 block (z null), each field with its range as the normalisation:
!< 1. every cell's four stencil sensors and the Ducros ratio equal the recomputed ones (`==`), so the flag counts do;
!< 2. SETH's findings (`seth_test_sensor_fields`): on the Taylor-Green field Ducros and Li, Chen & Ren's flag nothing; on a
!<    density and pressure step every stencil sensor flags the two columns next to it and nothing farther than 3 cells; on
!<    a contact (density step only) the ratio alone flags nothing, the hybrid's override flags the two columns, and the
!<    constant pressure flags nothing (its range is not amplified round-off).
!<
!< `test_flume_sensor FILE` also writes the six sensors of every cell and the counts, which `sensor_compare.py --unit FILE`
!< must reproduce.

use :: adam_flume_parameters,     only : IA_A, IA_P, IA_R, IA_U, IA_V, NV_AUX
use :: adam_flume_sensor_library, only : compute_sensor_fields, NV_SENSOR, sensor_inverse_range, SENSOR_NAME, sensor_range
use :: penf,                      only : I4P, R8P, str
use :: seth,                      only : seth_ducros, seth_sensor_lcr, seth_sensor_ren, seth_sensor_tau, seth_sensor_teno, &
                                         SETH_SENSOR_LCR_PSIC, SETH_SENSOR_REN_PSIC, SETH_SENSOR_TAU_ETA, SETH_SENSOR_TENO_CT

implicit none

integer(I4P), parameter :: N=32_I4P, NGC=3_I4P             !< Cells per active direction, ghost cells.
real(R8P),    parameter :: PI=acos(-1._R8P)                !< Pi.
real(R8P),    parameter :: FLOOR=1.e-8_R8P, JUMP=0.1_R8P   !< FLUME's defaults.
real(R8P),    parameter :: THR=0.2_R8P                     !< Ducros threshold.
real(R8P)               :: qa(NV_AUX,1-NGC:N+NGC,1-NGC:N+NGC,1-NGC:1+NGC)    !< Auxiliary variables.
real(R8P)               :: s(NV_SENSOR,1-NGC:N+NGC,1-NGC:N+NGC,1-NGC:1+NGC)  !< Sensor fields.
real(R8P)               :: dxyz(3), rmu(2), x, y           !< Steps, inverse ranges, coordinates.
logical                 :: ok                              !< Aggregate pass flag.
integer(I4P)            :: i, j, c                         !< Counters.
integer(I4P)            :: u                               !< Dump unit, 0 without a file.
character(len=256)      :: arg                             !< Dump file.

ok = .true.
u = 0
if (command_argument_count() >= 1) then
   call get_command_argument(1, arg)
   open(newunit=u, file=trim(arg), action='write', status='replace')
endif
dxyz = [2._R8P / N, 2._R8P / N, 1._R8P]
! 1. sine in x and y
call blank
do j=1-NGC, N+NGC ; do i=1-NGC, N+NGC
   x = xc(i) ; y = xc(j)
   qa(IA_R,i,j,:) = 1._R8P + 0.3_R8P * sin(6._R8P * PI * x) * cos(2._R8P * PI * y)
   qa(IA_P,i,j,:) = 2._R8P + 0.5_R8P * cos(4._R8P * PI * x + PI * y)
   qa(IA_U,i,j,:) = sin(PI * x) ; qa(IA_V,i,j,:) = cos(3._R8P * PI * y)
enddo ; enddo
call evaluate('sine')
! 2. Taylor-Green
call blank
do j=1-NGC, N+NGC ; do i=1-NGC, N+NGC
   x = xc(i) ; y = xc(j)
   qa(IA_U,i,j,:) = sin(PI * x) * cos(PI * y) ; qa(IA_V,i,j,:) = -cos(PI * x) * sin(PI * y)
   qa(IA_R,i,j,:) = 1._R8P + 0.25_R8P * (cos(2._R8P * PI * x) + cos(2._R8P * PI * y))
   qa(IA_P,i,j,:) = 1._R8P + 0.25_R8P * (cos(2._R8P * PI * x) + cos(2._R8P * PI * y))
enddo ; enddo
call evaluate('Taylor-Green')
if (count(s(6,1:N,1:N,1) >= THR) > 0) call fail('Taylor-Green: Ducros flags a divergence-free field')
if (count(s(1,1:N,1:N,1) < 1._R8P) > 0) call fail('Taylor-Green: Li, Chen & Ren''s flags a resolved vortex')
! 3. a step in density, pressure and velocity at x = 0
call blank
do i=1-NGC, N+NGC
   qa(IA_R,i,:,:) = merge(1._R8P, 2._R8P, i <= N/2) ; qa(IA_P,i,:,:) = merge(1._R8P, 4._R8P, i <= N/2)
   qa(IA_U,i,:,:) = merge(2._R8P, 1._R8P, i <= N/2)
enddo
call evaluate('step')
do c=1, 4
   if (.not.all(s(c,N/2:N/2+1,1:N,1) < 1._R8P)) call fail('step: '//trim(SENSOR_NAME(c))//' misses a cell next to it')
   if (any(s(c,1:N/2-3,1:N,1) < 1._R8P) .or. any(s(c,N/2+4:N,1:N,1) < 1._R8P)) &
      call fail('step: '//trim(SENSOR_NAME(c))//' flags a cell farther than 3 cells')
enddo
if (.not.all(s(6,N/2:N/2+1,1:N,1) >= THR)) call fail('step: the Ducros ratio misses a cell next to it')
! 4. a contact
call blank
do i=1-NGC, N+NGC
   qa(IA_R,i,:,:) = merge(1._R8P, 2._R8P, i <= N/2)
enddo
call evaluate('contact')
if (any(s(6,1:N,1:N,1) >= THR)) call fail('contact: the Ducros ratio flags it')
do c=1, 4 ! the constant pressure must not flag anything
   if (any(s(c,1:N/2-3,1:N,1) < 1._R8P) .or. any(s(c,N/2+4:N,1:N,1) < 1._R8P)) &
      call fail('contact: '//trim(SENSOR_NAME(c))//' flags a cell farther than 3 cells')
enddo
if (.not.all(s(5,N/2:N/2+1,1:N,1) >= THR)) call fail('contact: the density override misses a cell next to it')

if (u /= 0) close(u)
if (ok) then
   print '(A)', 'TEST PASSED: flume sensor'
else
   print '(A)', 'TEST FAILED: flume sensor'
   error stop 1
endif

contains
   pure function xc(m) result(x)
   !< Return the centre of cell `m` on [-1, 1].
   integer(I4P), intent(in) :: m !< Cell.
   real(R8P)                :: x !< Centre.

   x = -1._R8P + (real(m, R8P) - 0.5_R8P) * 2._R8P / N
   endfunction xc

   subroutine blank
   !< Set a uniform state at rest.

   qa = 0._R8P
   qa(IA_R,:,:,:) = 1._R8P ; qa(IA_P,:,:,:) = 1._R8P ; qa(IA_A,:,:,:) = 1._R8P
   endsubroutine blank

   subroutine fail(what)
   !< Record a failure.
   character(*), intent(in) :: what !< Message.

   print '(A)', 'FAIL: '//what
   ok = .false.
   endsubroutine fail

   subroutine evaluate(name)
   !< Compute the sensor fields and compare them with the definition; print the flag counts.
   character(*), intent(in) :: name                !< Field name.
   real(R8P)                :: lo(2), hi(2)        !< Ranges.
   real(R8P)                :: r(4), v(-2:3), w(4) !< Recomputed sensors, stencil, sensors of a face.
   real(R8P)                :: g(3,3), phi         !< Velocity gradient, Ducros ratio.
   integer(I4P)             :: i, j, d, f, q, m    !< Counters.
   integer(I4P)             :: cnt(4), bad         !< Recomputed flag counts, cells that differ.

   lo = huge(1._R8P) ; hi = -huge(1._R8P)
   call sensor_range(ni=N, nj=N, nk=1_I4P, ngc=NGC, qa=qa, lo=lo, hi=hi)
   rmu = sensor_inverse_range(lo=lo, hi=hi)
   call compute_sensor_fields(ni=N, nj=N, nk=1_I4P, ngc=NGC, dxyz=dxyz, is_null=[.false., .false., .true.], floor=FLOOR, &
                              jump_max=JUMP, rmu=rmu, qa=qa, s=s)
   cnt = 0 ; bad = 0
   do j=1, N
      do i=1, N
         r = 1._R8P
         do d=1, 2
            do f=0, 1 ! the left and the right face of the cell, its cells -2 ... 3
               do q=1, 2
                  do m=-2, 3
                     if (d == 1) v(m) = qa(merge(IA_R, IA_P, q == 1),i-1+f+m,j,1)
                     if (d == 2) v(m) = qa(merge(IA_R, IA_P, q == 1),i,j-1+f+m,1)
                  enddo
                  call seth_sensor_lcr( v, rmu(q), SETH_SENSOR_LCR_PSIC, w(1))
                  call seth_sensor_tau( v, rmu(q), SETH_SENSOR_TAU_ETA,  w(2))
                  call seth_sensor_teno(v, rmu(q), SETH_SENSOR_TENO_CT,  w(3))
                  call seth_sensor_ren( v, rmu(q), SETH_SENSOR_REN_PSIC, w(4))
                  r = min(r, w)
               enddo
            enddo
         enddo
         g = 0._R8P
         g(1,1) = (qa(IA_U,i+1,j,1) - qa(IA_U,i-1,j,1)) * 0.5_R8P * (1._R8P / dxyz(1))
         g(2,1) = (qa(IA_V,i+1,j,1) - qa(IA_V,i-1,j,1)) * 0.5_R8P * (1._R8P / dxyz(1))
         g(1,2) = (qa(IA_U,i,j+1,1) - qa(IA_U,i,j-1,1)) * 0.5_R8P * (1._R8P / dxyz(2))
         g(2,2) = (qa(IA_V,i,j+1,1) - qa(IA_V,i,j-1,1)) * 0.5_R8P * (1._R8P / dxyz(2))
         call seth_ducros(FLOOR * (1._R8P / dxyz(1))**2, g, phi)
         if (any(r /= s(1:4,i,j,1)) .or. abs(phi - s(6,i,j,1)) > 1.e-15_R8P) bad = bad + 1
         where (r < 1._R8P) cnt = cnt + 1
         if (u /= 0) write(u, '(A,6(1X,ES24.17))') name, s(:,i,j,1)
      enddo
   enddo
   print '(A,6I6)', name//': flagged cells (lcr tau teno ren, hybrid, ratio)', cnt, count(s(5:5,1:N,1:N,1) >= THR), &
                    count(s(6:6,1:N,1:N,1) >= THR)
   if (u /= 0) write(u, '(A,6(1X,I0))') 'count '//name, cnt, count(s(5:5,1:N,1:N,1) >= THR), count(s(6:6,1:N,1:N,1) >= THR)
   if (bad > 0) call fail(name//': '//trim(str(bad))//' cells differ from the definition')
   do d=1, 4
      if (count(s(d,1:N,1:N,1) < 1._R8P) /= cnt(d)) call fail(name//': flag count of '//trim(SENSOR_NAME(d)))
   enddo
   endsubroutine evaluate
endprogram test_flume_sensor
