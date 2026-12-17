!< FLUME, the conservative wall fluxes of the sharp closure (issue #178 3.6, E1).
program test_flume_silw_budget
!< FLUME, the conservative wall fluxes of the sharp closure (issue #178 3.6, E1).
!<
!< Two blocks of 8 x 16 cells side by side on [0, 1]^2 (a null z axis), a solid circle of radius 0.3 at the centre that
!< both blocks cut, and face fluxes that are a fixed pseudo-random function of the face's global position (so the face
!< the two blocks share carries one value in both). `silw_wall_budget` then `silw_close_wall_fluxes` (the totals of the
!< two blocks, as the reduction over the ranks gives them). Checks:
!< - the mass and energy budget of the fluid cells, recomputed independently from the flux difference of every fluid
!<   cell, equals the flux through the box faces alone, to round-off (the walls let nothing through); before the
!<   correction it does not;
!< - the momentum fluxes and every face that is not a wall face are unchanged, bit for bit;
!< - a second budget after the correction gives |R| / S at round-off.
!< Exit status 0 when the checks pass.
use :: adam_flume_cpu_silw_kernels, only : silw_wall_budget, silw_close_wall_fluxes
use :: penf,                        only : I4P, R8P

implicit none

integer(I4P), parameter :: NI = 8_I4P, NJ = 16_I4P, NK = 1_I4P, NGC = 3_I4P, NV = 5_I4P, NB = 2_I4P, SOLIDS = 1_I4P
real(R8P),    parameter :: H = 1._R8P / 16._R8P, RC = 0.3_R8P
real(R8P), allocatable  :: phi(:,:,:,:,:), flx(:,:,:,:,:), fly(:,:,:,:,:), flz(:,:,:,:,:)
real(R8P), allocatable  :: flx0(:,:,:,:,:), fly0(:,:,:,:,:)
real(R8P)               :: dxyz(3,NB), sums(4,SOLIDS), box(2), cells(2), cells0(2), scale
logical                 :: is_null(3), same
integer(I4P)            :: failed = 0_I4P, b, i, j, v

allocate(phi(SOLIDS+1,1-NGC:NI+NGC,1-NGC:NJ+NGC,1-NGC:NK+NGC,NB))
allocate(flx(NV,0:NI,1:NJ,1:NK,NB), fly(NV,1:NI,0:NJ,1:NK,NB), flz(NV,1:NI,1:NJ,0:NK,NB))
is_null = [.false., .false., .true.]
dxyz = H
do b=1, NB
   do j=1-NGC, NJ+NGC
      do i=1-NGC, NI+NGC
         phi(1,i,j,:,b) = RC - hypot(xc(i, b) - 0.5_R8P, yc(j) - 0.5_R8P) ! > 0 inside the solid
      enddo
   enddo
enddo
phi(2,:,:,:,:) = phi(1,:,:,:,:)
do b=1, NB
   do j=1, NJ
      do i=0, NI
         do v=1, NV
            flx(v,i,j,1,b) = noise(v, 2 * ((b - 1) * NI + i), 2 * j - 1)
         enddo
      enddo
   enddo
   do j=0, NJ
      do i=1, NI
         do v=1, NV
            fly(v,i,j,1,b) = noise(v, 2 * ((b - 1) * NI + i) - 1, 2 * j)
         enddo
      enddo
   enddo
enddo
flz = 0._R8P
flx0 = flx ; fly0 = fly
call budget(cells0, box)
call check(maxval(abs(cells0 - box)) > 1.e-6_R8P, 'before: the walls leak (largest |cells - box|)', maxval(abs(cells0 - box)))
call silw_wall_budget(ni=NI, nj=NJ, nk=NK, ngc=NGC, blocks_number=NB, solids=SOLIDS, is_null=is_null, dxyz=dxyz, &
                      phi=phi, flx=flx, fly=fly, flz=flz, sums=sums)
call silw_close_wall_fluxes(ni=NI, nj=NJ, nk=NK, ngc=NGC, blocks_number=NB, solids=SOLIDS, is_null=is_null, phi=phi, &
                            sums=sums, flx=flx, fly=fly, flz=flz)
call budget(cells, box)
scale = sum(abs(flx0)) * H
call check(maxval(abs(cells - box)) <= 1.e-13_R8P * scale, 'after: fluid-cell budget = box faces (largest |cells - box|)', &
           maxval(abs(cells - box)))
same = all(flx(2:4,:,:,:,:) == flx0(2:4,:,:,:,:)) .and. all(fly(2:4,:,:,:,:) == fly0(2:4,:,:,:,:))
call check(same, 'momentum fluxes unchanged (1 = yes)', merge(1._R8P, 0._R8P, same))
same = .true.
do b=1, NB
   do j=1, NJ
      do i=0, NI
         if (.not.wall(i, j, i+1, j, b)) same = same .and. all(flx(:,i,j,1,b) == flx0(:,i,j,1,b))
      enddo
   enddo
   do j=0, NJ
      do i=1, NI
         if (.not.wall(i, j, i, j+1, b)) same = same .and. all(fly(:,i,j,1,b) == fly0(:,i,j,1,b))
      enddo
   enddo
enddo
call check(same, 'faces other than the wall faces unchanged (1 = yes)', merge(1._R8P, 0._R8P, same))
call silw_wall_budget(ni=NI, nj=NJ, nk=NK, ngc=NGC, blocks_number=NB, solids=SOLIDS, is_null=is_null, dxyz=dxyz, &
                      phi=phi, flx=flx, fly=fly, flz=flz, sums=sums)
call check(all(abs(sums([1,3],1)) <= 1.e-14_R8P * sums([2,4],1)), 'second budget: |R| / S (largest)', &
           maxval(abs(sums([1,3],1)) / sums([2,4],1)))
if (failed == 0) then
   print '(A)', 'test_flume_silw_budget: all checks passed'
else
   print '(A,I0,A)', 'test_flume_silw_budget: FAILED, ', failed, ' check(s)'
   error stop 1
endif

contains
   pure function xc(i, b) result(x)
   !< Cell centre x of cell i of block b (block b covers [(b - 1) / 2, b / 2]).
   integer(I4P), intent(in) :: i, b
   real(R8P)                :: x

   x = (b - 1) * NI * H + (i - 0.5_R8P) * H
   endfunction xc

   pure function yc(j) result(y)
   !< Cell centre y of cell j.
   integer(I4P), intent(in) :: j
   real(R8P)                :: y

   y = (j - 0.5_R8P) * H
   endfunction yc

   pure function noise(v, ix, iy) result(f)
   !< A fixed pseudo-random value in (-1, 1) of a face, from its doubled global position (ix, iy): the face the two
   !< blocks share gets one value.
   integer(I4P), intent(in) :: v, ix, iy
   real(R8P)                :: f

   f = sin(12.9898_R8P * ix + 78.233_R8P * iy + 37.719_R8P * v) * 43758.5453_R8P
   f = f - aint(f)
   endfunction noise

   logical function solid(i, j, b)
   !< Cell (i, j) of block b is solid.
   integer(I4P), intent(in) :: i, j, b

   solid = phi(1,i,j,1,b) > 0._R8P
   endfunction solid

   logical function wall(i1, j1, i2, j2, b)
   !< The face between cells (i1, j1) and (i2, j2) of block b is a wall face owned by the block.
   integer(I4P), intent(in) :: i1, j1, i2, j2, b

   wall = solid(i1, j1, b) .neqv. solid(i2, j2, b)
   if (wall) then
      if (solid(i2, j2, b)) then
         wall = i1 >= 1 .and. j1 >= 1
      else
         wall = i2 <= NI .and. j2 <= NJ
      endif
   endif
   endfunction wall

   subroutine budget(cells, box)
   !< The rate of change of mass and energy of the fluid cells, from the flux difference of each fluid cell, and the
   !< net inflow through the box faces of the domain.
   real(R8P), intent(out) :: cells(2), box(2)
   integer(I4P)           :: m, vv

   cells = 0._R8P ; box = 0._R8P
   do m=1, 2
      vv = merge(1_I4P, 5_I4P, m == 1)
      do b=1, NB
         do j=1, NJ
            do i=1, NI
               if (solid(i, j, b)) cycle
               cells(m) = cells(m) - ((flx(vv,i,j,1,b) - flx(vv,i-1,j,1,b)) + (fly(vv,i,j,1,b) - fly(vv,i,j-1,1,b))) * H
            enddo
         enddo
         do j=1, NJ ! the left face of the domain (block 1) and the right one (block 2)
            if (b == 1) box(m) = box(m) + flx(vv,0,j,1,b) * H
            if (b == NB) box(m) = box(m) - flx(vv,NI,j,1,b) * H
         enddo
         do i=1, NI
            box(m) = box(m) + fly(vv,i,0,1,b) * H - fly(vv,i,NJ,1,b) * H
         enddo
      enddo
   enddo
   endsubroutine budget

   subroutine check(ok, label, val)
   logical,      intent(in) :: ok
   character(*), intent(in) :: label
   real(R8P),    intent(in) :: val

   if (.not.ok) failed = failed + 1
   print '(A,ES10.3,A)', label//': ', val, merge(': PASS', ': FAIL', ok)
   endsubroutine check
endprogram test_flume_silw_budget
