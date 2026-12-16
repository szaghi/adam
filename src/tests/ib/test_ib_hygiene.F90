!< ADAM, the legacy immersed-boundary closure's hygiene: scale invariance, anisotropic cells, one owner per cell (#178 0.3).
program test_ib_hygiene
!< ADAM, the legacy immersed-boundary closure's hygiene: scale invariance, anisotropic cells, one owner per cell (#178 0.3).
!<
!< Three properties of `ib_object%evolve_eikonal` and `ib_object%invert_eikonal`, each failing on the code before the fix:
!<
!< 1. **C-4, scale invariance.** One extension sweep on a circle, then the same with every length (cell centres, spacing,
!<    centre, radius) scaled by 2^-30: the swept states must be bitwise equal. The former weights added an absolute 1e-11
!<    to the sum of the phi differences, which at that scale (spacing ~3e-11) changed them at O(1).
!< 2. **C-6, anisotropic cells.** Cells twice as long in x as in y, a state that varies in y only: one sweep changes a
!<    solid cell by `w_y (q - q_upwind_y)`, so `w_y` is measured; it must equal `0.9 (|n_y|/dy) / (|n_x|/dx + |n_y|/dy)`
!<    (the extension along the wall normal n at pseudo-CFL 0.9) to 1 %, n the exact normal of the circle at the cell.
!<    The former weights used the undivided phi differences, `0.9 |n_y| dy / (|n_x| dx + |n_y| dy)`, half the value here.
!< 3. **C-7, one owner per cell.** Two identical circles, viscous walls (`bc_type = 1`, the momentum negated): a cell
!<    inside both must be negated once. The inversion ran once per containing solid, so it was negated twice (a no-op).
!<
!< One block, null z, no MPI run. Exit status 0 when every check passes, 1 otherwise.
use :: adam_field_object, only : field_object
use :: adam_grid_object,  only : grid_object
use :: adam_ib_object,    only : ib_object
use :: penf,              only : I4P, R8P

implicit none

integer(I4P), parameter :: NC = 32_I4P   !< Cells per axis.
integer(I4P), parameter :: NGC = 3_I4P   !< Ghost cells.
real(R8P),    parameter :: SCALE = 2._R8P**(-30) !< Length scale of check 1.
integer(I4P)            :: failures = 0  !< Failed checks.
real(R8P), allocatable  :: q1(:,:,:,:,:), q2(:,:,:,:,:) !< States.

! 1. C-4: scale invariance
call sweep(scale=1._R8P, dx=1._R8P/16._R8P, dy=1._R8P/16._R8P, q=q1)
call sweep(scale=SCALE, dx=1._R8P/16._R8P, dy=1._R8P/16._R8P, q=q2)
if (all(q1 == q2)) then
   print '(A)', 'check 1 (C-4): one sweep is bitwise invariant under a 2^-30 scaling of the lengths: PASS'
else
   print '(A,ES10.3,A)', 'check 1 (C-4): max relative difference after scaling ', &
         maxval(abs(q1 - q2) / max(abs(q1), tiny(1._R8P))), ': FAIL'
   failures = failures + 1
endif
! 2. C-6: anisotropic cells
call check_anisotropic
! 3. C-7: one owner per cell
call check_owner

if (failures == 0) then
   print '(A)', 'test_ib_hygiene: all checks passed'
else
   print '(A,I0,A)', 'test_ib_hygiene: FAILED, ', failures, ' check(s)'
   stop 1
endif

contains
   subroutine setup(scale, dx, dy, field, grid)
   !< One block of NC x NC cells, spacing (dx, dy) times `scale`, its lower corner at -NC/2 (dx, dy) times `scale`.
   real(R8P),          intent(in)    :: scale  !< Length scale.
   real(R8P),          intent(in)    :: dx, dy !< Cell spacing at scale 1.
   type(field_object), intent(inout) :: field  !< Coordinates.
   type(grid_object),  intent(inout) :: grid   !< Sizes.
   integer(I4P)                      :: c      !< Counter.

   grid%ngc = NGC ; grid%ni = NC ; grid%nj = NC ; grid%nk = 1
   grid%null_xyz = [.false., .false., .true.]
   field%nb = 1 ; field%blocks_number = 1
   allocate(field%x_cell(1-NGC:NC+NGC,1), field%y_cell(1-NGC:NC+NGC,1), field%z_cell(1-NGC:1+NGC,1), field%dxyz(3,1))
   do c=1-NGC, NC+NGC
      field%x_cell(c,1) = scale * dx * (c - 0.5_R8P - NC / 2)
      field%y_cell(c,1) = scale * dy * (c - 0.5_R8P - NC / 2)
   enddo
   field%z_cell = 0._R8P
   field%dxyz(:,1) = [scale * dx, scale * dy, scale * dx]
   endsubroutine setup

   subroutine circles(ib, n, bc_type, radius)
   !< `n` identical analytic circles of axis z centred at (0.1 radius, 0.05 radius), phi allocated.
   type(ib_object), intent(inout) :: ib      !< IB.
   integer(I4P),    intent(in)    :: n       !< Number of circles.
   integer(I4P),    intent(in)    :: bc_type !< Wall kind.
   real(R8P),       intent(in)    :: radius  !< Radius.
   integer(I4P)                   :: s       !< Counter.

   ib%solids_number = n
   allocate(ib%definition(n), ib%sphere(n), ib%bc_type(n))
   do s=1, n
      ib%definition(s) = 'analytical_circle'
      ib%bc_type(s) = bc_type
      ib%sphere(s)%center = [0.1_R8P * radius, 0.05_R8P * radius, 0._R8P]
      ib%sphere(s)%radius = radius
      ib%sphere(s)%axis = 'z'
   enddo
   allocate(ib%phi(1:n+1, 1-NGC:NC+NGC, 1-NGC:NC+NGC, 1-NGC:1+NGC, 1:1))
   ib%phi = -1._R8P
   endsubroutine circles

   subroutine sweep(scale, dx, dy, q)
   !< One extension sweep on a circle of radius 0.7 (times scale) with a smooth state set per cell index.
   real(R8P),              intent(in)  :: scale  !< Length scale.
   real(R8P),              intent(in)  :: dx, dy !< Cell spacing at scale 1.
   real(R8P), allocatable, intent(out) :: q(:,:,:,:,:) !< State after the sweep.
   type(field_object)                  :: field  !< Coordinates.
   type(grid_object)                   :: grid   !< Sizes.
   type(ib_object)                     :: ib     !< IB.
   integer(I4P)                        :: i, j, k !< Counters.

   call setup(scale=scale, dx=dx, dy=dy, field=field, grid=grid)
   call circles(ib=ib, n=1, bc_type=2, radius=0.7_R8P * scale)
   call ib%compute_phi(field=field, grid=grid)
   allocate(q(5, 1-NGC:NC+NGC, 1-NGC:NC+NGC, 1-NGC:1+NGC, 1:1))
   do j=1-NGC, NC+NGC
      do i=1-NGC, NC+NGC
         do k=1-NGC, 1+NGC
            q(:,i,j,k,1) = [1.0_R8P + 0.01_R8P * i, 0.3_R8P - 0.02_R8P * j, 0.1_R8P * i - 0.05_R8P * j, 0._R8P, &
                            2.5_R8P + 0.001_R8P * i * j]
         enddo
      enddo
   enddo
   call ib%evolve_eikonal(field=field, grid=grid, q=q)
   endsubroutine sweep

   subroutine check_anisotropic
   !< Check 2: the sweep weight along y on cells twice as long in x as in y.
   real(R8P), parameter :: DX = 1._R8P / 8._R8P, DY = 1._R8P / 16._R8P, RADIUS = 0.7_R8P, G = 0.1_R8P !< Setup.
   type(field_object)   :: field   !< Coordinates.
   type(grid_object)    :: grid    !< Sizes.
   type(ib_object)      :: ib      !< IB.
   real(R8P), allocatable :: q(:,:,:,:,:), q0(:,:,:,:,:) !< States.
   real(R8P)            :: nx, ny, w_measured, w_exact, worst !< Normal, weights, worst relative error.
   integer(I4P)         :: i, j, cells !< Counters.

   call setup(scale=1._R8P, dx=DX, dy=DY, field=field, grid=grid)
   call circles(ib=ib, n=1, bc_type=2, radius=RADIUS)
   call ib%compute_phi(field=field, grid=grid)
   allocate(q(5, 1-NGC:NC+NGC, 1-NGC:NC+NGC, 1-NGC:1+NGC, 1:1))
   do j=1-NGC, NC+NGC
      q(:,:,j,:,1) = 1._R8P + G * field%y_cell(j,1)
   enddo
   q0 = q
   call ib%evolve_eikonal(field=field, grid=grid, q=q)
   worst = 0._R8P ; cells = 0
   do j=1, NC
      do i=1, NC
         ! solid cells a few cells inside the wall, away from the medial axis, whose normal is not along an axis
         if (.not.(ib%phi(1,i,j,1,1) > 0._R8P .and. ib%phi(1,i,j,1,1) < 3._R8P * DY)) cycle
         nx = (field%x_cell(i,1) - ib%sphere(1)%center(1))
         ny = (field%y_cell(j,1) - ib%sphere(1)%center(2))
         if (abs(nx) < 0.2_R8P * RADIUS .or. abs(ny) < 0.2_R8P * RADIUS) cycle
         w_measured = abs(q0(1,i,j,1,1) - q(1,i,j,1,1)) / (G * DY)
         w_exact = 0.9_R8P * (abs(ny) / DY) / (abs(nx) / DX + abs(ny) / DY)
         worst = max(worst, abs(w_measured - w_exact) / w_exact)
         cells = cells + 1
      enddo
   enddo
   if (cells > 0 .and. worst < 1.e-2_R8P) then
      print '(A,I0,A,ES10.3,A)', 'check 2 (C-6): sweep weight along y on ', cells, ' cells, worst relative error ', &
            worst, ' < 1e-2: PASS'
   else
      print '(A,I0,A,ES10.3,A)', 'check 2 (C-6): sweep weight along y on ', cells, ' cells, worst relative error ', &
            worst, ': FAIL'
      failures = failures + 1
   endif
   endsubroutine check_anisotropic

   subroutine check_owner
   !< Check 3: a cell inside two identical viscous-wall circles has its momentum negated once.
   type(field_object)     :: field !< Coordinates.
   type(grid_object)      :: grid  !< Sizes.
   type(ib_object)        :: ib    !< IB.
   real(R8P), allocatable :: q(:,:,:,:,:) !< State.
   logical                :: inside(1:NC,1:NC) !< Solid cells.

   call setup(scale=1._R8P, dx=1._R8P/16._R8P, dy=1._R8P/16._R8P, field=field, grid=grid)
   call circles(ib=ib, n=2, bc_type=1, radius=0.7_R8P)
   call ib%compute_phi(field=field, grid=grid)
   allocate(q(5, 1-NGC:NC+NGC, 1-NGC:NC+NGC, 1-NGC:1+NGC, 1:1))
   q(1,:,:,:,:) = 1.4_R8P ; q(2,:,:,:,:) = 0.3_R8P ; q(3,:,:,:,:) = -0.2_R8P ; q(4,:,:,:,:) = 0._R8P
   q(5,:,:,:,:) = 2.5_R8P
   call ib%invert_eikonal(field=field, grid=grid, q=q)
   inside = ib%phi(1,1:NC,1:NC,1,1) > 0._R8P
   if (count(inside) > 0 .and. all(pack(q(2,1:NC,1:NC,1,1), inside) == -0.3_R8P) .and. &
       all(pack(q(3,1:NC,1:NC,1,1), inside) == 0.2_R8P)) then
      print '(A,I0,A)', 'check 3 (C-7): ', count(inside), ' cells inside two identical solids inverted once: PASS'
   else
      print '(A,I0,A)', 'check 3 (C-7): ', count(.not.(pack(q(2,1:NC,1:NC,1,1), inside) == -0.3_R8P)), &
            ' cells inside both solids not inverted exactly once: FAIL'
      failures = failures + 1
   endif
   endsubroutine check_owner
endprogram test_ib_hygiene
