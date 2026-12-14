!< Unit test of the cell-by-cell reflux check of the flux register library (issue #172).
program test_reflux_cell_check
!< Unit test of the cell-by-cell reflux check of the flux register library (issue #172).
!<
!< **Why this test exists.** FLUME's V3 conservation check sums the volume integrals: it cannot see an error that adds
!< as much to one coarse cell as it takes from another. `reflux_cell_residuals` compares every coarse cell's correction
!< with the one its seam faces owe it; this test pins it on integer data, where every expected number is exact.
!<
!< **What it pins** (two blocks of 4^3 cells, unit spacings, one variable):
!< - the destination map (`reflux_cell_destination`): hand-checked cells of an x, a y and a z face (the register's
!<   layout, inner tangential axis fastest);
!< - control A, a correct application: block 1 carries seam faces on its x-max, y-max and z-max sides (mismatch 1, 2
!<   and 4), applied by a reference loop over (j, k), (i, k), (i, j): every residual is exactly 0, the corner cell
!<   (4, 4, 4) has 3 contributing faces and the expected 7, the 9 edge cells 2 (3, 5 or 6), the 27 other face cells 1;
!< - control B, the nominal step on a capped half-step: block 2's x-min and x-max faces owe +2 and -2 (mismatch 2 on
!<   the first cell of each, the step used dt = 1), and the application scales them by the nominal dt = 2 (+4, -4):
!<   the global sum of the corrections is 0 and matches the owed one (a global check passes), the cell residuals are
!<   +2 and -2;
!< - control C, the destinations of the +2/-2 pair swapped (dt right): the global sum and the face amounts are unchanged,
!<   the cell residuals are -4 and +4;
!< - no other cell has a residual in any control, and a correction sent to a cell that no face owes anything (control D,
!<   +2 added to block 2's cell (2, 2, 2)) shows up there, with 0 contributions.
!<
!< Usage: `mpirun -np 1 exe/test_reflux_cell_check` (the library module links MPI; the test calls none).

use :: adam_flux_register_object, only : reflux_cell_destination, reflux_cell_residuals
use :: penf,                      only : I4P, R8P, str

implicit none

integer(I4P), parameter :: N(3) = [4_I4P, 4_I4P, 4_I4P] !< Interior cells per block.
integer(I4P), parameter :: NB = 2_I4P, NV = 1_I4P       !< Blocks, variables.
real(R8P)               :: dxyz(3,NB)                   !< Spacings.
real(R8P)               :: q0(NV,N(1),N(2),N(3),NB), q1(NV,N(1),N(2),N(3),NB)       !< States before and after.
real(R8P)               :: expected(NV,N(1),N(2),N(3),NB), expected_abs(NV,N(1),N(2),N(3),NB) !< Owed corrections.
real(R8P)               :: residual(NV,N(1),N(2),N(3),NB) !< Residuals.
integer(I4P)            :: contributions(N(1),N(2),N(3),NB) !< Contributions per cell.
real(R8P)               :: delta(NV,16,5)               !< Mismatch of each face cell.
integer(I4P)            :: f_block(5), f_axis(5), f_sgn(5), f_cells(5) !< Faces.
integer(I4P)            :: failures                     !< Failed checks.
integer(I4P)            :: i, j, k                      !< Counters.

failures = 0_I4P
dxyz = 1._R8P
call check_destinations

! faces: block 1 x-max (mismatch 1), y-max (2), z-max (4); block 2 x-min, x-max (mismatch 2 on their first cell only)
f_block = [1, 1, 1, 2, 2] ; f_axis = [1, 2, 3, 1, 1] ; f_sgn = [1, 1, 1, -1, 1] ; f_cells = 16
delta = 0._R8P
delta(1,:,1) = 1._R8P ; delta(1,:,2) = 2._R8P ; delta(1,:,3) = 4._R8P
delta(1,1,4) = 2._R8P ; delta(1,1,5) = 2._R8P

! control A: a correct reference application, dt = 1, on block 1's three faces
q0 = 10._R8P ; q1 = q0
do k=1, N(3) ; do j=1, N(2) ; q1(1,N(1),j,k,1) = q1(1,N(1),j,k,1) + 1._R8P ; enddo ; enddo ! x-max
do k=1, N(3) ; do i=1, N(1) ; q1(1,i,N(2),k,1) = q1(1,i,N(2),k,1) + 2._R8P ; enddo ; enddo ! y-max
do j=1, N(2) ; do i=1, N(1) ; q1(1,i,j,N(3),1) = q1(1,i,j,N(3),1) + 4._R8P ; enddo ; enddo ! z-max
call residuals(nf=3_I4P, dt=1._R8P)
call assert('A: every residual exactly 0', all(residual == 0._R8P))
call assert('A: corner (4,4,4) owed 7 by 3 faces', expected(1,4,4,4,1) == 7._R8P .and. contributions(4,4,4,1) == 3_I4P)
call assert('A: edge (4,4,1) owed 3 by 2 faces', expected(1,4,4,1,1) == 3._R8P .and. contributions(4,4,1,1) == 2_I4P)
call assert('A: edge (4,1,4) owed 5 by 2 faces', expected(1,4,1,4,1) == 5._R8P .and. contributions(4,1,4,1) == 2_I4P)
call assert('A: edge (1,4,4) owed 6 by 2 faces', expected(1,1,4,4,1) == 6._R8P .and. contributions(1,4,4,1) == 2_I4P)
call assert('A: 1 corner, 9 edge, 27 face cells', count(contributions(:,:,:,1) == 3) == 1 .and. &
            count(contributions(:,:,:,1) == 2) == 9 .and. count(contributions(:,:,:,1) == 1) == 27)

! control B: block 2's pair owes +2 at (4,1,1) (x-max, sgn +1) and -2 at (1,1,1) (x-min, sgn -1), dt = 1; the
! application scales both by the nominal step dt = 2 (+4, -4)
q0 = 10._R8P ; q1 = q0
q1(1,4,1,1,2) = q0(1,4,1,1,2) + 2._R8P * sum_owed(4_I4P, 1_I4P, 1_I4P)
q1(1,1,1,1,2) = q0(1,1,1,1,2) + 2._R8P * sum_owed(1_I4P, 1_I4P, 1_I4P)
call residuals(nf=2_I4P, dt=1._R8P, first=4_I4P)
call assert('B: owed +2 at (4,1,1), -2 at (1,1,1)', expected(1,4,1,1,2) == 2._R8P .and. expected(1,1,1,1,2) == -2._R8P)
call assert('B: applied +4/-4', q1(1,4,1,1,2) - q0(1,4,1,1,2) == 4._R8P .and. q1(1,1,1,1,2) - q0(1,1,1,1,2) == -4._R8P)
call assert('B: the global check passes (applied and owed sums both 0)', sum(q1 - q0) == 0._R8P .and. sum(expected) == 0._R8P)
call assert('B: cell residuals +2/-2', residual(1,4,1,1,2) == 2._R8P .and. residual(1,1,1,1,2) == -2._R8P)
call assert('B: no other residual', count(residual /= 0._R8P) == 2)

! control C: the destinations of the pair swapped, dt right
q0 = 10._R8P ; q1 = q0
q1(1,4,1,1,2) = q0(1,4,1,1,2) + sum_owed(1_I4P, 1_I4P, 1_I4P)
q1(1,1,1,1,2) = q0(1,1,1,1,2) + sum_owed(4_I4P, 1_I4P, 1_I4P)
call residuals(nf=2_I4P, dt=1._R8P, first=4_I4P)
call assert('C: the global sum and the face amounts unchanged', sum(q1 - q0) == 0._R8P .and. sum(expected) == 0._R8P)
call assert('C: applied -2/+2', q1(1,4,1,1,2) - q0(1,4,1,1,2) == -2._R8P .and. q1(1,1,1,1,2) - q0(1,1,1,1,2) == 2._R8P)
call assert('C: cell residuals -4/+4', residual(1,4,1,1,2) == -4._R8P .and. residual(1,1,1,1,2) == 4._R8P)
call assert('C: no other residual', count(residual /= 0._R8P) == 2)

! control D: a correction sent to a cell no face owes anything
q0 = 10._R8P ; q1 = q0
q1(1,4,1,1,2) = q0(1,4,1,1,2) + sum_owed(4_I4P, 1_I4P, 1_I4P)
q1(1,1,1,1,2) = q0(1,1,1,1,2) + sum_owed(1_I4P, 1_I4P, 1_I4P)
q1(1,2,2,2,2) = q0(1,2,2,2,2) + 2._R8P
call residuals(nf=2_I4P, dt=1._R8P, first=4_I4P)
call assert('D: the unexpected destination shows, with 0 contributions', residual(1,2,2,2,2) == 2._R8P .and. &
            contributions(2,2,2,2) == 0_I4P .and. count(residual /= 0._R8P) == 1)

if (failures == 0_I4P) then
   print '(A)', 'test_reflux_cell_check: PASSED'
else
   print '(A)', 'test_reflux_cell_check: FAILED ('//trim(str(failures, .true.))//' checks)'
   error stop 1
endif

contains
   subroutine residuals(nf, dt, first)
   !< Run the check on the faces first..first+nf-1.
   integer(I4P), intent(in)           :: nf    !< Faces number.
   real(R8P),    intent(in)           :: dt    !< Step the update used.
   integer(I4P), intent(in), optional :: first !< First face.
   integer(I4P)                       :: f0    !< First face, local.

   f0 = 1_I4P ; if (present(first)) f0 = first
   call reflux_cell_residuals(nv=NV, n=N, nb=NB, nf=nf, f_block=f_block(f0:f0+nf-1), f_axis=f_axis(f0:f0+nf-1), &
                              f_sgn=f_sgn(f0:f0+nf-1), f_cells=f_cells(f0:f0+nf-1), delta=delta(:,:,f0:f0+nf-1), dt=dt, &
                              dxyz=dxyz, q0=q0, q1=q1, expected=expected, expected_abs=expected_abs, residual=residual, &
                              contributions=contributions)
   endsubroutine residuals

   function sum_owed(i, j, k) result(s)
   !< The correction block 2's pair owes cell (i, j, k), dt = 1, unit spacings: sgn * mismatch of the face cell 1.
   integer(I4P), intent(in) :: i, j, k !< Cell.
   real(R8P)                :: s       !< Owed correction.

   s = 0._R8P
   if (i == N(1) .and. j == 1 .and. k == 1) s = real(f_sgn(5), R8P) * delta(1,1,5)
   if (i == 1    .and. j == 1 .and. k == 1) s = real(f_sgn(4), R8P) * delta(1,1,4)
   endfunction sum_owed

   subroutine check_destinations
   !< Hand-checked destinations: x face (inner y), y face (inner x), z face (inner x, outer y).
   integer(I4P) :: ijk(3) !< Destination.

   call reflux_cell_destination(axis=1_I4P, sgn=1_I4P, n=N, c=1_I4P, ijk=ijk)
   call assert('map: x-max c=1 -> (4,1,1)', all(ijk == [4, 1, 1]))
   call reflux_cell_destination(axis=1_I4P, sgn=-1_I4P, n=N, c=6_I4P, ijk=ijk)
   call assert('map: x-min c=6 -> (1,2,2)', all(ijk == [1, 2, 2]))
   call reflux_cell_destination(axis=2_I4P, sgn=1_I4P, n=N, c=7_I4P, ijk=ijk)
   call assert('map: y-max c=7 -> (3,4,2)', all(ijk == [3, 4, 2]))
   call reflux_cell_destination(axis=3_I4P, sgn=-1_I4P, n=N, c=16_I4P, ijk=ijk)
   call assert('map: z-min c=16 -> (4,4,1)', all(ijk == [4, 4, 1]))
   call reflux_cell_destination(axis=3_I4P, sgn=1_I4P, n=N, c=5_I4P, ijk=ijk)
   call assert('map: z-max c=5 -> (1,2,4)', all(ijk == [1, 2, 4]))
   endsubroutine check_destinations

   subroutine assert(label, ok)
   !< Print a check and count a failure.
   character(*), intent(in) :: label !< Check.
   logical,      intent(in) :: ok    !< Result.

   print '(A)', '  '//label//merge('  ok  ', '  FAIL', ok)
   if (.not.ok) failures = failures + 1_I4P
   endsubroutine assert
endprogram test_reflux_cell_check
