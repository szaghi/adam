!< ADAM, the wall normals of a FOSSIL wedge: mirror symmetry, medial-axis ties, exact face normals (issue #170, 2.3).
program test_ib_fossil_wedge
!< ADAM, the wall normals of a FOSSIL wedge: mirror symmetry, medial-axis ties, exact face normals (issue #170, 2.3).
!<
!< `test_ib_fossil_wedge <input.ini>`: the input's `[solid_1]` is the isosceles wedge curve of make_bodies.py, apex at
!< (`[test].apex_x`, 0), half-angle `[test].half_angle` (degrees), chord `[test].chord`, symmetric about y = 0, on a 2-D
!< grid (null z). Block 1: 64 x 64 cells over [-1, 1]^2, with the cell centres off the axis y = 0 (`[test].on_axis =
!< .false.`, the mirror of row j is row 65 - j) or on it (`.true.`, shifted by half a cell: the row of y = 0 lies on the
!< wedge's bisector, a medial axis of the solid). Block 2: 4 x 4 tiny cells inside the wedge, far from its faces (capped).
!< Checks:
!< - off the axis: phi and the normals mirror-symmetric within 1e-14 (n_y odd, phi and n_x even);
!< - every solid cell whose nearest wall point lies inside the upper (lower) face has the face's normal into the solid,
!<   (sin a, -cos a) ((sin a, cos a)), within 1e-12; every band normal is a unit vector within 1e-12;
!< - on the axis: every solid cell of the bisector row nearer the two faces than the base, within the reach of the
!<   extension (phi <= (ngc + n_eikonal + 1) dx: deeper normals are never read by a fluid cell), has the normal (1, 0)
!<   within 1e-14 (the bisector of the two feet's directions: without it, the normal of one face, n_y = -+cos a);
!< - block 2: phi = +r_b and zero normals; the inversion leaves every state finite and the capped cells unchanged.
!< Exit status 0 when every check passes, 1 otherwise.
use :: adam_field_object, only : field_object
use :: adam_grid_object,  only : grid_object
use :: adam_ib_object,    only : ib_object
use :: adam_ini_library,  only : ini_get, ini_load
use :: finer,             only : file_ini
use :: penf,              only : I4P, R8P
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

implicit none

integer(I4P), parameter :: NC = 64_I4P   !< Cells per axis, block 1.
integer(I4P), parameter :: NGC = 3_I4P   !< Ghost cells.
type(file_ini)          :: ini           !< Input.
type(field_object)      :: field         !< Coordinates.
type(grid_object)       :: grid          !< Sizes.
type(ib_object)         :: ib            !< The wedge.
character(999)          :: input_file    !< Input file name.
logical                 :: on_axis       !< Cell centres on y = 0.
real(R8P)               :: apex_x, alpha, chord, h !< Wedge apex abscissa, half-angle (radians), chord, half base.
real(R8P)               :: dx, rb, x, y, n_face(2), d_up, d_lo, d_base, s_up, s_lo
real(R8P)               :: asym, err_face, err_axis !< Measured errors.
real(R8P), allocatable  :: q(:,:,:,:,:)  !< Conservative variables.
integer(I4P)            :: failed, i, j, c, n_face_cells, n_axis_cells
real(R8P)               :: deg

failed = 0
if (command_argument_count() /= 1) then
   print '(A)', 'usage: test_ib_fossil_wedge <input.ini>'
   stop 1
endif
call get_command_argument(1, input_file)
call ini_load(filename=trim(input_file), ini=ini)
call ini_get(ini, 'test', 'on_axis', on_axis, default=.false.)
call ini_get(ini, 'test', 'apex_x', apex_x)
call ini_get(ini, 'test', 'half_angle', deg)
call ini_get(ini, 'test', 'chord', chord)
alpha = deg * acos(-1._R8P) / 180._R8P
h = chord * tan(alpha)

grid%ngc = NGC ; grid%ni = NC ; grid%nj = NC ; grid%nk = 1
grid%null_xyz = [.false., .false., .true.]
field%nb = 2 ; field%blocks_number = 2
allocate(field%x_cell(1-NGC:NC+NGC,2), field%y_cell(1-NGC:NC+NGC,2), field%z_cell(1-NGC:1+NGC,2), field%dxyz(3,2))
dx = 2._R8P / NC
! the cell spacing the extension's weights read (issue #178 0.3); z is null, any positive value
field%dxyz(:,1) = [dx, dx, 1._R8P]
field%dxyz(:,2) = [1.e-3_R8P, 1.e-3_R8P, 1._R8P]
do c=1-NGC, NC+NGC
   field%x_cell(c,1) = -1._R8P + (c - 0.5_R8P) * dx
   field%y_cell(c,1) = merge(-1._R8P + c * dx, -1._R8P + (c - 0.5_R8P) * dx, on_axis)
   ! block 2: tiny cells around (apex_x + 0.8 chord, 0), deep inside the wedge (4 cells used, the rest unused)
   field%x_cell(c,2) = apex_x + 0.8_R8P * chord + (c - 0.5_R8P) * 1.e-3_R8P
   field%y_cell(c,2) = (c - 0.5_R8P) * 1.e-3_R8P
enddo
field%z_cell = 0._R8P
call ib%initialize(field=field, grid=grid, file_parameters=ini)
call ib%compute_phi(field=field, grid=grid)
associate(phi=>ib%phi, nrm=>ib%normal)

! mirror symmetry (centres off the axis)
asym = 0._R8P
if (.not. on_axis) then
   do j=1-NGC, NC+NGC
      do i=1-NGC, NC+NGC
         asym = max(asym, abs(phi(1,i,j,1,1) - phi(1,i,NC+1-j,1,1)), abs(nrm(1,i,j,1,1) - nrm(1,i,NC+1-j,1,1)), &
                          abs(nrm(2,i,j,1,1) + nrm(2,i,NC+1-j,1,1)))
      enddo
   enddo
   call check(asym <= 1.e-14_R8P, 'phi and normals mirror-symmetric about y = 0')
endif

! face normals and unit normals; the bisector row on the axis
err_face = 0._R8P ; err_axis = 0._R8P ; n_face_cells = 0 ; n_axis_cells = 0
do j=1-NGC, NC+NGC
   do i=1-NGC, NC+NGC
      if (phi(1,i,j,1,1) <= 0._R8P) cycle
      if (abs(norm2(nrm(1:3,i,j,1,1)) - 1._R8P) > 1.e-12_R8P) call check(.false., 'unit normal in a solid band cell')
      x = field%x_cell(i,1) ; y = field%y_cell(j,1)
      ! distances to the two faces (lines through the apex) and to the base; s_* the abscissa along a face
      d_up = (x - apex_x) * sin(alpha) - y * cos(alpha)
      d_lo = (x - apex_x) * sin(alpha) + y * cos(alpha)
      d_base = apex_x + chord - x
      s_up = (x - apex_x) * cos(alpha) + y * sin(alpha)
      s_lo = (x - apex_x) * cos(alpha) - y * sin(alpha)
      if (d_up < d_lo - 1.e-9_R8P .and. d_up < d_base - 1.e-9_R8P .and. s_up > 0._R8P .and. &
          s_up < chord / cos(alpha)) then
         n_face = [sin(alpha), -cos(alpha)]
         err_face = max(err_face, norm2(nrm(1:2,i,j,1,1) - n_face)) ; n_face_cells = n_face_cells + 1
      elseif (d_lo < d_up - 1.e-9_R8P .and. d_lo < d_base - 1.e-9_R8P .and. s_lo > 0._R8P .and. &
              s_lo < chord / cos(alpha)) then
         n_face = [sin(alpha), cos(alpha)]
         err_face = max(err_face, norm2(nrm(1:2,i,j,1,1) - n_face)) ; n_face_cells = n_face_cells + 1
      endif
      if (on_axis .and. y == 0._R8P .and. d_up < d_base - 1.e-9_R8P .and. &
          phi(1,i,j,1,1) <= real(NGC + ib%n_eikonal + 1, R8P) * dx) then
         err_axis = max(err_axis, norm2(nrm(1:2,i,j,1,1) - [1._R8P, 0._R8P])) ; n_axis_cells = n_axis_cells + 1
      endif
   enddo
enddo
call check(n_face_cells > 0 .and. err_face <= 1.e-12_R8P, 'face normals exact')
if (on_axis) call check(n_axis_cells > 0 .and. err_axis <= 1.e-14_R8P, 'bisector normals (1, 0) on the axis')

! block 2: capped inside, zero normals; the inversion keeps every state finite, the capped cells unchanged
rb = real(NGC + ib%n_eikonal + 2, R8P) * (field%x_cell(2,2) - field%x_cell(1,2))
call check(all(phi(1,:,:,:,2) == rb), 'block 2 capped inside at +r_b')
call check(all(nrm(1:3,:,:,:,2) == 0._R8P), 'block 2 normals zero')
allocate(q(5, 1-NGC:NC+NGC, 1-NGC:NC+NGC, 1-NGC:1+NGC, 1:2))
q(1,:,:,:,:) = 1.4_R8P ; q(2,:,:,:,:) = 0.3_R8P ; q(3,:,:,:,:) = -0.2_R8P ; q(4,:,:,:,:) = 0._R8P
q(5,:,:,:,:) = 2.5_R8P
call ib%invert_eikonal(field=field, grid=grid, q=q)
call check(all(ieee_is_finite(q)), 'states finite after the inversion')
call check(all(q(2,:,:,:,2) == 0.3_R8P) .and. all(q(3,:,:,:,2) == -0.2_R8P), 'capped cells unchanged by the inversion')
call ib%evolve_eikonal(field=field, grid=grid, q=q)
call check(all(ieee_is_finite(q)), 'states finite after an eikonal sweep')
endassociate

print '(A,L1,A,ES10.3,A,I0,A,ES10.3,A,I0,A,ES10.3)', 'on_axis ', on_axis, ': mirror asymmetry ', asym, &
      ', face cells ', n_face_cells, ' error ', err_face, ', bisector cells ', n_axis_cells, ' error ', err_axis
if (failed == 0) then
   print '(A)', 'test_ib_fossil_wedge: all checks passed'
else
   print '(A,I0,A)', 'test_ib_fossil_wedge: ', failed, ' check(s) failed'
   stop 1
endif

contains
   subroutine check(ok, what)
   !< Count a failed check, printing it.
   logical,      intent(in) :: ok   !< Check result.
   character(*), intent(in) :: what !< Check description.

   if (.not. ok) then
      failed = failed + 1
      print '(A)', 'FAILED: '//what
   endif
   endsubroutine check
endprogram test_ib_fossil_wedge
