!< ADAM, the wall inversion on a cell whose distance-function gradient vanishes (issue #170, step 2.3).
program test_ib_invert_guard
!< ADAM, the wall inversion on a cell whose distance-function gradient vanishes (issue #170, step 2.3).
!<
!< `invert_eikonal` reflects the normal momentum of every solid cell along the normal of phi. An analytic circle centred
!< on a cell centre of a grid whose coordinates are exact binary fractions gives phi(i+1) = phi(i-1) and
!< phi(j+1) = phi(j-1) at the centre cell: the gradient is exactly zero there (a medial axis, where the distance is not
!< differentiable). The inversion divided by its modulus and wrote NaN into the momentum. The cell must keep its state.
!< One block of 64 x 64 cells over [-1, 1]^2 (spacing 1/32), null z, circle of radius 0.3 at (0.015625, 0.015625), the
!< centre of cell (33, 33); a uniform state. Exit status 0 when the state stays finite, 1 otherwise.
use :: adam_field_object, only : field_object
use :: adam_grid_object,  only : grid_object
use :: adam_ib_object,    only : ib_object
use :: penf,              only : I4P, R8P
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

implicit none

integer(I4P), parameter :: NC = 64_I4P                         !< Cells per axis.
integer(I4P), parameter :: NGC = 3_I4P                         !< Ghost cells.
type(field_object)      :: field                               !< Coordinates.
type(grid_object)       :: grid                                !< Sizes.
type(ib_object)         :: ib                                  !< One analytic circle.
real(R8P), allocatable  :: q(:,:,:,:,:)                        !< Conservative variables.
integer(I4P)            :: c                                   !< Counter.

grid%ngc = NGC ; grid%ni = NC ; grid%nj = NC ; grid%nk = 1
grid%null_xyz = [.false., .false., .true.]
field%nb = 1 ; field%blocks_number = 1
allocate(field%x_cell(1-NGC:NC+NGC,1), field%y_cell(1-NGC:NC+NGC,1), field%z_cell(1-NGC:1+NGC,1))
do c=1-NGC, NC+NGC
   field%x_cell(c,1) = -1._R8P + (c - 0.5_R8P) / 32._R8P
   field%y_cell(c,1) = field%x_cell(c,1)
enddo
field%z_cell = 0._R8P
ib%solids_number = 1
allocate(ib%definition(1), ib%sphere(1), ib%bc_type(1))
ib%definition(1) = 'analytical_circle'
ib%bc_type(1) = 2
ib%sphere(1)%center = [0.015625_R8P, 0.015625_R8P, 0._R8P]
ib%sphere(1)%radius = 0.3_R8P
ib%sphere(1)%axis = 'z'
allocate(ib%phi(1:2, 1-NGC:NC+NGC, 1-NGC:NC+NGC, 1-NGC:1+NGC, 1:1))
ib%phi = -1._R8P
call ib%compute_phi(field=field, grid=grid)
print '(A,3ES12.4)', 'phi at the centre cell and its x, y neighbours: ', ib%phi(1,33,33,1,1), &
      ib%phi(1,34,33,1,1) - ib%phi(1,32,33,1,1), ib%phi(1,33,34,1,1) - ib%phi(1,33,32,1,1)
allocate(q(5, 1-NGC:NC+NGC, 1-NGC:NC+NGC, 1-NGC:1+NGC, 1:1))
q(1,:,:,:,:) = 1.4_R8P ; q(2,:,:,:,:) = 0.3_R8P ; q(3,:,:,:,:) = -0.2_R8P ; q(4,:,:,:,:) = 0._R8P
q(5,:,:,:,:) = 2.5_R8P
call ib%invert_eikonal(field=field, grid=grid, q=q)
if (all(ieee_is_finite(q))) then
   print '(A)', 'test_ib_invert_guard: all checks passed'
else
   print '(A,I0,A)', 'test_ib_invert_guard: FAILED, ', count(.not. ieee_is_finite(q)), ' non-finite values after the inversion'
   stop 1
endif
endprogram test_ib_invert_guard
