!< ADAM, the [solid_N] input of FOSSIL solids: a load driver for fossil-geometry/load.sh (issue #170, step 2.1).
program test_ib_fossil_load
!< ADAM, the [solid_N] input of FOSSIL solids: a load driver for fossil-geometry/load.sh (issue #170, step 2.1).
!<
!< `test_ib_fossil_load <input.ini>` initializes `ib_object` from the input, on a one-block grid whose null axes are
!< `[test].null_x/null_y/null_z` (default none), and prints the solids' description and `LOADED <n> solids`. Exit status 0
!< on success; an input `ib_object` refuses stops with status 1 and its message (load.sh checks both).
use :: adam_field_object, only : field_object
use :: adam_grid_object,  only : grid_object
use :: adam_ib_object,    only : ib_object
use :: adam_ini_library,  only : ini_get, ini_load
use :: finer,             only : file_ini
use :: penf,              only : I4P

implicit none

type(file_ini)     :: ini        !< Input.
type(field_object) :: field      !< One-block field.
type(grid_object)  :: grid       !< Grid sizes and null axes.
type(ib_object)    :: ib         !< IB under test.
character(999)     :: input_file !< Input file name.

if (command_argument_count() /= 1) then
   print '(A)', 'usage: test_ib_fossil_load <input.ini>'
   stop 1
endif
call get_command_argument(1, input_file)
call ini_load(filename=trim(input_file), ini=ini)
call ini_get(ini, 'test', 'null_x', grid%null_xyz(1), default=.false.)
call ini_get(ini, 'test', 'null_y', grid%null_xyz(2), default=.false.)
call ini_get(ini, 'test', 'null_z', grid%null_xyz(3), default=.false.)
grid%ngc = 2
grid%ni = 4 ; grid%nj = 4 ; grid%nk = 4
field%nb = 1
field%blocks_number = 1
call ib%initialize(field=field, grid=grid, file_parameters=ini)
print '(A,I0,A)', 'LOADED ', ib%solids_number, ' solids'
endprogram test_ib_fossil_load
