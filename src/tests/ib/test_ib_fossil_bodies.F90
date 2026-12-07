!< ADAM, geometry check of the FOSSIL bodies written by make_bodies.py (issue #170, G1).
program test_ib_fossil_bodies
!< ADAM, geometry check of the FOSSIL bodies written by make_bodies.py (issue #170, G1).
!<
!< Reads the manifest written by `src/tests/flume/geometry/make_bodies.py` (one body per line:
!< `<stl|curve> <file> <exact volume or area> <sagitta> <reference radius>`) and loads every body with FOSSIL, the path
!< the solids of #170 take. An STL must be watertight, manifold and a volume; a curve must be valid (closed, oriented
!< counter-clockwise, no zero-length segment, no self-intersection). Every body is inscribed in its analytic surface
!< within the sagitta s, so the faceted volume (area) V_h lies in [V (1 - 2 s / R), V], up to round-off: the bound
!< checked is `0 <= (V - V_h) / V <= 2 s / R + 1e-12`. Usage: `test_ib_fossil_bodies <manifest>`. Exit status 0 when
!< every check passes, 1 otherwise.
use :: fossil, only : surface_stl_object, curve_object, CURVE_VALID
use :: penf,   only : I4P, R8P

implicit none

type(surface_stl_object) :: surface             !< FOSSIL surface.
type(curve_object)       :: curve               !< FOSSIL curve.
character(1024)          :: manifest, line      !< Manifest file, line.
character(16)            :: kind                !< Body kind.
character(1000)          :: file_name           !< Body file.
real(R8P)                :: exact, sagitta, rref !< Exact volume (area), sagitta, reference radius.
real(R8P)                :: measured, deficit   !< Faceted volume (area), relative deficit.
integer(I4P)             :: u, ios, st, bodies  !< Unit, statuses, bodies checked.
integer(I4P)             :: failed              !< Failed checks.

failed = 0
bodies = 0
if (command_argument_count() /= 1) then
   print '(A)', 'usage: test_ib_fossil_bodies <manifest>'
   stop 1
endif
call get_command_argument(1, manifest)
open(newunit=u, file=trim(manifest), action='read', status='old', iostat=ios)
if (ios /= 0) then
   print '(A)', 'test_ib_fossil_bodies: cannot open '//trim(manifest)
   stop 1
endif
do
   read(u, '(A)', iostat=ios) line
   if (ios /= 0) exit
   if (len_trim(line) == 0) cycle
   ! split by blanks: list-directed input would end the file name at its first '/'
   line = adjustl(line)
   kind = line(1:index(line, ' ') - 1) ; line = adjustl(line(index(line, ' '):))
   file_name = line(1:index(line, ' ') - 1) ; line = adjustl(line(index(line, ' '):))
   read(line, *) exact, sagitta, rref
   bodies = bodies + 1
   select case(trim(kind))
   case('stl')
      call surface%load_from_file(file_name=trim(file_name), guess_format=.true., status=st)
      call check(st == 0, trim(file_name)//': load_from_file status 0')
      call check(surface%is_watertight(), trim(file_name)//': watertight')
      call check(surface%is_manifold(), trim(file_name)//': manifold')
      call check(surface%is_volume(), trim(file_name)//': volume')
      measured = surface%get_volume()
   case('curve')
      call curve%load_from_file(file_name=trim(file_name), normal_axis=3_I4P, status=st)
      call check(st == 0, trim(file_name)//': load_from_file status 0')
      call check(curve%check_validity(check_self_intersections=.true.) == CURVE_VALID, trim(file_name)//': valid curve')
      measured = curve%get_area()
   case default
      call check(.false., 'unknown body kind '//trim(kind))
      cycle
   endselect
   deficit = (exact - measured) / exact
   print '(A,A,A,ES12.5,A,ES10.3,A,ES10.3)', trim(kind), ' ', trim(file_name), measured, &
         ', relative deficit ', deficit, ', bound 2 s / R ', 2._R8P * sagitta / rref
   call check(deficit >= -1.e-12_R8P .and. deficit <= 2._R8P * sagitta / rref + 1.e-12_R8P, &
              trim(file_name)//': faceted volume within the sagitta bound')
enddo
close(u)
call check(bodies > 0, 'the manifest lists at least one body')
if (failed == 0) then
   print '(A,I0,A)', 'test_ib_fossil_bodies: all checks passed (', bodies, ' bodies)'
else
   print '(A,I0,A)', 'test_ib_fossil_bodies: ', failed, ' check(s) failed'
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
endprogram test_ib_fossil_bodies
