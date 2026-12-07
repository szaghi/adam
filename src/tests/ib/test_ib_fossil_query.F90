!< ADAM, test that FOSSIL links into ADAM and answers distance queries against an analytic sphere (issue #170, step 0.1).
program test_ib_fossil_query
!< ADAM, test that FOSSIL links into ADAM and answers distance queries against an analytic sphere (issue #170, step 0.1).
!<
!< An icosphere (an icosahedron subdivided `LEVELS` times, vertices on the sphere of centre `CENTER` and radius `RADIUS`) is
!< written as an ASCII STL file and loaded by FOSSIL's `load_from_file`, the path every STL solid of ADAM takes. FOSSIL's
!< signed distance (negative inside) is checked at `NP` deterministic points of the box `CENTER +- 2 RADIUS` against the
!< distance from the sphere, `|p - c| - R`. The icosphere is convex with its vertices on the sphere, so the Hausdorff
!< distance between the two surfaces is the sagitta `s = R - min_f d_f` (`d_f` the distance from the centre to the plane
!< of facet f), and the two signed distance functions differ by at most `s` everywhere: the bound checked is
!< `|d_FOSSIL - d_sphere| <= s + 1e-13 R`. The surface must also be watertight, manifold and a volume, every normal unit,
!< and every foot point within 1e-13 R of the faceted surface (its distance to the polyhedron is 0).
!<
!< On the OpenACC build (`DEV_OAC`) the same points are queried on the device (`enter_device`, `query_many_device`) and
!< the distances, feet and normals must be bitwise equal to the host's. Exit status 0 when every check passes, 1 otherwise.
use :: fossil, only : surface_stl_object, SIGN_PSEUDO_NORMAL, STATUS_OK
use :: penf,   only : I4P, R8P
use :: vecfor, only : vector_R8P

implicit none

integer(I4P), parameter :: LEVELS    = 3_I4P                                   !< Subdivision levels (20 x 4^3 = 1280 facets).
integer(I4P), parameter :: NP        = 1000_I4P                                !< Query points.
real(R8P),    parameter :: CENTER(3) = [0.1_R8P, -0.2_R8P, 0.3_R8P]            !< Sphere centre.
real(R8P),    parameter :: RADIUS    = 0.5_R8P                                 !< Sphere radius.
character(*), parameter :: STL_FILE  = 'test_ib_fossil_query.stl'              !< Scratch STL file.
type(surface_stl_object)  :: surface                                           !< FOSSIL surface.
real(R8P), allocatable    :: tri(:,:,:)                                        !< Icosphere facets [3 coords, 3 vertices, nf].
type(vector_R8P)          :: points(NP)                                        !< Query points.
real(R8P)                 :: d(NP), foot(3,NP), nrm(3,NP)                      !< Host distances, feet, normals.
real(R8P)                 :: d_sphere, sagitta, err, err_max, x(3)             !< Reference, bound, errors, point.
integer(I4P)              :: failed, st, i                                     !< Failed checks, status, counter.
#ifdef DEV_OAC
real(R8P)                 :: dd(NP), foot_d(3,NP), nrm_d(3,NP)                 !< Device distances, feet, normals.
integer(I4P)              :: mismatches                                        !< Device/host mismatches.
#endif

failed = 0
call make_icosphere(levels=LEVELS, tri=tri)
sagitta = icosphere_sagitta(tri)
call write_stl(tri=tri, file_name=STL_FILE)
call surface%load_from_file(file_name=STL_FILE, guess_format=.true., status=st)
call check(st == 0, 'load_from_file status 0')
call check(surface%get_facets_number() == size(tri, dim=3), 'facet count')
call check(surface%is_watertight(), 'watertight')
call check(surface%is_manifold(), 'manifold')
call check(surface%is_volume(), 'volume')

do i=1, NP
   x = CENTER + 2._R8P * RADIUS * (2._R8P * [lcg(3*i-2), lcg(3*i-1), lcg(3*i)] - 1._R8P)
   points(i)%x = x(1) ; points(i)%y = x(2) ; points(i)%z = x(3)
enddo
call surface%query_many(points=points, distances=d, closest_points=foot, normals=nrm, &
                        is_signed=.true., sign_algorithm=SIGN_PSEUDO_NORMAL, status=st)
call check(st == STATUS_OK, 'query_many status')
err_max = 0._R8P
do i=1, NP
   d_sphere = sqrt((points(i)%x - CENTER(1))**2 + (points(i)%y - CENTER(2))**2 + (points(i)%z - CENTER(3))**2) - RADIUS
   err = abs(d(i) - d_sphere)
   err_max = max(err_max, err)
   if (err > sagitta + 1.e-13_R8P * RADIUS) call check(.false., 'distance within the sagitta bound')
   if (abs(norm2(nrm(:,i)) - 1._R8P) > 1.e-13_R8P) call check(.false., 'unit normal')
   if (polyhedron_distance(foot(:,i), tri) > 1.e-13_R8P * RADIUS) call check(.false., 'foot on the faceted surface')
enddo
print '(A,I0,A,ES10.3,A,ES10.3)', 'facets ', size(tri, dim=3), ', sagitta ', sagitta, ', max |d_FOSSIL - d_sphere| ', err_max

#ifdef DEV_OAC
call surface%enter_device
call surface%query_many_device(points=points, distances=dd, closest_points=foot_d, normals=nrm_d, &
                               is_signed=.true., sign_algorithm=SIGN_PSEUDO_NORMAL, status=st)
call check(st == STATUS_OK, 'query_many_device status')
mismatches = count(dd /= d) + count(any(foot_d /= foot, dim=1)) + count(any(nrm_d /= nrm, dim=1))
print '(A,I0,A,ES10.3)', 'device vs host mismatches ', mismatches, ', max |d_device - d_host| ', maxval(abs(dd - d))
call check(mismatches == 0, 'device bitwise equal to host')
call surface%exit_device
#endif

open(newunit=st, file=STL_FILE) ; close(st, status='delete')
if (failed == 0) then
   print '(A)', 'test_ib_fossil_query: all checks passed'
else
   print '(A,I0,A)', 'test_ib_fossil_query: ', failed, ' check(s) failed'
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

   pure function lcg(k) result(r)
   !< Deterministic pseudo-random number in [0, 1) of index k (a fixed-seed linear congruential map).
   integer(I4P), intent(in) :: k !< Index.
   real(R8P)                :: r !< Number.
   integer(8)               :: s !< State.

   s = modulo(1103515245_8 * int(k, 8) * 2654435761_8 + 12345_8, 2147483648_8)
   s = modulo(1103515245_8 * s + 12345_8, 2147483648_8)
   r = real(s, R8P) / 2147483648._R8P
   endfunction lcg

   subroutine make_icosphere(levels, tri)
   !< Icosahedron subdivided `levels` times, vertices projected on the sphere, facets oriented outward.
   integer(I4P),           intent(in)  :: levels     !< Subdivision levels.
   real(R8P), allocatable, intent(out) :: tri(:,:,:) !< Facets [3, 3, nf].
   real(R8P), allocatable              :: new(:,:,:) !< Subdivided facets.
   real(R8P)                           :: v(3,12), m(3,3), t !< Icosahedron vertices, mid points, golden ratio.
   integer(I4P), parameter             :: f(3,20) = reshape([1,12,6, 1,6,2, 1,2,8, 1,8,11, 1,11,12, 2,6,10, 6,12,5, &
                                                             12,11,3, 11,8,7, 8,2,9, 4,10,5, 4,5,3, 4,3,7, 4,7,9, &
                                                             4,9,10, 5,10,6, 3,5,12, 7,3,11, 9,7,8, 10,9,2], [3,20])
   integer(I4P)                        :: l, k, n    !< Counters.

   t = (1._R8P + sqrt(5._R8P)) / 2._R8P
   v = reshape([-1._R8P, t, 0._R8P,  1._R8P, t, 0._R8P,  -1._R8P,-t, 0._R8P,  1._R8P,-t, 0._R8P, &
                 0._R8P,-1._R8P, t,  0._R8P, 1._R8P, t,   0._R8P,-1._R8P,-t,  0._R8P, 1._R8P,-t, &
                 t, 0._R8P,-1._R8P,  t, 0._R8P, 1._R8P,  -t, 0._R8P,-1._R8P, -t, 0._R8P, 1._R8P], [3,12])
   allocate(tri(3,3,20))
   do k=1, 20
      do l=1, 3
         tri(:,l,k) = v(:,f(l,k))
      enddo
   enddo
   do l=1, levels
      n = size(tri, dim=3)
      allocate(new(3,3,4*n))
      do k=1, n
         m(:,1) = 0.5_R8P * (tri(:,1,k) + tri(:,2,k))
         m(:,2) = 0.5_R8P * (tri(:,2,k) + tri(:,3,k))
         m(:,3) = 0.5_R8P * (tri(:,3,k) + tri(:,1,k))
         new(:,:,4*k-3) = reshape([tri(:,1,k), m(:,1), m(:,3)], [3,3])
         new(:,:,4*k-2) = reshape([m(:,1), tri(:,2,k), m(:,2)], [3,3])
         new(:,:,4*k-1) = reshape([m(:,3), m(:,2), tri(:,3,k)], [3,3])
         new(:,:,4*k  ) = reshape([m(:,1), m(:,2), m(:,3)], [3,3])
      enddo
      call move_alloc(new, tri)
   enddo
   do k=1, size(tri, dim=3)
      do l=1, 3
         tri(:,l,k) = CENTER + RADIUS * tri(:,l,k) / norm2(tri(:,l,k))
      enddo
      if (dot_product(cross(tri(:,2,k) - tri(:,1,k), tri(:,3,k) - tri(:,1,k)), &
                      sum(tri(:,:,k), dim=2) / 3._R8P - CENTER) < 0._R8P) then
         m(:,1) = tri(:,2,k) ; tri(:,2,k) = tri(:,3,k) ; tri(:,3,k) = m(:,1)
      endif
   enddo
   endsubroutine make_icosphere

   pure function cross(a, b) result(c)
   !< Cross product.
   real(R8P), intent(in) :: a(3), b(3) !< Vectors.
   real(R8P)             :: c(3)       !< a x b.

   c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
   endfunction cross

   pure function icosphere_sagitta(tri) result(s)
   !< Sagitta of the icosphere: R minus the smallest distance from the centre to a facet plane.
   real(R8P), intent(in) :: tri(:,:,:) !< Facets.
   real(R8P)             :: s          !< Sagitta.
   real(R8P)             :: n(3)       !< Facet normal.
   integer(I4P)          :: k          !< Counter.

   s = 0._R8P
   do k=1, size(tri, dim=3)
      n = cross(tri(:,2,k) - tri(:,1,k), tri(:,3,k) - tri(:,1,k))
      n = n / norm2(n)
      s = max(s, RADIUS - abs(dot_product(tri(:,1,k) - CENTER, n)))
   enddo
   endfunction icosphere_sagitta

   pure function polyhedron_distance(p, tri) result(dist)
   !< Unsigned distance from p to the union of the facets (brute force, closest point on each triangle).
   real(R8P), intent(in) :: p(3)       !< Point.
   real(R8P), intent(in) :: tri(:,:,:) !< Facets.
   real(R8P)             :: dist       !< Distance.
   integer(I4P)          :: k          !< Counter.

   dist = huge(1._R8P)
   do k=1, size(tri, dim=3)
      dist = min(dist, norm2(p - closest_on_triangle(p, tri(:,1,k), tri(:,2,k), tri(:,3,k))))
   enddo
   endfunction polyhedron_distance

   pure function closest_on_triangle(p, a, b, c) result(q)
   !< Closest point of the triangle abc to p (Ericson, Real-Time Collision Detection, 5.1.5).
   real(R8P), intent(in) :: p(3), a(3), b(3), c(3) !< Point, vertices.
   real(R8P)             :: q(3)                   !< Closest point.
   real(R8P)             :: ab(3), ac(3), ap(3), bp(3), cp(3), d1, d2, d3, d4, d5, d6, va, vb, vc, v, w, den

   ab = b - a ; ac = c - a ; ap = p - a
   d1 = dot_product(ab, ap) ; d2 = dot_product(ac, ap)
   if (d1 <= 0._R8P .and. d2 <= 0._R8P) then ; q = a ; return ; endif
   bp = p - b ; d3 = dot_product(ab, bp) ; d4 = dot_product(ac, bp)
   if (d3 >= 0._R8P .and. d4 <= d3) then ; q = b ; return ; endif
   vc = d1 * d4 - d3 * d2
   if (vc <= 0._R8P .and. d1 >= 0._R8P .and. d3 <= 0._R8P) then ; q = a + d1 / (d1 - d3) * ab ; return ; endif
   cp = p - c ; d5 = dot_product(ab, cp) ; d6 = dot_product(ac, cp)
   if (d6 >= 0._R8P .and. d5 <= d6) then ; q = c ; return ; endif
   vb = d5 * d2 - d1 * d6
   if (vb <= 0._R8P .and. d2 >= 0._R8P .and. d6 <= 0._R8P) then ; q = a + d2 / (d2 - d6) * ac ; return ; endif
   va = d3 * d6 - d5 * d4
   if (va <= 0._R8P .and. (d4 - d3) >= 0._R8P .and. (d5 - d6) >= 0._R8P) then
      q = b + (d4 - d3) / ((d4 - d3) + (d5 - d6)) * (c - b) ; return
   endif
   den = 1._R8P / (va + vb + vc) ; v = vb * den ; w = vc * den
   q = a + ab * v + ac * w
   endfunction closest_on_triangle

   subroutine write_stl(tri, file_name)
   !< Write the facets as an ASCII STL file (full precision).
   real(R8P),    intent(in) :: tri(:,:,:) !< Facets.
   character(*), intent(in) :: file_name  !< File name.
   real(R8P)                :: n(3)       !< Facet normal.
   integer(I4P)             :: u, k, l    !< Unit, counters.

   open(newunit=u, file=file_name, action='write', status='replace')
   write(u, '(A)') 'solid icosphere'
   do k=1, size(tri, dim=3)
      n = cross(tri(:,2,k) - tri(:,1,k), tri(:,3,k) - tri(:,1,k))
      n = n / norm2(n)
      write(u, '(A,3(1X,ES24.16E3))') '  facet normal', n
      write(u, '(A)') '    outer loop'
      do l=1, 3
         write(u, '(A,3(1X,ES24.16E3))') '      vertex', tri(:,l,k)
      enddo
      write(u, '(A)') '    endloop'
      write(u, '(A)') '  endfacet'
   enddo
   write(u, '(A)') 'endsolid icosphere'
   close(u)
   endsubroutine write_stl
endprogram test_ib_fossil_query
