!< ADAM, exact wall points of the immersed solids: foot point, normal, distance, feature (issue #178 1.1, IV-1).
program test_ib_geometry
!< ADAM, exact wall points of the immersed solids: foot point, normal, distance, feature (issue #178 1.1, IV-1).
!<
!< The sharp closure takes the wall position and direction from the foot point P_a and normal n of each ghost point, so
!< they must be exact (`adam_ib_geometry_library`) or, for a faceted FOSSIL surface, converge with the facet size:
!<
!< 1. **Analytic solids, both sides of the wall.** At deterministic points around a sphere, a circle (each axis) and a
!<    rectangle (each axis), solid inside and `inside_fluid`: the foot lies on the wall (|P_a - c| = R, or on a face),
!<    n is a unit vector, x = P_a + s d n with d the returned distance and s = +1 where x is in the solid, -1 in the
!<    fluid, and d equals |phi(x)| of the closed form; every relation to 1e-14 of the size. The circle and rectangle keep
!<    the coordinate along their axis.
!< 2. **Rectangle corners.** Outside points beyond a corner have `feature = 1` and the normal from the corner to x (the
!<    vertex fan); beyond a face `feature = 0` and the face normal.
!< 3. **Ties.** The centre of a sphere and of a circle, and a point equidistant from two faces of a rectangle, return
!<    `found = .false.`
!< 4. **FOSSIL convergence.** Icospheres of 320, 1280 and 5120 facets on a sphere, at points within 0.1 R of the wall:
!<    the wall position converges as the sagitta, O(l^2) in the facet size l (the signed distance and the radial offset
!<    of FOSSIL's foot points from the sphere, order >= 1.8 between the finest pair), the wall direction as O(l) (the
!<    normals, order >= 0.8, measured 0.90 with FOSSIL's facet and pseudo-normals). The foot point itself also moves
!<    along the wall by O(l) times the distance from it (the facet's plane is tilted by O(l / R)): that part is not a
!<    wall error and is not checked.
!<
!< No MPI run. Exit status 0 when every check passes, 1 otherwise.
use :: adam_ib_geometry_library, only : convex_edge_tie, wall_point_circle, wall_point_rectangle, wall_point_sphere
use :: fossil,                   only : surface_stl_object, SIGN_PSEUDO_NORMAL, STATUS_OK
use :: penf,                     only : I4P, R8P
use :: vecfor,                   only : vector_R8P

implicit none

real(R8P),    parameter :: CENTER(3) = [0.1_R8P, -0.2_R8P, 0.3_R8P] !< Centre of every solid.
real(R8P),    parameter :: RADIUS    = 0.5_R8P                     !< Sphere and circle radius.
real(R8P),    parameter :: EDGE(2)   = [0.8_R8P, 0.5_R8P]          !< Rectangle sides.
real(R8P),    parameter :: TOL       = 1.e-14_R8P                  !< Relative tolerance of the exact relations.
integer(I4P), parameter :: NP        = 2000_I4P                    !< Points per solid.
integer(I4P)            :: failed = 0                              !< Failed checks.
real(R8P)               :: worst                                   !< Worst relative residual of a family.
integer(I4P)            :: ax, side                                !< Axis, side of the wall.

! 1. analytic solids, both sides of the wall
do side=0, 1
   worst = sphere_residual(inside_fluid=side == 1)
   call check(worst <= TOL, 'sphere'//merge(' (inside = fluid)', '                 ', side == 1), worst)
   do ax=1, 3
      worst = circle_residual(axis=ax, inside_fluid=side == 1)
      call check(worst <= TOL, 'circle, axis '//'xyz'(ax:ax)//merge(' (inside = fluid)', '                 ', side == 1), worst)
      worst = rectangle_residual(axis=ax, inside_fluid=side == 1)
      call check(worst <= TOL, 'rectangle, axis '//'xyz'(ax:ax)//merge(' (inside = fluid)', '                 ', side == 1), &
                 worst)
   enddo
enddo
! 2. rectangle corners and faces from outside
call check_corners
! 3. ties
call check_ties
! 4. FOSSIL convergence
call check_fossil
call check_convex_ties

if (failed == 0) then
   print '(A)', 'test_ib_geometry: all checks passed'
else
   print '(A,I0,A)', 'test_ib_geometry: FAILED, ', failed, ' check(s)'
   stop 1
endif

contains
   subroutine check(ok, label, value)
   !< Print a check and count a failure.
   logical,      intent(in) :: ok    !< Outcome.
   character(*), intent(in) :: label !< What.
   real(R8P),    intent(in) :: value !< Measured value.

   print '(A,ES10.3,A)', label//': ', value, merge(': PASS', ': FAIL', ok)
   if (.not.ok) failed = failed + 1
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

   pure function point(i, half) result(x)
   !< Deterministic point i of the box CENTER +- half.
   integer(I4P), intent(in) :: i    !< Index.
   real(R8P),    intent(in) :: half !< Half side.
   real(R8P)                :: x(3) !< Point.

   x = CENTER + half * (2._R8P * [lcg(3*i-2), lcg(3*i-1), lcg(3*i)] - 1._R8P)
   endfunction point

   function sphere_residual(inside_fluid) result(worst)
   !< Worst relative residual of the exact relations of the sphere's wall points.
   logical, intent(in) :: inside_fluid !< The solid is the outside.
   real(R8P)           :: worst        !< Worst residual.
   real(R8P)           :: x(3), foot(3), n(3), d, phi, s !< Point, wall point, closed-form phi, side.
   integer(I4P)        :: i, feature   !< Counter, feature.
   logical             :: found        !< Unique foot.

   worst = 0._R8P
   do i=1, NP
      x = point(i, 2._R8P * RADIUS)
      call wall_point_sphere(center=CENTER, radius=RADIUS, inside_fluid=inside_fluid, x=x, foot=foot, normal=n, &
                             distance=d, feature=feature, found=found)
      phi = RADIUS - norm2(x - CENTER) ; if (inside_fluid) phi = -phi
      s = sign(1._R8P, phi)
      worst = max(worst, abs(norm2(foot - CENTER) - RADIUS) / RADIUS, abs(norm2(n) - 1._R8P), &
                  norm2(x - (foot + s * d * n)) / RADIUS, abs(d - abs(phi)) / RADIUS, merge(0._R8P, 1._R8P, found), &
                  real(feature, R8P))
   enddo
   endfunction sphere_residual

   function circle_residual(axis, inside_fluid) result(worst)
   !< Worst relative residual of the exact relations of a circle's wall points.
   integer(I4P), intent(in) :: axis         !< Axis.
   logical,      intent(in) :: inside_fluid !< The solid is the outside.
   real(R8P)                :: worst        !< Worst residual.
   real(R8P)                :: x(3), foot(3), n(3), d, phi, s, r(3) !< Point, wall point, closed-form phi, side.
   integer(I4P)             :: i, feature   !< Counter, feature.
   logical                  :: found        !< Unique foot.

   worst = 0._R8P
   do i=1, NP
      x = point(i, 2._R8P * RADIUS)
      call wall_point_circle(center=CENTER, radius=RADIUS, axis=axis, inside_fluid=inside_fluid, x=x, foot=foot, &
                             normal=n, distance=d, feature=feature, found=found)
      r = x - CENTER ; r(axis) = 0._R8P
      phi = RADIUS - norm2(r) ; if (inside_fluid) phi = -phi
      s = sign(1._R8P, phi)
      r = foot - CENTER ; r(axis) = 0._R8P
      worst = max(worst, abs(norm2(r) - RADIUS) / RADIUS, abs(norm2(n) - 1._R8P), abs(n(axis)), &
                  abs(foot(axis) - x(axis)) / RADIUS, norm2(x - (foot + s * d * n)) / RADIUS, &
                  abs(d - abs(phi)) / RADIUS, merge(0._R8P, 1._R8P, found), real(feature, R8P))
   enddo
   endfunction circle_residual

   function rectangle_residual(axis, inside_fluid) result(worst)
   !< Worst relative residual of the exact relations of a rectangle's wall points.
   integer(I4P), intent(in) :: axis         !< Axis.
   logical,      intent(in) :: inside_fluid !< The solid is the outside.
   real(R8P)                :: worst        !< Worst residual.
   real(R8P)                :: x(3), foot(3), n(3), d, phi, s, h(2), r(2), on_wall !< Point, wall point, phi, side.
   integer(I4P)             :: i, feature, a(2) !< Counter, feature, in-plane axes.
   logical                  :: found        !< Unique foot.

   a = pack([1_I4P, 2_I4P, 3_I4P], [1_I4P, 2_I4P, 3_I4P] /= axis)
   h = 0.5_R8P * EDGE
   worst = 0._R8P
   do i=1, NP
      x = point(i, EDGE(1))
      call wall_point_rectangle(center=CENTER, edge=EDGE, axis=axis, inside_fluid=inside_fluid, x=x, foot=foot, &
                                normal=n, distance=d, feature=feature, found=found)
      r = x(a) - CENTER(a)
      if (all(abs(r) < h)) then
         phi = minval(h - abs(r))                                          ! inside: the nearest face
      else
         phi = -norm2(max(abs(r) - h, 0._R8P))                             ! outside: the distance to the rectangle
      endif
      if (inside_fluid) phi = -phi
      s = sign(1._R8P, phi)
      r = foot(a) - CENTER(a)
      on_wall = min(abs(abs(r(1)) - h(1)) + max(abs(r(2)) - h(2), 0._R8P), &
                    abs(abs(r(2)) - h(2)) + max(abs(r(1)) - h(1), 0._R8P)) ! zero on the boundary of the rectangle
      worst = max(worst, on_wall / h(2), abs(norm2(n) - 1._R8P), abs(n(axis)), abs(foot(axis) - x(axis)) / h(2), &
                  norm2(x - (foot + s * d * n)) / h(2), abs(d - abs(phi)) / h(2), merge(0._R8P, 1._R8P, found))
   enddo
   endfunction rectangle_residual

   subroutine check_corners
   !< Rectangle (axis z): beyond a corner the vertex fan, beyond a face its normal.
   real(R8P)    :: x(3), foot(3), n(3), d, err, corner(3) !< Point, wall point, error, corner.
   integer(I4P) :: feature, ok_count                     !< Feature, passed sub-checks.
   logical      :: found                                 !< Unique foot.

   ok_count = 0
   corner = CENTER + [0.5_R8P * EDGE(1), 0.5_R8P * EDGE(2), 0._R8P]
   x = corner + [0.3_R8P, 0.1_R8P, 0.05_R8P]
   call wall_point_rectangle(center=CENTER, edge=EDGE, axis=3_I4P, inside_fluid=.false., x=x, foot=foot, normal=n, &
                             distance=d, feature=feature, found=found)
   err = norm2(foot(1:2) - corner(1:2)) + norm2(n(1:2) + [0.3_R8P, 0.1_R8P] / norm2([0.3_R8P, 0.1_R8P]))
   if (feature == 1 .and. found .and. err <= TOL) ok_count = ok_count + 1
   x = CENTER + [0.5_R8P * EDGE(1) + 0.2_R8P, 0.1_R8P, 0._R8P]
   call wall_point_rectangle(center=CENTER, edge=EDGE, axis=3_I4P, inside_fluid=.false., x=x, foot=foot, normal=n, &
                             distance=d, feature=feature, found=found)
   err = err + norm2(n - [-1._R8P, 0._R8P, 0._R8P]) + abs(d - 0.2_R8P)
   if (feature == 0 .and. found) ok_count = ok_count + 1
   call check(ok_count == 2 .and. err <= 10._R8P * TOL, 'rectangle: corner vertex fan and face normal from outside', err)
   endsubroutine check_corners

   subroutine check_ties
   !< The centre of a sphere and a circle, a point equidistant from two faces of a rectangle: no unique foot.
   real(R8P)    :: foot(3), n(3), d !< Wall point.
   integer(I4P) :: feature, ties    !< Feature, ties found.
   logical      :: found            !< Unique foot.

   ties = 0
   call wall_point_sphere(center=CENTER, radius=RADIUS, inside_fluid=.false., x=CENTER, foot=foot, normal=n, &
                          distance=d, feature=feature, found=found)
   if (.not.found) ties = ties + 1
   call wall_point_circle(center=CENTER, radius=RADIUS, axis=3_I4P, inside_fluid=.false., x=CENTER + [0._R8P, 0._R8P, 1._R8P], &
                          foot=foot, normal=n, distance=d, feature=feature, found=found)
   if (.not.found) ties = ties + 1
   ! 0.25 from the faces x = 0.5 and y = 0.25 of a 1 x 0.5 rectangle at the origin (exact binary fractions)
   call wall_point_rectangle(center=[0._R8P, 0._R8P, 0._R8P], edge=[1._R8P, 0.5_R8P], axis=3_I4P, inside_fluid=.false., &
                             x=[0.25_R8P, 0._R8P, 0._R8P], foot=foot, normal=n, distance=d, feature=feature, found=found)
   if (.not.found) ties = ties + 1
   call check(ties == 3, 'ties: no unique foot point at the 3 medial-axis points (count of ties found)', real(ties, R8P))
   endsubroutine check_ties

   subroutine check_fossil
   !< FOSSIL foot points on icospheres against the analytic sphere: order >= 1.8 in the facet size.
   type(surface_stl_object) :: surface        !< FOSSIL surface.
   real(R8P), allocatable   :: tri(:,:,:)     !< Facets.
   type(vector_R8P)         :: points(NP)     !< Query points.
   real(R8P)                :: dd(NP), foot(3,NP), nrm(3,NP), x(3), fa(3), na(3), d, ell(3), order !< Data.
   real(R8P)                :: err_d(3), err_r(3), err_n(3) !< Distance, radial and normal errors per level.
   integer(I4P)             :: lev, i, st, feature, cnt !< Counters, status.
   logical                  :: found          !< Unique foot.
   character(*), parameter  :: STL = 'test_ib_geometry.stl' !< Scratch file.

   cnt = 0
   do i=1, NP*10
      x = point(i, 1.2_R8P * RADIUS)
      if (abs(norm2(x - CENTER) - RADIUS) > 0.1_R8P * RADIUS) cycle
      cnt = cnt + 1
      points(cnt)%x = x(1) ; points(cnt)%y = x(2) ; points(cnt)%z = x(3)
      if (cnt == NP) exit
   enddo
   do lev=2, 4
      call make_icosphere(levels=lev, tri=tri)
      ell(lev-1) = norm2(tri(:,2,1) - tri(:,1,1))
      call write_stl(tri=tri, file_name=STL)
      call surface%load_from_file(file_name=STL, guess_format=.true., status=st)
      call surface%query_many(points=points(1:cnt), distances=dd(1:cnt), closest_points=foot(:,1:cnt), &
                              normals=nrm(:,1:cnt), is_signed=.true., sign_algorithm=SIGN_PSEUDO_NORMAL, status=st)
      err_d(lev-1) = 0._R8P ; err_r(lev-1) = 0._R8P ; err_n(lev-1) = 0._R8P
      do i=1, cnt
         x = [points(i)%x, points(i)%y, points(i)%z]
         call wall_point_sphere(center=CENTER, radius=RADIUS, inside_fluid=.false., x=x, foot=fa, normal=na, distance=d, &
                                feature=feature, found=found)
         ! FOSSIL: negative inside, normals outward; the library: phi positive inside, normals into the solid
         err_d(lev-1) = max(err_d(lev-1), abs(abs(dd(i)) - d))
         err_r(lev-1) = max(err_r(lev-1), abs(norm2(foot(:,i) - CENTER) - RADIUS))
         err_n(lev-1) = max(err_n(lev-1), norm2(nrm(:,i) / norm2(nrm(:,i)) + na))
      enddo
      print '(A,I0,A,I0,A,ES10.3,A,3ES10.3)', 'FOSSIL icosphere level ', lev, ', ', size(tri, dim=3), ' facets: edge ', &
            ell(lev-1), ', max errors distance, radial, normal ', err_d(lev-1), err_r(lev-1), err_n(lev-1)
      call surface%destroy
   enddo
   open(newunit=i, file=STL) ; close(i, status='delete')
   order = log(err_d(2) / err_d(3)) / log(ell(2) / ell(3))
   call check(order >= 1.8_R8P, 'FOSSIL wall distance: order in the facet size, finest pair (>= 1.8)', order)
   order = log(err_r(2) / err_r(3)) / log(ell(2) / ell(3))
   call check(order >= 1.8_R8P, 'FOSSIL foot points, radial offset: order in the facet size, finest pair (>= 1.8)', order)
   order = log(err_n(2) / err_n(3)) / log(ell(2) / ell(3))
   call check(order >= 0.8_R8P, 'FOSSIL normals: order in the facet size, finest pair (>= 0.8; measured 0.90)', order)
   endsubroutine check_fossil

   subroutine check_convex_ties
   !< FOSSIL's ambiguous feet and the rule that keeps them (issue #178 3.2): inside a cube, a point on the bisector of
   !< an edge is ambiguous (two faces at the same distance) and accepted (its feet 90 degrees apart); at the middle of a
   !< thin slab the point is ambiguous and refused (its feet on opposed faces).
   type(surface_stl_object) :: surface               !< FOSSIL surface.
   real(R8P), allocatable   :: tri(:,:,:)            !< Facets.
   type(vector_R8P)         :: pts(1)                !< Query point.
   real(R8P)                :: dd(1), foot(3,1), f2(3,1), x(3) !< Distance, feet, point.
   logical                  :: amb(1), ok(2)         !< FOSSIL tie, the rule's answers.
   integer(I4P)             :: st, c                 !< Status, case.
   character(*), parameter  :: STL = 'test_ib_geometry_box.stl' !< Scratch file.

   do c=1, 2
      if (c == 1) then
         call make_box(lo=[-1._R8P, -1._R8P, -1._R8P], hi=[1._R8P, 1._R8P, 1._R8P], tri=tri)
         x = [0.875_R8P, 0.875_R8P, 0.125_R8P] ! the bisector of the edge x = y = 1
      else
         call make_box(lo=[-1._R8P, -1._R8P, -0.0625_R8P], hi=[1._R8P, 1._R8P, 0.0625_R8P], tri=tri)
         x = [0.125_R8P, -0.25_R8P, 0._R8P]    ! the middle of the slab
      endif
      call write_stl(tri=tri, file_name=STL)
      call surface%load_from_file(file_name=STL, guess_format=.true., status=st)
      pts(1)%x = x(1) ; pts(1)%y = x(2) ; pts(1)%z = x(3)
      call surface%query_many(points=pts, distances=dd, closest_points=foot, ambiguous=amb, second_foot_points=f2, &
                              is_signed=.true., sign_algorithm=SIGN_PSEUDO_NORMAL, status=st)
      ok(c) = amb(1) .and. (convex_edge_tie(a=foot(:,1) - x, b=f2(:,1) - x) .eqv. (c == 1))
      call surface%destroy
   enddo
   open(newunit=st, file=STL) ; close(st, status='delete')
   call check(ok(1), 'ties: a cube edge''s bisector is ambiguous in FOSSIL and kept (feet 90 degrees apart)', 0._R8P)
   call check(ok(2), 'ties: a thin slab''s mid-plane is ambiguous in FOSSIL and refused (opposed feet)', 0._R8P)
   endsubroutine check_convex_ties

   subroutine make_box(lo, hi, tri)
   !< The 12 facets of the box [lo, hi], outward oriented.
   real(R8P),              intent(in)  :: lo(3), hi(3) !< Corners.
   real(R8P), allocatable, intent(out) :: tri(:,:,:)   !< Facets [3, 3, 12].
   real(R8P)                           :: q(3,4), nrm(3), e(3) !< Quad, its normal, the outward direction.
   integer(I4P)                        :: a, s, f, b, c !< Axis, side, facet, tangent axes.

   allocate(tri(3,3,12))
   f = 0
   do a=1, 3
      b = mod(a, 3) + 1 ; c = mod(a + 1, 3) + 1
      do s=0, 1
         q(a,:) = merge(hi(a), lo(a), s == 1)
         q(b,:) = [lo(b), hi(b), hi(b), lo(b)]
         q(c,:) = [lo(c), lo(c), hi(c), hi(c)]
         e = 0._R8P ; e(a) = merge(1._R8P, -1._R8P, s == 1)
         nrm = [(q(2,2)-q(2,1))*(q(3,3)-q(3,1)) - (q(3,2)-q(3,1))*(q(2,3)-q(2,1)), &
                (q(3,2)-q(3,1))*(q(1,3)-q(1,1)) - (q(1,2)-q(1,1))*(q(3,3)-q(3,1)), &
                (q(1,2)-q(1,1))*(q(2,3)-q(2,1)) - (q(2,2)-q(2,1))*(q(1,3)-q(1,1))]
         if (dot_product(nrm, e) < 0._R8P) q = q(:,[1, 4, 3, 2])
         tri(:,:,f+1) = q(:,[1, 2, 3]) ; tri(:,:,f+2) = q(:,[1, 3, 4])
         f = f + 2
      enddo
   enddo
   endsubroutine make_box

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
endprogram test_ib_geometry
