!< ADAM, exact wall points of the analytic immersed solids: foot point, normal, distance, feature (issue #178 1.1).
module adam_ib_geometry_library
!< ADAM, exact wall points of the analytic immersed solids: foot point, normal, distance, feature (issue #178 1.1).
!<
!< The sharp closure of #178 (#64 section 4.1) needs, for every ghost point x, the closest point P_a of the wall (the
!< foot point), the wall normal n at P_a and the distance |x - P_a|, exact: the closure takes the wall position and
!< direction from them, so an error here is a wall error. These are the closed forms for the analytic solids of
!< `ib_object` (sphere, circle, rectangle), on either side of the wall (`inside_fluid`: the solid is the outside of the
!< primitive). FOSSIL answers the same question for STL surfaces and curves (`query_many`).
!<
!< Conventions, those of `ib_object`'s phi (positive inside the solid):
!< - the normal points into the solid, along the gradient of phi, so a fluid point is reached from the wall along -n;
!< - `feature = 0` where the wall is smooth at P_a, `feature = 1` when P_a is an edge or a corner of a rectangle, where
!<   the normal is the direction from P_a to x (the vertex fan: the limit of the face normals is not unique there);
!< - `found = .false.` where the foot point is not unique (the centre of a sphere or circle, a point equidistant from
!<   two faces of a rectangle): the caller decides (a ghost point there has no wall direction);
!< - the coordinate along a circle's or rectangle's axis is kept: the foot point lies in the plane of x normal to it.
!<
!< Every routine is `pure` and works with any length unit (no tolerance carries a length: the ties are exact compares).
use :: penf, only : I4P, R8P

implicit none
private
public :: convex_edge_tie
public :: convex_edge_foot
public :: wall_point_circle
public :: wall_point_rectangle
public :: wall_point_sphere

contains
   pure function convex_edge_tie(a, b) result(ok)
   !< True when the directions `a`, `b` from a point to its two tied feet are within 120 degrees: the bisector of a
   !< convex edge (or vertex), not the two faces of a thin solid. A zero direction (the point on the wall) is a tie
   !< of no consequence: accepted. The rule `ib_object%wall_points` applies to FOSSIL's ambiguous feet (issue #178 3.2).
   real(R8P), intent(in) :: a(3), b(3) !< Directions to the two feet.
   logical               :: ok         !< Accepted.
   real(R8P)             :: la, lb     !< Lengths.

   la = sqrt(dot_product(a, a)) ; lb = sqrt(dot_product(b, b))
   ok = .true.
   if (la > 0._R8P .and. lb > 0._R8P) ok = dot_product(a, b) > -0.5_R8P * la * lb
   endfunction convex_edge_tie

   pure subroutine convex_edge_foot(a, b, nref, offset, normal, distance)
   !< The foot of a point tied between two feet across a convex edge (or vertex), built from both alike (issue #178
   !< 3.4): the point on the edge along the bisector of the directions `a`, `b` from the point to its two feet, at the
   !< distance where the bisector meets the two faces' planes (their mean, exact when the feet lie inside the faces), and
   !< the bisector as the normal, oriented as `nref`. Symmetric in `a` and `b` (sums only), so two mirror-image points
   !< get mirror-image feet whichever foot the query returned first: taking the query's own foot made the sharp closure
   !< of a 256-gon cylinder 1e-2 asymmetric at its 45-degree vertices. Both directions must be nonzero and within 120
   !< degrees (`convex_edge_tie`).
   real(R8P), intent(in)  :: a(3), b(3) !< Directions to the two feet.
   real(R8P), intent(in)  :: nref(3)    !< Reference orientation of the normal.
   real(R8P), intent(out) :: offset(3)  !< Foot minus point.
   real(R8P), intent(out) :: normal(3)  !< Unit normal, oriented as nref.
   real(R8P), intent(out) :: distance   !< |offset|.
   real(R8P)              :: ea(3), eb(3), m(3), la, lb, c !< Unit directions, bisector, lengths, cosine.

   la = sqrt(dot_product(a, a)) ; lb = sqrt(dot_product(b, b))
   ea = a / la ; eb = b / lb
   m = ea + eb
   m = m / sqrt(dot_product(m, m))
   c = 0.5_R8P * (dot_product(m, ea) + dot_product(m, eb))
   distance = 0.5_R8P * (la + lb) / c
   offset = distance * m
   normal = m
   if (dot_product(m, nref) < 0._R8P) normal = -m
   endsubroutine convex_edge_foot

   pure subroutine wall_point_sphere(center, radius, inside_fluid, x, foot, normal, distance, feature, found)
   !< Wall point of a sphere: the radial projection of x on the sphere.
   real(R8P),    intent(in)  :: center(3)    !< Centre.
   real(R8P),    intent(in)  :: radius       !< Radius.
   logical,      intent(in)  :: inside_fluid !< The solid is the outside of the sphere.
   real(R8P),    intent(in)  :: x(3)         !< Point.
   real(R8P),    intent(out) :: foot(3)      !< Foot point.
   real(R8P),    intent(out) :: normal(3)    !< Unit normal into the solid.
   real(R8P),    intent(out) :: distance     !< |x - foot|.
   integer(I4P), intent(out) :: feature      !< 0: smooth wall.
   logical,      intent(out) :: found        !< The foot point is unique (x is not the centre).
   real(R8P)                 :: r(3), rr     !< x - centre, its length.

   r = x - center
   rr = len2(r)
   feature = 0_I4P
   found = rr > 0._R8P
   if (.not.found) then
      foot = x ; normal = 0._R8P ; distance = radius
      return
   endif
   r = r / rr
   foot = center + radius * r
   normal = merge(r, -r, inside_fluid) ! out of the sphere when its outside is the solid
   distance = abs(rr - radius)
   endsubroutine wall_point_sphere

   pure subroutine wall_point_circle(center, radius, axis, inside_fluid, x, foot, normal, distance, feature, found)
   !< Wall point of an infinite circular cylinder of axis `axis` (1, 2, 3 = x, y, z): the radial projection of x in its
   !< cross-section plane.
   real(R8P),    intent(in)  :: center(3)    !< A point of the axis.
   real(R8P),    intent(in)  :: radius       !< Radius.
   integer(I4P), intent(in)  :: axis         !< Axis direction.
   logical,      intent(in)  :: inside_fluid !< The solid is the outside of the cylinder.
   real(R8P),    intent(in)  :: x(3)         !< Point.
   real(R8P),    intent(out) :: foot(3)      !< Foot point.
   real(R8P),    intent(out) :: normal(3)    !< Unit normal into the solid.
   real(R8P),    intent(out) :: distance     !< |x - foot|.
   integer(I4P), intent(out) :: feature      !< 0: smooth wall.
   logical,      intent(out) :: found        !< The foot point is unique (x is not on the axis).
   real(R8P)                 :: r(3), rr     !< x - axis point in the cross-section, its length.

   r = x - center
   r(axis) = 0._R8P
   rr = len2(r)
   feature = 0_I4P
   found = rr > 0._R8P
   if (.not.found) then
      foot = x ; normal = 0._R8P ; distance = radius
      return
   endif
   r = r / rr
   foot = x - (rr - radius) * r
   normal = merge(r, -r, inside_fluid)
   distance = abs(rr - radius)
   endsubroutine wall_point_circle

   pure subroutine wall_point_rectangle(center, edge, axis, inside_fluid, x, foot, normal, distance, feature, found)
   !< Wall point of an infinite rectangular prism of axis `axis`: `edge(1)`, `edge(2)` its side lengths along the first
   !< and the second of the two axes normal to `axis`, in x, y, z order (the convention of `ib_object`).
   !<
   !< Inside the rectangle the closest wall point is on the nearest face (smooth, normal the face's outward normal times
   !< -1 for a solid rectangle); a point equidistant from two faces is a tie (`found = .false.`). Outside, it is the
   !< clamp of x on the rectangle: on a face (smooth) or at a corner (`feature = 1`, normal from the corner to x).
   real(R8P),    intent(in)  :: center(3)    !< Centre.
   real(R8P),    intent(in)  :: edge(2)      !< Side lengths.
   integer(I4P), intent(in)  :: axis         !< Axis direction.
   logical,      intent(in)  :: inside_fluid !< The solid is the outside of the prism.
   real(R8P),    intent(in)  :: x(3)         !< Point.
   real(R8P),    intent(out) :: foot(3)      !< Foot point.
   real(R8P),    intent(out) :: normal(3)    !< Unit normal into the solid.
   real(R8P),    intent(out) :: distance     !< |x - foot|.
   integer(I4P), intent(out) :: feature      !< 0: on a face; 1: at a corner.
   logical,      intent(out) :: found        !< The foot point is unique.
   integer(I4P)              :: a(2)         !< The two in-plane axes.
   real(R8P)                 :: h(2), r(2)   !< Half sides, x - centre in the plane.
   real(R8P)                 :: gap(2)       !< Distance of x inside from each pair of faces (inside: positive).
   real(R8P)                 :: c(2), out(3), dd !< Clamped point, outward direction, its length.
   integer(I4P)              :: m            !< Axis of the nearest face pair.

   select case(axis)
   case(1)
      a = [2_I4P, 3_I4P]
   case(2)
      a = [1_I4P, 3_I4P]
   case default
      a = [1_I4P, 2_I4P]
   endselect
   h = 0.5_R8P * edge
   r = x(a) - center(a)
   gap = h - abs(r)
   foot = x
   normal = 0._R8P
   feature = 0_I4P
   found = .true.
   if (all(gap > 0._R8P)) then
      ! inside: the nearest face; a tie leaves the foot point ambiguous (the medial axis of the rectangle)
      m = minloc(gap, dim=1)
      found = gap(1) /= gap(2)
      foot(a(m)) = center(a(m)) + sign(h(m), r(m))
      out = 0._R8P
      out(a(m)) = sign(1._R8P, r(m))           ! outward normal of that face
      normal = merge(out, -out, inside_fluid)  ! into the solid
      distance = gap(m)
   else
      ! on the wall or outside: the clamp of x on the rectangle
      c = max(-h, min(h, r))
      foot(a) = center(a) + c
      out = x - foot
      dd = len2(out)
      if (dd > 0._R8P) then
         out = out / dd
      else ! on the wall: the face normal (a corner gives no direction)
         if (abs(r(1)) == h(1) .and. abs(r(2)) == h(2)) then
            found = .false.
            out = 0._R8P
         elseif (abs(r(1)) == h(1)) then
            out(a(1)) = sign(1._R8P, r(1))
         else
            out(a(2)) = sign(1._R8P, r(2))
         endif
      endif
      if (abs(c(1)) == h(1) .and. abs(c(2)) == h(2)) feature = 1_I4P ! a corner
      normal = merge(out, -out, inside_fluid)
      distance = dd
   endif
   endsubroutine wall_point_rectangle
   pure function len2(v) result(l)
   !< Euclidean length as sqrt(v . v): homogeneous bit for bit under a power-of-two scaling (`norm2` rescales by a
   !< factor that is not a power of two), so lengths can be scaled without changing a weight (#49).
   real(R8P), intent(in) :: v(:) !< Vector.
   real(R8P)             :: l    !< Length.

   l = sqrt(dot_product(v, v))
   endfunction len2
endmodule adam_ib_geometry_library
