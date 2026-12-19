!< ADAM, the exact fluid fractions of the immersed solids' cells (issue #178 5.1).
module adam_ib_fractions_library
!< ADAM, the exact fluid fractions of the immersed solids' cells (issue #178 5.1).
!<
!< The measure of a solid primitive inside an axis-aligned box, for the budget defect D_h of the conservation monitors
!< (#64 section 4.6): the fluid mass of a cell is its fluid fraction times its volume times its density.
!< - a disc in a rectangle (2-D): exact, from the closed form of the disc's area left of x and below y (the primitive
!<   G(X) = (X s + r^2 asin(X / r)) / 2 of s = sqrt(r^2 - X^2), piecewise at the abscissae where |y| = s);
!< - a ball in a box (3-D): the exact disc areas of its slices, integrated in z by 16-point Gauss-Legendre between the
!<   heights where a slice's circle passes a corner or an edge line of the box (the integrand is smooth between them;
!<   at a tangency it behaves as a 3/2 power, so the quadrature is accurate to about 1e-10 of the cell, not round-off);
!< - a rectangle in a rectangle: exact;
!< - a closed polygon in a rectangle: exact, the polygon clipped by the rectangle (Sutherland-Hodgman against a convex
!<   clip region keeps the shoelace area of any simple polygon) and its signed shoelace area.
!< Cells entirely inside or outside a disc or ball take 1 or 0 without arithmetic (no cancellation).
use :: penf, only : I4P, R8P

implicit none
private
public :: ball_box_volume
public :: disc_rect_area
public :: polygon_rect_area
public :: rect_rect_area

real(R8P), parameter :: GL_X(8) = [0.0950125098376374_R8P, 0.2816035507792589_R8P, 0.4580167776572274_R8P, &
                                   0.6178762444026438_R8P, 0.7554044083550030_R8P, 0.8656312023878318_R8P, &
                                   0.9445750230732326_R8P, 0.9894009349916499_R8P] !< 16-point Gauss-Legendre nodes (half).
real(R8P), parameter :: GL_W(8) = [0.1894506104550685_R8P, 0.1826034150449236_R8P, 0.1691565193950025_R8P, &
                                   0.1495959888165767_R8P, 0.1246289712555339_R8P, 0.0951585116824928_R8P, &
                                   0.0622535239386479_R8P, 0.0271524594117541_R8P] !< Their weights.

contains
   pure function disc_rect_area(c, r, lo, hi) result(area)
   !< Area of the disc of centre `c` and radius `r` inside the rectangle [lo, hi].
   real(R8P), intent(in) :: c(2), r       !< Disc.
   real(R8P), intent(in) :: lo(2), hi(2)  !< Rectangle.
   real(R8P)             :: area          !< Area.
   real(R8P)             :: x0, x1, y0, y1, dx, dy, far2 !< Box relative to the centre, nearest offsets, farthest corner.

   x0 = lo(1) - c(1) ; x1 = hi(1) - c(1) ; y0 = lo(2) - c(2) ; y1 = hi(2) - c(2)
   dx = max(x0, 0._R8P, -x1) ; dy = max(y0, 0._R8P, -y1)
   if (dx * dx + dy * dy >= r * r) then ! the box misses the disc
      area = 0._R8P
      return
   endif
   far2 = max(x0 * x0, x1 * x1) + max(y0 * y0, y1 * y1)
   if (far2 <= r * r) then ! the box inside the disc
      area = (x1 - x0) * (y1 - y0)
      return
   endif
   area = quadrant(x1, y1) - quadrant(x0, y1) - quadrant(x1, y0) + quadrant(x0, y0)
   area = min(max(area, 0._R8P), (x1 - x0) * (y1 - y0))
   contains
      pure function quadrant(x, y) result(a)
      !< Area of the disc (centre 0) with X <= x and Y <= y.
      real(R8P), intent(in) :: x, y !< Corner.
      real(R8P)             :: a    !< Area.
      real(R8P)             :: xm, h !< Clamped abscissa, |y| crossing.

      xm = min(max(x, -r), r)
      if (y >= r) then
         a = 2._R8P * (g(xm) - g(-r))
      elseif (y <= -r) then
         a = 0._R8P
      else
         h = sqrt(r * r - y * y)
         if (y >= 0._R8P) then ! 2 s beyond |X| > h, y + s within
            a = 2._R8P * (g(min(xm, -h)) - g(-r)) + seg(-h, min(xm, h), y)
            if (xm > h) a = a + 2._R8P * (g(xm) - g(h))
         else ! y + s within |X| <= h, nothing beyond
            a = seg(-h, min(xm, h), y)
         endif
      endif
      endfunction quadrant

      pure function seg(p, q, y) result(a)
      !< Integral of y + s over [p, q] (0 when q <= p).
      real(R8P), intent(in) :: p, q, y !< Bounds, ordinate.
      real(R8P)             :: a       !< Integral.

      a = 0._R8P
      if (q > p) a = y * (q - p) + g(q) - g(p)
      endfunction seg

      pure function g(x) result(v)
      !< Primitive of s(X) = sqrt(r^2 - X^2).
      real(R8P), intent(in) :: x !< Abscissa.
      real(R8P)             :: v !< Value.

      v = 0.5_R8P * (x * sqrt(max(r * r - x * x, 0._R8P)) + r * r * asin(min(max(x / r, -1._R8P), 1._R8P)))
      endfunction g
   endfunction disc_rect_area

   pure function ball_box_volume(c, r, lo, hi) result(vol)
   !< Volume of the ball of centre `c` and radius `r` inside the box [lo, hi] (the slices' exact areas integrated in z).
   real(R8P), intent(in) :: c(3), r      !< Ball.
   real(R8P), intent(in) :: lo(3), hi(3) !< Box.
   real(R8P)             :: vol          !< Volume.
   real(R8P)             :: zb(20), d(8), za, zz, zm, zh, s, far2, near2 !< Break heights, distances, interval.
   integer(I4P)          :: n, i, k, m   !< Counters.

   near2 = sum(max(lo - c, 0._R8P, c - hi)**2)
   if (near2 >= r * r) then
      vol = 0._R8P
      return
   endif
   far2 = sum(max((lo - c)**2, (hi - c)**2))
   if (far2 <= r * r) then
      vol = product(hi - lo)
      return
   endif
   ! the in-plane distances where a slice's circle meets a line or a corner of the box's (x, y) rectangle
   d(1) = abs(lo(1) - c(1)) ; d(2) = abs(hi(1) - c(1)) ; d(3) = abs(lo(2) - c(2)) ; d(4) = abs(hi(2) - c(2))
   d(5) = hypot(d(1), d(3)) ; d(6) = hypot(d(1), d(4)) ; d(7) = hypot(d(2), d(3)) ; d(8) = hypot(d(2), d(4))
   za = max(lo(3), c(3) - r) ; zz = min(hi(3), c(3) + r)
   n = 2 ; zb(1) = za ; zb(2) = zz
   do i=1, 8
      if (d(i) >= r) cycle
      s = sqrt(r * r - d(i) * d(i))
      do k=-1, 1, 2
         if (c(3) + k * s > za .and. c(3) + k * s < zz) then
            n = n + 1 ; zb(n) = c(3) + k * s
         endif
      enddo
   enddo
   call sort(zb(1:n))
   vol = 0._R8P
   do i=1, n-1
      if (zb(i+1) <= zb(i)) cycle
      zm = 0.5_R8P * (zb(i) + zb(i+1)) ; zh = 0.5_R8P * (zb(i+1) - zb(i))
      do m=1, 8
         vol = vol + zh * GL_W(m) * (slice(zm - zh * GL_X(m)) + slice(zm + zh * GL_X(m)))
      enddo
   enddo
   contains
      pure function slice(z) result(a)
      !< Area of the ball's slice at height z inside the box's rectangle.
      real(R8P), intent(in) :: z !< Height.
      real(R8P)             :: a !< Area.

      a = disc_rect_area(c=c(1:2), r=sqrt(max(r * r - (z - c(3))**2, 0._R8P)), lo=lo(1:2), hi=hi(1:2))
      endfunction slice

      pure subroutine sort(v)
      !< Insertion sort.
      real(R8P), intent(inout) :: v(:) !< Values.
      real(R8P)                :: t    !< Value.
      integer(I4P)             :: a, b !< Counters.

      do a=2, size(v)
         t = v(a) ; b = a - 1
         do while (b >= 1)
            if (v(b) <= t) exit
            v(b+1) = v(b) ; b = b - 1
         enddo
         v(b+1) = t
      enddo
      endsubroutine sort
   endfunction ball_box_volume

   pure function rect_rect_area(c, e, lo, hi) result(area)
   !< Area of the rectangle of centre `c` and edges `e` inside the rectangle [lo, hi].
   real(R8P), intent(in) :: c(2), e(2)   !< Rectangle.
   real(R8P), intent(in) :: lo(2), hi(2) !< Box.
   real(R8P)             :: area         !< Area.

   area = max(0._R8P, min(hi(1), c(1) + 0.5_R8P * e(1)) - max(lo(1), c(1) - 0.5_R8P * e(1))) * &
          max(0._R8P, min(hi(2), c(2) + 0.5_R8P * e(2)) - max(lo(2), c(2) - 0.5_R8P * e(2)))
   endfunction rect_rect_area

   pure function polygon_rect_area(u, v, lo, hi) result(area)
   !< Signed area of the closed polygon (u, v) inside the rectangle [lo, hi] (counter-clockwise positive).
   real(R8P), intent(in) :: u(:), v(:)   !< Vertices.
   real(R8P), intent(in) :: lo(2), hi(2) !< Rectangle.
   real(R8P)             :: area         !< Signed area.
   real(R8P)             :: pa(2,2*size(u)+8), pb(2,2*size(u)+8) !< Clipped polygons.
   real(R8P)             :: p(2), q(2)   !< Edge ends.
   integer(I4P)          :: na, nb, e, i, ip !< Sizes, clip edge, counters.

   na = size(u)
   pa(1,1:na) = u ; pa(2,1:na) = v
   do e=1, 4 ! x >= lo(1), x <= hi(1), y >= lo(2), y <= hi(2)
      nb = 0
      do i=1, na
         ip = i + 1_I4P ; if (i == na) ip = 1_I4P
         p = pa(:,i) ; q = pa(:,ip)
         if (inside(q, e)) then
            if (.not.inside(p, e)) then
               nb = nb + 1 ; pb(:,nb) = cross(p, q, e)
            endif
            nb = nb + 1 ; pb(:,nb) = q
         elseif (inside(p, e)) then
            nb = nb + 1 ; pb(:,nb) = cross(p, q, e)
         endif
      enddo
      na = nb
      if (na == 0) exit
      pa(:,1:na) = pb(:,1:na)
   enddo
   area = 0._R8P
   do i=1, na
      ip = i + 1_I4P ; if (i == na) ip = 1_I4P
      area = area + pa(1,i) * pa(2,ip) - pa(1,ip) * pa(2,i)
   enddo
   area = 0.5_R8P * area
   contains
      pure logical function inside(p, e)
      !< The point is on the inner side of clip edge e.
      real(R8P),    intent(in) :: p(2) !< Point.
      integer(I4P), intent(in) :: e    !< Edge.

      select case(e)
      case(1) ; inside = p(1) >= lo(1)
      case(2) ; inside = p(1) <= hi(1)
      case(3) ; inside = p(2) >= lo(2)
      case default ; inside = p(2) <= hi(2)
      endselect
      endfunction inside

      pure function cross(p, q, e) result(x)
      !< The crossing of segment p-q with clip edge e.
      real(R8P),    intent(in) :: p(2), q(2) !< Segment.
      integer(I4P), intent(in) :: e          !< Edge.
      real(R8P)                :: x(2)       !< Crossing.
      real(R8P)                :: t          !< Parameter.

      select case(e)
      case(1) ; t = (lo(1) - p(1)) / (q(1) - p(1)) ; x = [lo(1), p(2) + t * (q(2) - p(2))]
      case(2) ; t = (hi(1) - p(1)) / (q(1) - p(1)) ; x = [hi(1), p(2) + t * (q(2) - p(2))]
      case(3) ; t = (lo(2) - p(2)) / (q(2) - p(2)) ; x = [p(1) + t * (q(1) - p(1)), lo(2)]
      case default ; t = (hi(2) - p(2)) / (q(2) - p(2)) ; x = [p(1) + t * (q(1) - p(1)), hi(2)]
      endselect
      endfunction cross
   endfunction polygon_rect_area
endmodule adam_ib_fractions_library
