!< ADAM, the point sets of the sharp immersed-boundary closure: ghost points, clouds and weights (issue #178 1.2).
program test_ib_points
!< ADAM, the point sets of the sharp immersed-boundary closure: ghost points, clouds and weights (issue #178 1.2).
!<
!< `ib_points_object%build` on two single-block grids, every cloud inside the block and its ghost layers:
!< - **2-D annulus:** the supersonic-vortex walls of IV-0 (inner circle r = 1, outer `inside = fluid` circle r = 1.384)
!<   on 64 x 64 cells over [-1.5, 1.5]^2, z null;
!< - **3-D sphere:** an analytic sphere of radius 0.5 on 40^3 cells over [-1, 1]^3.
!< Checks, each a property the closure relies on:
!< 1. every solid cell within ngc cells (along an axis) of a fluid cell is a ghost point, and no other cell is;
!< 2. every ghost point has a full-rank cloud (the build stops otherwise), of fluid nodes on the fluid side of the
!<    tangent plane at its foot point;
!< 3. the degree-4 fit is exact on a quartic: for f(x) a polynomial of total degree 4, the weights reproduce f at the
!<    extrapolation points P_0..P_4 and the auxiliary points, and its tangential derivatives at P_a, to 1e-9 relative
!<    (the fit's conditioning grows with the cloud's spread in cells; measured margins are printed);
!< 4. the degree-0 weights sum to 1 (a constant is reproduced exactly up to round-off);
!< 6. the viscous functionals (#178 6.1, `viscous`): d/dn and the second derivatives in (n, t1, t2) of the quartic at P_a,
!<    to 1e-8 relative (the second derivatives amplify the fit's round-off by 1/h^2 against the values);
!< 5. the weights are free of lengths: scaling every length by 2^-20 leaves the value weights bitwise equal.
!< No MPI run. Exit status 0 when every check passes, 1 otherwise.
use :: adam_field_object,     only : field_object
use :: adam_globals,          only : mpih
use :: adam_grid_object,      only : grid_object
use :: adam_ib_object,        only : ib_object
use :: adam_ib_points_object, only : ib_points_object, NFUN, FUN_P0, FUN_Q0, FUN_DT1, FUN_DT2, FUN_A1, NFUN_V, FUNV_DN, &
                                     FUNV_NN, FUNV_T1T1, FUNV_T2T2, FUNV_NT1, FUNV_NT2, FUNV_T1T2
use :: adam_tree_object,      only : tree_object
use :: penf,                  only : I4P, R8P

implicit none

integer(I4P), parameter :: NGC = 3_I4P  !< Ghost cells.
integer(I4P)            :: failed = 0   !< Failed checks.
type(ib_points_object)  :: pts, pts2    !< Point sets.

call mpih%initialize(do_mpi_init=.true., do_device_init=.false.)
! 2-D annulus
call annulus(scale=1._R8P, pts=pts)
call check_all(pts=pts, label='annulus 64^2')
call annulus(scale=2._R8P**(-20), pts=pts2)
call check(all(pts%cl_w(FUN_P0:FUN_P0+4,:) == pts2%cl_w(FUN_P0:FUN_P0+4,:)) .and. &
           all(pts%cl_w(FUN_A1:FUN_A1+2,:) == pts2%cl_w(FUN_A1:FUN_A1+2,:)), &
           'annulus: value weights bitwise equal under a 2^-20 scaling of the lengths', 0._R8P)
! 3-D sphere
call sphere(pts=pts)
call check_all(pts=pts, label='sphere 40^3')

if (failed == 0) then
   print '(A)', 'test_ib_points: all checks passed'
else
   print '(A,I0,A)', 'test_ib_points: FAILED, ', failed, ' check(s)'
endif
call mpih%finalize
if (failed /= 0) stop 1

contains
   subroutine check(ok, label, value)
   !< Print a check and count a failure.
   logical,      intent(in) :: ok    !< Outcome.
   character(*), intent(in) :: label !< What.
   real(R8P),    intent(in) :: value !< Measured value.

   print '(A,ES10.3,A)', label//': ', value, merge(': PASS', ': FAIL', ok)
   if (.not.ok) failed = failed + 1
   endsubroutine check

   subroutine block(nc, lo, hi, null_z, field, grid)
   !< One block of nc^d cells over [lo, hi]^d.
   integer(I4P),       intent(in)    :: nc     !< Cells per axis.
   real(R8P),          intent(in)    :: lo, hi !< Extent.
   logical,            intent(in)    :: null_z !< z null.
   type(field_object), intent(inout) :: field  !< Coordinates.
   type(grid_object),  intent(inout) :: grid   !< Sizes.
   real(R8P)                         :: d      !< Spacing.
   integer(I4P)                      :: c, nk  !< Counter, z cells.

   d = (hi - lo) / nc
   nk = merge(1_I4P, nc, null_z)
   grid%ngc = NGC ; grid%ni = nc ; grid%nj = nc ; grid%nk = nk
   grid%null_xyz = [.false., .false., null_z]
   grid%domain_emin = lo ; grid%domain_emax = hi
   if (null_z) then
      grid%domain_emin(3) = -0.5_R8P * d ; grid%domain_emax(3) = 0.5_R8P * d
   endif
   field%nb = 1 ; field%blocks_number = 1
   allocate(field%x_cell(1-NGC:nc+NGC,1), field%y_cell(1-NGC:nc+NGC,1), field%z_cell(1-NGC:nk+NGC,1), field%dxyz(3,1))
   do c=1-NGC, nc+NGC
      field%x_cell(c,1) = lo + (c - 0.5_R8P) * d
      field%y_cell(c,1) = field%x_cell(c,1)
   enddo
   do c=1-NGC, nk+NGC
      field%z_cell(c,1) = merge(0._R8P, lo + (c - 0.5_R8P) * d, null_z)
   enddo
   field%dxyz(:,1) = d
   endsubroutine block

   subroutine annulus(scale, pts)
   !< The IV-0 annulus walls on one block, lengths times `scale`.
   real(R8P),              intent(in)  :: scale !< Length scale.
   type(ib_points_object), intent(out) :: pts   !< Point sets.
   type(field_object)                  :: field !< Coordinates.
   type(grid_object)                   :: grid  !< Sizes.
   type(ib_object)                     :: ib    !< Two circles.
   type(tree_object)                   :: tree  !< Unused (every cloud node is in the block).

   call block(nc=64_I4P, lo=-1.5_R8P * scale, hi=1.5_R8P * scale, null_z=.true., field=field, grid=grid)
   ib%solids_number = 2
   allocate(ib%definition(2), ib%sphere(2), ib%bc_type(2), ib%inside_fluid(2))
   ib%definition = 'analytical_circle'
   ib%bc_type = 2
   ib%sphere(1)%center = 0._R8P ; ib%sphere(1)%radius = 1._R8P * scale ; ib%sphere(1)%axis = 'z'
   ib%sphere(2)%center = 0._R8P ; ib%sphere(2)%radius = 1.384_R8P * scale ; ib%sphere(2)%axis = 'z'
   ib%inside_fluid = [.false., .true.]
   allocate(ib%phi(1:3, 1-NGC:64+NGC, 1-NGC:64+NGC, 1-NGC:1+NGC, 1:1))
   ib%phi = -1._R8P
   call ib%compute_phi(field=field, grid=grid)
   call pts%build(ib=ib, field=field, grid=grid, tree=tree, alpha=1.25_R8P, viscous=.true.)
   call check_ghosts(pts=pts, ib=ib, grid=grid, label='annulus')
   endsubroutine annulus

   subroutine sphere(pts)
   !< An analytic sphere on one 3-D block.
   type(ib_points_object), intent(out) :: pts   !< Point sets.
   type(field_object)                  :: field !< Coordinates.
   type(grid_object)                   :: grid  !< Sizes.
   type(ib_object)                     :: ib    !< One sphere.
   type(tree_object)                   :: tree  !< Unused.

   call block(nc=40_I4P, lo=-1._R8P, hi=1._R8P, null_z=.false., field=field, grid=grid)
   ib%solids_number = 1
   allocate(ib%definition(1), ib%sphere(1), ib%bc_type(1))
   ib%definition = 'analytical_sphere'
   ib%bc_type = 2
   ib%sphere(1)%center = [0.013_R8P, -0.021_R8P, 0.007_R8P] ; ib%sphere(1)%radius = 0.5_R8P
   allocate(ib%phi(1:2, 1-NGC:40+NGC, 1-NGC:40+NGC, 1-NGC:40+NGC, 1:1))
   ib%phi = -1._R8P
   call ib%compute_phi(field=field, grid=grid)
   call pts%build(ib=ib, field=field, grid=grid, tree=tree, alpha=1.25_R8P, viscous=.true.)
   call check_ghosts(pts=pts, ib=ib, grid=grid, label='sphere')
   endsubroutine sphere

   subroutine check_ghosts(pts, ib, grid, label)
   !< Check 1: the ghost set is exactly the solid cells within ngc cells (along an axis) of a fluid cell.
   type(ib_points_object), intent(in) :: pts   !< Point sets.
   type(ib_object),        intent(in) :: ib    !< Solids.
   type(grid_object),      intent(in) :: grid  !< Sizes.
   character(*),           intent(in) :: label !< Case.
   integer(I4P)                       :: i, j, k, a, m, o(3), expected, ns !< Counters.
   logical                            :: ghost !< Expected ghost.

   ns = ib%solids_number + 1
   expected = 0
   do k=1, grid%nk
      do j=1, grid%nj
         do i=1, grid%ni
            if (.not.(ib%phi(ns,i,j,k,1) > 0._R8P)) cycle
            ghost = .false.
            do a=1, 3
               if (grid%null_xyz(a)) cycle
               do m=-NGC, NGC
                  o = 0 ; o(a) = m
                  if (ib%phi(ns,i+o(1),j+o(2),k+o(3),1) <= 0._R8P) ghost = .true.
               enddo
            enddo
            if (ghost) expected = expected + 1
         enddo
      enddo
   enddo
   call check(pts%ngp == expected .and. pts%ngp > 0, label//': ghost points (count) equal to the stencil reach', &
              real(pts%ngp, R8P))
   endsubroutine check_ghosts

   subroutine check_all(pts, label)
   !< Checks 2-4 on every ghost point.
   type(ib_points_object), intent(in) :: pts   !< Point sets.
   character(*),           intent(in) :: label !< Case.
   real(R8P)                          :: worst_v, worst_d, worst_q0, fsum, ex, scale_f, worst_side !< Errors.
   real(R8P)                          :: worst_vis !< Error of the viscous functionals (#178 6.1).
   real(R8P)                          :: p(3), grad(3), hes(3,3), dirs(3,3) !< Point, gradient, Hessian, frame.
   integer(I4P)                       :: pa(NFUN_V), pb(NFUN_V) !< The frame directions of each viscous functional.
   integer(I4P)                       :: g, f, j, c    !< Counters.

   worst_v = 0._R8P ; worst_d = 0._R8P ; worst_q0 = 0._R8P ; worst_side = -huge(1._R8P) ; worst_vis = 0._R8P
   ! (direction a, direction b) of each viscous functional, 1 = n, 2 = t1, 3 = t2; b = 0 for the first derivative
   pa(FUNV_DN) = 1 ; pb(FUNV_DN) = 0 ; pa(FUNV_NN) = 1 ; pb(FUNV_NN) = 1 ; pa(FUNV_T1T1) = 2 ; pb(FUNV_T1T1) = 2
   pa(FUNV_T2T2) = 3 ; pb(FUNV_T2T2) = 3 ; pa(FUNV_NT1) = 1 ; pb(FUNV_NT1) = 2 ; pa(FUNV_NT2) = 1 ; pb(FUNV_NT2) = 3
   pa(FUNV_T1T2) = 2 ; pb(FUNV_T1T2) = 3
   do g=1, pts%ngp
      associate(o=>pts%cl_off(g), e=>pts%cl_off(g+1)-1)
      scale_f = maxval([(abs(quartic(pts%cl_x(:,c), pts%gp_foot(:,g), pts%gp_h(g))), c=o, e)])
      do c=o, e
         worst_side = max(worst_side, dot_product(pts%cl_x(:,c) - pts%gp_foot(:,g), pts%gp_normal(:,g)))
      enddo
      do j=0, 4
         p = pts%gp_foot(:,g) - j * pts%gp_h(g) * pts%gp_normal(:,g)
         fsum = sum([(pts%cl_w(FUN_P0+j,c) * quartic(pts%cl_x(:,c), pts%gp_foot(:,g), pts%gp_h(g)), c=o, e)])
         worst_v = max(worst_v, abs(fsum - quartic(p, pts%gp_foot(:,g), pts%gp_h(g))) / scale_f)
      enddo
      do j=1, 3
         fsum = sum([(pts%cl_w(FUN_A1+j-1,c) * quartic(pts%cl_x(:,c), pts%gp_foot(:,g), pts%gp_h(g)), c=o, e)])
         ex = quartic(pts%gp_aux(:,j,g), pts%gp_foot(:,g), pts%gp_h(g))
         worst_v = max(worst_v, abs(fsum - ex) / scale_f)
      enddo
      grad = quartic_gradient(pts%gp_foot(:,g), pts%gp_foot(:,g), pts%gp_h(g))
      do f=1, pts%dims - 1 ! in 2-D t2 is the null axis, along which nothing varies
         fsum = sum([(pts%cl_w(FUN_DT1+f-1,c) * quartic(pts%cl_x(:,c), pts%gp_foot(:,g), pts%gp_h(g)), c=o, e)])
         worst_d = max(worst_d, abs(fsum - dot_product(grad, pts%gp_tangent(:,f,g))) * pts%gp_h(g) / scale_f)
      enddo
      worst_q0 = max(worst_q0, abs(sum(pts%cl_w(FUN_Q0,o:e)) - 1._R8P))
      ! the viscous functionals (#178 6.1): d/dn and the second derivatives in (n, t1, t2) of the quartic at P_a; in 2-D
      ! the ones along t2 (the null axis) are not checked
      hes = quartic_hessian(pts%gp_h(g))
      dirs(:,1) = pts%gp_normal(:,g) ; dirs(:,2) = pts%gp_tangent(:,1,g) ; dirs(:,3) = pts%gp_tangent(:,2,g)
      do f=1, NFUN_V
         if (pts%dims == 2 .and. (pa(f) == 3 .or. pb(f) == 3)) cycle
         fsum = sum([(pts%cl_wv(f,c) * quartic(pts%cl_x(:,c), pts%gp_foot(:,g), pts%gp_h(g)), c=o, e)])
         if (pb(f) == 0) then
            ex = dot_product(grad, dirs(:,pa(f))) * pts%gp_h(g)
            fsum = fsum * pts%gp_h(g)
         else
            ex = dot_product(dirs(:,pa(f)), matmul(hes, dirs(:,pb(f)))) * pts%gp_h(g)**2
            fsum = fsum * pts%gp_h(g)**2
         endif
         worst_vis = max(worst_vis, abs(fsum - ex) / scale_f)
      enddo
      endassociate
   enddo
   call check(worst_side < 0._R8P, label//': every cloud node on the fluid side of the tangent plane (largest n.(x-P_a))', &
              worst_side)
   call check(worst_v <= 1.e-9_R8P, label//': quartic reproduced at P_0..P_4 and A_1..A_3 (worst relative error)', worst_v)
   call check(worst_d <= 1.e-9_R8P, label//': tangential derivatives of the quartic at P_a (worst relative error)', worst_d)
   call check(worst_q0 <= 1.e-14_R8P, label//': degree-0 weights sum to 1 (worst error)', worst_q0)
   call check(worst_vis <= 1.e-8_R8P, label//': the viscous functionals (d/dn, the second derivatives) of the quartic at '// &
              'P_a (worst relative error)', worst_vis)
   endsubroutine check_all

   pure function quartic(x, x0, h) result(f)
   !< A polynomial of total degree 4 in the scaled coordinates (x - x0) / h (every monomial family present).
   real(R8P), intent(in) :: x(3), x0(3), h !< Point, origin, scale.
   real(R8P)             :: f              !< Value.
   real(R8P)             :: y(3)           !< Scaled point.

   y = (x - x0) / h
   f = 1.3_R8P + 0.7_R8P * y(1) - 0.4_R8P * y(2) + 0.2_R8P * y(3) + 0.11_R8P * y(1)**2 - 0.07_R8P * y(1) * y(2) &
       + 0.05_R8P * y(2)**2 + 0.03_R8P * y(1) * y(3) + 0.013_R8P * y(1)**3 - 0.009_R8P * y(1) * y(2)**2 &
       + 0.004_R8P * y(2)**3 * y(3) + 0.0021_R8P * y(1)**4 - 0.0017_R8P * y(1)**2 * y(2)**2 + 0.0011_R8P * y(2)**4 &
       + 0.0009_R8P * y(3)**4 - 0.0005_R8P * y(1) * y(2) * y(3)**2
   endfunction quartic

   pure function quartic_gradient(x, x0, h) result(gr)
   !< Gradient of `quartic` (physical units).
   real(R8P), intent(in) :: x(3), x0(3), h !< Point, origin, scale.
   real(R8P)             :: gr(3)          !< Gradient.
   real(R8P)             :: y(3)           !< Scaled point.

   y = (x - x0) / h
   gr(1) = 0.7_R8P + 0.22_R8P * y(1) - 0.07_R8P * y(2) + 0.03_R8P * y(3) + 0.039_R8P * y(1)**2 - 0.009_R8P * y(2)**2 &
           + 0.0084_R8P * y(1)**3 - 0.0034_R8P * y(1) * y(2)**2 - 0.0005_R8P * y(2) * y(3)**2
   gr(2) = -0.4_R8P - 0.07_R8P * y(1) + 0.1_R8P * y(2) - 0.018_R8P * y(1) * y(2) + 0.012_R8P * y(2)**2 * y(3) &
           - 0.0034_R8P * y(1)**2 * y(2) + 0.0044_R8P * y(2)**3 - 0.0005_R8P * y(1) * y(3)**2
   gr(3) = 0.2_R8P + 0.03_R8P * y(1) + 0.004_R8P * y(2)**3 + 0.0036_R8P * y(3)**3 - 0.001_R8P * y(1) * y(2) * y(3)
   gr = gr / h
   endfunction quartic_gradient

   pure function quartic_hessian(h) result(he)
   !< Hessian of `quartic` at its origin (physical units): its degree-2 terms.
   real(R8P), intent(in) :: h        !< Scale.
   real(R8P)             :: he(3,3)  !< Hessian.

   he = 0._R8P
   he(1,1) = 0.22_R8P ; he(2,2) = 0.1_R8P
   he(1,2) = -0.07_R8P ; he(2,1) = -0.07_R8P
   he(1,3) = 0.03_R8P ; he(3,1) = 0.03_R8P
   he = he / h**2
   endfunction quartic_hessian
endprogram test_ib_points
