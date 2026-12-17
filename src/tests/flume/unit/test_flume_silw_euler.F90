!< FLUME, the ghost values of the sharp closure's Euler slip wall against an exact flow (issue #178 3.1).
program test_flume_silw_euler
!< FLUME, the ghost values of the sharp closure's Euler slip wall against an exact flow (issue #178 3.1).
!<
!< The supersonic vortex (Aftosmis, Gaitonde, Tavares 1994) between the IV-0 annulus walls is an exact steady Euler flow
!< with u.n = 0 on both circles, and its formulas extend smoothly into the solid (the density bracket stays positive
!< down to r ~ 0.77). The clouds of `adam_ib_points_object` are filled with the exact states and `silw_euler_ghost` must
!< return the exact smooth extension at every ghost point, to the closure's order: on single-block grids of 64, 128 and
!< 256 cells per side the largest relative ghost error must converge at order >= 3.5 between the finest pair (the ghost
!< value is a degree-4 polynomial through data of order 5 and a 4th-order wall derivative). No fallback and no
!< positivity blend may occur on this smooth flow, and with `silw_extrapolation = hybrid` (the default, issue #178 3.5)
!< the TENO discontinuity indicator must not fire: the ghost values are those of the linear weights. The indicator must
!< fire on a jump among the five samples and not on a smooth profile, with the same answer for the data scaled by
!< 1e-6 or 1e6. No MPI run beyond one rank. Exit status 0 when the checks pass.
!<
!< A near-vacuum wall (issue #178 R-4): the same clouds with density and momentum scaled by a factor falling to 1e-4 at
!< the inner wall over a few cells, the pressure kept (a hot, rarefied layer: the sound speed grows towards the wall),
!< must give admissible ghost states whose wave speed |u| + c is at most twice the largest of their cloud. Without the bound, the component-wise extrapolation of a
!< steep density and momentum returned ghosts 10-25x faster than the flow at the Mach 3 cylinder's rear wall, and the
!< limiter's Lax-Friedrichs backbone beside them was not positive under the fluid's time step.
use :: adam_field_object,             only : field_object
use :: adam_globals,                  only : mpih
use :: adam_grid_object,              only : grid_object
use :: adam_ib_object,                only : ib_object
use :: adam_ib_points_object,         only : ib_points_object
use :: adam_tree_object,              only : tree_object
use :: adam_flume_silw_euler_library, only : silw_euler_ghost, rotate_to_wall, left_eigenvectors, euler_wall_state, &
                                              wave_speed, SPEED_CAP
use :: adam_ib_silw_library,          only : mr_weno_extrapolate, teno_discontinuity, SILW_EXTRAP_LINEAR, &
                                              SILW_EXTRAP_HYBRID
use :: penf,                          only : I4P, R8P

implicit none

integer(I4P), parameter :: NGC = 3_I4P                      !< Ghost cells.
real(R8P),    parameter :: GAMMA = 1.4_R8P                  !< Specific heats ratio.
real(R8P),    parameter :: R_IN = 1._R8P, R_OUT = 1.384_R8P !< Wall radii.
real(R8P),    parameter :: MACH = 2.25_R8P                  !< Inner Mach number.
integer(I4P)            :: failed = 0                       !< Failed checks.
real(R8P)               :: err(3), order                    !< Errors per level, order.
integer(I4P)            :: lev, bad                         !< Level, fallbacks or blends.
real(R8P)               :: ratio                            !< Near-vacuum wall: largest ghost/cloud speed ratio.
integer(I4P)            :: inadm                            !< Near-vacuum wall: inadmissible ghosts.
integer(I4P)            :: switches                         !< Hybrid: ghost points where the indicator fired.
real(R8P)               :: step(0:4), smooth(0:4), sc       !< Indicator samples, scale.
logical                 :: same                             !< The indicator does not change with the scale.
integer(I4P)            :: k                                !< Counter.

call mpih%initialize(do_mpi_init=.true., do_device_init=.false.)
bad = 0 ; switches = 0
do lev=1, 3
   err(lev) = ghost_error(nc=32_I4P * 2_I4P**lev, bad=bad, mode=SILW_EXTRAP_HYBRID, switches=switches)
   print '(A,I4,A,ES12.4)', 'N ', 32 * 2**lev, ': largest relative ghost error ', err(lev)
enddo
order = log(err(2) / err(3)) / log(2._R8P)
call check(order >= 3.5_R8P, 'ghost error order, finest pair (>= 3.5)', order)
call check(bad == 0, 'no fallback and no positivity blend on the smooth flow (count)', real(bad, R8P))
call check(switches == 0, 'hybrid: no switch to the nonlinear weights on the smooth flow (count)', real(switches, R8P))
step = [1._R8P, 1._R8P, 1._R8P, 0.125_R8P, 0.125_R8P] ! the Sod densities, a jump between sigma = 2 and 3
smooth = [(1._R8P + 0.3_R8P * sin(0.4_R8P * k), k=0, 4)] ! a resolved wave, ~16 samples per wavelength
call check(teno_discontinuity(step), 'TENO indicator fires on a jump (1 = yes)', merge(1._R8P, 0._R8P, teno_discontinuity(step)))
call check(.not.teno_discontinuity(smooth), 'TENO indicator quiet on a resolved wave (1 = fired)', &
           merge(1._R8P, 0._R8P, teno_discontinuity(smooth)))
same = .true.
do lev=1, 2
   sc = merge(1.e-6_R8P, 1.e6_R8P, lev == 1)
   same = same .and. (teno_discontinuity(sc * step) .eqv. teno_discontinuity(step)) &
               .and. (teno_discontinuity(sc * smooth) .eqv. teno_discontinuity(smooth))
enddo
call check(same, 'TENO indicator unchanged for the data scaled by 1e-6 and 1e6 (1 = yes)', merge(1._R8P, 0._R8P, same))
bad = 0 ; ratio = 0._R8P ; inadm = 0
err(1) = ghost_error(nc=64_I4P, bad=bad, mode=SILW_EXTRAP_LINEAR, vacuum=.true., ratio=ratio, inadm=inadm)
print '(A,I0,A)', 'near-vacuum inner wall, N 64: ', bad, ' ghosts blended or fallen back'
call check(inadm == 0, 'near-vacuum wall: inadmissible ghost states (count)', real(inadm, R8P))
call check(ratio <= SPEED_CAP * (1._R8P + 1.e-12_R8P), 'near-vacuum wall: ghost |u|+c over its cloud largest (<= 2)', ratio)
if (failed == 0) then
   print '(A)', 'test_flume_silw_euler: all checks passed'
else
   print '(A,I0,A)', 'test_flume_silw_euler: FAILED, ', failed, ' check(s)'
endif
call mpih%finalize
if (failed /= 0) stop 1

contains
   subroutine check(ok, label, val)
   !< Print a check and count a failure.
   logical,      intent(in) :: ok    !< Outcome.
   character(*), intent(in) :: label !< What.
   real(R8P),    intent(in) :: val   !< Measured value.

   print '(A,ES10.3,A)', label//': ', val, merge(': PASS', ': FAIL', ok)
   if (.not.ok) failed = failed + 1
   endsubroutine check

   pure function exact(x) result(q)
   !< The supersonic vortex at x, conservative, extended smoothly inside the inner wall (no clamp).
   real(R8P), intent(in) :: x(3)    !< Point.
   real(R8P)             :: q(5)    !< State.
   real(R8P)             :: r, s, rho, p, speed !< Radius, ratio, density, pressure, speed.

   r = sqrt(x(1)**2 + x(2)**2)
   s = R_IN / r
   rho = (1._R8P + 0.5_R8P * (GAMMA - 1._R8P) * MACH**2 * (1._R8P - s * s))**(1._R8P / (GAMMA - 1._R8P))
   p = rho**GAMMA / GAMMA
   speed = MACH * s
   q = [rho, -rho * speed * x(2) / r, rho * speed * x(1) / r, 0._R8P, p / (GAMMA - 1._R8P) + 0.5_R8P * rho * speed**2]
   endfunction exact

   function ghost_error(nc, bad, mode, vacuum, ratio, inadm, switches) result(e)
   !< Largest relative error of the ghost values on one block of nc^2 cells over [-1.5, 1.5]^2, with the extrapolation
   !< weights `mode` (`switches` counts the ghost points where the hybrid took the nonlinear ones). With `vacuum` the cloud
   !< states are scaled towards 1e-4 at the inner wall (see the header): `ratio` returns the largest ghost wave speed
   !< over its cloud's largest, `inadm` the ghosts with no positive density or pressure.
   integer(I4P), intent(in)    :: nc    !< Cells per side.
   integer(I4P), intent(inout) :: bad   !< Fallbacks and blends seen.
   integer(I4P), intent(in)    :: mode  !< Extrapolation weights.
   logical,      intent(in),    optional :: vacuum !< Near-vacuum inner wall.
   real(R8P),    intent(inout), optional :: ratio  !< Largest ghost/cloud speed ratio.
   integer(I4P), intent(inout), optional :: inadm  !< Inadmissible ghosts.
   integer(I4P), intent(inout), optional :: switches !< Hybrid switches seen.
   real(R8P)                   :: e     !< Error.
   type(field_object)          :: field !< Coordinates.
   type(grid_object)           :: grid  !< Sizes.
   type(ib_object)             :: ib    !< The two walls.
   type(tree_object)           :: tree  !< Unused.
   type(ib_points_object)      :: pts   !< Point sets.
   real(R8P), allocatable      :: qn(:,:) !< Cloud states.
   real(R8P)                   :: d, qg(5), qe(5), theta, a !< Spacing, ghost, exact, blend, auxiliary spacing.
   logical                     :: ok    !< Closure applied.
   logical                     :: sw    !< The hybrid switched.
   integer(I4P)                :: c, g, m, o !< Counters.
   logical                     :: vac   !< Near-vacuum inner wall.
   real(R8P)                   :: smax, r, pg, f !< Cloud largest speed, radius, pressure, density factor.

   vac = .false. ; if (present(vacuum)) vac = vacuum

   d = 3._R8P / nc
   grid%ngc = NGC ; grid%ni = nc ; grid%nj = nc ; grid%nk = 1
   grid%null_xyz = [.false., .false., .true.]
   grid%domain_emin = [-1.5_R8P, -1.5_R8P, -0.5_R8P * d] ; grid%domain_emax = [1.5_R8P, 1.5_R8P, 0.5_R8P * d]
   field%nb = 1 ; field%blocks_number = 1
   allocate(field%x_cell(1-NGC:nc+NGC,1), field%y_cell(1-NGC:nc+NGC,1), field%z_cell(1-NGC:1+NGC,1), field%dxyz(3,1))
   do c=1-NGC, nc+NGC
      field%x_cell(c,1) = -1.5_R8P + (c - 0.5_R8P) * d
      field%y_cell(c,1) = field%x_cell(c,1)
   enddo
   field%z_cell = 0._R8P
   field%dxyz(:,1) = d
   ib%solids_number = 2
   allocate(ib%definition(2), ib%sphere(2), ib%bc_type(2), ib%inside_fluid(2))
   ib%definition = 'analytical_circle' ; ib%bc_type = 2
   ib%sphere(1)%center = 0._R8P ; ib%sphere(1)%radius = R_IN ; ib%sphere(1)%axis = 'z'
   ib%sphere(2)%center = 0._R8P ; ib%sphere(2)%radius = R_OUT ; ib%sphere(2)%axis = 'z'
   ib%inside_fluid = [.false., .true.]
   allocate(ib%phi(1:3, 1-NGC:nc+NGC, 1-NGC:nc+NGC, 1-NGC:1+NGC, 1:1))
   ib%phi = -1._R8P
   call ib%compute_phi(field=field, grid=grid)
   call pts%build(ib=ib, field=field, grid=grid, tree=tree, alpha=1.25_R8P)
   e = 0._R8P
   if (nc == 64) call trace(pts=pts, g=1_I4P)
   do g=1, pts%ngp
      o = pts%cl_off(g)
      m = pts%cl_off(g+1) - o
      if (allocated(qn)) deallocate(qn)
      allocate(qn(5,m))
      smax = 0._R8P
      do c=1, m
         qn(:,c) = exact(pts%cl_x(:,o+c-1))
         if (vac) then ! density and momentum fall to 1e-4 at the inner wall over a few cells, the pressure kept
            r = sqrt(pts%cl_x(1,o+c-1)**2 + pts%cl_x(2,o+c-1)**2)
            f = 10._R8P**(-4._R8P * exp(-max(r - R_IN, 0._R8P) / (2._R8P * d)))
            pg = (GAMMA - 1._R8P) * (qn(5,c) - 0.5_R8P * (qn(2,c)**2 + qn(3,c)**2) / qn(1,c))
            qn(1:4,c) = f * qn(1:4,c)
            qn(5,c) = pg / (GAMMA - 1._R8P) + 0.5_R8P * (qn(2,c)**2 + qn(3,c)**2) / qn(1,c)
         endif
         smax = max(smax, wave_speed(GAMMA, qn(:,c)))
      enddo
      a = pts%alpha * sqrt(2._R8P) * d
      call silw_euler_ghost(gamma=GAMMA, n=pts%gp_normal(:,g), t1=pts%gp_tangent(:,1,g), t2=pts%gp_tangent(:,2,g), &
                            h=pts%gp_h(g), a=a, d=pts%gp_dist(g), m=m, qn=qn, w=pts%cl_w(:,o:o+m-1), mode=mode, &
                            qg=qg, theta=theta, ok=ok, switched=sw)
      if (.not.ok .or. theta < 1._R8P) bad = bad + 1
      if (sw .and. present(switches)) switches = switches + 1
      if (vac) then
         pg = (GAMMA - 1._R8P) * (qg(5) - 0.5_R8P * (qg(2)**2 + qg(3)**2 + qg(4)**2) / qg(1))
         if (.not.(qg(1) > 0._R8P .and. pg > 0._R8P)) then
            inadm = inadm + 1
         else
            ratio = max(ratio, wave_speed(GAMMA, qg) / smax)
         endif
         cycle
      endif
      qe = exact([field%x_cell(pts%gp_cell(1,g),1), field%y_cell(pts%gp_cell(2,g),1), 0._R8P])
      e = max(e, maxval(abs(qg - qe)) / maxval(abs(qe)))
   enddo
   endfunction ghost_error
   subroutine trace(pts, g)
   !< Diagnostic: the stages of one ghost point against the exact values.
   type(ib_points_object), intent(in) :: pts !< Point sets.
   integer(I4P),           intent(in) :: g   !< Ghost point.
   real(R8P)    :: n(3), t1(3), t2(3), s(5,0:4), sx(5,0:4), un(5), u_q0(5), dt1, dt2, ue(5), slope, el(5,5)
   real(R8P)    :: vs(0:4), v_ext(5), dv_ext(5), u0(5), u1(5), uw(5), up(5), um(5), eps, ua(5,3), uax(5,3)
   integer(I4P) :: c, j, k, o, m
   logical      :: ok

   n = pts%gp_normal(:,g) ; t1 = pts%gp_tangent(:,1,g) ; t2 = pts%gp_tangent(:,2,g)
   o = pts%cl_off(g) ; m = pts%cl_off(g+1) - o
   print '(A,3F10.5,A,3F9.5,A,F9.5,A,I4)', 'trace: foot ', pts%gp_foot(:,g), ' n ', n, ' d ', pts%gp_dist(g), ' m ', m
   s = 0 ; u_q0 = 0 ; dt1 = 0 ; dt2 = 0 ; ua = 0
   do c=1, m
      call rotate_to_wall(q=exact(pts%cl_x(:,o+c-1)), n=n, t1=t1, t2=t2, u=un)
      do j=0, 4
         s(:,j) = s(:,j) + pts%cl_w(1+j,o+c-1) * un
      enddo
      u_q0 = u_q0 + pts%cl_w(6,o+c-1) * un
      dt1 = dt1 + pts%cl_w(7,o+c-1) * un(2) * un(3) / un(1)
      do j=1, 3
         ua(:,j) = ua(:,j) + pts%cl_w(8+j,o+c-1) * un
      enddo
   enddo
   do j=0, 4
      call rotate_to_wall(q=exact(pts%gp_foot(:,g) - j * pts%gp_h(g) * n), n=n, t1=t1, t2=t2, u=sx(:,j))
      print '(A,I1,A,5ES12.4,A,5ES12.4)', '  sample P', j, ' fit ', s(:,j), ' exact ', sx(:,j)
   enddo
   do j=1, 3
      call rotate_to_wall(q=exact(pts%gp_aux(:,j,g)), n=n, t1=t1, t2=t2, u=uax(:,j))
      print '(A,I1,A,5ES12.4,A,5ES12.4)', '  aux A', j, ' fit ', ua(:,j), ' exact ', uax(:,j)
   enddo
   do k=1, 5
      call mr_weno_extrapolate(v=s(k,:), q0=u_q0(k), value=ue(k), slope=slope, linear=.true.)
   enddo
   call rotate_to_wall(q=exact(pts%gp_foot(:,g)), n=n, t1=t1, t2=t2, u=uw)
   print '(A,5ES12.4,A,5ES12.4)', '  u_ext ', ue, ' exact wall ', uw
   call left_eigenvectors(gamma=GAMMA, u=ue, el=el, ok=ok)
   do k=1, 5
      do j=0, 4
         vs(j) = dot_product(el(k,:), s(:,j))
      enddo
      call mr_weno_extrapolate(v=vs, q0=dot_product(el(k,:), u_q0), value=v_ext(k), slope=slope, linear=.true.)
      dv_ext(k) = -slope / pts%gp_h(g)
   enddo
   call euler_wall_state(gamma=GAMMA, el=el, v_ext=v_ext, dv_ext=dv_ext, res2=-(dt1 + dt2), u0=u0, u1=u1, ok=ok)
   eps = 1.e-6_R8P
   call rotate_to_wall(q=exact(pts%gp_foot(:,g) + eps * n), n=n, t1=t1, t2=t2, u=up)
   call rotate_to_wall(q=exact(pts%gp_foot(:,g) - eps * n), n=n, t1=t1, t2=t2, u=um)
   print '(A,L2,A,5ES12.4)', '  ok ', ok, ' u0 ', u0
   print '(A,5ES12.4)', '  u1 (dU/dx^)      ', u1
   print '(A,5ES12.4)', '  exact dU/dx^     ', (up - um) / (2 * eps)
   print '(A,2ES12.4)', '  dt1, dt2 ', dt1, dt2
   endsubroutine trace
endprogram test_flume_silw_euler
