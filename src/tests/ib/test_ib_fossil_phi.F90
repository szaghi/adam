!< ADAM, the distance function of a FOSSIL solid against its analytic twin (issue #170, step 2.2).
program test_ib_fossil_phi
!< ADAM, the distance function of a FOSSIL solid against its analytic twin (issue #170, step 2.2).
!<
!< `test_ib_fossil_phi <input.ini>`: the input holds two solids, `[solid_1]` a FOSSIL solid (an icosphere STL or an N-gon
!< curve, scaled and translated) and `[solid_2]` the analytic sphere or circle it is inscribed in, and a `[test]` section:
!< `null_z` (2-D), `ngc`, `cells` (per block and axis), `blocks0` (blocks per axis of level 0), `sagitta` (the FOSSIL
!< body's sagitta in the world frame). The grid is two levels of blocks covering [-1, 1]^d, both whole: `blocks0` and
!< `2 blocks0` per axis (compute_phi works block by block, so the levels need not form a tree). Checks:
!< - band blocks (cells not all capped): |phi_1 - phi_2| <= s + 1e-13 on every cell, ghosts included;
!< - capped blocks: phi_1 = +-r_b, r_b = (ngc + n_eikonal + 2) dx, with the sign of phi_2 and |phi_2| >= r_b - s;
!< - the sign of phi_1 is the sign of phi_2 on every cell farther than s from the analytic surface (a cell between the
!<   faceted and the analytic surface may have either sign);
!< - the solid marker's vote (a sign change over the block, ghosts included, as `mark_by_solid`) is the same for the two
!<   solids on every block, except blocks with a cell within s of the analytic surface;
!< - the plane of a curve is copied along the null axis.
!< The FOSSIL AMR marker (`mark_fossil`, step 2.4) on the same blocks: with `band = 0` it marks every block where phi_1
!< changes sign (0 missed); with `[test].feature_band > 0` it also marks every block whose box, inflated by the band,
!< holds a sharp feature known from the geometry: `[test].feature = ring` (the base edge of a cone: the circle of radius
!< `ring_radius` in the plane x = `ring_x`, centred on (x, `ring_y`, `ring_z`), sampled at 720 points) or `wedge` (the
!< three corners of the wedge with apex (`apex_x`, `apex_y`), half-angle `half_angle` degrees, chord `chord`).
!< With one solid only (no analytic twin) the twin checks are skipped.
!< `[test].device_compare = .true.` (step 3.2): compute_phi again with the FOSSIL queries on the device
!< (`fossil_device`), timed, and compare phi and the normals of the two paths cell by cell (mismatches, largest
!< difference); with `[test].device_bitwise = .true.` any mismatch fails (a build without FMA on the host).
!< Prints the blocks per class and the wall time of compute_phi. Exit status 0 when every check passes, 1 otherwise.
use :: adam_field_object, only : field_object
use :: adam_grid_object,  only : grid_object
use :: adam_ib_object,    only : ib_object
use :: adam_ini_library,  only : ini_get, ini_load
use :: finer,             only : file_ini
use :: penf,              only : I4P, I8P, R8P

implicit none

type(file_ini)         :: ini                       !< Input.
type(field_object)     :: field                     !< Blocks coordinates.
type(grid_object)      :: grid                      !< Grid sizes and null axes.
type(ib_object)        :: ib                        !< IB under test.
character(999)         :: input_file                !< Input file name.
integer(I4P)           :: nc, nb0, ngc, dims        !< Cells per block, blocks of level 0, ghosts, dimensions.
real(R8P)              :: sagitta                   !< FOSSIL body's sagitta, world frame.
real(R8P)              :: rb, p1, p2, err, err_max  !< Band radius, phis, errors.
integer(I4P)           :: failed, b, i, j, k        !< Failed checks, counters.
integer(I4P)           :: n_band, n_capped, n_vote  !< Blocks per class, marker votes.
integer(I4P)           :: n_mismatch, n_excused     !< Sign or vote mismatches, excused ones.
integer(I8P)           :: t0, t1, rate              !< Clock.
logical                :: change1, change2, capped  !< Votes, block capped.
logical, allocatable   :: near(:)                   !< FOSSIL marker's blocks.
real(R8P)              :: feature_band              !< Feature band (0: no feature check).
character(16)          :: feature                   !< Known feature kind: ring, wedge, none.
integer(I4P)           :: n_marked, n_missed, n_feature !< Marker counts.
logical                :: twin                      !< An analytic twin is present.
logical                :: device_compare, device_bitwise !< Compare the device queries with the host's (3.2).
real(R8P), allocatable :: phi_h(:,:,:,:,:), nrm_h(:,:,:,:,:) !< Host path's phi and normals.
real(R8P)              :: t_host, t_dev             !< compute_phi wall times.

failed = 0
if (command_argument_count() /= 1) then
   print '(A)', 'usage: test_ib_fossil_phi <input.ini>'
   stop 1
endif
call get_command_argument(1, input_file)
call ini_load(filename=trim(input_file), ini=ini)
call ini_get(ini, 'test', 'null_z', grid%null_xyz(3), default=.false.)
call ini_get(ini, 'test', 'ngc', ngc, default=3_I4P)
call ini_get(ini, 'test', 'cells', nc, default=8_I4P)
call ini_get(ini, 'test', 'blocks0', nb0, default=4_I4P)
call ini_get(ini, 'test', 'sagitta', sagitta)
call ini_get(ini, 'test', 'feature_band', feature_band, default=0._R8P)
call ini_get(ini, 'test', 'feature', feature, default='none')
call ini_get(ini, 'test', 'device_compare', device_compare, default=.false.)
call ini_get(ini, 'test', 'device_bitwise', device_bitwise, default=.false.)
dims = merge(2_I4P, 3_I4P, grid%null_xyz(3))
call make_grid
call ib%initialize(field=field, grid=grid, file_parameters=ini)
twin = ib%solids_number == 2
call system_clock(t0, rate)
call ib%compute_phi(field=field, grid=grid)
call system_clock(t1)
print '(A,F10.4,A,I0,A)', 'compute_phi: ', real(t1 - t0, R8P) / real(rate, R8P), ' s, ', field%blocks_number, ' blocks'
if (device_compare) then
   t_host = real(t1 - t0, R8P) / real(rate, R8P)
   phi_h = ib%phi
   nrm_h = ib%normal
   ib%fossil_device = .true.
   call ib%compute_phi(field=field, grid=grid) ! the first call maps the geometry: time the second
   call system_clock(t0, rate)
   call ib%compute_phi(field=field, grid=grid)
   call system_clock(t1)
   t_dev = real(t1 - t0, R8P) / real(rate, R8P)
   print '(A,F10.4,A,F10.4,A,F8.2)', 'device queries: compute_phi ', t_dev, ' s (host ', t_host, ' s), speed-up ', &
         t_host / t_dev
   print '(A,I0,A,ES10.3,A,I0,A,ES10.3)', 'device vs host: phi mismatches ', count(ib%phi /= phi_h), ' max ', &
         maxval(abs(ib%phi - phi_h)), ', normal mismatches ', count(ib%normal /= nrm_h), ' max ', &
         maxval(abs(ib%normal - nrm_h))
   call check(maxval(abs(ib%phi - phi_h)) <= 1.e-14_R8P .and. maxval(abs(ib%normal - nrm_h)) <= 1.e-13_R8P, &
              'device queries within 1e-14 (phi), 1e-13 (normals) of the host''s')
   if (device_bitwise) call check(all(ib%phi == phi_h) .and. all(ib%normal == nrm_h), 'device queries bitwise')
endif

err_max = 0._R8P
n_band = 0 ; n_capped = 0 ; n_vote = 0 ; n_mismatch = 0 ; n_excused = 0
if (twin) then
do b=1, field%blocks_number
   rb = real(ngc + ib%n_eikonal + 2, R8P) * (field%x_cell(2,b) - field%x_cell(1,b))
   capped = all(abs(abs(ib%phi(1,:,:,:,b)) - rb) == 0._R8P)
   if (capped) then
      n_capped = n_capped + 1
      do k=lbound(ib%phi,4), ubound(ib%phi,4)
         do j=lbound(ib%phi,3), ubound(ib%phi,3)
            do i=lbound(ib%phi,2), ubound(ib%phi,2)
               p1 = ib%phi(1,i,j,k,b) ; p2 = ib%phi(2,i,j,k,b)
               if (sign(1._R8P, p1) /= sign(1._R8P, p2) .or. abs(p2) < rb - sagitta) &
                  call check(.false., 'a capped cell on the wrong side or within the band')
            enddo
         enddo
      enddo
   else
      n_band = n_band + 1
      do k=lbound(ib%phi,4), ubound(ib%phi,4)
         do j=lbound(ib%phi,3), ubound(ib%phi,3)
            do i=lbound(ib%phi,2), ubound(ib%phi,2)
               p1 = ib%phi(1,i,j,k,b) ; p2 = ib%phi(2,i,j,k,b)
               err = abs(p1 - p2)
               err_max = max(err_max, err)
               if (err > sagitta + 1.e-13_R8P) call check(.false., 'band cell within the sagitta of the analytic phi')
               if (abs(p2) > sagitta .and. sign(1._R8P, p1) /= sign(1._R8P, p2)) &
                  call check(.false., 'sign of a cell farther than the sagitta from the surface')
            enddo
         enddo
      enddo
   endif
   if (dims == 2) then
      do k=lbound(ib%phi,4), ubound(ib%phi,4)
         if (any(ib%phi(1,:,:,k,b) /= ib%phi(1,:,:,1,b))) call check(.false., 'the curve plane copied along z')
      enddo
   endif
   change1 = any(ib%phi(1,:,:,:,b) > 0._R8P) .and. any(ib%phi(1,:,:,:,b) < 0._R8P)
   change2 = any(ib%phi(2,:,:,:,b) > 0._R8P) .and. any(ib%phi(2,:,:,:,b) < 0._R8P)
   if (change2) n_vote = n_vote + 1
   if (change1 .neqv. change2) then
      if (minval(abs(ib%phi(2,:,:,:,b))) <= sagitta) then
         n_excused = n_excused + 1
      else
         n_mismatch = n_mismatch + 1
      endif
   endif
enddo
call check(n_mismatch == 0, 'the solid marker votes the same blocks')
call check(n_band > 0 .and. n_capped > 0, 'both block classes present')
print '(A,I0,A,I0,A,I0,A,I0,A)', 'blocks: ', n_band, ' band, ', n_capped, ' capped; marker votes ', n_vote, &
      ' (', n_excused, ' mismatches within the sagitta)'
print '(A,ES10.3,A,ES10.3)', 'max |phi_FOSSIL - phi_analytic| on band cells ', err_max, ', sagitta ', sagitta
endif

! the FOSSIL AMR marker: every block where phi_1 changes sign, every block within feature_band of a known feature
allocate(near(field%blocks_number))
call ib%mark_fossil(field=field, grid=grid, solid=1_I4P, band=0._R8P, feature_band=feature_band, feature_angle=30._R8P, &
                    near=near)
n_marked = count(near) ; n_missed = 0 ; n_feature = 0
do b=1, field%blocks_number
   change1 = any(ib%phi(1,:,:,:,b) > 0._R8P) .and. any(ib%phi(1,:,:,:,b) < 0._R8P)
   if (change1 .and. .not. near(b)) n_missed = n_missed + 1
   if (feature_band > 0._R8P .and. holds_feature(b)) then
      n_feature = n_feature + 1
      if (.not. near(b)) n_missed = n_missed + 1
   endif
enddo
call check(n_missed == 0, 'the FOSSIL marker misses no block crossed by the wall or holding a feature')
if (feature_band > 0._R8P) call check(n_feature > 0, 'some block holds a feature')
print '(A,I0,A,I0,A,I0)', 'FOSSIL marker: ', n_marked, ' blocks marked, ', n_feature, ' hold a feature, missed ', n_missed
if (failed == 0) then
   print '(A)', 'test_ib_fossil_phi: all checks passed'
else
   print '(A,I0,A)', 'test_ib_fossil_phi: ', failed, ' check(s) failed'
   stop 1
endif

contains
   subroutine check(ok, what)
   !< Count a failed check, printing it the first time.
   logical,      intent(in) :: ok   !< Check result.
   character(*), intent(in) :: what !< Check description.

   if (.not. ok) then
      if (failed == 0) print '(A)', 'FAILED (first): '//what
      failed = failed + 1
   endif
   endsubroutine check

   function holds_feature(b) result(yes)
   !< True if the box of block b's cell centres, ghosts included, inflated by `feature_band`, holds a known feature point.
   integer(I4P), intent(in) :: b             !< Block.
   logical                  :: yes           !< Result.
   real(R8P)                :: lo(3), hi(3)  !< Inflated box.
   real(R8P)                :: p(3), t, rr, ax, ay, hh, a, ch !< Feature point, parameters.
   integer(I4P)             :: m             !< Counter.

   yes = .false.
   lo = [field%x_cell(1-ngc,b), field%y_cell(1-ngc,b), field%z_cell(1-ngc,b)] - feature_band
   hi = [field%x_cell(grid%ni+ngc,b), field%y_cell(grid%nj+ngc,b), field%z_cell(grid%nk+ngc,b)] + feature_band
   select case(trim(feature))
   case('ring')
      call ini_get(ini, 'test', 'ring_x', ax)
      call ini_get(ini, 'test', 'ring_y', ay)
      call ini_get(ini, 'test', 'ring_z', t)
      call ini_get(ini, 'test', 'ring_radius', rr)
      do m=0, 719
         p = [ax, ay + rr * cos(m * acos(-1._R8P) / 360._R8P), t + rr * sin(m * acos(-1._R8P) / 360._R8P)]
         if (all(p >= lo .and. p <= hi)) yes = .true.
      enddo
   case('wedge')
      call ini_get(ini, 'test', 'apex_x', ax)
      call ini_get(ini, 'test', 'apex_y', ay)
      call ini_get(ini, 'test', 'half_angle', a)
      call ini_get(ini, 'test', 'chord', ch)
      hh = ch * tan(a * acos(-1._R8P) / 180._R8P)
      do m=1, 3
         p = [ax, ay, 0._R8P]
         if (m == 2) p = [ax + ch, ay - hh, 0._R8P]
         if (m == 3) p = [ax + ch, ay + hh, 0._R8P]
         if (all(p(1:2) >= lo(1:2) .and. p(1:2) <= hi(1:2))) yes = .true.
      enddo
   endselect
   endfunction holds_feature

   subroutine make_grid
   !< Two whole levels of blocks over [-1, 1]^dims, `nc` cells per axis (1 along a null axis), `ngc` ghosts.
   integer(I4P) :: l, nl, bi, bj, bk, nbk, c, nb !< Level, blocks per axis, counters.
   real(R8P)    :: h, dx                         !< Block size, cell size.

   grid%ngc = ngc
   grid%ni = nc ; grid%nj = nc ; grid%nk = merge(1_I4P, nc, dims == 2)
   nb = nb0**dims + (2*nb0)**dims
   field%nb = nb
   field%blocks_number = nb
   allocate(field%x_cell(1-ngc:grid%ni+ngc, nb), field%y_cell(1-ngc:grid%nj+ngc, nb), &
            field%z_cell(1-ngc:grid%nk+ngc, nb))
   b = 0
   do l=0, 1
      nl = nb0 * 2**l
      h = 2._R8P / nl
      dx = h / nc
      nbk = merge(1_I4P, nl, dims == 2)
      do bk=1, nbk
         do bj=1, nl
            do bi=1, nl
               b = b + 1
               do c=1-ngc, nc+ngc
                  field%x_cell(c,b) = -1._R8P + (bi - 1) * h + (c - 0.5_R8P) * dx
                  field%y_cell(c,b) = -1._R8P + (bj - 1) * h + (c - 0.5_R8P) * dx
               enddo
               if (dims == 3) then
                  do c=1-ngc, nc+ngc
                     field%z_cell(c,b) = -1._R8P + (bk - 1) * h + (c - 0.5_R8P) * dx
                  enddo
               else
                  field%z_cell(:,b) = 0._R8P
               endif
            enddo
         enddo
      enddo
   enddo
   endsubroutine make_grid
endprogram test_ib_fossil_phi
