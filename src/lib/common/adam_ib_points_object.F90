!< ADAM, the point sets of the sharp immersed-boundary closure: ghost points, auxiliary points, clouds, weights (#178 1.2).
module adam_ib_points_object
!< ADAM, the point sets of the sharp immersed-boundary closure: ghost points, auxiliary points, clouds, weights (#178 1.2).
!<
!< The new simplified inverse Lax-Wendroff closure (SILW, Liu et al. 2024; #64 sections 4.1-4.3) fills every solid cell
!< that a fluid stencil reads (a **ghost point** g) from the wall state at its foot point P_a: a degree-4 polynomial Q is
!< fitted by least squares on a **cloud** of fluid cells around P_a, and the closure reads linear functionals of Q (its
!< values along the inward normal, its tangential derivatives at P_a, its values at the **auxiliary points**). Every
!< functional is a fixed linear combination of the cloud values, so its weights are computed once per geometry (decision
!< D8 of #178) and shared by every variable and product the closure fits.
!<
!< Per ghost point g (cell centre x_g in solid s, the owner of the cell):
!< - P_a, n, d, feature: `ib_object%wall_points` (the normal n points into the solid);
!< - P_j = P_a - j h n, j = 0..4 (h the largest cell spacing of the non-null axes), the extrapolation stencil of #64 4.3;
!< - the auxiliary points A_k = P_a - k alpha delta n, k = 1..3, delta = sqrt(sum of the squared spacings of the
!<   non-null axes) (Liu et al. 2024 in 2-D; the 3-D form a derivation, #64 4.1), alpha = `silw_alpha`;
!< - the cloud: the fluid cells within `CLOUD_RADIUS` h of P_a on the fluid side of the wall's tangent plane at P_a
!<   (interior cells of their owning block, local or on another rank: never a ghost-layer copy),
!<   grown by one h until the degree-4 fit has full rank (at most `CLOUD_RADIUS_MAX` h); the small cloud for Q0 (degree 0,
!<   the mean of the fluid cells within 1.1 h of P_a, grown the same way to at least one node).
!<
!< Functionals (`NFUN` = 11 per ghost point, `FUN_*`): Q(P_0..P_4), Q0(P_a), dQ/dt1(P_a), dQ/dt2(P_a), Q(A_1..A_3).
!< t1, t2 complete n to an orthonormal frame (any rotation of the tangents is equivalent, Liu et al. 2022); in 2-D t2 is
!< the null axis and dQ/dt2 is 0.
!<
!< **Layout** (SoA, one rank): `gp_*` per ghost point in tree order (block, k, j, i), the cloud of g as the CSR range
!< `cl_off(g):cl_off(g+1)-1` of `cl_*`, offsets from an exclusive scan: the build is deterministic, with no atomic
!< append, so the CPU and the device lists are the same bit for bit. A cloud node is an interior cell (i, j, k, b) of
!< this rank, or of another rank (`cl_rank /= myrank`): those reach the closure through the gather (step 1.4): the
!< distinct remote cells, requested once per build, sent by their owners at each fill into the slots `cl_slot`.
!<
!< **Visibility.** A node must lie on the fluid side of the tangent plane at P_a: exact for a convex wall and for every
!< cloud whose radius is smaller than the wall's radius of curvature; a node seen through a thin solid or a concave
!< pocket deeper than the cloud is not excluded (a segment test, if a case needs it, is a later step).
!<
!< **Units.** The fit uses coordinates scaled by h, so the weights are free of lengths (#49): scaling every length by a
!< power of two changes no weight.
use :: adam_field_object, only : field_object
use :: adam_grid_object,  only : grid_object
use :: adam_ib_object,    only : ib_object
use :: adam_mpih_global,  only : mpih
use :: adam_tree_object,  only : tree_object
use :: mpi
use :: penf

implicit none
private
public :: ib_points_object
public :: NFUN, FUN_P0, FUN_Q0, FUN_DT1, FUN_DT2, FUN_A1
public :: NFUN_V, FUNV_DN, FUNV_NN, FUNV_T1T1, FUNV_T2T2, FUNV_NT1, FUNV_NT2, FUNV_T1T2

integer(I4P), parameter :: NFUN    = 11_I4P !< Functionals per ghost point.
integer(I4P), parameter :: FUN_P0  = 1_I4P  !< Q(P_0..P_4): FUN_P0 + j, j = 0..4.
integer(I4P), parameter :: FUN_Q0  = 6_I4P  !< Q0(P_a), the degree-0 fit.
integer(I4P), parameter :: FUN_DT1 = 7_I4P  !< dQ/dt1 at P_a.
integer(I4P), parameter :: FUN_DT2 = 8_I4P  !< dQ/dt2 at P_a.
integer(I4P), parameter :: FUN_A1  = 9_I4P  !< Q(A_1..A_3): FUN_A1 + k - 1, k = 1..3.
integer(I4P), parameter :: DEGREE  = 4_I4P  !< Degree of the cloud polynomial.
real(R8P),    parameter :: CLOUD_RADIUS     = 5._R8P   !< Initial cloud radius, in h.
real(R8P),    parameter :: CLOUD_RADIUS_MAX = 8._R8P   !< Largest cloud radius, in h.
real(R8P),    parameter :: SMALL_RADIUS     = 1.1_R8P  !< Radius of the degree-0 cloud, in h.
! the viscous functionals at P_a (#178 6.1, built with `viscous`): the normal derivative and the second derivatives in the
! frame (n, t1, t2), n into the solid; Q itself at P_a is FUN_P0, its tangential derivatives FUN_DT1, FUN_DT2
integer(I4P), parameter :: NFUN_V    = 7_I4P !< Viscous functionals per ghost point.
integer(I4P), parameter :: FUNV_DN   = 1_I4P !< dQ/dn at P_a.
integer(I4P), parameter :: FUNV_NN   = 2_I4P !< d2Q/dn2.
integer(I4P), parameter :: FUNV_T1T1 = 3_I4P !< d2Q/dt1^2.
integer(I4P), parameter :: FUNV_T2T2 = 4_I4P !< d2Q/dt2^2.
integer(I4P), parameter :: FUNV_NT1  = 5_I4P !< d2Q/dn dt1.
integer(I4P), parameter :: FUNV_NT2  = 6_I4P !< d2Q/dn dt2.
integer(I4P), parameter :: FUNV_T1T2 = 7_I4P !< d2Q/dt1 dt2.
real(R8P),    parameter :: RANK_TOL         = 1.e-10_R8P !< Relative pivot below which the fit is rank deficient.

type :: ib_points_object
   !< Point sets of the sharp closure on one rank.
   integer(I4P)              :: ngp=0_I4P          !< Ghost points.
   integer(I4P)              :: ncl=0_I4P          !< Cloud nodes (all clouds).
   integer(I4P)              :: layers=0_I4P       !< Solid layers read by the fluid stencils (ngc).
   integer(I4P)              :: dims=0_I4P         !< Non-null axes.
   logical                   :: null_xyz(3)=.false. !< Null axes of the grid.
   real(R8P)                 :: alpha=1.25_R8P     !< Auxiliary point parameter.
   logical                   :: strict=.true.      !< Stop on a ghost point without a unique foot point or a full-rank
                                                   !< cloud, and on a cloud node off the ghost point's level; otherwise
                                                   !< count them (`n_ambiguous`, `n_rank_deficient`, `n_level`) and
                                                   !< leave those ghost points without weights.
   integer(I4P)              :: n_ambiguous=0_I4P  !< Ghost points without a unique foot point (not strict).
   integer(I4P)              :: n_rank_deficient=0_I4P !< Ghost points without a full-rank cloud (not strict).
   integer(I4P)              :: n_level=0_I4P      !< Cloud nodes found on another level (not strict).
   integer(I4P)              :: n_remote=0_I4P     !< Cloud nodes on another rank.
   integer(I4P), allocatable :: gp_cell(:,:)       !< Ghost point cell (i, j, k, b) [4, ngp].
   integer(I4P), allocatable :: gp_solid(:)        !< Owning solid [ngp].
   real(R8P),    allocatable :: gp_foot(:,:)       !< Foot point P_a [3, ngp].
   real(R8P),    allocatable :: gp_normal(:,:)     !< Normal into the solid [3, ngp].
   real(R8P),    allocatable :: gp_tangent(:,:,:)  !< Tangents t1, t2 [3, 2, ngp].
   real(R8P),    allocatable :: gp_dist(:)         !< Distance of the cell centre from P_a [ngp].
   real(R8P),    allocatable :: gp_h(:)            !< Spacing h of the ghost point's block [ngp].
   integer(I4P), allocatable :: gp_feature(:)      !< 0 smooth, 1 edge or corner [ngp].
   real(R8P),    allocatable :: gp_aux(:,:,:)      !< Auxiliary points A_1..A_3 [3, 3, ngp].
   integer(I4P), allocatable :: cl_off(:)          !< Cloud of g: cl_off(g) .. cl_off(g+1)-1 [ngp+1].
   integer(I4P), allocatable :: cl_cell(:,:)       !< Cloud node cell (i, j, k, b) on its rank [4, ncl].
   integer(I4P), allocatable :: cl_rank(:)         !< Cloud node rank [ncl].
   real(R8P),    allocatable :: cl_x(:,:)          !< Cloud node centre [3, ncl].
   real(R8P),    allocatable :: cl_w(:,:)          !< Weights of the functionals [NFUN, ncl].
   logical                   :: viscous=.false.    !< Build the viscous functionals too (#178 6.1, the no-slip walls).
   real(R8P),    allocatable :: cl_wv(:,:)         !< Weights of the viscous functionals [NFUN_V, ncl] (with `viscous`).
   integer(I4P), allocatable :: cl_slot(:)         !< Slot of a remote node in the gather buffer, 0 for a local one [ncl].
   integer(I4P)              :: nslots=0_I4P       !< Distinct remote nodes this rank receives (gather buffer slots).
   integer(I4P)              :: nsend=0_I4P        !< Cells this rank sends to the others.
   integer(I4P), allocatable :: send_cell(:,:)     !< Cells sent, grouped by destination rank [4, nsend].
   integer(I4P), allocatable :: send_count(:)      !< Cells sent to each rank [0:procs-1].
   integer(I4P), allocatable :: recv_count(:)      !< Slots received from each rank [0:procs-1].
   contains
      procedure, pass(self) :: build   !< Build every list for the current geometry and grid.
      procedure, pass(self) :: destroy !< Destroy the lists.
      procedure, pass(self) :: gather  !< Gather the remote cloud nodes' values (step 1.4).
      procedure, pass(self), private :: build_gather !< Build the exchange of the remote cloud nodes.
endtype ib_points_object

type :: cloud_t
   !< One cloud during the build.
   integer(I4P), allocatable :: cell(:,:) !< Node cells [4, m].
   integer(I4P), allocatable :: rank(:)   !< Node ranks [m].
   real(R8P),    allocatable :: x(:,:)    !< Node centres [3, m].
   real(R8P),    allocatable :: w(:,:)    !< Weights [NFUN, m].
   real(R8P),    allocatable :: wv(:,:)   !< Viscous weights [NFUN_V, m] (with `viscous`).
endtype cloud_t

contains
   subroutine destroy(self)
   !< Destroy the lists.
   class(ib_points_object), intent(inout) :: self !< Point sets.
   type(ib_points_object)                 :: fresh !< Default state.

   select type(self)
   type is(ib_points_object)
      self = fresh
   endselect
   endsubroutine destroy

   subroutine build(self, ib, field, grid, tree, alpha, strict, viscous)
   !< Build the ghost points, their wall points, auxiliary points, clouds and weights on this rank.
   class(ib_points_object), intent(inout) :: self  !< Point sets.
   type(ib_object),         intent(in)    :: ib    !< Immersed solids (phi current).
   type(field_object),      intent(in)    :: field !< Field.
   type(grid_object),       intent(inout) :: grid  !< Grid.
   type(tree_object),       intent(inout) :: tree  !< Tree (replicated): ranks and blocks of the cloud nodes.
   real(R8P),               intent(in)    :: alpha !< Auxiliary point parameter.
   logical,                 intent(in), optional :: strict !< Stop on a defect (default), or count it.
   logical,                 intent(in), optional :: viscous !< Build the viscous functionals too (#178 6.1).
   integer(I4P), allocatable              :: count_cl(:)              !< Cloud size of each ghost point.
   real(R8P),    allocatable              :: x(:,:), dist(:)          !< Ghost point centres, distances.
   integer(I4P), allocatable              :: feature(:)               !< Features.
   logical,      allocatable              :: found(:)                 !< Unique foot points.
   type(cloud_t), allocatable             :: clouds(:)                !< Clouds before compaction.
   integer(I4P)                           :: g, s, n                  !< Counters.

   call self%destroy
   if (present(strict)) self%strict = strict
   if (present(viscous)) self%viscous = viscous
   self%layers = grid%ngc
   self%alpha = alpha
   self%dims = count(.not.grid%null_xyz)
   self%null_xyz = grid%null_xyz
   call ghost_cells(ib=ib, field=field, grid=grid, layers=self%layers, cells=self%gp_cell, solids=self%gp_solid)
   self%ngp = size(self%gp_solid)
   allocate(self%gp_foot(3,self%ngp), self%gp_normal(3,self%ngp), self%gp_tangent(3,2,self%ngp), self%gp_dist(self%ngp), &
            self%gp_h(self%ngp), self%gp_feature(self%ngp), self%gp_aux(3,3,self%ngp), x(3,self%ngp))
   do g=1, self%ngp
      x(:,g) = cell_centre(field, self%gp_cell(:,g))
      self%gp_h(g) = maxval(field%dxyz(:,self%gp_cell(4,g)), mask=.not.grid%null_xyz)
   enddo
   ! wall points, solid by solid (one FOSSIL batch per solid)
   do s=1, ib%solids_number
      n = count(self%gp_solid == s)
      if (n == 0) cycle
      allocate(dist(n), feature(n), found(n))
      block
         integer(I4P) :: idx(n)
         real(R8P)    :: foot(3,n), normal(3,n)
         idx = pack([(g, g=1, self%ngp)], self%gp_solid == s)
         call ib%wall_points(solid=s, x=x(:,idx), foot=foot, normal=normal, distance=dist, feature=feature, found=found)
         if (.not.all(found)) then
            g = idx(minloc(merge(1, 0, found), dim=1))
            if (self%strict) &
               call mpih%error_stop(msg=': the ghost point at '//trim(str(x(:,g)))//' of solid '//trim(str(s, .true.))// &
                                        ' has no unique foot point (a medial axis within the stencil reach; '// &
                                        '[solids] closure = legacy runs without the sharp closure)')
            self%n_ambiguous = self%n_ambiguous + count(.not.found)
            where (.not.found) self%gp_solid(idx) = -s ! marked: no weights are built for it
         endif
         self%gp_foot(:,idx) = foot
         self%gp_normal(:,idx) = normal
         self%gp_dist(idx) = dist
         self%gp_feature(idx) = feature
      endblock
      deallocate(dist, feature, found)
   enddo
   do g=1, self%ngp
      if (self%gp_solid(g) < 0) then ! an ambiguous foot point (not strict): a placeholder frame
         self%gp_normal(:,g) = 0._R8P ; self%gp_normal(minloc(merge(1, 0, grid%null_xyz), dim=1),g) = 1._R8P
      endif
      self%gp_tangent(:,:,g) = tangents(self%gp_normal(:,g), grid%null_xyz)
      self%gp_aux(:,:,g) = auxiliary_points(self%gp_foot(:,g), self%gp_normal(:,g), &
                                            sqrt(sum(field%dxyz(:,self%gp_cell(4,g))**2, mask=.not.grid%null_xyz)), alpha)
   enddo
   ! clouds and weights
   allocate(clouds(self%ngp), count_cl(self%ngp))
   do g=1, self%ngp
      if (self%gp_solid(g) < 0) then
         allocate(clouds(g)%cell(4,0), clouds(g)%rank(0), clouds(g)%x(3,0), clouds(g)%w(NFUN,0))
      else
         call make_cloud(self=self, g=g, ib=ib, field=field, grid=grid, tree=tree, cloud=clouds(g))
      endif
      count_cl(g) = size(clouds(g)%rank)
      self%n_remote = self%n_remote + count(clouds(g)%rank /= mpih%myrank)
   enddo
   allocate(self%cl_off(self%ngp+1))
   self%cl_off(1) = 1
   do g=1, self%ngp
      self%cl_off(g+1) = self%cl_off(g) + count_cl(g)
   enddo
   self%ncl = self%cl_off(self%ngp+1) - 1
   allocate(self%cl_cell(4,self%ncl), self%cl_rank(self%ncl), self%cl_x(3,self%ncl), self%cl_w(NFUN,self%ncl))
   if (self%viscous) allocate(self%cl_wv(NFUN_V,self%ncl))
   do g=1, self%ngp
      associate(o=>self%cl_off(g), m=>count_cl(g))
      self%cl_cell(:,o:o+m-1) = clouds(g)%cell
      self%cl_rank(o:o+m-1) = clouds(g)%rank
      self%cl_x(:,o:o+m-1) = clouds(g)%x
      self%cl_w(:,o:o+m-1) = clouds(g)%w
      if (self%viscous .and. m > 0) then ! a cloud without weights (not strict) keeps zeros, as cl_w's caller skips it
         if (allocated(clouds(g)%wv)) then
            self%cl_wv(:,o:o+m-1) = clouds(g)%wv
         else
            self%cl_wv(:,o:o+m-1) = 0._R8P
         endif
      endif
      endassociate
   enddo
   call self%build_gather
   endsubroutine build

   subroutine build_gather(self)
   !< The exchange of the remote cloud nodes (issue #178 1.4), collective: every rank lists the distinct cells it needs
   !< from each other rank (sorted by rank, block, k, j, i: deterministic), sends the lists to their owners
   !< (MPI_ALLTOALLV), and records the slot of each remote node of its clouds in the gather buffer. At each fill the
   !< owners send those cells' values in the same order (`gather`).
   class(ib_points_object), intent(inout) :: self !< Point sets.
   integer(I4P), allocatable              :: key(:,:), order(:), req(:,:), sdisp(:), rdisp(:) !< Requests, displacements.
   integer(I4P)                           :: nreq, c, n, r, procs, ierr !< Counters, ranks, error.

   procs = mpih%procs_number
   allocate(self%cl_slot(self%ncl), self%send_count(0:procs-1), self%recv_count(0:procs-1))
   self%cl_slot = 0
   ! the remote nodes, (rank, b, k, j, i, node) sorted, duplicates merged into one slot
   nreq = count(self%cl_rank /= mpih%myrank)
   allocate(key(6,nreq))
   n = 0
   do c=1, self%ncl
      if (self%cl_rank(c) == mpih%myrank) cycle
      n = n + 1
      key(:,n) = [self%cl_rank(c), self%cl_cell(4,c), self%cl_cell(3,c), self%cl_cell(2,c), self%cl_cell(1,c), c]
   enddo
   call sort_keys(key, order)
   self%nslots = 0
   self%recv_count = 0
   allocate(req(4,nreq))
   do n=1, nreq
      associate(k=>key(:,order(n)))
      if (n == 1) then
         self%nslots = 1
      elseif (any(k(1:5) /= key(1:5,order(n-1)))) then
         self%nslots = self%nslots + 1
      endif
      if (n == 1 .or. self%nslots > sum(self%recv_count)) then
         self%recv_count(k(1)) = self%recv_count(k(1)) + 1
         req(:,self%nslots) = [k(5), k(4), k(3), k(2)] ! i, j, k, b
      endif
      self%cl_slot(k(6)) = self%nslots
      endassociate
   enddo
   ! the owners learn what to send
   call MPI_ALLTOALL(self%recv_count, 1, MPI_INTEGER, self%send_count, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
   self%nsend = sum(self%send_count)
   allocate(self%send_cell(4,self%nsend), sdisp(0:procs-1), rdisp(0:procs-1))
   sdisp(0) = 0 ; rdisp(0) = 0
   do r=1, procs-1
      sdisp(r) = sdisp(r-1) + 4 * self%send_count(r-1)
      rdisp(r) = rdisp(r-1) + 4 * self%recv_count(r-1)
   enddo
   call MPI_ALLTOALLV(req, 4 * self%recv_count, rdisp, MPI_INTEGER, self%send_cell, 4 * self%send_count, sdisp, &
                      MPI_INTEGER, MPI_COMM_WORLD, ierr)
   endsubroutine build_gather

   subroutine gather(self, q, buffer)
   !< Gather the values of the remote cloud nodes into `buffer(:, slot)` (collective; issue #178 1.4). `q` must hold
   !< current interior values on every rank (the exchange reads interior cells only).
   class(ib_points_object), intent(in)  :: self        !< Point sets.
   real(R8P),               intent(in)  :: q(1:,1-self%layers:,1-self%layers:,1-self%layers:,1:) !< State.
   real(R8P), allocatable,  intent(out) :: buffer(:,:) !< Gathered values [nv, nslots].
   real(R8P), allocatable               :: send(:,:)   !< Packed values [nv, nsend].
   integer(I4P), allocatable            :: sdisp(:), rdisp(:) !< Displacements.
   integer(I4P)                         :: nv, c, r, procs, ierr !< Sizes, counters, error.

   nv = size(q, dim=1)
   procs = mpih%procs_number
   allocate(send(nv,self%nsend), buffer(nv,self%nslots), sdisp(0:procs-1), rdisp(0:procs-1))
   do c=1, self%nsend
      send(:,c) = q(:,self%send_cell(1,c),self%send_cell(2,c),self%send_cell(3,c),self%send_cell(4,c))
   enddo
   sdisp(0) = 0 ; rdisp(0) = 0
   do r=1, procs-1
      sdisp(r) = sdisp(r-1) + nv * self%send_count(r-1)
      rdisp(r) = rdisp(r-1) + nv * self%recv_count(r-1)
   enddo
   call MPI_ALLTOALLV(send, nv * self%send_count, sdisp, MPI_REAL8, buffer, nv * self%recv_count, rdisp, MPI_REAL8, &
                      MPI_COMM_WORLD, ierr)
   endsubroutine gather

   pure subroutine sort_keys(key, order)
   !< Order of the columns of `key` in lexicographic order of rows 1..5: a stable bottom-up merge sort on an index, so
   !< equal keys keep their input order (the order the former insertion sort gave, bit for bit; that one was O(n^2) and
   !< took hours on the remote nodes of a 3-D grid, issue #178 3.3).
   integer(I4P),              intent(in)  :: key(:,:) !< Keys [6, n].
   integer(I4P), allocatable, intent(out) :: order(:) !< Sorted order.
   integer(I4P), allocatable              :: tmp(:)   !< Merge buffer.
   integer(I4P)                           :: n, w, lo, mid, hi, i, j, k !< Size, run width, run bounds, counters.

   n = size(key, dim=2)
   order = [(i, i=1, n)]
   allocate(tmp(n))
   w = 1
   do while (w < n)
      lo = 1
      do while (lo <= n - w)
         mid = lo + w - 1
         hi = min(lo + 2 * w - 1, n)
         i = lo ; j = mid + 1 ; k = lo
         do while (i <= mid .and. j <= hi)
            if (less(key(1:5,order(j)), key(1:5,order(i)))) then ! strictly less: the left run first on ties (stable)
               tmp(k) = order(j) ; j = j + 1
            else
               tmp(k) = order(i) ; i = i + 1
            endif
            k = k + 1
         enddo
         do while (i <= mid)
            tmp(k) = order(i) ; i = i + 1 ; k = k + 1
         enddo
         do while (j <= hi)
            tmp(k) = order(j) ; j = j + 1 ; k = k + 1
         enddo
         order(lo:hi) = tmp(lo:hi)
         lo = lo + 2 * w
      enddo
      w = 2 * w
   enddo
   contains
      pure logical function less(a, b)
      !< a < b lexicographically.
      integer(I4P), intent(in) :: a(:), b(:) !< Keys.
      integer(I4P)             :: m          !< Counter.

      less = .false.
      do m=1, size(a)
         if (a(m) /= b(m)) then
            less = a(m) < b(m)
            return
         endif
      enddo
      endfunction less
   endsubroutine sort_keys

   ! private: the clouds
   subroutine make_cloud(self, g, ib, field, grid, tree, cloud)
   !< The cloud of ghost point g and its weights: the fluid cells within r h of P_a on the fluid side of the tangent
   !< plane, r from CLOUD_RADIUS grown by 1 until the degree-4 fit has full rank.
   class(ib_points_object), intent(inout) :: self  !< Point sets (ghost point data set).
   integer(I4P),            intent(in)    :: g     !< Ghost point.
   type(ib_object),         intent(in)    :: ib    !< Immersed solids.
   type(field_object),      intent(in)    :: field !< Field.
   type(grid_object),       intent(inout) :: grid  !< Grid.
   type(tree_object),       intent(inout) :: tree  !< Tree.
   type(cloud_t),           intent(out)   :: cloud !< Cloud.
   real(R8P)                              :: r     !< Radius, in h.
   integer(I4P)                           :: rank_ok !< Rank of the fit.

   r = CLOUD_RADIUS
   do
      call cloud_nodes(self=self, g=g, ib=ib, field=field, grid=grid, tree=tree, radius=r, cloud=cloud)
      call cloud_weights(self=self, g=g, cloud=cloud, rank_ok=rank_ok)
      if (rank_ok == 1_I4P) exit
      r = r + 1._R8P
      if (r > CLOUD_RADIUS_MAX) then
         if (self%strict) &
            call mpih%error_stop(msg=': the cloud of the ghost point at '//trim(str(cell_centre(field, self%gp_cell(:,g))))//&
                                     ' has no full-rank degree-4 fit within '//trim(str(CLOUD_RADIUS_MAX))//' cells '// &
                                     '([solids] closure = legacy runs without the sharp closure)')
         self%n_rank_deficient = self%n_rank_deficient + 1_I4P
         deallocate(cloud%cell, cloud%rank, cloud%x, cloud%w)
         allocate(cloud%cell(4,0), cloud%rank(0), cloud%x(3,0), cloud%w(NFUN,0))
         exit
      endif
   enddo
   endsubroutine make_cloud

   subroutine cloud_nodes(self, g, ib, field, grid, tree, radius, cloud)
   !< The fluid cells within `radius` h of P_a, on the fluid side of the tangent plane, in a fixed order (offsets of the
   !< ghost cell, k, j, i): cells of the ghost point's block, its ghost layers included (fresh neighbour data at the fill),
   !< then cells of other blocks, located in the tree (another rank: a gathered node).
   class(ib_points_object), intent(inout) :: self   !< Point sets.
   integer(I4P),            intent(in)    :: g      !< Ghost point.
   type(ib_object),         intent(in)    :: ib     !< Immersed solids.
   type(field_object),      intent(in)    :: field  !< Field.
   type(grid_object),       intent(inout) :: grid   !< Grid.
   type(tree_object),       intent(inout) :: tree   !< Tree.
   real(R8P),               intent(in)    :: radius !< Radius, in h.
   type(cloud_t),           intent(out)   :: cloud  !< Cloud (nodes only).
   integer(I4P)                           :: lo(3), hi(3), o(3), c(4), m, pass, rank_node !< Ranges, offset, node.
   integer(I4P)                           :: o1, o2, o3 !< Offset counters.
   real(R8P)                              :: xg(3), xc(3), d(3), h, phi_node !< Points, spacing, phi.
   logical                                :: fluid  !< The node is a fluid cell.
   integer(I4P)                           :: b      !< Ghost point's block.

   b = self%gp_cell(4,g)
   h = self%gp_h(g)
   d = field%dxyz(:,b)
   xg = cell_centre(field, self%gp_cell(:,g))
   lo = 0 ; hi = 0
   where (.not.grid%null_xyz)
      lo = -ceiling((radius * h + abs(self%gp_foot(:,g) - xg)) / d)
      hi = -lo
   endwhere
   m = 0
   do pass=1, 2
      if (pass == 2) allocate(cloud%cell(4,m), cloud%rank(m), cloud%x(3,m), cloud%w(NFUN,m))
      m = 0
      do o3=lo(3), hi(3)
         do o2=lo(2), hi(2)
            do o1=lo(1), hi(1)
               o = [o1, o2, o3]
               xc = xg + o * d
               where (grid%null_xyz) xc = xg
               if (len2(xc - self%gp_foot(:,g)) > radius * h) cycle
               if (dot_product(xc - self%gp_foot(:,g), self%gp_normal(:,g)) >= 0._R8P) cycle ! solid side of the plane
               if (any(xc < grid%domain_emin .or. xc > grid%domain_emax)) cycle              ! outside the domain
               call locate(xc=xc, o=o, cell=c, rank_node=rank_node, phi_node=phi_node, fluid=fluid)
               if (.not.fluid) cycle
               m = m + 1
               if (pass == 2) then
                  cloud%cell(:,m) = c
                  cloud%rank(m) = rank_node
                  cloud%x(:,m) = xc
               endif
            enddo
         enddo
      enddo
   enddo
   contains
      subroutine locate(xc, o, cell, rank_node, phi_node, fluid)
      !< Cell, rank and phi of the node at xc (offset o from the ghost cell).
      real(R8P),    intent(in)  :: xc(3)     !< Node centre.
      integer(I4P), intent(in)  :: o(3)      !< Offset from the ghost cell.
      integer(I4P), intent(out) :: cell(4)   !< Node cell on its rank.
      integer(I4P), intent(out) :: rank_node !< Node rank.
      real(R8P),    intent(out) :: phi_node  !< Summary phi of the node (local), or the geometric one (remote).
      logical,      intent(out) :: fluid     !< The node is a fluid cell.
      integer(I4P)              :: ijk(3), ijkl(4), s, nfeat(1) !< Cell, block coordinates, counter, feature.
      integer(I8P)              :: code      !< Block code.
      real(R8P)                 :: emin(3), foot(3,1), nrm(3,1), dist(1), phis !< Block corner, wall point, phi.
      real(R8P)                 :: dl(3)     !< Cell spacing of the located block.
      logical                   :: ok(1)     !< Unique foot point.

      ijk = self%gp_cell(1:3,g) + o
      ! the ghost point's block interior directly; a cell beyond it (its ghost layers included) from the block that
      ! owns it, so the fill reads interior values only (local or gathered) and needs no fresh halo
      if (all(ijk >= 1 .and. ijk <= [grid%ni, grid%nj, grid%nk])) then
         cell = [ijk, self%gp_cell(4,g)]
         rank_node = mpih%myrank
         phi_node = ib%phi(ib%solids_number+1,ijk(1),ijk(2),ijk(3),cell(4))
      else
         code = tree%get_closest_block(grid=grid, point=xc)
         associate(node=>tree%node(code=code))
            rank_node = node%myrank
            call tree%morton_to_coordinates(code=code, i=ijkl(1), j=ijkl(2), k=ijkl(3), l=ijkl(4))
            call grid%compute_metrics(coordinates=ijkl, emin=emin, dx=dl(1), dy=dl(2), dz=dl(3))
            ! decision D3 (#178): every cloud node on the ghost point's level, so no IB stencil meets a 2:1 seam
            if (any(dl /= field%dxyz(:,self%gp_cell(4,g)) .and. .not.grid%null_xyz)) then
               if (self%strict) call mpih%error_stop(msg=': the cloud of the ghost point at '//trim(str(xg))// &
                                                         ' reaches a block of another level at '//trim(str(xc))// &
                                                         ' (the solid band must stay on the finest level, #178 D3; '// &
                                                         '[solids] closure = legacy runs without the sharp closure)')
               self%n_level = self%n_level + 1_I4P
               fluid = .false.
               return
            endif
            cell(1:3) = floor((xc - emin) / field%dxyz(:,self%gp_cell(4,g))) + 1
            where (grid%null_xyz) cell(1:3) = 1
            cell(4) = int(node%block_index, I4P)
         endassociate
         if (rank_node == mpih%myrank) then
            phi_node = ib%phi(ib%solids_number+1,cell(1),cell(2),cell(3),cell(4))
         else ! another rank: the geometric phi, the largest signed distance over the solids
            phi_node = -huge(1._R8P)
            do s=1, ib%solids_number
               call ib%wall_points(solid=s, x=reshape(xc, [3,1]), foot=foot, normal=nrm, distance=dist, feature=nfeat, &
                                   found=ok)
               phis = sign(dist(1), dot_product(xc - foot(:,1), nrm(:,1)))
               phi_node = max(phi_node, phis)
            enddo
         endif
      endif
      fluid = .not.(phi_node > 0._R8P)
      endsubroutine locate
   endsubroutine cloud_nodes

   subroutine cloud_weights(self, g, cloud, rank_ok)
   !< The weights of the NFUN functionals on the cloud: least squares on the degree-4 monomials in (x - P_a) / h,
   !< w = A (A^T A)^-1 l = Q R^-T l with A = QR (Householder); the degree-0 functional is the mean of the nodes within
   !< SMALL_RADIUS h (grown by h until one node is in). `rank_ok` = 0 when the fit is rank deficient.
   class(ib_points_object), intent(in)    :: self    !< Point sets.
   integer(I4P),            intent(in)    :: g       !< Ghost point.
   type(cloud_t),           intent(inout) :: cloud   !< Cloud (weights set).
   integer(I4P),            intent(out)   :: rank_ok !< 1: full rank.
   integer(I4P), allocatable              :: expo(:,:) !< Monomial exponents [3, nc].
   real(R8P),    allocatable              :: a(:,:), v(:,:), beta(:), l(:,:), y(:) !< Matrix, reflectors, functionals.
   real(R8P),    allocatable              :: lv(:,:) !< The viscous functionals (#178 6.1).
   real(R8P)                              :: xi(3), rmax, r0, nrm(3), t(3,2) !< Scaled point, pivot, radius, frame.
   integer(I4P)                           :: m, nc, i, j, f, n0 !< Sizes, counters.

   m = size(cloud%rank)
   rank_ok = 0
   call exponents(self%dims, expo)
   nc = size(expo, dim=2)
   if (m < nc) return
   allocate(a(m,nc), l(nc,NFUN), y(m))
   do i=1, m
      xi = compact((cloud%x(:,i) - self%gp_foot(:,g)) / self%gp_h(g), self%null_xyz)
      a(i,:) = monomials(expo, xi)
   enddo
   ! the functionals, as rows of monomial values or derivatives
   nrm = self%gp_normal(:,g)
   t = self%gp_tangent(:,:,g)
   do j=0, 4
      l(:,FUN_P0+j) = monomials(expo, compact(-real(j, R8P) * nrm, self%null_xyz))
   enddo
   l(:,FUN_Q0) = 0._R8P
   l(:,FUN_DT1) = derivative(expo, compact(t(:,1), self%null_xyz)) / self%gp_h(g)
   l(:,FUN_DT2) = derivative(expo, compact(t(:,2), self%null_xyz)) / self%gp_h(g)
   do j=1, 3
      l(:,FUN_A1+j-1) = monomials(expo, compact((self%gp_aux(:,j,g) - self%gp_foot(:,g)) / self%gp_h(g), self%null_xyz))
   enddo
   ! the viscous functionals (#178 6.1): the normal derivative and the second derivatives in the frame (n, t1, t2)
   if (self%viscous) then
      allocate(lv(nc,NFUN_V))
      lv(:,FUNV_DN) = derivative(expo, compact(nrm, self%null_xyz)) / self%gp_h(g)
      lv(:,FUNV_NN) = derivative2(expo, compact(nrm, self%null_xyz), compact(nrm, self%null_xyz)) / self%gp_h(g)**2
      lv(:,FUNV_T1T1) = derivative2(expo, compact(t(:,1), self%null_xyz), compact(t(:,1), self%null_xyz)) / &
                        self%gp_h(g)**2
      lv(:,FUNV_T2T2) = derivative2(expo, compact(t(:,2), self%null_xyz), compact(t(:,2), self%null_xyz)) / &
                        self%gp_h(g)**2
      lv(:,FUNV_NT1) = derivative2(expo, compact(nrm, self%null_xyz), compact(t(:,1), self%null_xyz)) / self%gp_h(g)**2
      lv(:,FUNV_NT2) = derivative2(expo, compact(nrm, self%null_xyz), compact(t(:,2), self%null_xyz)) / self%gp_h(g)**2
      lv(:,FUNV_T1T2) = derivative2(expo, compact(t(:,1), self%null_xyz), compact(t(:,2), self%null_xyz)) / &
                        self%gp_h(g)**2
   endif
   ! Householder QR of a
   allocate(v(m,nc), beta(nc))
   call householder(a, v, beta)
   rmax = maxval([(abs(a(i,i)), i=1, nc)])
   if (any([(abs(a(i,i)) < RANK_TOL * rmax, i=1, nc)])) return
   ! w = Q R^-T l, for every functional but Q0
   do f=1, NFUN
      if (f == FUN_Q0) cycle
      y = 0._R8P
      do i=1, nc ! R^T y = l (forward substitution)
         y(i) = (l(i,f) - dot_product(a(1:i-1,i), y(1:i-1))) / a(i,i)
      enddo
      do j=nc, 1, -1 ! apply the reflectors in reverse: Q y
         y(j:m) = y(j:m) - beta(j) * dot_product(v(j:m,j), y(j:m)) * v(j:m,j)
      enddo
      cloud%w(f,:) = y
   enddo
   if (self%viscous) then
      if (allocated(cloud%wv)) deallocate(cloud%wv)
      allocate(cloud%wv(NFUN_V,m))
      do f=1, NFUN_V
         y = 0._R8P
         do i=1, nc ! R^T y = lv (forward substitution)
            y(i) = (lv(i,f) - dot_product(a(1:i-1,i), y(1:i-1))) / a(i,i)
         enddo
         do j=nc, 1, -1 ! apply the reflectors in reverse: Q y
            y(j:m) = y(j:m) - beta(j) * dot_product(v(j:m,j), y(j:m)) * v(j:m,j)
         enddo
         cloud%wv(f,:) = y
      enddo
   endif
   ! the degree-0 functional: the mean of the nearest nodes
   r0 = SMALL_RADIUS
   do
      n0 = count([(len2(cloud%x(:,i) - self%gp_foot(:,g)) <= r0 * self%gp_h(g), i=1, m)])
      if (n0 > 0) exit
      r0 = r0 + 1._R8P
   enddo
   do i=1, m
      cloud%w(FUN_Q0,i) = merge(1._R8P / n0, 0._R8P, len2(cloud%x(:,i) - self%gp_foot(:,g)) <= r0 * self%gp_h(g))
   enddo
   rank_ok = 1
   endsubroutine cloud_weights

   subroutine exponents(dims, expo)
   !< Exponents of the monomials of total degree <= DEGREE in the first `dims` scaled coordinates of the non-null axes;
   !< in 2-D the null axis has exponent 0. Order: total degree, then lexicographic.
   integer(I4P),              intent(in)  :: dims      !< Non-null axes (2 or 3).
   integer(I4P), allocatable, intent(out) :: expo(:,:) !< Exponents [3, nc].
   integer(I4P)                           :: p, i, j, k, n, pass !< Counters.

   do pass=1, 2
      n = 0
      do p=0, DEGREE
         do k=0, merge(p, 0, dims == 3)
            do j=0, p - k
               i = p - k - j
               n = n + 1
               if (pass == 2) expo(:,n) = [i, j, k]
            enddo
         enddo
      enddo
      if (pass == 1) allocate(expo(3,n))
   enddo
   endsubroutine exponents

   pure function monomials(expo, xi) result(row)
   !< Monomials at the scaled point xi. In 2-D the scaled coordinates are those of the two non-null axes, taken in order
   !< (the caller's xi is 3-D: the null axis component is 0 and its exponent too).
   integer(I4P), intent(in) :: expo(:,:)                !< Exponents.
   real(R8P),    intent(in) :: xi(3)                    !< Scaled point.
   real(R8P)                :: row(size(expo, dim=2))   !< Values.
   integer(I4P)             :: n                        !< Counter.

   do n=1, size(expo, dim=2)
      row(n) = xi(1)**expo(1,n) * xi(2)**expo(2,n) * xi(3)**expo(3,n)
   enddo
   endfunction monomials

   pure function derivative(expo, t) result(row)
   !< Derivative of the monomials along the unit direction t at xi = 0 (scaled coordinates): only the degree-1
   !< monomials contribute.
   integer(I4P), intent(in) :: expo(:,:)              !< Exponents.
   real(R8P),    intent(in) :: t(3)                   !< Direction.
   real(R8P)                :: row(size(expo, dim=2)) !< Values.
   integer(I4P)             :: n                      !< Counter.

   row = 0._R8P
   do n=1, size(expo, dim=2)
      if (sum(expo(:,n)) == 1) row(n) = t(maxloc(expo(:,n), dim=1))
   enddo
   endfunction derivative

   pure function derivative2(expo, a, b) result(row)
   !< Second derivative of the monomials along the unit directions a and b at xi = 0 (scaled coordinates): only the
   !< degree-2 monomials contribute, xi_p xi_q giving a_p b_q + a_q b_p (2 a_p b_p for p = q).
   integer(I4P), intent(in) :: expo(:,:)              !< Exponents.
   real(R8P),    intent(in) :: a(3), b(3)             !< Directions.
   real(R8P)                :: row(size(expo, dim=2)) !< Values.
   integer(I4P)             :: n, p, q                !< Counters, axes.

   row = 0._R8P
   do n=1, size(expo, dim=2)
      if (sum(expo(:,n)) /= 2) cycle
      if (maxval(expo(:,n)) == 2) then
         p = maxloc(expo(:,n), dim=1)
         row(n) = 2._R8P * a(p) * b(p)
      else
         p = findloc(expo(:,n), 1, dim=1)
         q = findloc(expo(:,n), 1, dim=1, back=.true.)
         row(n) = a(p) * b(q) + a(q) * b(p)
      endif
   enddo
   endfunction derivative2

   pure subroutine householder(a, v, beta)
   !< Householder QR in place: on exit the upper triangle of a is R; v(:,j), beta(j) the reflectors, H_j = I - beta v v^T.
   real(R8P), intent(inout) :: a(:,:)    !< Matrix [m, n], m >= n.
   real(R8P), intent(out)   :: v(:,:)    !< Reflectors [m, n].
   real(R8P), intent(out)   :: beta(:)   !< Coefficients [n].
   real(R8P)                :: alpha, s  !< Reflector norm, sign.
   integer(I4P)             :: j, k, m   !< Counters, rows.

   m = size(a, dim=1)
   v = 0._R8P
   do j=1, size(a, dim=2)
      alpha = len2(a(j:m,j))
      if (alpha == 0._R8P) then
         beta(j) = 0._R8P
         cycle
      endif
      s = sign(1._R8P, a(j,j))
      v(j:m,j) = a(j:m,j)
      v(j,j) = v(j,j) + s * alpha
      beta(j) = 2._R8P / dot_product(v(j:m,j), v(j:m,j))
      do k=j, size(a, dim=2)
         a(j:m,k) = a(j:m,k) - beta(j) * dot_product(v(j:m,j), a(j:m,k)) * v(j:m,j)
      enddo
   enddo
   endsubroutine householder

   ! private: the ghost set
   subroutine ghost_cells(ib, field, grid, layers, cells, solids)
   !< The interior solid cells within `layers` cells, along a non-null axis, of a fluid cell (ghost layers of phi
   !< included), in tree order (block, k, j, i), with their owning solid (the largest phi, the lowest index on a tie).
   type(ib_object),           intent(in)  :: ib          !< Immersed solids.
   type(field_object),        intent(in)  :: field       !< Field.
   type(grid_object),         intent(in)  :: grid        !< Grid.
   integer(I4P),              intent(in)  :: layers      !< Solid layers read by the stencils.
   integer(I4P), allocatable, intent(out) :: cells(:,:)  !< Ghost cells (i, j, k, b) [4, n].
   integer(I4P), allocatable, intent(out) :: solids(:)   !< Owning solids [n].
   integer(I4P)                           :: ns          !< Summary slot of phi.
   integer(I4P)                           :: b, i, j, k, m, a, n, s, pass !< Counters.
   integer(I4P)                           :: o(3)        !< Offset.
   logical                                :: ghost       !< The cell is a ghost point.

   ns = ib%solids_number + 1
   n = 0
   do pass=1, 2
      if (pass == 2) allocate(cells(4,n), solids(n))
      n = 0
      do b=1, field%blocks_number
         do k=1, grid%nk
            do j=1, grid%nj
               do i=1, grid%ni
                  if (.not.(ib%phi(ns,i,j,k,b) > 0._R8P)) cycle
                  ghost = .false.
                  axes: do a=1, 3
                     if (grid%null_xyz(a)) cycle
                     do m=-layers, layers
                        if (m == 0) cycle
                        o = 0 ; o(a) = m
                        if (.not.(ib%phi(ns,i+o(1),j+o(2),k+o(3),b) > 0._R8P)) then
                           ghost = .true.
                           exit axes
                        endif
                     enddo
                  enddo axes
                  if (.not.ghost) cycle
                  n = n + 1
                  if (pass == 2) then
                     cells(:,n) = [i, j, k, b]
                     solids(n) = 1
                     do s=2, ib%solids_number
                        if (ib%phi(s,i,j,k,b) > ib%phi(solids(n),i,j,k,b)) solids(n) = s
                     enddo
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine ghost_cells

   pure function cell_centre(field, cell) result(x)
   !< Centre of cell (i, j, k, b).
   type(field_object), intent(in) :: field   !< Field.
   integer(I4P),       intent(in) :: cell(4) !< Cell.
   real(R8P)                      :: x(3)    !< Centre.

   x = [field%x_cell(cell(1),cell(4)), field%y_cell(cell(2),cell(4)), field%z_cell(cell(3),cell(4))]
   endfunction cell_centre

   pure function tangents(n, null_xyz) result(t)
   !< Two unit tangents completing n to an orthonormal frame; in 2-D the second is the null axis.
   real(R8P), intent(in) :: n(3)        !< Unit normal.
   logical,   intent(in) :: null_xyz(3) !< Null axes.
   real(R8P)             :: t(3,2)      !< Tangents.
   real(R8P)             :: e(3)        !< Helper axis.
   integer(I4P)          :: a           !< Axis.

   if (count(null_xyz) == 1) then
      a = findloc(null_xyz, .true., dim=1)
      t(:,2) = 0._R8P ; t(a,2) = 1._R8P
      t(:,1) = cross(t(:,2), n)
   else
      e = 0._R8P ; e(minloc(abs(n), dim=1)) = 1._R8P
      t(:,1) = cross(n, e)
      t(:,1) = t(:,1) / len2(t(:,1))
      t(:,2) = cross(n, t(:,1))
   endif
   endfunction tangents

   pure function auxiliary_points(foot, n, delta, alpha) result(aux)
   !< A_k = P_a - k alpha delta n, k = 1..3.
   real(R8P), intent(in) :: foot(3), n(3) !< Foot point, normal into the solid.
   real(R8P), intent(in) :: delta, alpha  !< Diagonal spacing, parameter.
   real(R8P)             :: aux(3,3)      !< Auxiliary points.
   integer(I4P)          :: k             !< Counter.

   do k=1, 3
      aux(:,k) = foot - real(k, R8P) * alpha * delta * n
   enddo
   endfunction auxiliary_points

   pure function compact(v, null_xyz) result(c)
   !< The components of v along the non-null axes first, in order, then zeros: the scaled coordinates of the basis.
   real(R8P), intent(in) :: v(3)        !< Vector.
   logical,   intent(in) :: null_xyz(3) !< Null axes.
   real(R8P)             :: c(3)        !< Compacted vector.
   integer(I4P)          :: a, n        !< Counters.

   c = 0._R8P
   n = 0
   do a=1, 3
      if (null_xyz(a)) cycle
      n = n + 1
      c(n) = v(a)
   enddo
   endfunction compact

   pure function cross(a, b) result(c)
   !< Cross product.
   real(R8P), intent(in) :: a(3), b(3) !< Vectors.
   real(R8P)             :: c(3)       !< a x b.

   c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
   endfunction cross
   pure function len2(v) result(l)
   !< Euclidean length as sqrt(v . v): homogeneous bit for bit under a power-of-two scaling (`norm2` rescales by a
   !< factor that is not a power of two), so lengths can be scaled without changing a weight (#49).
   real(R8P), intent(in) :: v(:) !< Vector.
   real(R8P)             :: l    !< Length.

   l = sqrt(dot_product(v, v))
   endfunction len2
endmodule adam_ib_points_object
