!< PRISM: the separable static solve of the removal at the PML planes, distributed in slabs (outflow R1s, experimental).
!<
!< The operators (prism_pic_removal_object: first derivative with the odd or circular extension, h, c, eigenvectors of
!< A = D^T diag(h) D) built on the host once. The removed charge on the blocks (rho_old, [nb, ni, nj, nk]) is solved as a
!< slab-decomposed FFT: it goes from the blocks to slabs of whole k planes (rank r: k in [kz0(r)+1, kz0(r)+kzn(r)]), the
!< x and y transforms run there, a transposition (all-to-all) brings slabs of whole j planes for the z transform and the
!< eigenvalues, and back; the first and mixed derivatives are applied inside the backward chain (banded, along whole
!< lines), so phi is never assembled:
!<  g1 = D1 V1 V2 V3 S, g2 = V1 D2 V2 V3 S, g3 = V1 V2 D3 V3 S, D1 g2, D1 g3, V1 D2 V2 D3 V3 S (S = Lambda^-1 V^T rho);
!< the six fields go back to the blocks (bo, [nb, ni, nj, nk, 6]): g1, g2, g3 on every cell (h = 1 out of the layers),
!< the mixed derivatives only where the c of their faces is not zero. The dense transforms are (strided batched) GEMMs:
!< cuBLAS on the NVIDIA FNL modes (_CUBLAS), a plain loop elsewhere (device loop on the device builds, OpenMP loop on the
!< CPU ones, FUNDAL's macros). The exchanges are MPI_ALLTOALLV on the buffers (device buffers on the device builds,
!< GPU-aware MPI as the ghost exchange); np 1 copies. Both backends use this object; the correction of the fields is theirs.
#include "fundal.H"

module adam_prism_pic_removal_slab_object

use :: adam_mpih_global, only : mpih
use :: adam_prism_pic_removal_object, only : prism_pic_removal_object
use :: fundal
use :: mpi
use :: penf, only : I4P, I8P, R8P, str
use, intrinsic :: iso_c_binding, only : c_ptr, c_null_ptr, c_loc, c_int, c_double, c_long_long
#ifdef _CUBLAS
use :: openacc, only : acc_get_cuda_stream, acc_async_sync
#endif

implicit none
private
public :: prism_pic_removal_slab_object


#ifdef _CUBLAS
interface
   integer(c_int) function cublasCreate_v2(handle) bind(C, name='cublasCreate_v2')
   import :: c_ptr, c_int
   type(c_ptr) :: handle
   endfunction cublasCreate_v2
   integer(c_int) function cublasDestroy_v2(handle) bind(C, name='cublasDestroy_v2')
   import :: c_ptr, c_int
   type(c_ptr), value :: handle
   endfunction cublasDestroy_v2
   integer(c_int) function cublasSetStream_v2(handle, stream) bind(C, name='cublasSetStream_v2')
   import :: c_ptr, c_int
   type(c_ptr), value :: handle, stream
   endfunction cublasSetStream_v2
   integer(c_int) function cublasDgemmStridedBatched(handle, transa, transb, m, n, k, alpha, a, lda, stridea, b, ldb, &
                                                     strideb, beta, c, ldc, stridec, batch) &
                                                     bind(C, name='cublasDgemmStridedBatched')
   import :: c_ptr, c_int, c_double, c_long_long
   type(c_ptr),         value :: handle, a, b, c
   integer(c_int),      value :: transa, transb, m, n, k, lda, ldb, ldc, batch
   real(c_double)             :: alpha, beta
   integer(c_long_long), value :: stridea, strideb, stridec
   endfunction cublasDgemmStridedBatched
endinterface
#endif

type :: prism_pic_removal_slab_object
   !< The separable static solve of the removal at the PML planes, in slabs.
   logical                      :: active = .false.   !< Operators built.
   type(prism_pic_removal_object) :: host             !< Host operators (built once).
   integer(I4P)                 :: n(3) = 0_I4P       !< Global cells.
   integer(I4P)                 :: removed = 0_I4P    !< Particles removed at the planes since the start (all ranks).
   integer(I4P)                 :: events = 0_I4P     !< Steps with removals.
   integer(I4P)                 :: np = 1_I4P         !< Ranks.
   integer(I4P)                 :: me = 0_I4P         !< This rank.
   integer(I4P)                 :: mk = 0_I4P         !< k planes of this rank's K slab.
   integer(I4P)                 :: mj = 0_I4P         !< j planes of this rank's J slab.
   integer(I4P)                 :: j0 = 0_I4P         !< j offset of this rank's J slab.
   integer(I4P)                 :: nl = 0_I4P         !< Interior cells of this rank's blocks.
   integer(I4P)                 :: sk = 0_I4P         !< Cells of the K slab, n1 n2 mk.
   integer(I4P)                 :: sj = 0_I4P         !< Cells of the J slab, n1 mj n3.
   integer(I4P)                 :: nt(3) = 0_I4P      !< Band width (non-zeros per row) of the derivatives.
   real(R8P), pointer, contiguous :: v1(:,:) => null(), v2(:,:) => null(), v3(:,:) => null() !< Eigenvectors [n, n].
   real(R8P), pointer, contiguous :: bv1(:,:) => null(), bv2(:,:) => null(), bv3(:,:) => null() !< Derivative rows: values [nt, n].
   integer(I4P), pointer, contiguous :: bc1(:,:) => null(), bc2(:,:) => null(), bc3(:,:) => null() !< Derivative rows: columns.
   real(R8P), pointer, contiguous :: l1(:) => null(), l2(:) => null(), l3(:) => null()       !< Eigenvalues.
   real(R8P), pointer, contiguous :: h1(:) => null(), h2(:) => null(), h3(:) => null()       !< Static stretching h.
   real(R8P), pointer, contiguous :: c1(:) => null(), c2(:) => null(), c3(:) => null()       !< Static auxiliary factor c.
   real(R8P), pointer, contiguous :: kb(:,:) => null()          !< K slab buffers [sk, 8].
   real(R8P), pointer, contiguous :: jb(:,:) => null()          !< J slab buffers [sj, 2].
   real(R8P), pointer, contiguous :: xs(:) => null(), xr(:) => null() !< Exchange buffers (send, receive).
   real(R8P), pointer, contiguous :: bo(:,:,:,:,:) => null()    !< On the blocks: g1, g2, g3, D1 D2, D1 D3, D2 D3 phi [nb,ni,nj,nk,6].
   real(R8P), pointer, contiguous :: rho_old(:,:,:,:) => null() !< End-of-step charge before the removal [nb, ni, nj, nk].
   integer(I4P), pointer, contiguous :: off(:,:) => null()      !< Global offsets of the blocks [nb, 3].
   integer(I4P), pointer, contiguous :: bmap(:) => null()       !< Block side of the exchange: block cell of the buffer element [nl].
   integer(I4P), pointer, contiguous :: smap(:) => null()       !< Slab side of the exchange: K slab cell of the buffer element [sk].
   integer(I4P), pointer, contiguous :: ownk(:) => null(), ownj(:) => null() !< Rank of a k (j) plane in the K (J) slabs.
   integer(I4P), pointer, contiguous :: kz0(:) => null(), kzn(:) => null()   !< K slabs: offset and planes [0:np-1].
   integer(I4P), pointer, contiguous :: jy0(:) => null(), jyn(:) => null()   !< J slabs: offset and planes [0:np-1].
   integer(I4P), allocatable :: cnt_b(:), dsp_b(:)  !< Block side counts and displacements [0:np-1].
   integer(I4P), allocatable :: cnt_s(:), dsp_s(:)  !< Slab side counts and displacements [0:np-1].
   ! the return of D1 D2, D1 D3, D2 D3 phi, needed only where their faces' c is not zero (two layers each): maps of those
   ! cells only, the three fields' maps concatenated (offsets rb0, rs0, lengths rnb, rns)
   integer(I4P), pointer, contiguous :: rbmap(:) => null()      !< Block side of the restricted return.
   integer(I4P), pointer, contiguous :: rsmap(:) => null()      !< Slab side of the restricted return.
   integer(I4P), allocatable :: rcnt_b(:,:), rdsp_b(:,:) !< Block side counts and displacements [0:np-1, 3].
   integer(I4P), allocatable :: rcnt_s(:,:), rdsp_s(:,:) !< Slab side counts and displacements [0:np-1, 3].
   integer(I4P) :: rb0(3) = 0_I4P, rs0(3) = 0_I4P, rnb(3) = 0_I4P, rns(3) = 0_I4P
   integer(I4P), allocatable :: hk0(:), hkn(:), hj0(:), hjn(:) !< Host copies of the slab offsets and planes.
   type(c_ptr)        :: blas = c_null_ptr            !< cuBLAS handle.
   real(R8P)          :: lmax = 0._R8P                !< Largest eigenvalue sum.
   real(R8P)          :: t_comm = 0._R8P              !< Seconds of the exchanges of the last solve.
   contains
      procedure, pass(self) :: initialize
      procedure, pass(self) :: solve
      procedure, pass(self) :: destroy
      procedure, pass(self) :: exchange
      procedure, pass(self) :: transpose_kj
      procedure, pass(self) :: gemm
endtype prism_pic_removal_slab_object

contains
   subroutine initialize(self, n, ds, periodic, h, c, half_stencil, nb, ni, nj, nk, off)
   !< Build the operators on the host (prism_pic_removal_object) and their device copies, the slabs, the exchange maps.
   class(prism_pic_removal_slab_object), intent(inout) :: self
   integer(I4P), intent(in) :: n(3), half_stencil, nb, ni, nj, nk
   real(R8P),    intent(in) :: ds(3), h(:,:), c(:,:)
   logical,      intent(in) :: periodic(3)
   integer(I4P), intent(in) :: off(:,:) !< [nb, 3]
   integer(I4P), allocatable :: nbs(:), bdsp(:), offs(:), offall(:), hownk(:), hownj(:), hbmap(:), hsmap(:), pos(:)
   integer(I4P), allocatable :: hb(:), hs(:), rhb(:), rhs(:)
   integer(I4P) :: ierr, r, b, nall, nx, f
#ifdef _CUBLAS
   integer(c_int) :: istat
#endif

   call self%host%initialize(n=n, ds=ds, periodic=periodic, h=h, c=c, half_stencil=half_stencil)
   self%n = n
   self%np = mpih%procs_number ; self%me = mpih%myrank
   call put2(self%v1, self%host%ax(1)%v) ; call put2(self%v2, self%host%ax(2)%v) ; call put2(self%v3, self%host%ax(3)%v)
   call band(self%host%ax(1)%dop, self%bv1, self%bc1, self%nt(1))
   call band(self%host%ax(2)%dop, self%bv2, self%bc2, self%nt(2))
   call band(self%host%ax(3)%dop, self%bv3, self%bc3, self%nt(3))
   call put1(self%l1, self%host%ax(1)%lam) ; call put1(self%l2, self%host%ax(2)%lam) ; call put1(self%l3, self%host%ax(3)%lam)
   call put1(self%h1, self%host%ax(1)%h) ; call put1(self%h2, self%host%ax(2)%h) ; call put1(self%h3, self%host%ax(3)%h)
   call put1(self%c1, self%host%ax(1)%c) ; call put1(self%c2, self%host%ax(2)%c) ; call put1(self%c3, self%host%ax(3)%c)
   self%lmax = maxval(self%host%ax(1)%lam) + maxval(self%host%ax(2)%lam) + maxval(self%host%ax(3)%lam)
   ! slabs: balanced partitions of the k planes (K slabs) and of the j planes (J slabs)
   allocate(self%hk0(0:self%np-1), self%hkn(0:self%np-1), self%hj0(0:self%np-1), self%hjn(0:self%np-1))
   allocate(hownk(n(3)), hownj(n(2)))
   do r=0, self%np-1
      self%hk0(r) = int((int(r, I8P)*n(3))/self%np, I4P) ; self%hkn(r) = int((int(r+1, I8P)*n(3))/self%np, I4P) - self%hk0(r)
      self%hj0(r) = int((int(r, I8P)*n(2))/self%np, I4P) ; self%hjn(r) = int((int(r+1, I8P)*n(2))/self%np, I4P) - self%hj0(r)
      hownk(self%hk0(r)+1:self%hk0(r)+self%hkn(r)) = r
      hownj(self%hj0(r)+1:self%hj0(r)+self%hjn(r)) = r
   enddo
   self%mk = self%hkn(self%me) ; self%mj = self%hjn(self%me) ; self%j0 = self%hj0(self%me)
   self%sk = n(1)*n(2)*self%mk ; self%sj = n(1)*self%mj*n(3) ; self%nl = nb*ni*nj*nk
   call puti(self%ownk, hownk, 1_I4P) ; call puti(self%ownj, hownj, 1_I4P)
   call puti(self%kz0, self%hk0, 0_I4P) ; call puti(self%kzn, self%hkn, 0_I4P)
   call puti(self%jy0, self%hj0, 0_I4P) ; call puti(self%jyn, self%hjn, 0_I4P)
   ! the blocks of every rank (same ni, nj, nk on every rank: one refinement level)
   allocate(nbs(0:self%np-1), bdsp(0:self%np-1))
   call MPI_ALLGATHER(nb, 1, MPI_INTEGER, nbs, 1, MPI_INTEGER, MPI_COMM_WORLD, mpih%error)
   bdsp(0) = 0 ; do r=1, self%np-1 ; bdsp(r) = bdsp(r-1) + nbs(r-1) ; enddo
   nall = sum(nbs)
   allocate(offs(3*nb), offall(3*nall))
   do b=1, nb ; offs(3*b-2:3*b) = off(b,:) ; enddo
   call MPI_ALLGATHERV(offs, 3*nb, MPI_INTEGER, offall, 3*nbs, 3*bdsp, MPI_INTEGER, MPI_COMM_WORLD, mpih%error)
   ! the exchange maps: every interior cell (the removed charge, g1, g2, g3), then the restricted return
   allocate(self%cnt_b(0:self%np-1), self%dsp_b(0:self%np-1), self%cnt_s(0:self%np-1), self%dsp_s(0:self%np-1))
   allocate(pos(0:self%np-1))
   call build_maps(0_I4P, self%cnt_b, self%dsp_b, self%cnt_s, self%dsp_s, hbmap, hsmap)
   if (sum(self%cnt_s) /= self%sk .or. sum(self%cnt_b) /= self%nl) &
      call mpih%error_stop(msg=': pic removal: the blocks do not tile the global grid')
   allocate(self%rcnt_b(0:self%np-1,3), self%rdsp_b(0:self%np-1,3), self%rcnt_s(0:self%np-1,3), self%rdsp_s(0:self%np-1,3))
   allocate(rhb(0), rhs(0))
   do f=1, 3
      call build_maps(3_I4P+f, self%rcnt_b(:,f), self%rdsp_b(:,f), self%rcnt_s(:,f), self%rdsp_s(:,f), hb, hs)
      self%rb0(f) = size(rhb) ; self%rnb(f) = sum(self%rcnt_b(:,f)) ; rhb = [rhb, hb(1:self%rnb(f))]
      self%rs0(f) = size(rhs) ; self%rns(f) = sum(self%rcnt_s(:,f)) ; rhs = [rhs, hs(1:self%rns(f))]
   enddo
   rhb = [rhb, 1_I4P] ; rhs = [rhs, 1_I4P] ! one pad element: the first element of an empty map stays in bounds
   call puti(self%rbmap, rhb, 1_I4P) ; call puti(self%rsmap, rhs, 1_I4P)
   call puti(self%bmap, hbmap, 1_I4P) ; call puti(self%smap, hsmap, 1_I4P)
   ! work arrays
   call dev_alloc(fptr_dev=self%kb, ubounds=[max(1,self%sk),8], lbounds=[1,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: K slab allocation failed')
   call dev_alloc(fptr_dev=self%jb, ubounds=[max(1,self%sj),2], lbounds=[1,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: J slab allocation failed')
   nx = max(1, self%nl, 2*self%sk, 2*self%sj)
   call dev_alloc(fptr_dev=self%xs, ubounds=[nx], lbounds=[1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: exchange buffer allocation failed')
   call dev_alloc(fptr_dev=self%xr, ubounds=[nx], lbounds=[1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: exchange buffer allocation failed')
   call dev_alloc(fptr_dev=self%bo, ubounds=[nb,ni,nj,nk,6], lbounds=[1,1,1,1,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: block fields allocation failed')
   call dev_alloc(fptr_dev=self%rho_old, ubounds=[nb,ni,nj,nk], lbounds=[1,1,1,1], ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: rho_old allocation failed')
   call dev_alloc(fptr_dev=self%off, ubounds=[nb,3], lbounds=[1,1], ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: offsets allocation failed')
   call dev_memcpy_to_device(dst=self%off, src=off)
#ifdef _CUBLAS
   istat = cublasCreate_v2(self%blas)
   if (istat /= 0) call mpih%error_stop(msg=': pic removal: cublasCreate failed, status '//trim(str(int(istat,I4P))))
   istat = cublasSetStream_v2(self%blas, transfer(acc_get_cuda_stream(acc_async_sync), c_null_ptr))
   if (istat /= 0) call mpih%error_stop(msg=': pic removal: cublasSetStream failed, status '//trim(str(int(istat,I4P))))
#endif
   self%active = .true.
   contains
      subroutine build_maps(sel, cb, db, cs, dsx, hb, hs)
      !< The maps of the cells kept by sel (keep): block side ordered by destination rank, then block, k, j, i; slab side
      !< (the K slab cells) ordered by source rank, then its block, k, j, i. Both sides walk the blocks in the same order.
      integer(I4P),              intent(in)  :: sel
      integer(I4P),              intent(out) :: cb(0:), db(0:), cs(0:), dsx(0:)
      integer(I4P), allocatable, intent(out) :: hb(:), hs(:)
      integer(I4P) :: r, b, i, j, k, s, ig, jg, kg
      cb = 0
      do b=1, nb
         do k=1, nk
            s = hownk(off(b,3)+k)
            do j=1, nj
               do i=1, ni
                  if (keep(sel, off(b,1)+i, off(b,2)+j, off(b,3)+k)) cb(s) = cb(s) + 1
               enddo
            enddo
         enddo
      enddo
      db(0) = 0 ; do r=1, self%np-1 ; db(r) = db(r-1) + cb(r-1) ; enddo
      allocate(hb(max(1, sum(cb)))) ; hb = 1 ; pos = db
      do b=1, nb
         do k=1, nk
            s = hownk(off(b,3)+k)
            do j=1, nj
               do i=1, ni
                  if (.not.keep(sel, off(b,1)+i, off(b,2)+j, off(b,3)+k)) cycle
                  pos(s) = pos(s) + 1 ; hb(pos(s)) = b + nb*((i-1) + ni*((j-1) + nj*(k-1)))
               enddo
            enddo
         enddo
      enddo
      cs = 0
      do r=0, self%np-1
         do b=1, nbs(r)
            do k=1, nk
               kg = offall(3*(bdsp(r)+b)) + k
               if (hownk(kg) /= self%me) cycle
               do j=1, nj
                  do i=1, ni
                     if (keep(sel, offall(3*(bdsp(r)+b)-2)+i, offall(3*(bdsp(r)+b)-1)+j, kg)) cs(r) = cs(r) + 1
                  enddo
               enddo
            enddo
         enddo
      enddo
      dsx(0) = 0 ; do r=1, self%np-1 ; dsx(r) = dsx(r-1) + cs(r-1) ; enddo
      allocate(hs(max(1, sum(cs)))) ; hs = 1 ; pos = dsx
      do r=0, self%np-1
         do b=1, nbs(r)
            do k=1, nk
               kg = offall(3*(bdsp(r)+b)) + k
               if (hownk(kg) /= self%me) cycle
               do j=1, nj
                  jg = offall(3*(bdsp(r)+b)-1) + j
                  do i=1, ni
                     ig = offall(3*(bdsp(r)+b)-2) + i
                     if (.not.keep(sel, ig, jg, kg)) cycle
                     pos(r) = pos(r) + 1
                     hs(pos(r)) = ig + n(1)*((jg - 1) + n(2)*(kg - self%hk0(self%me) - 1))
                  enddo
               enddo
            enddo
         enddo
      enddo
      endsubroutine build_maps
      logical function keep(sel, ig, jg, kg)
      !< Cell kept by the map sel: 0 every cell; 4 (D1 D2 phi) c1 or c2 not zero (x and y faces), 5 (D1 D3) c1 or c3,
      !< 6 (D2 D3) c2 or c3. Where c is zero the faces' term is zero: the cell is not needed.
      integer(I4P), intent(in) :: sel, ig, jg, kg
      associate(c1=>self%host%ax(1)%c, c2=>self%host%ax(2)%c, c3=>self%host%ax(3)%c)
      select case(sel)
      case(4_I4P) ; keep = c1(ig) /= 0._R8P .or. c2(jg) /= 0._R8P
      case(5_I4P) ; keep = c1(ig) /= 0._R8P .or. c3(kg) /= 0._R8P
      case(6_I4P) ; keep = c2(jg) /= 0._R8P .or. c3(kg) /= 0._R8P
      case default ; keep = .true.
      endselect
      endassociate
      endfunction keep
      subroutine put1(p, a)
      real(R8P), pointer, contiguous, intent(inout) :: p(:)
      real(R8P),          intent(in)    :: a(:)
      integer(I4P) :: ierr
      call dev_alloc(fptr_dev=p, ubounds=[size(a)], lbounds=[1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: allocation failed')
      call dev_memcpy_to_device(dst=p, src=a)
      endsubroutine put1
      subroutine put2(p, a)
      real(R8P), pointer, contiguous, intent(inout) :: p(:,:)
      real(R8P),          intent(in)    :: a(:,:)
      integer(I4P) :: ierr
      call dev_alloc(fptr_dev=p, ubounds=[size(a,1),size(a,2)], lbounds=[1,1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: allocation failed')
      call dev_memcpy_to_device(dst=p, src=a)
      endsubroutine put2
      subroutine puti(p, a, lb)
      integer(I4P), pointer, contiguous, intent(inout) :: p(:)
      integer(I4P),          intent(in)    :: a(:)
      integer(I4P),          intent(in)    :: lb
      integer(I4P) :: ierr
      call dev_alloc(fptr_dev=p, ubounds=[lb+size(a)-1], lbounds=[lb], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: allocation failed')
      call dev_memcpy_to_device(dst=p, src=a)
      endsubroutine puti
      subroutine band(dop, pv, pc, nt)
      !< The rows of a derivative matrix as (column, value) pairs, padded with zeros of the diagonal.
      real(R8P),             intent(in)    :: dop(:,:)
      real(R8P),    pointer, contiguous, intent(inout) :: pv(:,:)
      integer(I4P), pointer, contiguous, intent(inout) :: pc(:,:)
      integer(I4P),          intent(out)   :: nt
      real(R8P),    allocatable :: hv(:,:)
      integer(I4P), allocatable :: hc(:,:)
      integer(I4P) :: m, row, col, t, ierr
      m = size(dop, 1)
      nt = 1
      do row=1, m ; nt = max(nt, count(dop(row,:) /= 0._R8P)) ; enddo
      allocate(hv(nt,m), hc(nt,m)) ; hv = 0._R8P
      do row=1, m
         hc(:,row) = row ; t = 0
         do col=1, m
            if (dop(row,col) /= 0._R8P) then ; t = t + 1 ; hc(t,row) = col ; hv(t,row) = dop(row,col) ; endif
         enddo
      enddo
      call dev_alloc(fptr_dev=pv, ubounds=[nt,m], lbounds=[1,1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: allocation failed')
      call dev_memcpy_to_device(dst=pv, src=hv)
      call dev_alloc(fptr_dev=pc, ubounds=[nt,m], lbounds=[1,1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: allocation failed')
      call dev_memcpy_to_device(dst=pc, src=hc)
      endsubroutine band
   endsubroutine initialize

   subroutine solve(self, t_solve)
   !< The removed charge on the blocks (rho_old) solved in slabs (see the module header): bo holds g1, g2, g3 on every
   !< cell and the mixed derivatives where the c of their faces is not zero.
   class(prism_pic_removal_slab_object), intent(inout) :: self
   real(R8P),    intent(out)   :: t_solve   !< Seconds of the solve (exchanges, transforms, derivatives).
   real(R8P), pointer, contiguous :: rho_old(:,:,:,:), bo(:,:,:,:,:), kb(:,:), jb(:,:)
   integer(I4P) :: n1, n2, n3, mk, mj, a
   integer(I4P), parameter :: OUTS(6) = [3, 7, 8, 4, 5, 1] !< K slab buffers of g1, g2, g3, D1 D2, D1 D3, D2 D3 phi.
   real(R8P)    :: t0

   rho_old => self%rho_old ; bo => self%bo ; kb => self%kb ; jb => self%jb
   n1 = self%n(1) ; n2 = self%n(2) ; n3 = self%n(3) ; mk = self%mk ; mj = self%mj
   t0 = MPI_WTIME() ; self%t_comm = 0._R8P
   ! blocks -> K slabs
   call gather(self%nl, self%bmap, rho_old, self%xs)
   call self%exchange(self%cnt_b, self%dsp_b, self%cnt_s, self%dsp_s)
   call scatter(self%sk, self%smap, self%xr, kb(:,1))
   ! forward x, y (K slabs), z (J slabs); Lambda^-1
   call self%gemm(.true., .false., n1, n2*mk, n1, self%v1, n1, 0, kb(:,1), n1, 0, kb(:,2), n1, 0, 1)
   call self%gemm(.false., .false., n1, n2, n2, kb(:,2), n1, n1*n2, self%v2, n2, 0, kb(:,1), n1, n1*n2, mk)
   call self%transpose_kj(na=1, forward=.true., f1=kb(:,1), f2=kb(:,1), z1=jb(:,1), z2=jb(:,1))
   call self%gemm(.false., .false., n1*mj, n3, n3, jb(:,1), n1*mj, 0, self%v3, n3, 0, jb(:,2), n1*mj, 0, 1)
   call eigen_scale(self, jb(:,2))
   ! backward z: A = V3 S, B = D3 A
   call self%gemm(.false., .true., n1*mj, n3, n3, jb(:,2), n1*mj, 0, self%v3, n3, 0, jb(:,1), n1*mj, 0, 1)
   call band_z(n1, mj, n3, self%nt(3), self%bc3, self%bv3, jb(:,1), jb(:,2))
   call self%transpose_kj(na=2, forward=.false., f1=kb(:,1), f2=kb(:,2), z1=jb(:,1), z2=jb(:,2))
   ! backward y: AV = V2 A, AW = D2 AV, BV = V2 B, BW = D2 BV
   call self%gemm(.false., .true., n1, n2, n2, kb(:,1), n1, n1*n2, self%v2, n2, 0, kb(:,3), n1, n1*n2, mk)
   call band_y(n1, n2, mk, self%nt(2), self%bc2, self%bv2, kb(:,3), kb(:,4))
   call self%gemm(.false., .true., n1, n2, n2, kb(:,2), n1, n1*n2, self%v2, n2, 0, kb(:,5), n1, n1*n2, mk)
   call band_y(n1, n2, mk, self%nt(2), self%bc2, self%bv2, kb(:,5), kb(:,6))
   ! backward x: g2 = V1 AW, g3 = V1 BV, D2 D3 phi = V1 BW, phi = V1 AV; g1 = D1 phi, D1 g2, D1 g3
   call self%gemm(.false., .false., n1, n2*mk, n1, self%v1, n1, 0, kb(:,4), n1, 0, kb(:,7), n1, 0, 1)
   call self%gemm(.false., .false., n1, n2*mk, n1, self%v1, n1, 0, kb(:,5), n1, 0, kb(:,8), n1, 0, 1)
   call self%gemm(.false., .false., n1, n2*mk, n1, self%v1, n1, 0, kb(:,6), n1, 0, kb(:,1), n1, 0, 1)
   call self%gemm(.false., .false., n1, n2*mk, n1, self%v1, n1, 0, kb(:,3), n1, 0, kb(:,2), n1, 0, 1)
   call band_x(n1, n2, mk, self%nt(1), self%bc1, self%bv1, kb(:,2), kb(:,3))
   call band_x(n1, n2, mk, self%nt(1), self%bc1, self%bv1, kb(:,7), kb(:,4))
   call band_x(n1, n2, mk, self%nt(1), self%bc1, self%bv1, kb(:,8), kb(:,5))
   ! K slabs -> blocks
   do a=1, 3 ! g1, g2, g3: every cell (h = 1 out of the layers)
      call gather(self%sk, self%smap, kb(:,OUTS(a)), self%xs)
      call self%exchange(self%cnt_s, self%dsp_s, self%cnt_b, self%dsp_b)
      call scatter(self%nl, self%bmap, self%xr, bo(:,:,:,:,a))
   enddo
   do a=4, 6 ! the mixed derivatives: only where their faces' c is not zero (bo stays 0 elsewhere, multiplied by c = 0)
      call gather(self%rns(a-3), self%rsmap(self%rs0(a-3)+1:), kb(:,OUTS(a)), self%xs)
      call self%exchange(self%rcnt_s(:,a-3), self%rdsp_s(:,a-3), self%rcnt_b(:,a-3), self%rdsp_b(:,a-3))
      call scatter(self%rnb(a-3), self%rbmap(self%rb0(a-3)+1:), self%xr, bo(:,:,:,:,a))
   enddo
   !$acc wait
   t_solve = MPI_WTIME() - t0
   self%events = self%events + 1_I4P
   endsubroutine solve

   subroutine exchange(self, scnt, sdsp, rcnt, rdsp)
   !< xr <- xs, all to all (np 1: a device copy). The buffers are on the device (GPU-aware MPI, as the ghost exchange).
   class(prism_pic_removal_slab_object), intent(inout) :: self
   integer(I4P), intent(in) :: scnt(0:), sdsp(0:), rcnt(0:), rdsp(0:)
   real(R8P), pointer, contiguous :: xs(:), xr(:)
   integer(I4P) :: p, m
   real(R8P)    :: t0

   t0 = MPI_WTIME()
   xs => self%xs ; xr => self%xr
   if (self%np == 1_I4P) then
      m = scnt(0)
      !$acc parallel loop gang vector independent DEVICEVAR(xs, xr)
      !$omp OMPLOOP DEVICEPTR(xs, xr)
      do p=1, m
         xr(p) = xs(p)
      enddo
   else
      call MPI_ALLTOALLV(xs(1), scnt, sdsp, MPI_REAL8, xr(1), rcnt, rdsp, MPI_REAL8, MPI_COMM_WORLD, mpih%error)
   endif
   self%t_comm = self%t_comm + MPI_WTIME() - t0
   endsubroutine exchange

   subroutine transpose_kj(self, na, forward, f1, f2, z1, z2)
   !< K slabs <-> J slabs (forward: f -> z). Packing positions: to rank s from this rank's K slab the block (i, jl, kl),
   !< jl in 1..jyn(s), kl in 1..mk, of array a at na n1 mk jy0(s) + (a-1) n1 jyn(s) mk + i + n1 (jl-1 + jyn(s)(kl-1));
   !< from rank r into this rank's J slab at na n1 mj kz0(r) + (a-1) n1 mj kzn(r) + i + n1 (jl-1 + mj (kl-1)).
   class(prism_pic_removal_slab_object), intent(inout) :: self
   integer(I4P), intent(in)    :: na
   logical,      intent(in)    :: forward
   real(R8P),    intent(inout) :: f1(self%n(1),self%n(2),*), f2(self%n(1),self%n(2),*)
   real(R8P),    intent(inout) :: z1(self%n(1),max(1,self%mj),*), z2(self%n(1),max(1,self%mj),*)
   real(R8P), pointer, contiguous    :: xs(:), xr(:)
   integer(I4P), pointer, contiguous :: ownj(:), ownk(:), jy0(:), jyn(:), kz0(:), kzn(:)
   integer(I4P), allocatable :: kcnt(:), kdsp(:), jcnt(:), jdsp(:)
   integer(I4P) :: n1, n2, n3, mk, mj, i, j, k, s, r, jl, kl, p
   integer(I4P) :: kk0

   xs => self%xs ; xr => self%xr ; ownj => self%ownj ; ownk => self%ownk
   jy0 => self%jy0 ; jyn => self%jyn ; kz0 => self%kz0 ; kzn => self%kzn
   n1 = self%n(1) ; n2 = self%n(2) ; n3 = self%n(3) ; mk = self%mk ; mj = self%mj
   allocate(kcnt(0:self%np-1), kdsp(0:self%np-1), jcnt(0:self%np-1), jdsp(0:self%np-1))
   do r=0, self%np-1
      kcnt(r) = na*n1*self%hjn(r)*mk ; kdsp(r) = na*n1*mk*self%hj0(r)   ! K side, to/from rank r
      jcnt(r) = na*n1*mj*self%hkn(r) ; jdsp(r) = na*n1*mj*self%hk0(r)   ! J side, to/from rank r
   enddo
   if (forward) then
      !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(f1, f2, xs, ownj, jy0, jyn) private(s, jl, p)
      !$omp OMPLOOP collapse(3) DEVICEPTR(f1, f2, xs, ownj, jy0, jyn) private(s, jl, p)
      do k=1, mk
         do j=1, n2
            do i=1, n1
               s = ownj(j) ; jl = j - jy0(s)
               p = na*n1*mk*jy0(s) + i + n1*((jl-1) + jyn(s)*(k-1))
               xs(p) = f1(i,j,k)
               if (na == 2) xs(p + n1*jyn(s)*mk) = f2(i,j,k)
            enddo
         enddo
      enddo
      call self%exchange(kcnt, kdsp, jcnt, jdsp)
      !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(z1, z2, xr, ownk, kz0, kzn) private(r, kl, p)
      !$omp OMPLOOP collapse(3) DEVICEPTR(z1, z2, xr, ownk, kz0, kzn) private(r, kl, p)
      do k=1, n3
         do j=1, mj
            do i=1, n1
               r = ownk(k) ; kl = k - kz0(r)
               p = na*n1*mj*kz0(r) + i + n1*((j-1) + mj*(kl-1))
               z1(i,j,k) = xr(p)
               if (na == 2) z2(i,j,k) = xr(p + n1*mj*kzn(r))
            enddo
         enddo
      enddo
   else
      !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(z1, z2, xs, ownk, kz0, kzn) private(r, kl, p)
      !$omp OMPLOOP collapse(3) DEVICEPTR(z1, z2, xs, ownk, kz0, kzn) private(r, kl, p)
      do k=1, n3
         do j=1, mj
            do i=1, n1
               r = ownk(k) ; kl = k - kz0(r)
               p = na*n1*mj*kz0(r) + i + n1*((j-1) + mj*(kl-1))
               xs(p) = z1(i,j,k)
               if (na == 2) xs(p + n1*mj*kzn(r)) = z2(i,j,k)
            enddo
         enddo
      enddo
      call self%exchange(jcnt, jdsp, kcnt, kdsp)
      !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(f1, f2, xr, ownj, jy0, jyn) private(s, jl, p)
      !$omp OMPLOOP collapse(3) DEVICEPTR(f1, f2, xr, ownj, jy0, jyn) private(s, jl, p)
      do k=1, mk
         do j=1, n2
            do i=1, n1
               s = ownj(j) ; jl = j - jy0(s)
               p = na*n1*mk*jy0(s) + i + n1*((jl-1) + jyn(s)*(k-1))
               f1(i,j,k) = xr(p)
               if (na == 2) f2(i,j,k) = xr(p + n1*jyn(s)*mk)
            enddo
         enddo
      enddo
   endif
   endsubroutine transpose_kj

   subroutine gemm(self, ta, tb, m, n, k, a, lda, sa, b, ldb, sb, c, ldc, sc, batch)
   !< c_i = op(a_i) op(b_i), i = 1..batch (strides sa, sb, sc), on the device: cuBLAS (_CUBLAS) or a plain device loop.
   class(prism_pic_removal_slab_object), intent(in) :: self
   logical,      intent(in)            :: ta, tb
   integer(I4P), intent(in)            :: m, n, k, lda, sa, ldb, sb, ldc, sc, batch
   real(R8P),    intent(in),    target :: a(*), b(*)
   real(R8P),    intent(inout), target :: c(*)
#ifdef _CUBLAS
   integer(c_int) :: istat
   real(c_double) :: one, zero
#else
   integer(I8P) :: i, j, l, ib, ia0, ib0, ic0
   real(R8P)    :: s, x, y
#endif

   if (m <= 0 .or. n <= 0 .or. k <= 0 .or. batch <= 0) return
#ifdef _CUBLAS
   one = 1._R8P ; zero = 0._R8P
   istat = cublasDgemmStridedBatched(self%blas, merge(1_c_int, 0_c_int, ta), merge(1_c_int, 0_c_int, tb), m, n, k, one, &
                                     c_loc(a), lda, int(sa, c_long_long), c_loc(b), ldb, int(sb, c_long_long), zero, &
                                     c_loc(c), ldc, int(sc, c_long_long), batch)
   if (istat /= 0) call mpih%error_stop(msg=': pic removal: cublasDgemmStridedBatched failed, status '// &
                                        trim(str(int(istat,I4P))))
#else
   !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(a, b, c) private(s, x, y, ia0, ib0, ic0)
   !$omp OMPLOOP collapse(3) DEVICEPTR(a, b, c) private(s, x, y, ia0, ib0, ic0)
   do ib=1, batch
      do j=1, n
         do i=1, m
            ia0 = (ib-1)*sa ; ib0 = (ib-1)*sb ; ic0 = (ib-1)*sc
            s = 0._R8P
            !$acc loop seq
            do l=1, k
               if (ta) then ; x = a(ia0 + l + (i-1)*lda) ; else ; x = a(ia0 + i + (l-1)*lda) ; endif
               if (tb) then ; y = b(ib0 + j + (l-1)*ldb) ; else ; y = b(ib0 + l + (j-1)*ldb) ; endif
               s = s + x * y
            enddo
            c(ic0 + i + (j-1)*ldc) = s
         enddo
      enddo
   enddo
#endif
   endsubroutine gemm

   subroutine eigen_scale(self, w)
   !< w /= lambda1(i) + lambda2(j) + lambda3(k) on the J slab (the null eigenvalues dropped).
   class(prism_pic_removal_slab_object), intent(in) :: self
   real(R8P), intent(inout) :: w(self%n(1),max(1,self%mj),*)
   real(R8P), pointer, contiguous :: l1(:), l2(:), l3(:)
   integer(I4P) :: i, j, k, n1, mj, n3, j0
   real(R8P)    :: s, lmax

   l1 => self%l1 ; l2 => self%l2 ; l3 => self%l3
   n1 = self%n(1) ; mj = self%mj ; n3 = self%n(3) ; j0 = self%j0 ; lmax = self%lmax
   !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(w, l1, l2, l3) private(s)
   !$omp OMPLOOP collapse(3) DEVICEPTR(w, l1, l2, l3) private(s)
   do k=1, n3
      do j=1, mj
         do i=1, n1
            s = l1(i) + l2(j0+j) + l3(k)
            if (s > 1.e-12_R8P * lmax) then
               w(i,j,k) = w(i,j,k) / s
            else
               w(i,j,k) = 0._R8P
            endif
         enddo
      enddo
   enddo
   endsubroutine eigen_scale

   subroutine gather(m, map, src, dst)
   !< dst(p) = src(map(p)), p = 1..m.
   integer(I4P), intent(in)    :: m, map(*)
   real(R8P),    intent(in)    :: src(*)
   real(R8P),    intent(inout) :: dst(*)
   integer(I4P) :: p

   !$acc parallel loop gang vector independent DEVICEVAR(map, src, dst)
   !$omp OMPLOOP DEVICEPTR(map, src, dst)
   do p=1, m
      dst(p) = src(map(p))
   enddo
   endsubroutine gather

   subroutine scatter(m, map, src, dst)
   !< dst(map(p)) = src(p), p = 1..m (map a permutation).
   integer(I4P), intent(in)    :: m, map(*)
   real(R8P),    intent(in)    :: src(*)
   real(R8P),    intent(inout) :: dst(*)
   integer(I4P) :: p

   !$acc parallel loop gang vector independent DEVICEVAR(map, src, dst)
   !$omp OMPLOOP DEVICEPTR(map, src, dst)
   do p=1, m
      dst(map(p)) = src(p)
   enddo
   endsubroutine scatter

   subroutine band_x(n1, n2, n3, nt, cols, vals, f, g)
   !< g(i,j,k) = sum_t vals(t,i) f(cols(t,i),j,k): a derivative along the whole x lines.
   integer(I4P), intent(in)    :: n1, n2, n3, nt, cols(nt,*)
   real(R8P),    intent(in)    :: vals(nt,*), f(n1,n2,*)
   real(R8P),    intent(inout) :: g(n1,n2,*)
   integer(I4P) :: i, j, k, t
   real(R8P)    :: s

   !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(cols, vals, f, g) private(s)
   !$omp OMPLOOP collapse(3) DEVICEPTR(cols, vals, f, g) private(s)
   do k=1, n3
      do j=1, n2
         do i=1, n1
            s = 0._R8P
            !$acc loop seq
            do t=1, nt
               s = s + vals(t,i) * f(cols(t,i),j,k)
            enddo
            g(i,j,k) = s
         enddo
      enddo
   enddo
   endsubroutine band_x

   subroutine band_y(n1, n2, n3, nt, cols, vals, f, g)
   !< g(i,j,k) = sum_t vals(t,j) f(i,cols(t,j),k): a derivative along the whole y lines.
   integer(I4P), intent(in)    :: n1, n2, n3, nt, cols(nt,*)
   real(R8P),    intent(in)    :: vals(nt,*), f(n1,n2,*)
   real(R8P),    intent(inout) :: g(n1,n2,*)
   integer(I4P) :: i, j, k, t
   real(R8P)    :: s

   !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(cols, vals, f, g) private(s)
   !$omp OMPLOOP collapse(3) DEVICEPTR(cols, vals, f, g) private(s)
   do k=1, n3
      do j=1, n2
         do i=1, n1
            s = 0._R8P
            !$acc loop seq
            do t=1, nt
               s = s + vals(t,j) * f(i,cols(t,j),k)
            enddo
            g(i,j,k) = s
         enddo
      enddo
   enddo
   endsubroutine band_y

   subroutine band_z(n1, n2, n3, nt, cols, vals, f, g)
   !< g(i,j,k) = sum_t vals(t,k) f(i,j,cols(t,k)): a derivative along the whole z lines.
   integer(I4P), intent(in)    :: n1, n2, n3, nt, cols(nt,*)
   real(R8P),    intent(in)    :: vals(nt,*), f(n1,max(1,n2),*)
   real(R8P),    intent(inout) :: g(n1,max(1,n2),*)
   integer(I4P) :: i, j, k, t
   real(R8P)    :: s

   !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(cols, vals, f, g) private(s)
   !$omp OMPLOOP collapse(3) DEVICEPTR(cols, vals, f, g) private(s)
   do k=1, n3
      do j=1, n2
         do i=1, n1
            s = 0._R8P
            !$acc loop seq
            do t=1, nt
               s = s + vals(t,k) * f(i,j,cols(t,k))
            enddo
            g(i,j,k) = s
         enddo
      enddo
   enddo
   endsubroutine band_z

   subroutine destroy(self)
   !< Free the device arrays and the cuBLAS handle.
   class(prism_pic_removal_slab_object), intent(inout) :: self
#ifdef _CUBLAS
   integer(c_int) :: istat
#endif

   call free2(self%v1) ; call free2(self%v2) ; call free2(self%v3)
   call free2(self%bv1) ; call free2(self%bv2) ; call free2(self%bv3)
   call free2i(self%bc1) ; call free2i(self%bc2) ; call free2i(self%bc3)
   call free1(self%l1) ; call free1(self%l2) ; call free1(self%l3)
   call free1(self%h1) ; call free1(self%h2) ; call free1(self%h3)
   call free1(self%c1) ; call free1(self%c2) ; call free1(self%c3)
   call free2(self%kb) ; call free2(self%jb) ; call free1(self%xs) ; call free1(self%xr)
   call free1i(self%bmap) ; call free1i(self%smap) ; call free1i(self%ownk) ; call free1i(self%ownj)
   call free1i(self%rbmap) ; call free1i(self%rsmap)
   if (allocated(self%rcnt_b)) deallocate(self%rcnt_b, self%rdsp_b, self%rcnt_s, self%rdsp_s)
   call free1i(self%kz0) ; call free1i(self%kzn) ; call free1i(self%jy0) ; call free1i(self%jyn)
   if (associated(self%bo)) then ; call dev_free(self%bo, mydev) ; nullify(self%bo) ; endif
   if (associated(self%rho_old)) then ; call dev_free(self%rho_old, mydev) ; nullify(self%rho_old) ; endif
   if (associated(self%off)) then ; call dev_free(self%off, mydev) ; nullify(self%off) ; endif
   if (allocated(self%cnt_b)) deallocate(self%cnt_b, self%dsp_b, self%cnt_s, self%dsp_s)
   if (allocated(self%hk0)) deallocate(self%hk0, self%hkn, self%hj0, self%hjn)
#ifdef _CUBLAS
   if (self%active) istat = cublasDestroy_v2(self%blas)
   self%blas = c_null_ptr
#endif
   self%active = .false.
   contains
      subroutine free1(p)
      real(R8P), pointer, contiguous, intent(inout) :: p(:)
      if (associated(p)) then ; call dev_free(p, mydev) ; nullify(p) ; endif
      endsubroutine free1
      subroutine free2(p)
      real(R8P), pointer, contiguous, intent(inout) :: p(:,:)
      if (associated(p)) then ; call dev_free(p, mydev) ; nullify(p) ; endif
      endsubroutine free2
      subroutine free1i(p)
      integer(I4P), pointer, contiguous, intent(inout) :: p(:)
      if (associated(p)) then ; call dev_free(p, mydev) ; nullify(p) ; endif
      endsubroutine free1i
      subroutine free2i(p)
      integer(I4P), pointer, contiguous, intent(inout) :: p(:,:)
      if (associated(p)) then ; call dev_free(p, mydev) ; nullify(p) ; endif
      endsubroutine free2i
   endsubroutine destroy
endmodule adam_prism_pic_removal_slab_object
