!< PRISM: the separable static solve of the removal at the PML planes, distributed in slabs (outflow R1s, experimental).
!<
!< The operators (prism_pic_removal_object: first derivative with the odd or circular extension, h, c, eigenvectors V
!< and inverse transpose W of h A, A = D^T diag(h) D) built on the host once. The removed charge on the blocks
!< (rho_old, [nb, ni, nj, nk]) is solved as a slab-decomposed FFT: it goes from the blocks to slabs of whole k planes
!< (rank r: k in [kz0(r)+1, kz0(r)+kzn(r)]), the x and y transforms run there, a transposition (all-to-all) brings
!< slabs of whole j planes for the z transform and the eigenvalues, and back: phi = V Lambda^-1 W^T rho on the K slabs.
!< phi goes back to the blocks once, with a halo of the half stencil on their faces and edges (pb), and its derivatives
!< are taken there (bo, [nb, ni, nj, nk, 6]):
!<  g1 = D1 phi, g2 = D2 phi, g3 = D3 phi on every cell (h = 1 out of the layers), the mixed ones D1 D2, D1 D3, D2 D3 phi
!< only where the c of their faces is not zero. The rows of the derivatives hold the odd (or circular) extension of phi,
!< so the halo beyond a PEC face is never read and the one beyond a periodic face holds the images.
!< The dense transforms are (strided batched) GEMMs:
!< cuBLAS on the NVIDIA FNL modes (_CUBLAS), a plain loop elsewhere (device loop on the device builds, OpenMP loop on the
!< CPU ones, FUNDAL's macros).
!<
!< The start of the layers ([PIC] pml_static_t0) uses the same solve. For a charge at rest it is the static equilibrium. The
!< fields of moving charges change in time, and the layers answer with the stretching at a small frequency s,
!< h(s) = (alpha+s)/(kappa(alpha+s)+gamma) = h + s h', h' = gamma/(kappa alpha+gamma)^2, c(s) = 1/kappa - h(s) = c - s h'.
!< At first order in the rate of change (first order in v/c), with J the current and rho_t = -div_h J:
!<  B = mu curl_h A, -Lap_h A = J, psi_B = c D(B)                                      (start_current, start_magnetic)
!<  D1 = -h' grad chi - h grad phi1, psi_D1 = c D(D1) - h' D(D_t), D_t = -h grad chi  (start_electric)
!<  -Lap_h chi = rho_t, -Lap_h phi1 = sum_d (h'_d D_d h_d D_d + h_d D_d h'_d D_d) chi
!< (Lap_h = sum_d h_d D_d h_d D_d). At a PEC face the potentials are odd, but the component of A normal to it, even. D1 is zero in the interior up to the images in the walls. psi_B alone, without D1, would
!< leave a spurious charge in the layers: div_h(D + psi_B/(alpha+gamma/kappa)) - rho is constant in time.
!<
!< The exchanges are MPI_ALLTOALLV on the buffers (device buffers on the device builds,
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
   integer(I4P)                 :: hs = 0_I4P         !< Halo of phi on the blocks (half stencil of the derivatives).
   real(R8P), pointer, contiguous :: v1(:,:) => null(), v2(:,:) => null(), v3(:,:) => null() !< Eigenvectors V [n, n].
   real(R8P), pointer, contiguous :: w1(:,:) => null(), w2(:,:) => null(), w3(:,:) => null() !< Inverse transpose W of V [n, n].
   real(R8P), pointer, contiguous :: bv1(:,:) => null(), bv2(:,:) => null(), bv3(:,:) => null() !< Derivative rows: values [nt, n].
   integer(I4P), pointer, contiguous :: bc1(:,:) => null(), bc2(:,:) => null(), bc3(:,:) => null() !< Derivative rows: column minus row.
   real(R8P), pointer, contiguous :: l1(:) => null(), l2(:) => null(), l3(:) => null()       !< Eigenvalues.
   real(R8P), pointer, contiguous :: h1(:) => null(), h2(:) => null(), h3(:) => null()       !< Static stretching h.
   real(R8P), pointer, contiguous :: c1(:) => null(), c2(:) => null(), c3(:) => null()       !< Static auxiliary factor c.
   real(R8P), pointer, contiguous :: e1(:) => null(), e2(:) => null(), e3(:) => null()       !< Rate h' of h with the frequency.
   real(R8P), pointer, contiguous :: ev1(:,:) => null(), ev2(:,:) => null(), ev3(:,:) => null() !< Even derivative rows: values.
   integer(I4P), pointer, contiguous :: ec1(:,:) => null(), ec2(:,:) => null(), ec3(:,:) => null() !< Even rows: column minus row.
   integer(I4P)                 :: net(3) = 0_I4P     !< Band width of the even derivatives.
   real(R8P), pointer, contiguous :: ve(:,:) => null(), we(:,:) => null(), le(:) => null() !< Start of the layers: V, W and the
                                                                !< eigenvalues of the even axis of the current component.
   real(R8P), pointer, contiguous :: sw(:,:,:,:,:) => null()    !< Start of the layers, on the blocks [nb,ni,nj,nk,0:9]: a charge
                                                                !< density, a vector (1:3), its auxiliary fields (4:9: x face y,
                                                                !< z components, y face x, z, z face x, y).
   real(R8P), pointer, contiguous :: kb(:,:) => null()          !< K slab buffers [sk, 2].
   real(R8P), pointer, contiguous :: jb(:,:) => null()          !< J slab buffers [sj, 2].
   real(R8P), pointer, contiguous :: xs(:) => null(), xr(:) => null() !< Exchange buffers (send, receive).
   real(R8P), pointer, contiguous :: pb(:,:,:,:) => null()      !< phi on the blocks, halo included [nb, 1-hs:ni+hs, ...].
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
   ! the return of phi with the halo of the blocks: the slab cells of a halo are sent to every block that reads them
   integer(I4P), pointer, contiguous :: rbmap(:) => null()      !< Block side of the return: cell of pb of the buffer element.
   integer(I4P), pointer, contiguous :: rsmap(:) => null()      !< Slab side of the return: K slab cell of the buffer element.
   integer(I4P), allocatable :: rcnt_b(:), rdsp_b(:) !< Block side counts and displacements [0:np-1].
   integer(I4P), allocatable :: rcnt_s(:), rdsp_s(:) !< Slab side counts and displacements [0:np-1].
   integer(I4P) :: rnb = 0_I4P, rns = 0_I4P          !< Elements of the return, block and slab side.
   integer(I4P), allocatable :: hk0(:), hkn(:), hj0(:), hjn(:) !< Host copies of the slab offsets and planes.
   type(c_ptr)        :: blas = c_null_ptr            !< cuBLAS handle.
   real(R8P)          :: lmax = 0._R8P                !< Largest eigenvalue sum.
   real(R8P)          :: t_comm = 0._R8P              !< Seconds of the exchanges of the last solve.
   contains
      procedure, pass(self) :: initialize
      procedure, pass(self) :: solve
      procedure, pass(self) :: start_open     !< Start of the layers: allocate the work array.
      procedure, pass(self) :: start_current  !< Start of the layers: a component of the current (in rho_old).
      procedure, pass(self) :: start_magnetic !< Start of the layers: B and its auxiliary fields in sw.
      procedure, pass(self) :: start_electric !< Start of the layers: D1 and its auxiliary fields in sw.
      procedure, pass(self) :: start_close    !< Start of the layers: free the work array.
      procedure, pass(self) :: destroy
      procedure, pass(self) :: exchange
      procedure, pass(self) :: transpose_kj
      procedure, pass(self) :: gemm
      procedure, pass(self) :: differentiate
endtype prism_pic_removal_slab_object

contains
   subroutine initialize(self, n, ds, periodic, h, c, hp, half_stencil, nb, ni, nj, nk, off)
   !< Build the operators on the host (prism_pic_removal_object) and their device copies, the slabs, the exchange maps.
   class(prism_pic_removal_slab_object), intent(inout) :: self
   integer(I4P), intent(in) :: n(3), half_stencil, nb, ni, nj, nk
   real(R8P),    intent(in) :: ds(3), h(:,:), c(:,:)
   real(R8P),    intent(in) :: hp(:,:)  !< h' of the cells [max(n), 3], s.
   logical,      intent(in) :: periodic(3)
   integer(I4P), intent(in) :: off(:,:) !< [nb, 3]
   integer(I4P), allocatable :: nbs(:), bdsp(:), offs(:), offall(:), hownk(:), hownj(:), hbmap(:), hsmap(:), pos(:)
   integer(I4P), allocatable :: rhb(:), rhs(:)
   integer(I4P) :: ierr, r, b, nall, nx
#ifdef _CUBLAS
   integer(c_int) :: istat
#endif

   call self%host%initialize(n=n, ds=ds, periodic=periodic, h=h, c=c, half_stencil=half_stencil)
   self%n = n ; self%hs = half_stencil
   self%np = mpih%procs_number ; self%me = mpih%myrank
   call put2(self%v1, self%host%ax(1)%v) ; call put2(self%v2, self%host%ax(2)%v) ; call put2(self%v3, self%host%ax(3)%v)
   call put2(self%w1, self%host%ax(1)%w) ; call put2(self%w2, self%host%ax(2)%w) ; call put2(self%w3, self%host%ax(3)%w)
   call band(self%host%ax(1)%dop, periodic(1), self%bv1, self%bc1, self%nt(1))
   call band(self%host%ax(2)%dop, periodic(2), self%bv2, self%bc2, self%nt(2))
   call band(self%host%ax(3)%dop, periodic(3), self%bv3, self%bc3, self%nt(3))
   ! the derivative with the even extension, D^e = -(D^o)^T
   call band(-transpose(self%host%ax(1)%dop), periodic(1), self%ev1, self%ec1, self%net(1))
   call band(-transpose(self%host%ax(2)%dop), periodic(2), self%ev2, self%ec2, self%net(2))
   call band(-transpose(self%host%ax(3)%dop), periodic(3), self%ev3, self%ec3, self%net(3))
   call put1(self%e1, hp(1:n(1),1)) ; call put1(self%e2, hp(1:n(2),2)) ; call put1(self%e3, hp(1:n(3),3))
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
   ! the exchange maps: every interior cell (the removed charge, g1, g2, g3), then the return of phi with its halo
   allocate(self%cnt_b(0:self%np-1), self%dsp_b(0:self%np-1), self%cnt_s(0:self%np-1), self%dsp_s(0:self%np-1))
   allocate(pos(0:self%np-1))
   call build_maps(0_I4P, self%cnt_b, self%dsp_b, self%cnt_s, self%dsp_s, hbmap, hsmap)
   if (sum(self%cnt_s) /= self%sk .or. sum(self%cnt_b) /= self%nl) &
      call mpih%error_stop(msg=': pic removal: the blocks do not tile the global grid')
   allocate(self%rcnt_b(0:self%np-1), self%rdsp_b(0:self%np-1), self%rcnt_s(0:self%np-1), self%rdsp_s(0:self%np-1))
   call build_maps(self%hs, self%rcnt_b, self%rdsp_b, self%rcnt_s, self%rdsp_s, rhb, rhs)
   self%rnb = sum(self%rcnt_b) ; self%rns = sum(self%rcnt_s)
   call puti(self%rbmap, rhb, 1_I4P) ; call puti(self%rsmap, rhs, 1_I4P)
   call puti(self%bmap, hbmap, 1_I4P) ; call puti(self%smap, hsmap, 1_I4P)
   ! work arrays
   call dev_alloc(fptr_dev=self%kb, ubounds=[max(1,self%sk),2], lbounds=[1,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: K slab allocation failed')
   call dev_alloc(fptr_dev=self%jb, ubounds=[max(1,self%sj),2], lbounds=[1,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: J slab allocation failed')
   nx = max(1, self%nl, self%sk, self%sj, self%rnb, self%rns)
   call dev_alloc(fptr_dev=self%xs, ubounds=[nx], lbounds=[1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: exchange buffer allocation failed')
   call dev_alloc(fptr_dev=self%xr, ubounds=[nx], lbounds=[1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: exchange buffer allocation failed')
   call dev_alloc(fptr_dev=self%pb, ubounds=[nb,ni+self%hs,nj+self%hs,nk+self%hs], &
                  lbounds=[1,1-self%hs,1-self%hs,1-self%hs], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: block potential allocation failed')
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
      subroutine build_maps(g, cb, db, cs, dsx, hb, hs)
      !< The maps of the cells of the blocks with a halo of g cells on their faces and edges (the corners are not read):
      !< block side ordered by the other rank, then block, k, j, i; slab side (the K slab cells) ordered by the other rank,
      !< then its block, k, j, i. Both sides walk the blocks in the same order. The halo beyond a periodic face maps to the
      !< image cell, the one beyond the other faces is left out.
      integer(I4P),              intent(in)  :: g
      integer(I4P),              intent(out) :: cb(0:), db(0:), cs(0:), dsx(0:)
      integer(I4P), allocatable, intent(out) :: hb(:), hs(:)
      integer(I4P) :: r, b, i, j, k, s, ig, jg, kg, pass, mi, mj, o(3)
      mi = ni + 2*g ; mj = nj + 2*g
      cb = 0
      do pass=1, 2
         if (pass == 2) then
            db(0) = 0 ; do r=1, self%np-1 ; db(r) = db(r-1) + cb(r-1) ; enddo
            allocate(hb(max(1, sum(cb)))) ; hb = 1 ; pos = db
         endif
         do b=1, nb
            do k=1-g, nk+g
               kg = image(off(b,3)+k, 3_I4P) ; if (kg == 0) cycle
               s = hownk(kg)
               do j=1-g, nj+g
                  if (image(off(b,2)+j, 2_I4P) == 0) cycle
                  do i=1-g, ni+g
                     if (image(off(b,1)+i, 1_I4P) == 0 .or. is_corner(i, j, k)) cycle
                     if (pass == 1) then
                        cb(s) = cb(s) + 1
                     else
                        pos(s) = pos(s) + 1 ; hb(pos(s)) = b + nb*((i-1+g) + mi*((j-1+g) + mj*(k-1+g)))
                     endif
                  enddo
               enddo
            enddo
         enddo
      enddo
      cs = 0
      do pass=1, 2
         if (pass == 2) then
            dsx(0) = 0 ; do r=1, self%np-1 ; dsx(r) = dsx(r-1) + cs(r-1) ; enddo
            allocate(hs(max(1, sum(cs)))) ; hs = 1 ; pos = dsx
         endif
         do r=0, self%np-1
            do b=1, nbs(r)
               o = offall(3*(bdsp(r)+b)-2:3*(bdsp(r)+b))
               do k=1-g, nk+g
                  kg = image(o(3)+k, 3_I4P) ; if (kg == 0) cycle
                  if (hownk(kg) /= self%me) cycle
                  do j=1-g, nj+g
                     jg = image(o(2)+j, 2_I4P) ; if (jg == 0) cycle
                     do i=1-g, ni+g
                        ig = image(o(1)+i, 1_I4P) ; if (ig == 0 .or. is_corner(i, j, k)) cycle
                        if (pass == 1) then
                           cs(r) = cs(r) + 1
                        else
                           pos(r) = pos(r) + 1
                           hs(pos(r)) = ig + n(1)*((jg - 1) + n(2)*(kg - self%hk0(self%me) - 1))
                        endif
                     enddo
                  enddo
               enddo
            enddo
         enddo
      enddo
      endsubroutine build_maps
      integer(I4P) function image(ig, d)
      !< Global cell of the index ig of axis d: ig inside, its periodic image beyond a periodic face, 0 beyond the others.
      integer(I4P), intent(in) :: ig, d
      image = ig
      if (ig >= 1 .and. ig <= n(d)) return
      image = 0 ; if (periodic(d)) image = modulo(ig - 1, n(d)) + 1
      endfunction image
      logical function is_corner(i, j, k)
      !< Halo cell beyond the block along the three axes: no derivative (first or mixed) reads it.
      integer(I4P), intent(in) :: i, j, k
      is_corner = (i < 1 .or. i > ni) .and. (j < 1 .or. j > nj) .and. (k < 1 .or. k > nk)
      endfunction is_corner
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
      subroutine band(dop, circular, pv, pc, nt)
      !< The rows of a derivative matrix as (column minus row, value) pairs, padded with zeros of the diagonal; along a
      !< periodic axis the offset is the one of the nearest image. Every offset must be within the halo of phi.
      real(R8P),             intent(in)    :: dop(:,:)
      logical,               intent(in)    :: circular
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
         hc(:,row) = 0 ; t = 0
         do col=1, m
            if (dop(row,col) /= 0._R8P) then ; t = t + 1 ; hc(t,row) = col - row ; hv(t,row) = dop(row,col) ; endif
         enddo
      enddo
      if (circular) then
         where (hc >  m/2) hc = hc - m
         where (hc < -m/2) hc = hc + m
      endif
      if (maxval(abs(hc)) > self%hs) &
         call mpih%error_stop(msg=': pic removal: a derivative reads beyond the halo of the potential')
      call dev_alloc(fptr_dev=pv, ubounds=[nt,m], lbounds=[1,1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: allocation failed')
      call dev_memcpy_to_device(dst=pv, src=hv)
      call dev_alloc(fptr_dev=pc, ubounds=[nt,m], lbounds=[1,1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: allocation failed')
      call dev_memcpy_to_device(dst=pc, src=hc)
      endsubroutine band
   endsubroutine initialize

   subroutine solve(self, t_solve, first_only, even_axis)
   !< The removed charge on the blocks (rho_old) solved in slabs (see the module header): bo holds g1, g2, g3 on every
   !< cell and the mixed derivatives where the c of their faces is not zero.
   class(prism_pic_removal_slab_object), intent(inout) :: self
   real(R8P),    intent(out)   :: t_solve   !< Seconds of the solve (exchanges, transforms, derivatives).
   logical,      intent(in), optional :: first_only !< The first derivatives only (bo(:,:,:,:,1:3)).
   integer(I4P), intent(in), optional :: even_axis  !< Axis along which phi is even about the PEC faces (its modes in ve, we,
                                                    !< le; the derivative along it is not meaningful). Odd by default.
   real(R8P), pointer, contiguous :: v1(:,:), v2(:,:), v3(:,:), w1(:,:), w2(:,:), w3(:,:), l1(:), l2(:), l3(:)
   real(R8P), pointer, contiguous :: rho_old(:,:,:,:), pb(:,:,:,:), kb(:,:), jb(:,:)
   integer(I4P) :: n1, n2, n3, mk, mj
   real(R8P)    :: t0

   rho_old => self%rho_old ; pb => self%pb ; kb => self%kb ; jb => self%jb
   v1 => self%v1 ; v2 => self%v2 ; v3 => self%v3 ; w1 => self%w1 ; w2 => self%w2 ; w3 => self%w3
   l1 => self%l1 ; l2 => self%l2 ; l3 => self%l3
   if (present(even_axis)) then
      select case (even_axis)
      case (1) ; v1 => self%ve ; w1 => self%we ; l1 => self%le
      case (2) ; v2 => self%ve ; w2 => self%we ; l2 => self%le
      case (3) ; v3 => self%ve ; w3 => self%we ; l3 => self%le
      endselect
   endif
   n1 = self%n(1) ; n2 = self%n(2) ; n3 = self%n(3) ; mk = self%mk ; mj = self%mj
   t0 = MPI_WTIME() ; self%t_comm = 0._R8P
   ! blocks -> K slabs
   call gather(self%nl, self%bmap, rho_old, self%xs)
   call self%exchange(self%cnt_b, self%dsp_b, self%cnt_s, self%dsp_s)
   call scatter(self%sk, self%smap, self%xr, kb(:,1))
   ! forward x, y (K slabs), z (J slabs); Lambda^-1
   call self%gemm(.true., .false., n1, n2*mk, n1, w1, n1, 0, kb(:,1), n1, 0, kb(:,2), n1, 0, 1)
   call self%gemm(.false., .false., n1, n2, n2, kb(:,2), n1, n1*n2, w2, n2, 0, kb(:,1), n1, n1*n2, mk)
   call self%transpose_kj(forward=.true., f=kb(:,1), z=jb(:,1))
   call self%gemm(.false., .false., n1*mj, n3, n3, jb(:,1), n1*mj, 0, w3, n3, 0, jb(:,2), n1*mj, 0, 1)
   call eigen_scale(self, jb(:,2), l1, l2, l3)
   ! backward z (J slabs), y, x (K slabs): phi
   call self%gemm(.false., .true., n1*mj, n3, n3, jb(:,2), n1*mj, 0, v3, n3, 0, jb(:,1), n1*mj, 0, 1)
   call self%transpose_kj(forward=.false., f=kb(:,1), z=jb(:,1))
   call self%gemm(.false., .true., n1, n2, n2, kb(:,1), n1, n1*n2, v2, n2, 0, kb(:,2), n1, n1*n2, mk)
   call self%gemm(.false., .false., n1, n2*mk, n1, v1, n1, 0, kb(:,2), n1, 0, kb(:,1), n1, 0, 1)
   ! K slabs -> blocks with their halo; the derivatives
   call gather(self%rns, self%rsmap, kb(:,1), self%xs)
   call self%exchange(self%rcnt_s, self%rdsp_s, self%rcnt_b, self%rdsp_b)
   call scatter(self%rnb, self%rbmap, self%xr, pb)
   call self%differentiate(first_only=first_only)
   !$acc wait
   t_solve = MPI_WTIME() - t0
   self%events = self%events + 1_I4P
   endsubroutine solve

   subroutine start_open(self)
   !< Start of the layers: allocate the work array, zeroed (freed by start_close: it is used once, at t0).
   class(prism_pic_removal_slab_object), intent(inout) :: self
   integer(I4P) :: ierr

   call dev_alloc(fptr_dev=self%sw, ubounds=[size(self%bo,1),size(self%bo,2),size(self%bo,3),size(self%bo,4),9], &
                  lbounds=[1,1,1,1,0], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': static start of the PML layers: work array allocation failed')
   endsubroutine start_open

   subroutine start_close(self)
   !< Start of the layers: free the work array.
   class(prism_pic_removal_slab_object), intent(inout) :: self

   if (associated(self%sw)) then ; call dev_free(self%sw, mydev) ; nullify(self%sw) ; endif
   endsubroutine start_close

   subroutine start_current(self, axis, mu, t_solve)
   !< Start of the layers: the component axis of the current, in rho_old: sw(0) -= h D J (the rate of the charge) and
   !< sw(1:3) += mu curl_h(A e), -Lap_h A = J.
   class(prism_pic_removal_slab_object), intent(inout) :: self
   integer(I4P), intent(in)    :: axis    !< Component of the current.
   real(R8P),    intent(in)    :: mu      !< Magnetic permeability.
   real(R8P),    intent(inout) :: t_solve !< Seconds of the solves, accumulated.
   real(R8P),    pointer, contiguous :: sw(:,:,:,:,:), bo(:,:,:,:,:), h1(:), h2(:), h3(:)
   integer(I4P), pointer, contiguous :: off(:,:)
   integer(I4P) :: b, i, j, k, nb, ni, nj, nk
   real(R8P)    :: g1, g2, g3, w1, w2, w3, t

   call spread_halo(self)
   select case (axis)
   case (1) ; call add_even_derivative(self, axis=1_I4P, weight=self%h1, factor=-1._R8P, m=0_I4P)
   case (2) ; call add_even_derivative(self, axis=2_I4P, weight=self%h2, factor=-1._R8P, m=0_I4P)
   case (3) ; call add_even_derivative(self, axis=3_I4P, weight=self%h3, factor=-1._R8P, m=0_I4P)
   endselect
   call even_open
   call self%solve(t_solve=t, first_only=.true., even_axis=axis)
   call even_close
   t_solve = t_solve + t
   sw => self%sw ; bo => self%bo ; h1 => self%h1 ; h2 => self%h2 ; h3 => self%h3 ; off => self%off
   nb = size(bo, 1) ; ni = size(bo, 2) ; nj = size(bo, 3) ; nk = size(bo, 4)
   w1 = merge(mu, 0._R8P, axis == 1_I4P) ; w2 = merge(mu, 0._R8P, axis == 2_I4P) ; w3 = merge(mu, 0._R8P, axis == 3_I4P)
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(sw, bo, h1, h2, h3, off) private(g1, g2, g3) &
   !$acc& firstprivate(w1, w2, w3)
   !$omp OMPLOOP collapse(4) DEVICEPTR(sw, bo, h1, h2, h3, off) private(g1, g2, g3) firstprivate(w1, w2, w3)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               g1 = h1(off(b,1)+i) * bo(b,i,j,k,1)
               g2 = h2(off(b,2)+j) * bo(b,i,j,k,2)
               g3 = h3(off(b,3)+k) * bo(b,i,j,k,3)
               sw(b,i,j,k,1) = sw(b,i,j,k,1) + (g2 * w3 - g3 * w2)
               sw(b,i,j,k,2) = sw(b,i,j,k,2) + (g3 * w1 - g1 * w3)
               sw(b,i,j,k,3) = sw(b,i,j,k,3) + (g1 * w2 - g2 * w1)
            enddo
         enddo
      enddo
   enddo
   contains
      subroutine even_open
      !< The modes of the component along its own axis (even about the PEC faces).
      real(R8P), allocatable :: v(:,:), w(:,:), lam(:)
      integer(I4P)           :: n, ierr(3)

      call self%host%even_modes(axis=axis, v=v, w=w, lam=lam)
      n = size(lam)
      call dev_alloc(fptr_dev=self%ve, ubounds=[n,n], lbounds=[1,1], ierr=ierr(1))
      call dev_alloc(fptr_dev=self%we, ubounds=[n,n], lbounds=[1,1], ierr=ierr(2))
      call dev_alloc(fptr_dev=self%le, ubounds=[n], lbounds=[1], ierr=ierr(3))
      if (any(ierr /= 0_I4P)) call mpih%error_stop(msg=': static start of the PML layers: even modes allocation failed')
      call dev_memcpy_to_device(dst=self%ve, src=v)
      call dev_memcpy_to_device(dst=self%we, src=w)
      call dev_memcpy_to_device(dst=self%le, src=lam)
      endsubroutine even_open

      subroutine even_close
      call dev_free(self%ve, mydev) ; call dev_free(self%we, mydev) ; call dev_free(self%le, mydev)
      nullify(self%ve, self%we, self%le)
      endsubroutine even_close
   endsubroutine start_current

   subroutine start_magnetic(self)
   !< Start of the layers, after the three components of the current: the auxiliary fields c D(B) of the field B in sw(1:3).
   class(prism_pic_removal_slab_object), intent(inout) :: self

   call load(self, 1_I4P)
   call add_even_derivative(self, axis=2_I4P, weight=self%c2, factor=1._R8P, m=6_I4P)
   call add_even_derivative(self, axis=3_I4P, weight=self%c3, factor=1._R8P, m=8_I4P)
   call load(self, 2_I4P)
   call add_even_derivative(self, axis=1_I4P, weight=self%c1, factor=1._R8P, m=4_I4P)
   call add_even_derivative(self, axis=3_I4P, weight=self%c3, factor=1._R8P, m=9_I4P)
   call load(self, 3_I4P)
   call add_even_derivative(self, axis=1_I4P, weight=self%c1, factor=1._R8P, m=5_I4P)
   call add_even_derivative(self, axis=2_I4P, weight=self%c2, factor=1._R8P, m=7_I4P)
   contains
      subroutine load(self, m)
      !< rho_old = sw(m), then phi's halo array holds it.
      class(prism_pic_removal_slab_object), intent(inout) :: self
      integer(I4P), intent(in) :: m

      call copy_to_source(self, m)
      call spread_halo(self)
      endsubroutine load
   endsubroutine start_magnetic

   subroutine start_electric(self, t_solve)
   !< Start of the layers, after start_magnetic: the rate of the charge in sw(0) gives D1 in sw(1:3) and its auxiliary fields
   !< in sw(4:9) (two solves).
   class(prism_pic_removal_slab_object), intent(inout) :: self
   real(R8P),    intent(inout) :: t_solve !< Seconds of the solves, accumulated.
   real(R8P)    :: t

   call copy_to_source(self, 0_I4P)
   call self%solve(t_solve=t)
   t_solve = t_solve + t
   call apply_potential(self, rate=.true.)
   ! the source of phi1
   call scaled_gradient(self, 1_I4P, self%h1) ; call spread_halo(self)
   call add_even_derivative(self, axis=1_I4P, weight=self%e1, factor=1._R8P, m=0_I4P)
   call scaled_gradient(self, 1_I4P, self%e1) ; call spread_halo(self)
   call add_even_derivative(self, axis=1_I4P, weight=self%h1, factor=1._R8P, m=0_I4P)
   call scaled_gradient(self, 2_I4P, self%h2) ; call spread_halo(self)
   call add_even_derivative(self, axis=2_I4P, weight=self%e2, factor=1._R8P, m=0_I4P)
   call scaled_gradient(self, 2_I4P, self%e2) ; call spread_halo(self)
   call add_even_derivative(self, axis=2_I4P, weight=self%h2, factor=1._R8P, m=0_I4P)
   call scaled_gradient(self, 3_I4P, self%h3) ; call spread_halo(self)
   call add_even_derivative(self, axis=3_I4P, weight=self%e3, factor=1._R8P, m=0_I4P)
   call scaled_gradient(self, 3_I4P, self%e3) ; call spread_halo(self)
   call add_even_derivative(self, axis=3_I4P, weight=self%h3, factor=1._R8P, m=0_I4P)
   call copy_to_source(self, 0_I4P)
   call self%solve(t_solve=t)
   t_solve = t_solve + t
   call apply_potential(self, rate=.false.)
   endsubroutine start_electric

   subroutine apply_potential(self, rate)
   !< The part of a potential (its derivatives in bo) in D1 and in its auxiliary fields. rate: chi, sw(1:3) = -h' grad chi,
   !< auxiliary fields of face p, component q, (h'_p h_q - c_p h'_q) D_p D_q chi, sw(0) = 0; else phi1, sw(1:3) -= h grad phi1,
   !< auxiliary fields -= c_p h_q D_p D_q phi1.
   class(prism_pic_removal_slab_object), intent(inout) :: self
   logical,      intent(in) :: rate !< chi or phi1.
   real(R8P),    pointer, contiguous :: sw(:,:,:,:,:), bo(:,:,:,:,:), h1(:), h2(:), h3(:), c1(:), c2(:), c3(:), e1(:), e2(:), e3(:)
   integer(I4P), pointer, contiguous :: off(:,:)
   integer(I4P) :: b, i, j, k, m, ig, jg, kg, nb, ni, nj, nk
   real(R8P)    :: g1, g2, g3, d12, d13, d23, u1, u2, u3, a1, a2, a3, z, x

   sw => self%sw ; bo => self%bo ; off => self%off
   h1 => self%h1 ; h2 => self%h2 ; h3 => self%h3 ; c1 => self%c1 ; c2 => self%c2 ; c3 => self%c3
   e1 => self%e1 ; e2 => self%e2 ; e3 => self%e3
   nb = size(bo, 1) ; ni = size(bo, 2) ; nj = size(bo, 3) ; nk = size(bo, 4)
   z = merge(0._R8P, 1._R8P, rate) ; x = 1._R8P - z
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(sw, bo, h1, h2, h3, c1, c2, c3, e1, e2, e3, off) &
   !$acc& private(m, ig, jg, kg, g1, g2, g3, d12, d13, d23, u1, u2, u3, a1, a2, a3) firstprivate(z, x)
   !$omp OMPLOOP collapse(4) DEVICEPTR(sw, bo, h1, h2, h3, c1, c2, c3, e1, e2, e3, off) &
   !$omp& private(m, ig, jg, kg, g1, g2, g3, d12, d13, d23, u1, u2, u3, a1, a2, a3) firstprivate(z, x)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               ig = off(b,1) + i ; jg = off(b,2) + j ; kg = off(b,3) + k
               g1 = bo(b,i,j,k,1) ; g2 = bo(b,i,j,k,2) ; g3 = bo(b,i,j,k,3)
               d12 = bo(b,i,j,k,4) ; d13 = bo(b,i,j,k,5) ; d23 = bo(b,i,j,k,6)
               ! u the stretching in front of the gradient, a the factor of the rate of D
               u1 = x * e1(ig) + z * h1(ig) ; u2 = x * e2(jg) + z * h2(jg) ; u3 = x * e3(kg) + z * h3(kg)
               a1 = x * e1(ig) ; a2 = x * e2(jg) ; a3 = x * e3(kg)
               !$acc loop seq
               do m=0, 9
                  sw(b,i,j,k,m) = z * sw(b,i,j,k,m)
               enddo
               sw(b,i,j,k,1) = sw(b,i,j,k,1) - u1 * g1
               sw(b,i,j,k,2) = sw(b,i,j,k,2) - u2 * g2
               sw(b,i,j,k,3) = sw(b,i,j,k,3) - u3 * g3
               sw(b,i,j,k,4) = sw(b,i,j,k,4) + (a1 * h2(jg) - c1(ig) * u2) * d12
               sw(b,i,j,k,5) = sw(b,i,j,k,5) + (a1 * h3(kg) - c1(ig) * u3) * d13
               sw(b,i,j,k,6) = sw(b,i,j,k,6) + (a2 * h1(ig) - c2(jg) * u1) * d12
               sw(b,i,j,k,7) = sw(b,i,j,k,7) + (a2 * h3(kg) - c2(jg) * u3) * d23
               sw(b,i,j,k,8) = sw(b,i,j,k,8) + (a3 * h1(ig) - c3(kg) * u1) * d13
               sw(b,i,j,k,9) = sw(b,i,j,k,9) + (a3 * h2(jg) - c3(kg) * u2) * d23
            enddo
         enddo
      enddo
   enddo
   endsubroutine apply_potential

   subroutine copy_to_source(self, m)
   !< rho_old = sw(m).
   class(prism_pic_removal_slab_object), intent(inout) :: self
   integer(I4P), intent(in) :: m
   real(R8P), pointer, contiguous :: sw(:,:,:,:,:), rho_old(:,:,:,:)
   integer(I4P) :: b, i, j, k, nb, ni, nj, nk

   sw => self%sw ; rho_old => self%rho_old
   nb = size(rho_old, 1) ; ni = size(rho_old, 2) ; nj = size(rho_old, 3) ; nk = size(rho_old, 4)
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(sw, rho_old) firstprivate(m)
   !$omp OMPLOOP collapse(4) DEVICEPTR(sw, rho_old) firstprivate(m)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               rho_old(b,i,j,k) = sw(b,i,j,k,m)
            enddo
         enddo
      enddo
   enddo
   endsubroutine copy_to_source

   subroutine scaled_gradient(self, axis, weight)
   !< rho_old = weight D_axis phi (the first derivatives of the last solve, in bo).
   class(prism_pic_removal_slab_object), intent(inout) :: self
   integer(I4P), intent(in) :: axis
   real(R8P),    intent(in) :: weight(*) !< Of the global cells of the axis.
   real(R8P),    pointer, contiguous :: bo(:,:,:,:,:), rho_old(:,:,:,:)
   integer(I4P), pointer, contiguous :: off(:,:)
   integer(I4P) :: b, i, j, k, ig, nb, ni, nj, nk

   bo => self%bo ; rho_old => self%rho_old ; off => self%off
   nb = size(rho_old, 1) ; ni = size(rho_old, 2) ; nj = size(rho_old, 3) ; nk = size(rho_old, 4)
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(bo, rho_old, off, weight) private(ig) firstprivate(axis)
   !$omp OMPLOOP collapse(4) DEVICEPTR(bo, rho_old, off, weight) private(ig) firstprivate(axis)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               ig = off(b,axis) + merge(i, merge(j, k, axis == 2_I4P), axis == 1_I4P)
               rho_old(b,i,j,k) = weight(ig) * bo(b,i,j,k,axis)
            enddo
         enddo
      enddo
   enddo
   endsubroutine scaled_gradient

   subroutine spread_halo(self)
   !< The field in rho_old on the blocks with its halo (pb), through the slabs as phi.
   class(prism_pic_removal_slab_object), intent(inout) :: self

   call gather(self%nl, self%bmap, self%rho_old, self%xs)
   call self%exchange(self%cnt_b, self%dsp_b, self%cnt_s, self%dsp_s)
   call scatter(self%sk, self%smap, self%xr, self%kb(:,1))
   call gather(self%rns, self%rsmap, self%kb(:,1), self%xs)
   call self%exchange(self%rcnt_s, self%rdsp_s, self%rcnt_b, self%rdsp_b)
   call scatter(self%rnb, self%rbmap, self%xr, self%pb)
   endsubroutine spread_halo

   subroutine add_even_derivative(self, axis, weight, factor, m)
   !< sw(m) += factor weight D^e_axis f, f the field in pb, D^e the derivative with the even extension at a PEC face.
   class(prism_pic_removal_slab_object), intent(inout) :: self
   integer(I4P), intent(in) :: axis, m
   real(R8P),    intent(in) :: weight(*) !< Of the global cells of the axis.
   real(R8P),    intent(in) :: factor
   real(R8P),    pointer, contiguous :: sw(:,:,:,:,:), pb(:,:,:,:), ev(:,:)
   integer(I4P), pointer, contiguous :: off(:,:), ec(:,:)
   integer(I4P) :: b, i, j, k, t, ig, s, i1, j1, k1, nb, ni, nj, nk, nt
   real(R8P)    :: g

   sw => self%sw ; pb => self%pb ; off => self%off
   select case (axis)
   case (1)      ; ev => self%ev1 ; ec => self%ec1
   case (2)      ; ev => self%ev2 ; ec => self%ec2
   case default  ; ev => self%ev3 ; ec => self%ec3
   endselect
   nt = self%net(axis) ; nb = size(sw, 1) ; ni = size(sw, 2) ; nj = size(sw, 3) ; nk = size(sw, 4)
   i1 = merge(1_I4P, 0_I4P, axis == 1_I4P) ; j1 = merge(1_I4P, 0_I4P, axis == 2_I4P) ; k1 = merge(1_I4P, 0_I4P, axis == 3_I4P)
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(sw, pb, ev, ec, off, weight) private(ig, s, g) &
   !$acc& firstprivate(axis, m, factor, nt, i1, j1, k1)
   !$omp OMPLOOP collapse(4) DEVICEPTR(sw, pb, ev, ec, off, weight) private(ig, s, g) &
   !$omp& firstprivate(axis, m, factor, nt, i1, j1, k1)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               ig = off(b,axis) + i1*i + j1*j + k1*k
               g = 0._R8P
               !$acc loop seq
               do t=1, nt
                  s = ec(t,ig)
                  g = g + ev(t,ig) * pb(b,i+i1*s,j+j1*s,k+k1*s)
               enddo
               sw(b,i,j,k,m) = sw(b,i,j,k,m) + factor * weight(ig) * g
            enddo
         enddo
      enddo
   enddo
   endsubroutine add_even_derivative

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

   subroutine transpose_kj(self, forward, f, z)
   !< K slabs <-> J slabs (forward: f -> z). Packing positions: to rank s from this rank's K slab the block (i, jl, kl),
   !< jl in 1..jyn(s), kl in 1..mk, at n1 mk jy0(s) + i + n1 (jl-1 + jyn(s)(kl-1)); from rank r into this rank's J slab at
   !< n1 mj kz0(r) + i + n1 (jl-1 + mj (kl-1)).
   class(prism_pic_removal_slab_object), intent(inout) :: self
   logical,      intent(in)    :: forward
   real(R8P),    intent(inout) :: f(self%n(1),self%n(2),*)
   real(R8P),    intent(inout) :: z(self%n(1),max(1,self%mj),*)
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
      kcnt(r) = n1*self%hjn(r)*mk ; kdsp(r) = n1*mk*self%hj0(r)   ! K side, to/from rank r
      jcnt(r) = n1*mj*self%hkn(r) ; jdsp(r) = n1*mj*self%hk0(r)   ! J side, to/from rank r
   enddo
   if (forward) then
      !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(f, xs, ownj, jy0, jyn) private(s, jl, p)
      !$omp OMPLOOP collapse(3) DEVICEPTR(f, xs, ownj, jy0, jyn) private(s, jl, p)
      do k=1, mk
         do j=1, n2
            do i=1, n1
               s = ownj(j) ; jl = j - jy0(s)
               p = n1*mk*jy0(s) + i + n1*((jl-1) + jyn(s)*(k-1))
               xs(p) = f(i,j,k)
            enddo
         enddo
      enddo
      call self%exchange(kcnt, kdsp, jcnt, jdsp)
      !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(z, xr, ownk, kz0, kzn) private(r, kl, p)
      !$omp OMPLOOP collapse(3) DEVICEPTR(z, xr, ownk, kz0, kzn) private(r, kl, p)
      do k=1, n3
         do j=1, mj
            do i=1, n1
               r = ownk(k) ; kl = k - kz0(r)
               p = n1*mj*kz0(r) + i + n1*((j-1) + mj*(kl-1))
               z(i,j,k) = xr(p)
            enddo
         enddo
      enddo
   else
      !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(z, xs, ownk, kz0, kzn) private(r, kl, p)
      !$omp OMPLOOP collapse(3) DEVICEPTR(z, xs, ownk, kz0, kzn) private(r, kl, p)
      do k=1, n3
         do j=1, mj
            do i=1, n1
               r = ownk(k) ; kl = k - kz0(r)
               p = n1*mj*kz0(r) + i + n1*((j-1) + mj*(kl-1))
               xs(p) = z(i,j,k)
            enddo
         enddo
      enddo
      call self%exchange(jcnt, jdsp, kcnt, kdsp)
      !$acc parallel loop gang vector collapse(3) independent DEVICEVAR(f, xr, ownj, jy0, jyn) private(s, jl, p)
      !$omp OMPLOOP collapse(3) DEVICEPTR(f, xr, ownj, jy0, jyn) private(s, jl, p)
      do k=1, mk
         do j=1, n2
            do i=1, n1
               s = ownj(j) ; jl = j - jy0(s)
               p = n1*mk*jy0(s) + i + n1*((jl-1) + jyn(s)*(k-1))
               f(i,j,k) = xr(p)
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

   subroutine eigen_scale(self, w, l1, l2, l3)
   !< w /= lambda1(i) + lambda2(j) + lambda3(k) on the J slab (the null eigenvalues dropped).
   class(prism_pic_removal_slab_object), intent(in) :: self
   real(R8P), intent(inout) :: w(self%n(1),max(1,self%mj),*)
   real(R8P), intent(in)    :: l1(*), l2(*), l3(*) !< Eigenvalues of the axes.
   integer(I4P) :: i, j, k, n1, mj, n3, j0
   real(R8P)    :: s, lmax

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
   !< dst(map(p)) = src(p), p = 1..m (map one to one).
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

   subroutine differentiate(self, first_only)
   !< The derivatives of phi on the blocks (bo) from phi with its halo (pb): the first ones on every cell, the mixed ones
   !< where c of their faces is not zero (bo stays 0 elsewhere, multiplied by c = 0).
   class(prism_pic_removal_slab_object), intent(inout) :: self
   logical, intent(in), optional :: first_only !< Skip the mixed derivatives.
   real(R8P),    pointer, contiguous :: pb(:,:,:,:), bo(:,:,:,:,:), bv1(:,:), bv2(:,:), bv3(:,:), c1(:), c2(:), c3(:)
   integer(I4P), pointer, contiguous :: bc1(:,:), bc2(:,:), bc3(:,:), off(:,:)
   integer(I4P) :: b, i, j, k, t, u, ig, jg, kg, nb, ni, nj, nk, nt1, nt2, nt3
   real(R8P)    :: g1, g2, g3, d12, d13, d23, r

   pb => self%pb ; bo => self%bo ; off => self%off
   bv1 => self%bv1 ; bv2 => self%bv2 ; bv3 => self%bv3 ; bc1 => self%bc1 ; bc2 => self%bc2 ; bc3 => self%bc3
   c1 => self%c1 ; c2 => self%c2 ; c3 => self%c3
   nb = size(bo, 1) ; ni = size(bo, 2) ; nj = size(bo, 3) ; nk = size(bo, 4)
   nt1 = self%nt(1) ; nt2 = self%nt(2) ; nt3 = self%nt(3)
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(pb, bo, bv1, bv2, bv3, bc1, bc2, bc3, off) &
   !$acc& private(ig, jg, kg, g1, g2, g3)
   !$omp OMPLOOP collapse(4) DEVICEPTR(pb, bo, bv1, bv2, bv3, bc1, bc2, bc3, off) private(ig, jg, kg, g1, g2, g3)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               ig = off(b,1) + i ; jg = off(b,2) + j ; kg = off(b,3) + k
               g1 = 0._R8P ; g2 = 0._R8P ; g3 = 0._R8P
               !$acc loop seq
               do t=1, nt1
                  g1 = g1 + bv1(t,ig) * pb(b,i+bc1(t,ig),j,k)
               enddo
               !$acc loop seq
               do t=1, nt2
                  g2 = g2 + bv2(t,jg) * pb(b,i,j+bc2(t,jg),k)
               enddo
               !$acc loop seq
               do t=1, nt3
                  g3 = g3 + bv3(t,kg) * pb(b,i,j,k+bc3(t,kg))
               enddo
               bo(b,i,j,k,1) = g1 ; bo(b,i,j,k,2) = g2 ; bo(b,i,j,k,3) = g3
            enddo
         enddo
      enddo
   enddo
   if (present(first_only)) then
      if (first_only) return
   endif
   !$acc parallel loop gang vector collapse(4) independent &
   !$acc& DEVICEVAR(pb, bo, bv1, bv2, bv3, bc1, bc2, bc3, off, c1, c2, c3) private(ig, jg, kg, d12, d13, d23, r)
   !$omp OMPLOOP collapse(4) DEVICEPTR(pb, bo, bv1, bv2, bv3, bc1, bc2, bc3, off, c1, c2, c3) &
   !$omp& private(ig, jg, kg, d12, d13, d23, r)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               ig = off(b,1) + i ; jg = off(b,2) + j ; kg = off(b,3) + k
               if (c1(ig) /= 0._R8P .or. c2(jg) /= 0._R8P) then
                  d12 = 0._R8P
                  !$acc loop seq
                  do u=1, nt2
                     r = 0._R8P
                     !$acc loop seq
                     do t=1, nt1
                        r = r + bv1(t,ig) * pb(b,i+bc1(t,ig),j+bc2(u,jg),k)
                     enddo
                     d12 = d12 + bv2(u,jg) * r
                  enddo
                  bo(b,i,j,k,4) = d12
               endif
               if (c1(ig) /= 0._R8P .or. c3(kg) /= 0._R8P) then
                  d13 = 0._R8P
                  !$acc loop seq
                  do u=1, nt3
                     r = 0._R8P
                     !$acc loop seq
                     do t=1, nt1
                        r = r + bv1(t,ig) * pb(b,i+bc1(t,ig),j,k+bc3(u,kg))
                     enddo
                     d13 = d13 + bv3(u,kg) * r
                  enddo
                  bo(b,i,j,k,5) = d13
               endif
               if (c2(jg) /= 0._R8P .or. c3(kg) /= 0._R8P) then
                  d23 = 0._R8P
                  !$acc loop seq
                  do u=1, nt3
                     r = 0._R8P
                     !$acc loop seq
                     do t=1, nt2
                        r = r + bv2(t,jg) * pb(b,i,j+bc2(t,jg),k+bc3(u,kg))
                     enddo
                     d23 = d23 + bv3(u,kg) * r
                  enddo
                  bo(b,i,j,k,6) = d23
               endif
            enddo
         enddo
      enddo
   enddo
   endsubroutine differentiate

   subroutine destroy(self)
   !< Free the device arrays and the cuBLAS handle.
   class(prism_pic_removal_slab_object), intent(inout) :: self
#ifdef _CUBLAS
   integer(c_int) :: istat
#endif

   call free2(self%v1) ; call free2(self%v2) ; call free2(self%v3)
   call free2(self%w1) ; call free2(self%w2) ; call free2(self%w3)
   call free2(self%bv1) ; call free2(self%bv2) ; call free2(self%bv3)
   call free2i(self%bc1) ; call free2i(self%bc2) ; call free2i(self%bc3)
   call free1(self%l1) ; call free1(self%l2) ; call free1(self%l3)
   call free1(self%h1) ; call free1(self%h2) ; call free1(self%h3)
   call free1(self%c1) ; call free1(self%c2) ; call free1(self%c3)
   call free1(self%e1) ; call free1(self%e2) ; call free1(self%e3)
   call free2(self%ev1) ; call free2(self%ev2) ; call free2(self%ev3)
   call free2i(self%ec1) ; call free2i(self%ec2) ; call free2i(self%ec3)
   call self%start_close
   call free2(self%kb) ; call free2(self%jb) ; call free1(self%xs) ; call free1(self%xr)
   call free1i(self%bmap) ; call free1i(self%smap) ; call free1i(self%ownk) ; call free1i(self%ownj)
   call free1i(self%rbmap) ; call free1i(self%rsmap)
   if (allocated(self%rcnt_b)) deallocate(self%rcnt_b, self%rdsp_b, self%rcnt_s, self%rdsp_s)
   call free1i(self%kz0) ; call free1i(self%kzn) ; call free1i(self%jy0) ; call free1i(self%jyn)
   if (associated(self%pb)) then ; call dev_free(self%pb, mydev) ; nullify(self%pb) ; endif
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
