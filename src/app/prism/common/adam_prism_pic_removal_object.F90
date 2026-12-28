!< PRISM, the removal of the particles at the planes in front of the PML faces (outflow phase R1s, experimental).

module adam_prism_pic_removal_object
!< PRISM, the removal of the particles at the planes in front of the PML faces (outflow phase R1s, experimental).
!<
!< A particle absorbed by a PML face is removed when it crosses the plane of the face (the PML interface moved inwards
!< by [PIC] wall_margin cells), before it reaches the layer. Its charge leaves the interior Gauss law, so the field of the
!< removed charge is taken away at once: the field D_c of a static equilibrium of the stretched (CFS) scheme with
!< rho_removed as the source of its stretched divergence, and the auxiliary fields that equilibrium holds in the layers.
!<
!< Static equilibrium of the CFS: psi' = gamma/kappa^2 D f - (alpha + gamma/kappa) psi rests at psi = c D f,
!< c = gamma/(kappa (kappa alpha + gamma)), and the stretched derivative (1/kappa - 1) D f + D f + ... at h D f,
!< h = alpha/(kappa alpha + gamma) (1 out of the layers). With D_c,d = -h_d D_d phi the stretched curl of D_c vanishes
!< (h_d depends on x_d only). The curl of the update is stretched in the same way, so at low frequency it is the
!< stretched divergence sum_d h_d D_d^e D_d that the scheme conserves in the layers, not the plain one: D_c solves
!<
!<   sum_d h_d A_d phi = rho,   A_d = (D_d^o)^T diag(h_d) D_d^o   (D^e = -(D^o)^T),
!<
!< the Poisson equation in the stretched coordinates (perfectly matched: Coulomb's field in the interior). With the plain
!< divergence (no h_d in front) the layers act as an anisotropic dielectric: D_c is off in the interior by a nearly
!< uniform field, and every removal leaves that error behind for good. The two divergences are the same where h = 1.
!<
!< D^o the first derivative of the field (GIDEON) with the odd extension of phi across a PEC face (the tangential D odd,
!< the normal D even, as the PEC ghosts) or the circular one along a periodic axis. The eigenvectors of h_d A_d come from
!< the symmetric h_d^1/2 A_d h_d^1/2 (Jacobi, at the start): with its U, h_d A_d = V lam W^T, V = h_d^1/2 U and
!< W = h_d^-1/2 U (W^T V = 1), a direct separable solve, the null eigenvalues skipped.
!<
!< Built once on the host; the solve is prism_pic_removal_slab_object (both backends). Uniform grid.
use :: adam_mpih_global, only : mpih
use :: gideon,           only : GIDEON_S_MAX, gideon_fd_d1_c
use :: penf,             only : I4P, R8P, str

implicit none
private
public :: prism_pic_removal_object

type :: removal_axis
   !< One axis of the separable operator.
   integer(I4P)              :: n = 0_I4P         !< Cells.
   logical                   :: periodic = .false. !< Circular extension (else odd, PEC).
   real(R8P)                 :: ds = 0._R8P       !< Cell size.
   real(R8P), allocatable    :: h(:)              !< Static stretching 1/s0 of the cells (1 out of the layers).
   real(R8P), allocatable    :: c(:)              !< Static auxiliary factor c of the cells (0 out of the layers).
   real(R8P), allocatable    :: dop(:,:)          !< First derivative with the odd (or circular) extension [n, n].
   real(R8P), allocatable    :: v(:,:)            !< Eigenvectors V of h A [n, n] (columns).
   real(R8P), allocatable    :: w(:,:)            !< Their inverse transpose W [n, n] (columns).
   real(R8P), allocatable    :: lam(:)            !< Eigenvalues of h A.
endtype removal_axis

type :: prism_pic_removal_object
   !< Removal of the particles at the PML planes: the separable static solve.
   logical            :: active = .false. !< Particles removed at the planes.
   type(removal_axis) :: ax(3)            !< Axes.
   integer(I4P)       :: removed = 0_I4P  !< Particles removed at the planes (all ranks) since the start.
   contains
      procedure, pass(self) :: initialize  !< Build the operators of the axes.
      procedure, pass(self) :: even_modes  !< Eigenvectors of an axis with the even extension.
endtype prism_pic_removal_object

contains
   subroutine initialize(self, n, ds, periodic, h, c, half_stencil)
   !< Build, for each axis, the first derivative of the field with the extension of phi, A = D^T diag(h) D and the
   !< eigenvectors of h A. The transpose identity D^e = -(D^o)^T, which makes the Gauss law of D_c exact, is checked.
   class(prism_pic_removal_object), intent(inout) :: self         !< Removal object.
   integer(I4P),                    intent(in)    :: n(3)         !< Cells of the global grid.
   real(R8P),                       intent(in)    :: ds(3)        !< Cell sizes.
   logical,                         intent(in)    :: periodic(3)  !< Periodic axes.
   real(R8P),                       intent(in)    :: h(:,:)       !< h of the cells [max(n), 3].
   real(R8P),                       intent(in)    :: c(:,:)       !< c of the cells [max(n), 3].
   integer(I4P),                    intent(in)    :: half_stencil !< Half width of the first derivative.
   real(R8P), allocatable                         :: dev(:,:), a(:,:)
   real(R8P)                                      :: err
   integer(I4P)                                   :: d, i, m

   do d=1, 3
      associate(x=>self%ax(d))
      x%n = n(d) ; x%ds = ds(d) ; x%periodic = periodic(d)
      allocate(x%h(n(d)), source=h(1:n(d),d))
      allocate(x%c(n(d)), source=c(1:n(d),d))
      allocate(x%dop(n(d),n(d)), dev(n(d),n(d)))
      call derivative_matrix(n=n(d), ds=ds(d), s1=half_stencil, periodic=periodic(d), parity=-1._R8P, dmat=x%dop)
      call derivative_matrix(n=n(d), ds=ds(d), s1=half_stencil, periodic=periodic(d), parity=1._R8P, dmat=dev)
      err = maxval(abs(dev + transpose(x%dop))) / maxval(abs(x%dop))
      if (err > 1.e-12_R8P) call mpih%error_stop(msg=': pic removal: D^e /= -(D^o)^T along axis '//trim(str(d,.true.))// &
                                                     ' (relative '//trim(str(err))//')')
      allocate(a(n(d),n(d)))
      do i=1, n(d)
         do m=1, n(d)
            a(m,i) = sqrt(x%h(m) * x%h(i)) * sum(x%dop(:,m) * x%h(:) * x%dop(:,i))
         enddo
      enddo
      if (any(x%h <= 0._R8P)) call mpih%error_stop(msg=': pic removal: the static stretching vanishes (alfa_min must be > 0)')
      allocate(x%v(n(d),n(d)), x%w(n(d),n(d)), x%lam(n(d)))
      call jacobi_eigen(a=a, v=x%v, lam=x%lam)
      do i=1, n(d)
         x%w(:,i) = x%v(:,i) / sqrt(x%h(:))
         x%v(:,i) = x%v(:,i) * sqrt(x%h(:))
      enddo
      deallocate(a, dev)
      endassociate
   enddo
   self%active = .true.
   endsubroutine initialize

   subroutine even_modes(self, axis, v, w, lam)
   !< The eigenvectors of h_d A^e_d, A^e_d = (D_d^e)^T diag(h_d) D_d^e, along an axis: those of a potential even about a PEC
   !< face, as the component of the vector potential normal to it (the tangential ones are odd, as phi). V, W as in the type.
   class(prism_pic_removal_object), intent(in)  :: self     !< Removal object.
   integer(I4P),                    intent(in)  :: axis     !< Axis.
   real(R8P), allocatable,          intent(out) :: v(:,:)   !< Eigenvectors V [n, n] (columns).
   real(R8P), allocatable,          intent(out) :: w(:,:)   !< Their inverse transpose W [n, n] (columns).
   real(R8P), allocatable,          intent(out) :: lam(:)   !< Eigenvalues.
   real(R8P), allocatable                       :: a(:,:)
   integer(I4P)                                 :: i, m, n

   associate(x=>self%ax(axis))
   n = x%n
   allocate(a(n,n), v(n,n), w(n,n), lam(n))
   do i=1, n
      do m=1, n
         a(m,i) = sqrt(x%h(m) * x%h(i)) * sum(x%dop(m,:) * x%h(:) * x%dop(i,:)) ! D^e = -(D^o)^T
      enddo
   enddo
   call jacobi_eigen(a=a, v=v, lam=lam)
   do i=1, n
      w(:,i) = v(:,i) / sqrt(x%h(:))
      v(:,i) = v(:,i) * sqrt(x%h(:))
   enddo
   endassociate
   endsubroutine even_modes

   ! private procedures
   subroutine derivative_matrix(n, ds, s1, periodic, parity, dmat)
   !< The field's first derivative (GIDEON, half stencil s1) as a matrix on n cells, with the circular extension or the
   !< cell-centred mirror of the given parity (-1 odd, +1 even) beyond both ends.
   integer(I4P), intent(in)  :: n            !< Cells.
   real(R8P),    intent(in)  :: ds           !< Cell size.
   integer(I4P), intent(in)  :: s1           !< Half stencil.
   logical,      intent(in)  :: periodic     !< Circular extension.
   real(R8P),    intent(in)  :: parity       !< Mirror parity.
   real(R8P),    intent(out) :: dmat(1:,1:)  !< Matrix [n, n].
   real(R8P)                 :: st(-GIDEON_S_MAX:GIDEON_S_MAX), e(n), d
   integer(I4P)              :: i, j, m, idx
   real(R8P)                 :: sgn

   do j=1, n
      e = 0._R8P ; e(j) = 1._R8P
      do i=1, n
         do m=-s1, s1
            idx = i + m ; sgn = 1._R8P
            if (periodic) then
               idx = modulo(idx - 1_I4P, n) + 1_I4P
            else
               if (idx < 1_I4P) then
                  idx = 1_I4P - idx ; sgn = parity
               elseif (idx > n) then
                  idx = 2_I4P*n + 1_I4P - idx ; sgn = parity
               endif
            endif
            st(m) = sgn * e(idx)
         enddo
         call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=ds, d=d)
         dmat(i,j) = d
      enddo
   enddo
   endsubroutine derivative_matrix

   subroutine jacobi_eigen(a, v, lam)
   !< Eigenvalues and eigenvectors of a symmetric matrix by the cyclic Jacobi method (a is overwritten).
   real(R8P), intent(inout) :: a(1:,1:)  !< Symmetric matrix [n, n].
   real(R8P), intent(out)   :: v(1:,1:)  !< Eigenvectors (columns).
   real(R8P), intent(out)   :: lam(1:)   !< Eigenvalues.
   integer(I4P)             :: n, p, q, sweep, r
   real(R8P)                :: off, tot, theta, t, cs, sn, app, aqq, apq, arp, arq, vrp, vrq

   n = size(a,1)
   v = 0._R8P
   do p=1, n
      v(p,p) = 1._R8P
   enddo
   do sweep=1, 100
      off = 0._R8P ; tot = 0._R8P
      do q=1, n
         do p=1, n
            if (p /= q) off = off + a(p,q)**2
            tot = tot + a(p,q)**2
         enddo
      enddo
      if (off <= 1.e-30_R8P * tot) exit
      do p=1, n-1
         do q=p+1, n
            apq = a(p,q)
            if (abs(apq) <= 1.e-300_R8P) cycle
            app = a(p,p) ; aqq = a(q,q)
            theta = (aqq - app) / (2._R8P * apq)
            t = sign(1._R8P, theta) / (abs(theta) + sqrt(theta**2 + 1._R8P))
            cs = 1._R8P / sqrt(t**2 + 1._R8P) ; sn = t * cs
            do r=1, n
               arp = a(r,p) ; arq = a(r,q)
               a(r,p) = cs*arp - sn*arq
               a(r,q) = sn*arp + cs*arq
            enddo
            do r=1, n
               arp = a(p,r) ; arq = a(q,r)
               a(p,r) = cs*arp - sn*arq
               a(q,r) = sn*arp + cs*arq
            enddo
            do r=1, n
               vrp = v(r,p) ; vrq = v(r,q)
               v(r,p) = cs*vrp - sn*vrq
               v(r,q) = sn*vrp + cs*vrq
            enddo
         enddo
      enddo
   enddo
   if (sweep > 100) call mpih%error_stop(msg=': pic removal: Jacobi eigenvalues did not converge')
   do p=1, n
      lam(p) = a(p,p)
   enddo
   endsubroutine jacobi_eigen
endmodule adam_prism_pic_removal_object
