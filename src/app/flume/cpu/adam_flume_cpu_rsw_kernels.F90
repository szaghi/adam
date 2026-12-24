!< ADAM, FLUME CPU kernels of the sixth-order energy-conserving shallow-water split flux (`rsw-ec6`, issue #186, 2.1).
module adam_flume_cpu_rsw_kernels
!< ADAM, FLUME CPU kernels of the sixth-order energy-conserving shallow-water split flux (`rsw-ec6`, issue #186, 2.1).
!<
!< Evaluates Pirozzoli's sixth-order conservative combination (`A = [3/4, -3/20, 1/60]`, SETH's `seth_keep_pe6`) of the
!< Wintermeyer / Fjordholm-Mishra-Tadmor energy-conserving two-point shallow-water flux (`f_h = <h> <u_d>`,
!< `f_{h u_n} = f_h <u_n> + delta_{dn} (g'/2) <h^2>`, `f_E = 0`) for `[eos] type = barotropic, exponents = 2`
!< (`P(h) = k_rsw h^2 = (g'/2) h^2`), writing slots `1..NV_EULER` of the face flux array.

! FLUME modules
use :: adam_flume_parameters, only : IA_R, IA_U, IA_V, IA_W, IQ_RE, NV_EULER
! third party modules
use :: penf,                  only : I4P, R8P
use :: seth,                  only : seth_keep_pe6

implicit none
private
public :: compute_rsw_ec6_face_fluxes

contains
   subroutine compute_rsw_ec6_face_fluxes(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, k_rsw, q_aux, fl)
   !< Compute the sixth-order energy-conserving shallow-water face fluxes along direction `d` (`1=x, 2=y, 3=z`).
   integer(I4P), intent(in)    :: d                                 !< Normal direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                        !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                   !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                     !< Actual blocks number.
   real(R8P),    intent(in)    :: k_rsw                             !< Shallow-water barotropic factor `K_1 = g' / 2`.
   real(R8P),    intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Auxiliary variables (`h, u, v, w, ...`).
   real(R8P),    intent(inout) :: fl(1:,1-di:,1-dj:,1-dk:,1:)       !< Face fluxes of direction `d`.
   real(R8P)                   :: w(NV_EULER,-2:3)                  !< Primitive stencil `(h, u, v, w, k_rsw h^2)`.
   real(R8P)                   :: f(NV_EULER)                       !< Face flux vector (`f(IQ_RE) = 0`).
   integer(I4P)                :: b, i, j, k, m                     !< Counters.

   !$omp parallel do collapse(4) default(firstprivate) shared(q_aux, fl)
   do b=1, blocks_number
      do k=1-dk, nk
         do j=1-dj, nj
            do i=1-di, ni
               do m=-2, 3
                  w(1,m) = q_aux(IA_R,i+m*di,j+m*dj,k+m*dk,b)
                  w(2,m) = q_aux(IA_U,i+m*di,j+m*dj,k+m*dk,b)
                  w(3,m) = q_aux(IA_V,i+m*di,j+m*dj,k+m*dk,b)
                  w(4,m) = q_aux(IA_W,i+m*di,j+m*dj,k+m*dk,b)
                  w(5,m) = k_rsw * (w(1,m) * w(1,m))
               enddo
               call seth_keep_pe6(d=d, gamma=2._R8P, w=w, f=f)
               f(IQ_RE) = 0._R8P
               fl(1:NV_EULER,i,j,k,b) = f
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine compute_rsw_ec6_face_fluxes
endmodule adam_flume_cpu_rsw_kernels
