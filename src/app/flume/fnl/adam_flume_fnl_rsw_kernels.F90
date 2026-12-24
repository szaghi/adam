!< ADAM, FLUME FNL device kernels of the sixth-order energy-conserving shallow-water split flux (`rsw-ec6`, #186, 2.1).

#include "fundal.H"

module adam_flume_fnl_rsw_kernels
!< ADAM, FLUME FNL device kernels of the sixth-order energy-conserving shallow-water split flux (`rsw-ec6`, #186, 2.1).
!<
!< Device twin of `adam_flume_cpu_rsw_kernels`: see there. Device arrays use the transposed layout `(b, i, j, k, v)`.

! FLUME modules
use :: adam_flume_parameters, only : IA_R, IA_U, IA_V, IA_W, IQ_RE, NV_EULER
! third party modules
use :: penf,                  only : I4P, R8P
use :: seth,                  only : seth_keep_pe6

implicit none
private
public :: compute_rsw_ec6_face_fluxes_dev

contains
   subroutine compute_rsw_ec6_face_fluxes_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, k_rsw, q_aux_gpu, fl_gpu)
   !< Device twin of `compute_rsw_ec6_face_fluxes`.
   integer(I4P), intent(in)    :: d                                     !< Normal direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                            !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                       !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                         !< Actual blocks number.
   real(R8P),    intent(in)    :: k_rsw                                 !< Shallow-water barotropic factor `K_1 = g' / 2`.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Auxiliary variables `[nb, i, j, k, nv_aux]`.
   real(R8P),    intent(inout) :: fl_gpu(1:,1-di:,1-dj:,1-dk:,1:)       !< Face fluxes `[nb, i, j, k, nv]`.
   real(R8P)                   :: w(NV_EULER,-2:3)                      !< Private stencil `(h, u, v, w, k_rsw h^2)`.
   real(R8P)                   :: f(NV_EULER)                           !< Private face flux vector (`f(IQ_RE) = 0`).
   integer(I4P)                :: b, i, j, k, m, n                      !< Counters.

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_aux_gpu,fl_gpu) &
   !$acc& firstprivate(d,di,dj,dk,ni,nj,nk,blocks_number,k_rsw) private(w,f)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_aux_gpu,fl_gpu)                               &
   !$omp& firstprivate(d,di,dj,dk,ni,nj,nk,blocks_number,k_rsw) private(w,f)
   do k=1-dk, nk
   do j=1-dj, nj
   do i=1-di, ni
   do b=1, blocks_number
      !$acc loop seq
      do m=-2, 3
         w(1,m) = q_aux_gpu(b,i+m*di,j+m*dj,k+m*dk,IA_R)
         w(2,m) = q_aux_gpu(b,i+m*di,j+m*dj,k+m*dk,IA_U)
         w(3,m) = q_aux_gpu(b,i+m*di,j+m*dj,k+m*dk,IA_V)
         w(4,m) = q_aux_gpu(b,i+m*di,j+m*dj,k+m*dk,IA_W)
         w(5,m) = k_rsw * (w(1,m) * w(1,m))
      enddo
      call seth_keep_pe6(d=d, gamma=2._R8P, w=w, f=f)
      f(IQ_RE) = 0._R8P
      !$acc loop seq
      do n=1, NV_EULER
         fl_gpu(b,i,j,k,n) = f(n)
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine compute_rsw_ec6_face_fluxes_dev
endmodule adam_flume_fnl_rsw_kernels
