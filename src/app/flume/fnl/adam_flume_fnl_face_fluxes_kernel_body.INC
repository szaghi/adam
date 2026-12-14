   ! Body of the FNL face-flux kernel (flux splitting), one source for every stencil width: included by the kernels
   ! `compute_face_fluxes_s<N>_dev` of `adam_flume_fnl_face_kernels_agnostic.INC` (N = 1 ... S_MAX), after their
   ! `#define` of `FACE_FLUX_STORE`, the device routine of that width holding the per-face work
   ! (`adam_flume_fnl_face_flux_point_body.INC`; issue #175, the AMD step). The kernel owns no array: its data clauses
   ! are the three device arrays and the launch-uniform scalars, so a launch maps nothing per thread (LCOMPILER-3473).
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   real(R8P),    intent(in)    :: gamma                                   !< Specific heats ratio.
   real(R8P),    intent(in)    :: ch                                      !< GLM cleaning speed (models with GLM only).
   logical,      intent(in)    :: is_characteristic                       !< Characteristic (or conservative) variables.
   real(R8P),    intent(in)    :: weno_zeps                               !< WENO parameter avoiding division by zero.
   real(R8P),    intent(in)    :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(inout) :: fl_gpu(1:,1-di:,1-dj:,1-dk:,1:)         !< Face fluxes of direction `d`.
   logical                     :: with_mu                                 !< Descaler wanted (weno_sigma /= 0).
   integer(I4P)                :: b, i, j, k                              !< Counters.

   with_mu = weno_sigma /= 0._R8P
   !$acc parallel loop independent gang vector collapse(4)                                                        &
   !$acc& DEVICEVAR(q_gpu,q_aux_gpu,fl_gpu)                                                                        &
   !$acc& firstprivate(d,di,dj,dk,ni,nj,nk,ngc,blocks_number,gamma,ch,is_characteristic,weno_zeps,weno_sigma,with_mu)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu,q_aux_gpu,fl_gpu)                                  &
   !$omp& firstprivate(d,di,dj,dk,ni,nj,nk,ngc,blocks_number,gamma,ch,is_characteristic,weno_zeps,weno_sigma,with_mu)
   do k=1-dk, nk
   do j=1-dj, nj
   do i=1-di, ni
   do b=1, blocks_number
      call FACE_FLUX_STORE(d=d, di=di, dj=dj, dk=dk, ngc=ngc, b=b, i=i, j=j, k=k, gamma=gamma, ch=ch,                      &
                           is_characteristic=is_characteristic, with_mu=with_mu, weno_zeps=weno_zeps, weno_sigma=weno_sigma, &
                           q_gpu=q_gpu, q_aux_gpu=q_aux_gpu, fl_gpu=fl_gpu)
   enddo
   enddo
   enddo
   enddo
