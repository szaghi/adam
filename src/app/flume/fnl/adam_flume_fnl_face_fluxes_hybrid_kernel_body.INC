   ! Body of the FNL face-flux kernel of the hybrid scheme, `compute_face_fluxes_hybrid_s<N>_dev` (the Euler module only,
   ! `FNL_FACE_HYBRID`; issue #175, 3.3): the flux-splitting kernel body with the hybrid predicate, so the faces that
   ! `overwrite_central_fluxes_dev` writes afterwards do no WENO work. Included after the `#define` of `FACE_FLUX_STORE`.
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   real(R8P),    intent(in)    :: gamma                                   !< Specific heats ratio.
   real(R8P),    intent(in)    :: ch                                      !< GLM cleaning speed (models with GLM only).
   logical,      intent(in)    :: is_characteristic                       !< Characteristic (or conservative) variables.
   real(R8P),    intent(in)    :: weno_zeps                               !< WENO parameter avoiding division by zero.
   real(R8P),    intent(in)    :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   real(R8P),    intent(in)    :: threshold                               !< Hybrid sensor threshold.
   integer(I4P), intent(in)    :: faces_gpu(1:,1:)                        !< Block faces not to read across [nb, 6].
   real(R8P),    intent(in)    :: psi_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Hybrid sensor, [nb, i, j, k, 1].
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(inout) :: fl_gpu(1:,1-di:,1-dj:,1-dk:,1:)         !< Face fluxes of direction `d`.
   logical                     :: with_mu                                 !< Descaler wanted (weno_sigma /= 0).
   integer(I4P)                :: nd, lo, hi                              !< Cells along `d`, the flag indexes of its block faces.
   integer(I4P)                :: b, i, j, k                              !< Counters.

   with_mu = weno_sigma /= 0._R8P
   nd = ni * di + nj * dj + nk * dk ; lo = 2_I4P * d - 1_I4P ; hi = 2_I4P * d
   !$acc parallel loop independent gang vector collapse(4)                                                        &
   !$acc& DEVICEVAR(faces_gpu,psi_gpu,q_gpu,q_aux_gpu,fl_gpu)                                                      &
   !$acc& firstprivate(d,di,dj,dk,ni,nj,nk,ngc,nd,lo,hi,blocks_number,gamma,ch,is_characteristic,weno_zeps,weno_sigma, &
   !$acc& with_mu,threshold)
   !$omp OMPLOOP collapse(4) DEVICEPTR(faces_gpu,psi_gpu,q_gpu,q_aux_gpu,fl_gpu)                &
   !$omp& firstprivate(d,di,dj,dk,ni,nj,nk,ngc,nd,lo,hi,blocks_number,gamma,ch,is_characteristic,weno_zeps,weno_sigma, &
   !$omp& with_mu,threshold)
   do k=1-dk, nk
   do j=1-dj, nj
   do i=1-di, ni
   do b=1, blocks_number
      if (is_central_face_dev(di=di, dj=dj, dk=dk, nd=nd, lo=lo, hi=hi, ngc=ngc, b=b, i=i, j=j, k=k, threshold=threshold, &
                              faces_gpu=faces_gpu, psi_gpu=psi_gpu)) cycle
      call FACE_FLUX_STORE(d=d, di=di, dj=dj, dk=dk, ngc=ngc, b=b, i=i, j=j, k=k, gamma=gamma, ch=ch,                      &
                           is_characteristic=is_characteristic, with_mu=with_mu, weno_zeps=weno_zeps, weno_sigma=weno_sigma, &
                           q_gpu=q_gpu, q_aux_gpu=q_aux_gpu, fl_gpu=fl_gpu)
   enddo
   enddo
   enddo
   enddo
