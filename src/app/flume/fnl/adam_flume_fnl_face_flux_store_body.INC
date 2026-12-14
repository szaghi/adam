   ! `FACE_FLUX_STORE`: the face flux of `FACE_FLUX_POINT` written into the face array; the flux vector is a local of this
   ! device routine, not a `private` array of the kernel (issue #175, the AMD step).
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ngc                                     !< Ghost cells.
   integer(I4P), intent(in)    :: b, i, j, k                              !< Block and face.
   real(R8P),    intent(in)    :: gamma                                   !< Specific heats ratio.
   real(R8P),    intent(in)    :: ch                                      !< GLM cleaning speed (models with GLM only).
   logical,      intent(in)    :: is_characteristic                       !< Characteristic (or conservative) variables.
   logical,      intent(in)    :: with_mu                                 !< Descaler wanted (weno_sigma /= 0).
   real(R8P),    intent(in)    :: weno_zeps                               !< WENO parameter avoiding division by zero.
   real(R8P),    intent(in)    :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(inout) :: fl_gpu(1:,1-di:,1-dj:,1-dk:,1:)         !< Face fluxes of direction `d`.
   real(R8P)                   :: flux(NV_K)                              !< Face flux.
   integer(I4P)                :: w                                       !< Counter.
   !$acc routine seq
   !$omp declare target

   call FACE_FLUX_POINT(d=d, di=di, dj=dj, dk=dk, ngc=ngc, b=b, i=i, j=j, k=k, gamma=gamma, ch=ch,                      &
                        is_characteristic=is_characteristic, with_mu=with_mu, weno_zeps=weno_zeps, weno_sigma=weno_sigma, &
                        q_gpu=q_gpu, q_aux_gpu=q_aux_gpu, flux=flux)
   do w=1, NV_K
      fl_gpu(b,i,j,k,w) = flux(w)
   enddo
