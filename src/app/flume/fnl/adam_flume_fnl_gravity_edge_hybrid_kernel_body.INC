   ! Body of the FNL hybrid gravity edge-correction kernel (`FNL_FACE_HYBRID`, issue #186, 2.2), included after the
   ! `#define` of `FACE_FLUX_MASS`: uses `central_face_mass_flux_dev` on central edge faces `fd = -1, nd + 1` (where
   ! `is_central_face_dev` holds) and `FACE_FLUX_MASS` otherwise.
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
   integer(I4P), intent(in)    :: ir                                      !< Index of the density (mass) variable.
   real(R8P),    intent(in)    :: gd                                      !< Gravity along `d`.
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(inout) :: gc_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)      !< Gravity energy correction [..., 1].
   logical                     :: with_mu                                 !< Descaler wanted (weno_sigma /= 0).
   real(R8P)                   :: fm                                      !< Private mass flux of the face.
   integer(I4P)                :: nd, n1, n2, lo, hi                      !< Cells along `d` and across it, face-flag indexes.
   integer(I4P)                :: fd, cd                                  !< Private face and cell index along `d`.
   integer(I4P)                :: b, i, j, k, t1, t2, side                !< Counters.

   nd = di * ni + dj * nj + dk * nk ; lo = 2_I4P * d - 1_I4P ; hi = 2_I4P * d
   n1 = merge(nj, ni, di == 1_I4P)
   n2 = merge(nj, nk, dk == 1_I4P)
   with_mu = weno_sigma /= 0._R8P
   !$acc parallel loop independent gang vector collapse(3)                                                         &
   !$acc& DEVICEVAR(faces_gpu,psi_gpu,q_gpu,q_aux_gpu,gc_gpu)                                                      &
   !$acc& firstprivate(d,di,dj,dk,ngc,nd,n1,n2,lo,hi,blocks_number,gamma,ch,is_characteristic,weno_zeps,           &
   !$acc& weno_sigma,with_mu,threshold,ir,gd) private(fm,fd,cd,i,j,k)
   !$omp OMPLOOP collapse(3) DEVICEPTR(faces_gpu,psi_gpu,q_gpu,q_aux_gpu,gc_gpu)                                   &
   !$omp& firstprivate(d,di,dj,dk,ngc,nd,n1,n2,lo,hi,blocks_number,gamma,ch,is_characteristic,weno_zeps,           &
   !$omp& weno_sigma,with_mu,threshold,ir,gd) private(fm,fd,cd,i,j,k)
   do t2=1, n2
   do t1=1, n1
   do b=1, blocks_number
      !$acc loop seq
      do side=1, 2
         fd = nd + 1_I4P
         cd = nd
         if (side == 1) then
            fd = -1_I4P
            cd = 1_I4P
         endif
         i = di * fd + (1 - di) * t1
         j = dj * fd + di * t1 + dk * t2
         k = dk * fd + (1 - dk) * t2
         if (is_central_face_dev(di=di, dj=dj, dk=dk, nd=nd, lo=lo, hi=hi, ngc=ngc, b=b, i=i, j=j, k=k,            &
                                 threshold=threshold, faces_gpu=faces_gpu, psi_gpu=psi_gpu)) then
            fm = central_face_mass_flux_dev(d=d, di=di, dj=dj, dk=dk, ngc=ngc, b=b, i=i, j=j, k=k, gamma=gamma,    &
                                            q_aux_gpu=q_aux_gpu)
         else
            fm = FACE_FLUX_MASS(d=d, di=di, dj=dj, dk=dk, ngc=ngc, b=b, i=i, j=j, k=k, gamma=gamma, ch=ch,         &
                                is_characteristic=is_characteristic, with_mu=with_mu, weno_zeps=weno_zeps,         &
                                weno_sigma=weno_sigma, ir=ir, q_gpu=q_gpu, q_aux_gpu=q_aux_gpu)
         endif
         i = di * cd + (1 - di) * t1
         j = dj * cd + di * t1 + dk * t2
         k = dk * cd + (1 - dk) * t2
         gc_gpu(b,i,j,k,1) = gc_gpu(b,i,j,k,1) - gd * fm / 24._R8P
      enddo
   enddo
   enddo
   enddo
