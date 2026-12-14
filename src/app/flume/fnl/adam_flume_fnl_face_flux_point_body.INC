   ! Per-face body of the flux-splitting face kernels, `FACE_FLUX_POINT` (one instance per stencil width, S a named
   ! constant, `weno_width` SETH's kernel of that width; issue #175, the AMD step): the stencil, the split fields, the
   ! reconstruction and the back-projection of face `(i,j,k)` of block `b` along `d` are locals of a device routine. A
   ! `private` array of a target region is mapped to and from the host at every launch by flang (LCOMPILER-3473), a local
   ! of a device routine costs nothing on any compiler, and with the device link inlining the routine the constant bounds
   ! let the compiler keep the arrays in registers. The kernels call it through `FACE_FLUX_STORE` (the face fluxes) and
   ! `FACE_FLUX_MASS` (the gravity edge correction).
   integer(I4P), intent(in)  :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)  :: ngc                                     !< Ghost cells.
   integer(I4P), intent(in)  :: b, i, j, k                              !< Block and face.
   real(R8P),    intent(in)  :: gamma                                   !< Specific heats ratio.
   real(R8P),    intent(in)  :: ch                                      !< GLM cleaning speed (models with GLM only).
   logical,      intent(in)  :: is_characteristic                       !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                                 !< Descaler wanted (weno_sigma /= 0).
   real(R8P),    intent(in)  :: weno_zeps                               !< WENO parameter avoiding division by zero.
   real(R8P),    intent(in)  :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)  :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(out) :: flux(NV_K)                              !< Face flux.
   real(R8P)                 :: qs(NV_K,1-S:S)                          !< Stencil conservative variables.
   real(R8P)                 :: qas(NV_AUX_K,1-S:S)                     !< Stencil auxiliary variables.
   real(R8P)                 :: fsplit(2,1-S:S-1,NV_K)                  !< Split fields.
   real(R8P)                 :: er(NV_K,NV_K)                           !< Right eigenvectors.
   real(R8P)                 :: mu(NV_K)                                !< Magnitude of each split field.
   real(R8P)                 :: rmu                                     !< WENO weights ratio of one field.
   real(R8P)                 :: vp(1-S:S), vm(1-S:S)                    !< Stencil of one field, left and right bias.
   real(R8P)                 :: vr(2,NV_K)                              !< Reconstructed split fields.
   integer(I4P)              :: m, f, w                                 !< Counters.
   !$acc routine seq
   !$omp declare target

   do m=1-S, S
      do w=1, NV_K
         qs(w,m) = q_gpu(b,i+m*di,j+m*dj,k+m*dk,w)
      enddo
      do w=1, NV_AUX_K
         qas(w,m) = q_aux_gpu(b,i+m*di,j+m*dj,k+m*dk,w)
      enddo
   enddo
   call face_split_fluxes(gamma=gamma, ch=ch, d=d, S=S, is_characteristic=is_characteristic, with_mu=with_mu, qs=qs, qas=qas, &
                          fsplit=fsplit, er=er, mu=mu)
   do f=1, NV_K
      do m=1-S, S-1
         vm(m+1) = fsplit(1,m,f)
         vp(m)   = fsplit(2,m,f)
      enddo
      rmu = 1._R8P
      if (with_mu) rmu = weno_sigma / mu(f) + (1._R8P - weno_sigma)
      call weno_width(vp=vp, vm=vm, eps=weno_zeps, rmu=rmu, rp=vr(2,f), rm=vr(1,f))
   enddo
   call compute_face_flux_back_projection(is_characteristic=is_characteristic, er=er, vr=vr, flux=flux)
