   ! Per-face device body of the 6-point TENO-6 flux-splitting kernels (`S = 3`, cells `-2..3`, issue #186, 2.3):
   ! included by hydrodynamic Euler FNL kernel modules (`FNL_FACE_TENO6`).
   integer(I4P), intent(in)  :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)  :: ngc                                     !< Ghost cells.
   integer(I4P), intent(in)  :: b, i, j, k                              !< Block and face.
   real(R8P),    intent(in)  :: gamma                                   !< Specific heats ratio / EOS parameter.
   real(R8P),    intent(in)  :: ch                                      !< GLM cleaning speed (unused on Euler).
   logical,      intent(in)  :: is_characteristic                       !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                                 !< Descaler wanted (weno_sigma /= 0).
   real(R8P),    intent(in)  :: weno_zeps                               !< WENO regulariser dummy.
   real(R8P),    intent(in)  :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)  :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(out) :: flux(NV_K)                              !< Face flux.
   real(R8P)                 :: qs(NV_K,-2:3)                           !< Stencil conservative variables.
   real(R8P)                 :: qas(NV_AUX_K,-2:3)                      !< Stencil auxiliary variables.
   real(R8P)                 :: fsplit(2,-2:3,NV_K)                     !< Six-point split fields (`2`: `f+`, `1`: `f-`).
   real(R8P)                 :: er(NV_K,NV_K)                           !< Right eigenvectors.
   real(R8P)                 :: mu(NV_K)                                !< Magnitude of each split field.
   real(R8P)                 :: rmu                                     !< Inverse descaler of one field.
   real(R8P)                 :: vp(-2:3), vm(-2:3)                      !< Six-point stencil of one field.
   real(R8P)                 :: vr(2,NV_K)                              !< Reconstructed split fields.
   integer(I4P)              :: m, f, w                                 !< Counters.
   !$acc routine seq
   !$omp declare target

   do m=-2, 3
      do w=1, NV_K
         qs(w,m) = q_gpu(b,i+m*di,j+m*dj,k+m*dk,w)
      enddo
      do w=1, NV_AUX_K
         qas(w,m) = q_aux_gpu(b,i+m*di,j+m*dj,k+m*dk,w)
      enddo
   enddo
   call face_split_fluxes_6(gamma=gamma, ch=ch, d=d, is_characteristic=is_characteristic, with_mu=with_mu, qs=qs, &
                            qas=qas, fsplit=fsplit, er=er, mu=mu)
   do f=1, NV_K
      do m=-2, 3
         vm(m) = fsplit(1,m,f)
         vp(m) = fsplit(2,m,f)
      enddo
      rmu = 1._R8P
      if (with_mu) rmu = weno_sigma / mu(f) + (1._R8P - weno_sigma)
      call weno_width(vp=vp, vm=vm, eps=weno_zeps, rmu=rmu, rp=vr(2,f), rm=vr(1,f))
   enddo
   call compute_face_flux_back_projection(is_characteristic=is_characteristic, er=er, vr=vr, flux=flux)
