   ! Body of the FLUME CPU routine `compute_face_fluxes_hybrid_teno6` (`S = 3`, 6-point Lax-Friedrichs split `-2..3`,
   ! issue #186, 2.2 & 2.3): skips the central faces that `overwrite_central_fluxes` writes afterwards.
   integer(I4P),      intent(in)    :: d                                     !< Direction, 1=x, 2=y, 3=z.
   integer(I4P),      intent(in)    :: di, dj, dk                            !< Unit step along `d`.
   integer(I4P),      intent(in)    :: ni, nj, nk, ngc                       !< Grid dimensions.
   integer(I4P),      intent(in)    :: blocks_number                         !< Actual blocks number.
   real(R8P),         intent(in)    :: gamma                                 !< Specific heats ratio.
   real(R8P),         intent(in)    :: ch                                    !< GLM cleaning speed (unused on Euler).
   logical,           intent(in)    :: is_characteristic                     !< Characteristic (or conservative) variables.
   type(weno_object), intent(in)    :: weno                                  !< WENO/TENO configuration.
   real(R8P),         intent(in)    :: threshold                             !< Hybrid sensor threshold.
   integer(I4P),      intent(in)    :: faces(1:,1:)                          !< Block faces not to read across [nb, 6].
   real(R8P),         intent(in)    :: psi(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Hybrid sensor [1, ...].
   real(R8P),         intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)         !< Conservative variables.
   real(R8P),         intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Auxiliary variables.
   real(R8P),         intent(inout) :: fl(1:,1-di:,1-dj:,1-dk:,1:)           !< Face fluxes of direction `d`.
   real(R8P)                        :: qs(NV_K,-2:3)                         !< Stencil conservative variables.
   real(R8P)                        :: qas(NV_AUX_K,-2:3)                    !< Stencil auxiliary variables.
   real(R8P)                        :: fsplit(2,-2:3,NV_K)                   !< Six-point split fields (`2`: `f+`, `1`: `f-`).
   real(R8P)                        :: er(NV_K,NV_K)                         !< Right eigenvectors.
   real(R8P)                        :: mu(NV_K)                              !< Magnitude of each split field (descaler).
   logical                          :: with_mu                               !< Descaler wanted (weno%sigma /= 0).
   real(R8P)                        :: rmu                                   !< Inverse descaler of one field.
   real(R8P)                        :: vp(-2:3), vm(-2:3)                    !< Six-point stencil of one field.
   real(R8P)                        :: vr(2,NV_K)                            !< Reconstructed split fields.
   integer(I4P)                     :: nd, lo, hi                            !< Cells along `d`, face-flag indexes.
   integer(I4P)                     :: b, i, j, k, m, f                      !< Counters.

   with_mu = weno%sigma /= 0._R8P
   nd = ni * di + nj * dj + nk * dk ; lo = 2_I4P * d - 1_I4P ; hi = 2_I4P * d
   !$omp parallel do collapse(4) default(firstprivate) shared(weno, faces, psi, q, q_aux, fl)
   do b=1, blocks_number
      do k=1-dk, nk
         do j=1-dj, nj
            do i=1-di, ni
               if (is_central_face(di=di, dj=dj, dk=dk, nd=nd, lo=lo, hi=hi, ngc=ngc, b=b, i=i, j=j, k=k, &
                                   threshold=threshold, faces=faces, psi=psi)) cycle
               do m=-2, 3
                  qs(:,m)  = q(1:NV_K,i+m*di,j+m*dj,k+m*dk,b)
                  qas(:,m) = q_aux(1:NV_AUX_K,i+m*di,j+m*dj,k+m*dk,b)
               enddo
               call face_split_fluxes_6(gamma=gamma, ch=ch, d=d, is_characteristic=is_characteristic, &
                                        with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
               do f=1, NV_K
                  do m=-2, 3
                     vp(m) = fsplit(2,m,f)
                     vm(m) = fsplit(1,m,f)
                  enddo
                  rmu = 1._R8P
                  if (with_mu) rmu = weno%sigma / mu(f) + (1._R8P - weno%sigma)
                  call weno_width(vp=vp, vm=vm, eps=weno%eps, rmu=rmu, rp=vr(2,f), rm=vr(1,f))
               enddo
               call compute_face_flux_back_projection(is_characteristic=is_characteristic, er=er, vr=vr, &
                                                      flux=fl(1:NV_K,i,j,k,b))
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
