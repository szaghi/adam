   ! Body of the FLUME CPU routine `compute_face_fluxes_hybrid` for ONE WENO stencil width, S a named constant
   ! (the Euler module only, `CPU_FACE_HYBRID`; issue #186, 2.2): skips the faces that `overwrite_central_fluxes`
   ! writes afterwards, using the shared `is_central_face` predicate.
   integer(I4P),      intent(in)    :: d                                     !< Direction, 1=x, 2=y, 3=z.
   integer(I4P),      intent(in)    :: di, dj, dk                            !< Unit step along `d`.
   integer(I4P),      intent(in)    :: ni, nj, nk, ngc                       !< Grid dimensions.
   integer(I4P),      intent(in)    :: blocks_number                         !< Actual blocks number.
   real(R8P),         intent(in)    :: gamma                                 !< Specific heats ratio.
   real(R8P),         intent(in)    :: ch                                    !< GLM cleaning speed (models with GLM only).
   logical,           intent(in)    :: is_characteristic                     !< Characteristic (or conservative) variables.
   type(weno_object), intent(in)    :: weno                                  !< WENO coefficients.
   real(R8P),         intent(in)    :: threshold                             !< Hybrid sensor threshold.
   integer(I4P),      intent(in)    :: faces(1:,1:)                          !< Block faces not to read across [nb, 6].
   real(R8P),         intent(in)    :: psi(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Hybrid sensor [1, ...].
   real(R8P),         intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)         !< Conservative variables.
   real(R8P),         intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Auxiliary variables.
   real(R8P),         intent(inout) :: fl(1:,1-di:,1-dj:,1-dk:,1:)           !< Face fluxes of direction `d`.
   real(R8P)                        :: qs(NV_K,1-S:S)                        !< Stencil conservative variables.
   real(R8P)                        :: qas(NV_AUX_K,1-S:S)                   !< Stencil auxiliary variables.
   real(R8P)                        :: fsplit(2,1-S:S-1,NV_K)                !< Split fields.
   real(R8P)                        :: er(NV_K,NV_K)                         !< Right eigenvectors.
   real(R8P)                        :: mu(NV_K)                              !< Magnitude of each split field (WENO descaler).
   logical                          :: with_mu                               !< Descaler wanted (weno%sigma /= 0).
   real(R8P)                        :: rmu                                   !< WENO weights ratio of one field.
   real(R8P)                        :: vp(1-S:S), vm(1-S:S)                  !< Stencil of one field, left and right bias.
   real(R8P)                        :: vr(2,NV_K)                            !< Reconstructed split fields.
   integer(I4P)                     :: nd, lo, hi                            !< Cells along `d`, face-flag indexes.
   integer(I4P)                     :: b, i, j, k, m, f                      !< Counters.

   vp(S) = 0._R8P ; vm(1-S) = 0._R8P ! not read by the kernel (SETH's stencil convention)
   with_mu = weno%sigma /= 0._R8P
   nd = ni * di + nj * dj + nk * dk ; lo = 2_I4P * d - 1_I4P ; hi = 2_I4P * d
   !$omp parallel do collapse(4) default(firstprivate) shared(weno, faces, psi, q, q_aux, fl)
   do b=1, blocks_number
      do k=1-dk, nk
         do j=1-dj, nj
            do i=1-di, ni
               if (is_central_face(di=di, dj=dj, dk=dk, nd=nd, lo=lo, hi=hi, ngc=ngc, b=b, i=i, j=j, k=k, &
                                   threshold=threshold, faces=faces, psi=psi)) cycle
               do m=1-S, S
                  qs(:,m)  = q(1:NV_K,i+m*di,j+m*dj,k+m*dk,b)
                  qas(:,m) = q_aux(1:NV_AUX_K,i+m*di,j+m*dj,k+m*dk,b)
               enddo
               call face_split_fluxes(gamma=gamma, ch=ch, d=d, S=S, is_characteristic=is_characteristic, &
                                      with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
               do f=1, NV_K
                  do m=1-S, S-1
                     vp(m)   = fsplit(2,m,f)
                     vm(m+1) = fsplit(1,m,f)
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
