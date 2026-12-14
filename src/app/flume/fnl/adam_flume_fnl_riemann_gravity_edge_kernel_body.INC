   ! Body of the FNL gravity edge-correction kernel `add_gravity_edge_correction_s<N>_dev` of the scheme `weno-riemann`,
   ! one source for every stencil width: included by the kernels of `adam_flume_fnl_riemann_face_kernels_agnostic.INC`,
   ! after their declaration of `S` and their `use` of SETH's WENO-JS interpolation kernel of that width with the
   ! weights ratios as `weno_width` (issue #139, S3b). `S` is not in the data clauses: a named constant cannot be, and a
   ! scalar is firstprivate by default in an OpenACC parallel and in an OpenMP target region.
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   real(R8P),    intent(in)    :: gamma                                   !< Specific heats ratio.
   real(R8P),    intent(in)    :: ch                                      !< GLM cleaning speed (models with GLM only).
   logical,      intent(in)    :: is_characteristic                       !< Characteristic (or primitive) variables.
   real(R8P),    intent(in)    :: weno_zeps                               !< WENO parameter avoiding division by zero.
   real(R8P),    intent(in)    :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   real(R8P),    intent(in)    :: cc(3)                                   !< Correction coefficients.
   real(R8P),    intent(in)    :: tau                                     !< Sensor threshold.
   integer(I4P), intent(in)    :: ir                                      !< Index of the density (mass) variable.
   real(R8P),    intent(in)    :: gd                                      !< Gravity along `d`.
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(inout) :: gc_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)      !< Gravity energy correction [..., 1].
   integer(I4P), parameter     :: ML = min(1-S,-1), MH = max(S,2) !< Gathered cells: stencil and correction cells -1 ... 2.
   real(R8P)                   :: qs(NV_K,ML:MH)                          !< Private stencil conservative variables.
   real(R8P)                   :: qas(NV_AUX_K,ML:MH)                     !< Private stencil auxiliary variables.
   real(R8P)                   :: fint(2,1-S:S-1,NV_K)                    !< Private fields to interpolate.
   real(R8P)                   :: er(NV_K,NV_K)                           !< Private right eigenvectors.
   real(R8P)                   :: mu(NV_K)                                !< Private magnitude of each field.
   logical                     :: with_mu                                 !< Descaler wanted (weno_sigma /= 0).
   real(R8P)                   :: rmu                                     !< Private WENO weights ratio of one field.
   real(R8P)                   :: vp(1-S:S), vm(1-S:S)!< Private stencil of one field, left and right bias.
   real(R8P)                   :: wr(2)                                   !< Private WENO weights ratio of one field.
   real(R8P)                   :: vr(2,NV_K)                              !< Private interpolated fields.
   real(R8P)                   :: qL(NV_K), qR(NV_K)                      !< Private face states.
   real(R8P)                   :: fr(NV_K)                                !< Private Riemann flux.
   real(R8P)                   :: fc(NV_K,-1:2)                           !< Private physical fluxes of cells -1 ... 2.
   real(R8P)                   :: wmin                                    !< Private minimum WENO weights ratio.
   real(R8P)                   :: sensor                                  !< Private correction switch.
   real(R8P)                   :: fm                                      !< Private mass flux of the face.
   logical                     :: fallback                                !< Private Riemann solver fallback flag.
   integer(I4P)                :: nd, n1, n2                              !< Cells along `d` and across it.
   integer(I4P)                :: fd, cd                                  !< Private face and cell index along `d`.
   integer(I4P)                :: b, i, j, k, m, f, w, t1, t2, side       !< Counters.

   nd = di * ni + dj * nj + dk * nk
   n1 = merge(nj, ni, di == 1_I4P)
   n2 = merge(nj, nk, dk == 1_I4P)
   with_mu = weno_sigma /= 0._R8P
   !$acc parallel loop independent gang vector collapse(3)                                                        &
   !$acc& DEVICEVAR(q_gpu,q_aux_gpu,gc_gpu)                                                                        &
   !$acc& firstprivate(d,di,dj,dk,nd,n1,n2,blocks_number,gamma,ch,is_characteristic,weno_zeps,weno_sigma,with_mu,cc,tau, &
   !$acc& ir,gd) private(rmu,qs,qas,fint,er,mu,vp,vm,wr,vr,qL,qR,fr,fc,wmin,sensor,fm,fallback,fd,cd,i,j,k)
   !$omp OMPLOOP collapse(3) DEVICEPTR(q_gpu,q_aux_gpu,gc_gpu)                                  &
   !$omp& map(to:cc) &
   !$omp& firstprivate(d,di,dj,dk,nd,n1,n2,blocks_number,gamma,ch,is_characteristic,weno_zeps,weno_sigma,with_mu,tau,ir,gd) &
   !$omp& private(rmu,qs,qas,fint,er,mu,vp,vm,wr,vr,qL,qR,fr,fc,wmin,sensor,fm,fallback,fd,cd,i,j,k)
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
         !$acc loop seq
         do m=ML, MH
            !$acc loop seq
            do w=1, NV_K
               qs(w,m) = q_gpu(b,i+m*di,j+m*dj,k+m*dk,w)
            enddo
            !$acc loop seq
            do w=1, NV_AUX_K
               qas(w,m) = q_aux_gpu(b,i+m*di,j+m*dj,k+m*dk,w)
            enddo
         enddo
         call face_interpolation_fields(gamma=gamma, ch=ch, d=d, S=S, is_characteristic=is_characteristic, with_mu=with_mu, &
                                        qs=qs(:,1-S:S), qas=qas(:,1-S:S), fint=fint, er=er, mu=mu)
         wmin = 1._R8P
         !$acc loop seq
         do f=1, NV_K
            !$acc loop seq
            do m=1-S, S-1
               vm(m+1) = fint(1,m,f)
               vp(m)   = fint(2,m,f)
            enddo
         rmu = 1._R8P
         if (with_mu) rmu = weno_sigma / mu(f) + (1._R8P - weno_sigma)
         call weno_width(vp=vp, vm=vm, eps=weno_zeps, rmu=rmu, &
                         rp=vr(2,f), rm=vr(1,f), wrp=wr(2), wrm=wr(1))
            wmin = min(wmin, wr(1), wr(2))
         enddo
         call face_states(gamma=gamma, ch=ch, is_characteristic=is_characteristic, er=er, vr=vr, q0=qs(:,0), &
                          q1=qs(:,1), qL=qL, qR=qR)
         call riemann_flux(gamma=gamma, ch=ch, d=d, qL=qL, qR=qR, f=fr, fallback=fallback)
         !$acc loop seq
         do m=-1, 2
            call cell_flux(gamma=gamma, ch=ch, d=d, q=qs(:,m), qa=qas(:,m), f=fc(:,m))
         enddo
         sensor = 0._R8P
         if (wmin >= tau) sensor = 1._R8P
         fm = fr(ir) + sensor * (cc(1) * fr(ir) + cc(2) * (fc(ir,0) + fc(ir,1)) + cc(3) * (fc(ir,-1) + fc(ir,2)) - fr(ir))
         i = di * cd + (1 - di) * t1
         j = dj * cd + di * t1 + dk * t2
         k = dk * cd + (1 - dk) * t2
         gc_gpu(b,i,j,k,1) = gc_gpu(b,i,j,k,1) - gd * fm / 24._R8P
      enddo
   enddo
   enddo
   enddo
