   ! Per-face body of the `weno-riemann` face kernels, `RIEMANN_FACE_POINT` (one instance per stencil width, S a named
   ! constant, `weno_width` SETH's interpolation kernel of that width with the weights ratios; issue #175, the AMD step):
   ! the stencil, the interpolated fields, the face states, the Riemann flux and the correction of face `(i,j,k)` of
   ! block `b` along `d` are locals of a device routine, which no launch maps (LCOMPILER-3473). The kernels call it
   ! through `RIEMANN_FACE_STORE` (the face fluxes and the fallback flag) and `RIEMANN_FACE_MASS` (the gravity edge).
   integer(I4P), intent(in)  :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)  :: ngc                                     !< Ghost cells.
   integer(I4P), intent(in)  :: b, i, j, k                              !< Block and face.
   integer(I4P), intent(in)  :: weno_kind                               !< WENO/TENO `kernel_id` (`1..7`).
   integer(I4P), intent(in)  :: solver                                  !< Riemann solver id (`RIEMANN_SOLVER_*`).
   real(R8P),    intent(in)  :: gamma                                   !< Specific heats ratio.
   real(R8P),    intent(in)  :: ch                                      !< GLM cleaning speed (models with GLM only).
   logical,      intent(in)  :: is_characteristic                       !< Characteristic (or primitive) variables.
   logical,      intent(in)  :: with_mu                                 !< Descaler wanted (weno_sigma /= 0).
   real(R8P),    intent(in)  :: weno_zeps                               !< WENO parameter avoiding division by zero.
   real(R8P),    intent(in)  :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   real(R8P),    intent(in)  :: cc(3)                                   !< Correction coefficients.
   real(R8P),    intent(in)  :: tau                                     !< Sensor threshold.
   real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)  :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(out) :: fl(NV_K)                                !< Corrected face flux.
   logical,      intent(out) :: fallback                                !< Riemann solver fallback flag.
   integer(I4P), parameter   :: ML = min(1-S,-1), MH = max(S,2)         !< Gathered cells: stencil and correction cells -1 ... 2.
   real(R8P)                 :: qs(NV_K,ML:MH)                          !< Stencil conservative variables.
   real(R8P)                 :: qas(NV_AUX_K,ML:MH)                     !< Stencil auxiliary variables.
   real(R8P)                 :: fint(2,1-S:S-1,NV_K)                    !< Fields to interpolate.
   real(R8P)                 :: er(NV_K,NV_K)                           !< Right eigenvectors.
   real(R8P)                 :: mu(NV_K)                                !< Magnitude of each field.
   real(R8P)                 :: rmu                                     !< WENO weights ratio of one field.
   real(R8P)                 :: vp(1-S:S), vm(1-S:S)                    !< Stencil of one field, left and right bias.
   real(R8P)                 :: wr(2)                                   !< WENO weights ratio of one field.
   real(R8P)                 :: vr(2,NV_K)                              !< Interpolated fields.
   real(R8P)                 :: qL(NV_K), qR(NV_K)                      !< Face states.
   real(R8P)                 :: fr(NV_K)                                !< Riemann flux.
   real(R8P)                 :: fc(NV_K,-1:2)                           !< Physical fluxes of cells -1 ... 2.
   real(R8P)                 :: wmin                                    !< Minimum WENO weights ratio.
   real(R8P)                 :: sensor                                  !< Correction switch.
   integer(I4P)              :: m, f, w                                 !< Counters.
   !$acc routine seq
   !$omp declare target

   do m=ML, MH
      do w=1, NV_K
         qs(w,m) = q_gpu(b,i+m*di,j+m*dj,k+m*dk,w)
      enddo
      do w=1, NV_AUX_K
         qas(w,m) = q_aux_gpu(b,i+m*di,j+m*dj,k+m*dk,w)
      enddo
   enddo
   call face_interpolation_fields(gamma=gamma, ch=ch, d=d, S=S, is_characteristic=is_characteristic, with_mu=with_mu, &
                                  qs=qs(:,1-S:S), qas=qas(:,1-S:S), fint=fint, er=er, mu=mu)
   wmin = 1._R8P
   do f=1, NV_K
      do m=1-S, S-1
         vm(m+1) = fint(1,m,f)
         vp(m)   = fint(2,m,f)
      enddo
      vp(S)   = fint(1,S-1,f)
      vm(1-S) = fint(2,1-S,f)
      rmu = 1._R8P
      if (with_mu) rmu = weno_sigma / mu(f) + (1._R8P - weno_sigma)
#ifdef RIEMANN_S3_TENO
      select case(weno_kind)
      case(6_I4P)
         call weno_teno5_interp_wr(vp=vp, vm=vm, eps=weno_zeps, rmu=rmu, rp=vr(2,f), rm=vr(1,f), wrp=wr(2), wrm=wr(1))
      case(7_I4P)
         call weno_teno6_interp_wr(vp=vp, vm=vm, eps=weno_zeps, rmu=rmu, rp=vr(2,f), rm=vr(1,f), wrp=wr(2), wrm=wr(1))
      case default
         call weno_width(vp=vp, vm=vm, eps=weno_zeps, rmu=rmu, rp=vr(2,f), rm=vr(1,f), wrp=wr(2), wrm=wr(1))
      endselect
#else
      call weno_width(vp=vp, vm=vm, eps=weno_zeps, rmu=rmu, rp=vr(2,f), rm=vr(1,f), wrp=wr(2), wrm=wr(1))
#endif
      wmin = min(wmin, wr(1), wr(2))
   enddo
   call face_states(gamma=gamma, ch=ch, is_characteristic=is_characteristic, er=er, vr=vr, q0=qs(:,0), q1=qs(:,1), &
                    qL=qL, qR=qR)
#ifdef RIEMANN_HLLC_LOWMACH
   call riemann_flux_hllc(solver=solver, gamma=gamma, d=d, qL=qL, qR=qR, f=fr, fallback=fallback)
#else
   call riemann_flux(gamma=gamma, ch=ch, d=d, qL=qL, qR=qR, f=fr, fallback=fallback)
#endif
   do m=-1, 2
      call cell_flux(gamma=gamma, ch=ch, d=d, q=qs(:,m), qa=qas(:,m), f=fc(:,m))
   enddo
   sensor = 0._R8P
   if (wmin >= tau) sensor = 1._R8P
   do w=1, NV_K
      fl(w) = fr(w) + sensor * (cc(1) * fr(w) + cc(2) * (fc(w,0) + fc(w,1)) + cc(3) * (fc(w,-1) + fc(w,2)) - fr(w))
   enddo
