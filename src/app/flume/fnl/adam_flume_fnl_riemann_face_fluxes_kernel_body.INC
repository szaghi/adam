   ! Body of the FNL face-flux kernel `compute_riemann_face_fluxes_s<N>_dev` of the scheme `weno-riemann`, one source
   ! for every stencil width: included by the kernels of `adam_flume_fnl_riemann_face_kernels_agnostic.INC` after their
   ! `#define` of `RIEMANN_FACE_STORE`, the device routine of that width holding the per-face work
   ! (`adam_flume_fnl_riemann_face_point_body.INC`; issue #175, the AMD step). The kernel owns no array: a launch maps
   ! the three device arrays, `cc` and the launch-uniform scalars, nothing per thread (LCOMPILER-3473).
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   integer(I4P), intent(in)    :: weno_kind                               !< WENO/TENO `kernel_id` (`1..7`).
   integer(I4P), intent(in)    :: solver                                  !< Riemann solver id (`RIEMANN_SOLVER_*`).
   real(R8P),    intent(in)    :: gamma                                   !< Specific heats ratio.
   real(R8P),    intent(in)    :: ch                                      !< GLM cleaning speed (models with GLM only).
   logical,      intent(in)    :: is_characteristic                       !< Characteristic (or primitive) variables.
   real(R8P),    intent(in)    :: weno_zeps                               !< WENO parameter avoiding division by zero.
   real(R8P),    intent(in)    :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   real(R8P),    intent(in)    :: cc(3)                                   !< Correction coefficients.
   real(R8P),    intent(in)    :: tau                                     !< Sensor threshold.
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(inout) :: fl_gpu(1:,1-di:,1-dj:,1-dk:,1:)         !< Face fluxes of direction `d`.
   integer(I4P), intent(out)   :: fallbacks                               !< Faces whose Riemann solver fell back.
   logical                     :: with_mu                                 !< Descaler wanted (weno_sigma /= 0).
   logical                     :: fallback                                !< Private Riemann solver fallback flag.
   integer(I4P)                :: b, i, j, k                              !< Counters.

   fallbacks = 0_I4P
   with_mu = weno_sigma /= 0._R8P
#ifdef FNL_RIEMANN_FALLBACKS
   ! the kernel modules whose solver can fall back (HLLD) define FNL_RIEMANN_FALLBACKS: only they carry the reduction
   ! (issue #175, step 2.5); for every other solver the count stays 0 without a reduction
   !$acc parallel loop independent gang vector collapse(4) reduction(+:fallbacks)                                 &
   !$acc& DEVICEVAR(q_gpu,q_aux_gpu,fl_gpu)                                                                        &
   !$acc& firstprivate(d,di,dj,dk,ni,nj,nk,ngc,blocks_number,weno_kind,solver,gamma,ch,is_characteristic,weno_zeps, &
   !$acc& weno_sigma,with_mu,cc,tau) private(fallback)
   !$omp OMPLOOP collapse(4) reduction(+:fallbacks) &
   !$omp& map(to:cc) &
   !$omp& DEVICEPTR(q_gpu,q_aux_gpu,fl_gpu)                                  &
   !$omp& firstprivate(d,di,dj,dk,ni,nj,nk,ngc,blocks_number,weno_kind,solver,gamma,ch,is_characteristic,weno_zeps, &
   !$omp& weno_sigma,with_mu,tau) private(fallback)
#else
   !$acc parallel loop independent gang vector collapse(4)                                                        &
   !$acc& DEVICEVAR(q_gpu,q_aux_gpu,fl_gpu)                                                                        &
   !$acc& firstprivate(d,di,dj,dk,ni,nj,nk,ngc,blocks_number,weno_kind,solver,gamma,ch,is_characteristic,weno_zeps, &
   !$acc& weno_sigma,with_mu,cc,tau) private(fallback)
   !$omp OMPLOOP collapse(4) &
   !$omp& map(to:cc) &
   !$omp& DEVICEPTR(q_gpu,q_aux_gpu,fl_gpu)                                  &
   !$omp& firstprivate(d,di,dj,dk,ni,nj,nk,ngc,blocks_number,weno_kind,solver,gamma,ch,is_characteristic,weno_zeps, &
   !$omp& weno_sigma,with_mu,tau) private(fallback)
#endif
   do k=1-dk, nk
   do j=1-dj, nj
   do i=1-di, ni
   do b=1, blocks_number
      call RIEMANN_FACE_STORE(d=d, di=di, dj=dj, dk=dk, ngc=ngc, b=b, i=i, j=j, k=k, weno_kind=weno_kind, solver=solver, &
                              gamma=gamma, ch=ch, is_characteristic=is_characteristic, with_mu=with_mu,                  &
                              weno_zeps=weno_zeps, weno_sigma=weno_sigma, cc=cc, tau=tau, q_gpu=q_gpu,                   &
                              q_aux_gpu=q_aux_gpu, fl_gpu=fl_gpu, fallback=fallback)
#ifdef FNL_RIEMANN_FALLBACKS
      if (fallback) fallbacks = fallbacks + 1_I4P
#endif
   enddo
   enddo
   enddo
   enddo
