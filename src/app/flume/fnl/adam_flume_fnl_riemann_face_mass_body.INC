   ! `RIEMANN_FACE_MASS`: the mass component of the corrected face flux of `RIEMANN_FACE_POINT`, for the gravity edge
   ! correction; the flux vector is a local of this device routine (issue #175, the AMD step).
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
   integer(I4P), intent(in)  :: ir                                      !< Index of the density (mass) variable.
   real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)  :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P)                 :: fm                                      !< Mass flux of the face.
   real(R8P)                 :: fl(NV_K)                                !< Corrected face flux.
   logical                   :: fallback                                !< Riemann solver fallback flag (not counted here).
   !$acc routine seq
   !$omp declare target

   call RIEMANN_FACE_POINT(d=d, di=di, dj=dj, dk=dk, ngc=ngc, b=b, i=i, j=j, k=k, weno_kind=weno_kind, solver=solver, &
                           gamma=gamma, ch=ch, is_characteristic=is_characteristic, with_mu=with_mu,                  &
                           weno_zeps=weno_zeps, weno_sigma=weno_sigma, cc=cc, tau=tau, q_gpu=q_gpu,                   &
                           q_aux_gpu=q_aux_gpu, fl=fl, fallback=fallback)
   fm = fl(ir)
