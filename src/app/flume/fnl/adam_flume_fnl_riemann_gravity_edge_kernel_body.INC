   ! Body of the FNL gravity edge-correction kernel `add_gravity_edge_correction_s<N>_dev` of the scheme `weno-riemann`,
   ! one source for every stencil width: included by the kernels of `adam_flume_fnl_riemann_face_kernels_agnostic.INC`
   ! after their `#define` of `RIEMANN_FACE_MASS`, the device routine of that width returning the corrected mass flux of
   ! a face (issue #175, the AMD step; the kernel owns no array).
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
   integer(I4P), intent(in)    :: ir                                      !< Index of the density (mass) variable.
   real(R8P),    intent(in)    :: gd                                      !< Gravity along `d`.
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(inout) :: gc_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)      !< Gravity energy correction [..., 1].
   logical                     :: with_mu                                 !< Descaler wanted (weno_sigma /= 0).
   real(R8P)                   :: fm                                      !< Private mass flux of the face.
   integer(I4P)                :: nd, n1, n2                              !< Cells along `d` and across it.
   integer(I4P)                :: fd, cd                                  !< Private face and cell index along `d`.
   integer(I4P)                :: b, i, j, k, t1, t2, side                !< Counters.

   nd = di * ni + dj * nj + dk * nk
   n1 = merge(nj, ni, di == 1_I4P)
   n2 = merge(nj, nk, dk == 1_I4P)
   with_mu = weno_sigma /= 0._R8P
   !$acc parallel loop independent gang vector collapse(3)                                                        &
   !$acc& DEVICEVAR(q_gpu,q_aux_gpu,gc_gpu)                                                                        &
   !$acc& firstprivate(d,di,dj,dk,ngc,nd,n1,n2,blocks_number,weno_kind,solver,gamma,ch,is_characteristic,weno_zeps, &
   !$acc& weno_sigma,with_mu,cc,tau,ir,gd) private(fm,fd,cd,i,j,k)
   !$omp OMPLOOP collapse(3) DEVICEPTR(q_gpu,q_aux_gpu,gc_gpu)                                  &
   !$omp& map(to:cc) &
   !$omp& firstprivate(d,di,dj,dk,ngc,nd,n1,n2,blocks_number,weno_kind,solver,gamma,ch,is_characteristic,weno_zeps, &
   !$omp& weno_sigma,with_mu,tau,ir,gd) private(fm,fd,cd,i,j,k)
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
         fm = RIEMANN_FACE_MASS(d=d, di=di, dj=dj, dk=dk, ngc=ngc, b=b, i=i, j=j, k=k, weno_kind=weno_kind, solver=solver,       &
                                gamma=gamma, ch=ch, is_characteristic=is_characteristic, with_mu=with_mu, weno_zeps=weno_zeps,   &
                                weno_sigma=weno_sigma, cc=cc, tau=tau, ir=ir, q_gpu=q_gpu, q_aux_gpu=q_aux_gpu)
         i = di * cd + (1 - di) * t1
         j = dj * cd + di * t1 + dk * t2
         k = dk * cd + (1 - dk) * t2
         gc_gpu(b,i,j,k,1) = gc_gpu(b,i,j,k,1) - gd * fm / 24._R8P
      enddo
   enddo
   enddo
   enddo
