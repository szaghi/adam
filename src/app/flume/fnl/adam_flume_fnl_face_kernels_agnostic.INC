   ! Model-agnostic FNL face-flux kernels (flux splitting): included in the `contains` part of every per-model kernel
   ! module `adam_flume_fnl_<model>_kernels` (issue #41, section 4), which provides, by use association:
   ! `NV_K`, `NV_AUX_K` (the model's conservative and auxiliary variables numbers, compile-time constants that size
   ! every private array: no model branching and no maximum-model buffers in the kernels), the model's
   ! split adapter `face_split_fluxes(gamma, ch, ...)` (one argument list for every model: the GLM cleaning speed `ch` is
   ! ignored by the models without cleaning), and `compute_face_flux_back_projection`. The host selects the model's
   ! module by `select case`, outside the kernels.
   !
   ! One kernel per stencil width. Each public routine is a host dispatcher: it selects, by the WENO half-width S, a
   ! kernel compiled with S a named constant (`_s1_dev` ... `_s5_dev`, WENO-1 to WENO-9, S_MAX = 5). Every kernel
   ! compiles the same body (`adam_flume_fnl_face_fluxes_kernel_body.INC`, `adam_flume_fnl_gravity_edge_kernel_body.INC`)
   ! and calls SETH's WENO-JS kernel of its width (`seth_weno<2S-1>_js`, issue #139 S3b), whose coefficients are
   ! compile-time constants: no table crosses the kernel boundary. With S a
   ! constant the stencil loops have constant bounds, and the device link-time optimisation (-gpu=lto) inlines the
   ! device routines with that constant: on one A30 the face kernel is 33% (WENO-9) to 65% (WENO-3) faster than the
   ! generic one, 56 ms instead of 103 ms per launch at WENO-5 (src/tests/flume/speedup/profile-couette3d/README.md,
   ! "One face-flux kernel per stencil width").
   !
   ! Since issue #175 (the AMD step) the per-face work is a device routine per width, `face_flux_point_s<N>`
   ! (`adam_flume_fnl_face_flux_point_body.INC`), whose locals are the stencil and the reconstruction arrays: the
   ! kernels own no array, so a launch maps nothing per thread (flang maps a `private` array of a target region to and
   ! from the host at every launch, LCOMPILER-3473). The kernel bodies name the routines of their width through the
   ! macros `FACE_FLUX_STORE` (the face fluxes) and `FACE_FLUX_MASS` (the gravity edge correction), defined per width
   ! below.

   subroutine compute_face_fluxes_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, gamma, ch, is_characteristic,  &
                                      weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< Compute the WENO face fluxes of direction `d`: face `(i,j,k)` lies between cells `(i,j,k)` and
   !< `(i+di,j+dj,k+dk)`, so the face array starts at index 0 along `d`.
   !<
   !< Per face (device twin of the CPU `compute_face_fluxes`): gather the stencil `m = 1-S ... S` into constant-bound
   !< privates, project and split it, reconstruct every field (the private `v` is the packed stencil of the WENO
   !< primitive), back-project. Host dispatcher: the kernel of the width S (see the top of this file).
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   integer(I4P), intent(in)    :: S                                       !< WENO stencil half-width.
   real(R8P),    intent(in)    :: gamma                                   !< Specific heats ratio.
   real(R8P),    intent(in)    :: ch                                      !< GLM cleaning speed (models with GLM only).
   logical,      intent(in)    :: is_characteristic                       !< Characteristic (or conservative) variables.
   real(R8P),    intent(in)    :: weno_zeps                               !< WENO parameter avoiding division by zero.
   real(R8P),    intent(in)    :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(inout) :: fl_gpu(1:,1-di:,1-dj:,1-dk:,1:)         !< Face fluxes of direction `d`.

   select case(S)
   case(1) ; call compute_face_fluxes_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,                 &
                                             is_characteristic, weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   case(2) ; call compute_face_fluxes_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,                 &
                                             is_characteristic, weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   case(3) ; call compute_face_fluxes_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,                 &
                                             is_characteristic, weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   case(4) ; call compute_face_fluxes_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,                 &
                                             is_characteristic, weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   case(5) ; call compute_face_fluxes_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,                 &
                                             is_characteristic, weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
#ifdef FNL_FACE_TENO6
   case(6) ; call compute_face_fluxes_teno5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,              &
                                                is_characteristic, weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   case(7) ; call compute_face_fluxes_teno6_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,              &
                                                is_characteristic, weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
#endif
   case default ; error stop 'compute_face_fluxes_dev: unsupported WENO/TENO kernel_id for this model'
   endselect
   endsubroutine compute_face_fluxes_dev

   subroutine add_gravity_edge_correction_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, gamma, ch,             &
                                              is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu, q_aux_gpu,      &
                                              gc_gpu)
   !< Add the faces beyond the block to the gravity energy correction of direction `d` (issue #73, M7-G2a; device twin
   !< of the CPU `add_gravity_edge_correction`): cell 1 takes `-g_d F^rho / 24` of face -1, cell `n_d` that of face
   !< `n_d + 1`, each face computed as `compute_face_fluxes_dev` does (the same body, its mass component kept). Host
   !< dispatcher: the kernel of the width S (see the top of this file).
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   integer(I4P), intent(in)    :: S                                       !< WENO stencil half-width.
   real(R8P),    intent(in)    :: gamma                                   !< Specific heats ratio.
   real(R8P),    intent(in)    :: ch                                      !< GLM cleaning speed (models with GLM only).
   logical,      intent(in)    :: is_characteristic                       !< Characteristic (or conservative) variables.
   real(R8P),    intent(in)    :: weno_zeps                               !< WENO parameter avoiding division by zero.
   real(R8P),    intent(in)    :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   integer(I4P), intent(in)    :: ir                                      !< Index of the density (mass) variable.
   real(R8P),    intent(in)    :: gd                                      !< Gravity along `d`.
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(inout) :: gc_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)      !< Gravity energy correction [..., 1].

   select case(S)
   case(1) ; call add_gravity_edge_correction_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                     is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu,          &
                                                     q_aux_gpu, gc_gpu)
   case(2) ; call add_gravity_edge_correction_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                     is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu,          &
                                                     q_aux_gpu, gc_gpu)
   case(3) ; call add_gravity_edge_correction_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                     is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu,          &
                                                     q_aux_gpu, gc_gpu)
   case(4) ; call add_gravity_edge_correction_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                     is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu,          &
                                                     q_aux_gpu, gc_gpu)
   case(5) ; call add_gravity_edge_correction_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                     is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu,          &
                                                     q_aux_gpu, gc_gpu)
#ifdef FNL_FACE_TENO6
   case(6) ; call add_gravity_edge_correction_teno5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,      &
                                                        is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu,       &
                                                        q_aux_gpu, gc_gpu)
   case(7) ; call add_gravity_edge_correction_teno6_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,      &
                                                        is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu,       &
                                                        q_aux_gpu, gc_gpu)
#endif
   case default ; error stop 'add_gravity_edge_correction_dev: unsupported WENO/TENO kernel_id for this model'
   endselect
   endsubroutine add_gravity_edge_correction_dev

#ifdef FNL_FACE_HYBRID
   subroutine compute_face_fluxes_hybrid_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, gamma, ch,              &
                                             is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu, psi_gpu,  &
                                             q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_dev` of the hybrid scheme (szaghi/adam#175, 3.3): the WENO flux only where the hybrid
   !< predicate (`is_central_face_dev`, the sensor `psi_gpu` of the four cells of the face against `threshold`, the
   !< flagged block faces `faces_gpu`) does not select the central flux, which `overwrite_central_fluxes_dev` writes
   !< afterwards. Defined by the modules that `#define FNL_FACE_HYBRID` (the Euler one). Host dispatcher by `S`.
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   integer(I4P), intent(in)    :: S                                       !< WENO stencil half-width.
   real(R8P),    intent(in)    :: gamma                                   !< Specific heats ratio.
   real(R8P),    intent(in)    :: ch                                      !< GLM cleaning speed (models with GLM only).
   logical,      intent(in)    :: is_characteristic                       !< Characteristic (or conservative) variables.
   real(R8P),    intent(in)    :: weno_zeps                               !< WENO parameter avoiding division by zero.
   real(R8P),    intent(in)    :: weno_sigma                              !< WENO descaler switch (0 Jiang-Shu, 1 SI).
   real(R8P),    intent(in)    :: threshold                               !< Hybrid sensor threshold.
   integer(I4P), intent(in)    :: faces_gpu(1:,1:)                        !< Block faces not to read across [nb, 6].
   real(R8P),    intent(in)    :: psi_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Hybrid sensor, [nb, i, j, k, 1].
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)       !< Conservative variables.
   real(R8P),    intent(in)    :: q_aux_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Auxiliary variables.
   real(R8P),    intent(inout) :: fl_gpu(1:,1-di:,1-dj:,1-dk:,1:)         !< Face fluxes of direction `d`.

   select case(S)
   case(1) ; call compute_face_fluxes_hybrid_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,    &
                                                    psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   case(2) ; call compute_face_fluxes_hybrid_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,    &
                                                    psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   case(3) ; call compute_face_fluxes_hybrid_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,    &
                                                    psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   case(4) ; call compute_face_fluxes_hybrid_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,    &
                                                    psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   case(5) ; call compute_face_fluxes_hybrid_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,    &
                                                    psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
#ifdef FNL_FACE_TENO6
   case(6) ; call compute_face_fluxes_hybrid_teno5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,       &
                                                       is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu, &
                                                       psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   case(7) ; call compute_face_fluxes_hybrid_teno6_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,       &
                                                       is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu, &
                                                       psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
#endif
   case default ; error stop 'compute_face_fluxes_hybrid_dev: unsupported WENO/TENO kernel_id'
   endselect
   endsubroutine compute_face_fluxes_hybrid_dev

   subroutine add_gravity_edge_correction_hybrid_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, gamma, ch,      &
                                                     is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,   &
                                                     psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_dev` of the hybrid scheme (szaghi/adam#186, 2.2): evaluates `central_face_mass_flux_dev`
   !< on central edge faces `fd = -1, nd + 1` (where `is_central_face_dev` holds) and WENO mass flux otherwise.
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   integer(I4P), intent(in)    :: S                                       !< WENO stencil half-width.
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

   select case(S)
   case(1) ; call add_gravity_edge_correction_hybrid_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,  &
                                                            is_characteristic, weno_zeps, weno_sigma, threshold,       &
                                                            faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   case(2) ; call add_gravity_edge_correction_hybrid_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,  &
                                                            is_characteristic, weno_zeps, weno_sigma, threshold,       &
                                                            faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   case(3) ; call add_gravity_edge_correction_hybrid_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,  &
                                                            is_characteristic, weno_zeps, weno_sigma, threshold,       &
                                                            faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   case(4) ; call add_gravity_edge_correction_hybrid_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,  &
                                                            is_characteristic, weno_zeps, weno_sigma, threshold,       &
                                                            faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   case(5) ; call add_gravity_edge_correction_hybrid_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,  &
                                                            is_characteristic, weno_zeps, weno_sigma, threshold,       &
                                                            faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
#ifdef FNL_FACE_TENO6
   case(6) ; call add_gravity_edge_correction_hybrid_teno5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma,   &
                                                               ch, is_characteristic, weno_zeps, weno_sigma,           &
                                                               threshold, faces_gpu, psi_gpu, ir, gd, q_gpu,           &
                                                               q_aux_gpu, gc_gpu)
   case(7) ; call add_gravity_edge_correction_hybrid_teno6_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma,   &
                                                               ch, is_characteristic, weno_zeps, weno_sigma,           &
                                                               threshold, faces_gpu, psi_gpu, ir, gd, q_gpu,           &
                                                               q_aux_gpu, gc_gpu)
#endif
   case default ; error stop 'add_gravity_edge_correction_hybrid_dev: unsupported WENO/TENO kernel_id'
   endselect
   endsubroutine add_gravity_edge_correction_hybrid_dev
#endif

#define FACE_FLUX_POINT face_flux_point_s1
#define FACE_FLUX_STORE face_flux_store_s1
#define FACE_FLUX_MASS face_flux_mass_s1
   subroutine compute_face_fluxes_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic,  &
                                         weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_dev` for WENO-1: the kernel calling the per-face device routine of the half-width S = 1.
#include "adam_flume_fnl_face_fluxes_kernel_body.INC"
   endsubroutine compute_face_fluxes_s1_dev

   subroutine add_gravity_edge_correction_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                                 is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu, q_aux_gpu,   &
                                                 gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-1: the kernel calling the per-face device routine of S = 1.
#include "adam_flume_fnl_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s1_dev

#ifdef FNL_FACE_HYBRID
   subroutine compute_face_fluxes_hybrid_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,              &
                                                is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,        &
                                                psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_hybrid_dev` for WENO-1: the kernel skipping the central faces, calling the device routine of S = 1.
#include "adam_flume_fnl_face_fluxes_hybrid_kernel_body.INC"
   endsubroutine compute_face_fluxes_hybrid_s1_dev

   subroutine add_gravity_edge_correction_hybrid_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,      &
                                                        is_characteristic, weno_zeps, weno_sigma, threshold,           &
                                                        faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_hybrid_dev` for WENO-1.
#include "adam_flume_fnl_gravity_edge_hybrid_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_s1_dev
#endif

   pure subroutine FACE_FLUX_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, flux)
   !< The WENO-1 flux of one face (the per-face body of the two kernels above): S = 1 a named constant.
   use :: seth, only : weno_width => seth_weno1_js
   integer(I4P), parameter :: S = 1_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_face_flux_point_body.INC"
   endsubroutine FACE_FLUX_POINT

   pure subroutine FACE_FLUX_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< The WENO-1 flux of one face written into the face array.
#include "adam_flume_fnl_face_flux_store_body.INC"
   endsubroutine FACE_FLUX_STORE

   pure function FACE_FLUX_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,     &
                                weno_sigma, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the WENO-1 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_face_flux_mass_body.INC"
   endfunction FACE_FLUX_MASS
#undef FACE_FLUX_POINT
#undef FACE_FLUX_STORE
#undef FACE_FLUX_MASS

#define FACE_FLUX_POINT face_flux_point_s2
#define FACE_FLUX_STORE face_flux_store_s2
#define FACE_FLUX_MASS face_flux_mass_s2
   subroutine compute_face_fluxes_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic,  &
                                         weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_dev` for WENO-3: the kernel calling the per-face device routine of the half-width S = 2.
#include "adam_flume_fnl_face_fluxes_kernel_body.INC"
   endsubroutine compute_face_fluxes_s2_dev

   subroutine add_gravity_edge_correction_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                                 is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu, q_aux_gpu,   &
                                                 gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-3: the kernel calling the per-face device routine of S = 2.
#include "adam_flume_fnl_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s2_dev

#ifdef FNL_FACE_HYBRID
   subroutine compute_face_fluxes_hybrid_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,              &
                                                is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,        &
                                                psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_hybrid_dev` for WENO-3: the kernel skipping the central faces, calling the device routine of S = 2.
#include "adam_flume_fnl_face_fluxes_hybrid_kernel_body.INC"
   endsubroutine compute_face_fluxes_hybrid_s2_dev

   subroutine add_gravity_edge_correction_hybrid_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,      &
                                                        is_characteristic, weno_zeps, weno_sigma, threshold,           &
                                                        faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_hybrid_dev` for WENO-3.
#include "adam_flume_fnl_gravity_edge_hybrid_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_s2_dev
#endif

   pure subroutine FACE_FLUX_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, flux)
   !< The WENO-3 flux of one face (the per-face body of the two kernels above): S = 2 a named constant.
   use :: seth, only : weno_width => seth_weno3_js
   integer(I4P), parameter :: S = 2_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_face_flux_point_body.INC"
   endsubroutine FACE_FLUX_POINT

   pure subroutine FACE_FLUX_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< The WENO-3 flux of one face written into the face array.
#include "adam_flume_fnl_face_flux_store_body.INC"
   endsubroutine FACE_FLUX_STORE

   pure function FACE_FLUX_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,     &
                                weno_sigma, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the WENO-3 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_face_flux_mass_body.INC"
   endfunction FACE_FLUX_MASS
#undef FACE_FLUX_POINT
#undef FACE_FLUX_STORE
#undef FACE_FLUX_MASS

#define FACE_FLUX_POINT face_flux_point_s3
#define FACE_FLUX_STORE face_flux_store_s3
#define FACE_FLUX_MASS face_flux_mass_s3
   subroutine compute_face_fluxes_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic,  &
                                         weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_dev` for WENO-5: the kernel calling the per-face device routine of the half-width S = 3.
#include "adam_flume_fnl_face_fluxes_kernel_body.INC"
   endsubroutine compute_face_fluxes_s3_dev

   subroutine add_gravity_edge_correction_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                                 is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu, q_aux_gpu,   &
                                                 gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-5: the kernel calling the per-face device routine of S = 3.
#include "adam_flume_fnl_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s3_dev

#ifdef FNL_FACE_HYBRID
   subroutine compute_face_fluxes_hybrid_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,              &
                                                is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,        &
                                                psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_hybrid_dev` for WENO-5: the kernel skipping the central faces, calling the device routine of S = 3.
#include "adam_flume_fnl_face_fluxes_hybrid_kernel_body.INC"
   endsubroutine compute_face_fluxes_hybrid_s3_dev

   subroutine add_gravity_edge_correction_hybrid_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,      &
                                                        is_characteristic, weno_zeps, weno_sigma, threshold,           &
                                                        faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_hybrid_dev` for WENO-5.
#include "adam_flume_fnl_gravity_edge_hybrid_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_s3_dev
#endif

   pure subroutine FACE_FLUX_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, flux)
   !< The WENO-5 flux of one face (the per-face body of the two kernels above): S = 3 a named constant.
   use :: seth, only : weno_width => seth_weno5_js
   integer(I4P), parameter :: S = 3_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_face_flux_point_body.INC"
   endsubroutine FACE_FLUX_POINT

   pure subroutine FACE_FLUX_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< The WENO-5 flux of one face written into the face array.
#include "adam_flume_fnl_face_flux_store_body.INC"
   endsubroutine FACE_FLUX_STORE

   pure function FACE_FLUX_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,     &
                                weno_sigma, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the WENO-5 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_face_flux_mass_body.INC"
   endfunction FACE_FLUX_MASS
#undef FACE_FLUX_POINT
#undef FACE_FLUX_STORE
#undef FACE_FLUX_MASS

#define FACE_FLUX_POINT face_flux_point_s4
#define FACE_FLUX_STORE face_flux_store_s4
#define FACE_FLUX_MASS face_flux_mass_s4
   subroutine compute_face_fluxes_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic,  &
                                         weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_dev` for WENO-7: the kernel calling the per-face device routine of the half-width S = 4.
#include "adam_flume_fnl_face_fluxes_kernel_body.INC"
   endsubroutine compute_face_fluxes_s4_dev

   subroutine add_gravity_edge_correction_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                                 is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu, q_aux_gpu,   &
                                                 gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-7: the kernel calling the per-face device routine of S = 4.
#include "adam_flume_fnl_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s4_dev

#ifdef FNL_FACE_HYBRID
   subroutine compute_face_fluxes_hybrid_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,              &
                                                is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,        &
                                                psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_hybrid_dev` for WENO-7: the kernel skipping the central faces, calling the device routine of S = 4.
#include "adam_flume_fnl_face_fluxes_hybrid_kernel_body.INC"
   endsubroutine compute_face_fluxes_hybrid_s4_dev

   subroutine add_gravity_edge_correction_hybrid_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,      &
                                                        is_characteristic, weno_zeps, weno_sigma, threshold,           &
                                                        faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_hybrid_dev` for WENO-7.
#include "adam_flume_fnl_gravity_edge_hybrid_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_s4_dev
#endif

   pure subroutine FACE_FLUX_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, flux)
   !< The WENO-7 flux of one face (the per-face body of the two kernels above): S = 4 a named constant.
   use :: seth, only : weno_width => seth_weno7_js
   integer(I4P), parameter :: S = 4_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_face_flux_point_body.INC"
   endsubroutine FACE_FLUX_POINT

   pure subroutine FACE_FLUX_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< The WENO-7 flux of one face written into the face array.
#include "adam_flume_fnl_face_flux_store_body.INC"
   endsubroutine FACE_FLUX_STORE

   pure function FACE_FLUX_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,     &
                                weno_sigma, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the WENO-7 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_face_flux_mass_body.INC"
   endfunction FACE_FLUX_MASS
#undef FACE_FLUX_POINT
#undef FACE_FLUX_STORE
#undef FACE_FLUX_MASS

#define FACE_FLUX_POINT face_flux_point_s5
#define FACE_FLUX_STORE face_flux_store_s5
#define FACE_FLUX_MASS face_flux_mass_s5
   subroutine compute_face_fluxes_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic,  &
                                         weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_dev` for WENO-9: the kernel calling the per-face device routine of the half-width S = 5.
#include "adam_flume_fnl_face_fluxes_kernel_body.INC"
   endsubroutine compute_face_fluxes_s5_dev

   subroutine add_gravity_edge_correction_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                                 is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu, q_aux_gpu,   &
                                                 gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-9: the kernel calling the per-face device routine of S = 5.
#include "adam_flume_fnl_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s5_dev

#ifdef FNL_FACE_HYBRID
   subroutine compute_face_fluxes_hybrid_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,              &
                                                is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,        &
                                                psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_hybrid_dev` for WENO-9: the kernel skipping the central faces, calling the device routine of S = 5.
#include "adam_flume_fnl_face_fluxes_hybrid_kernel_body.INC"
   endsubroutine compute_face_fluxes_hybrid_s5_dev

   subroutine add_gravity_edge_correction_hybrid_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,      &
                                                        is_characteristic, weno_zeps, weno_sigma, threshold,           &
                                                        faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_hybrid_dev` for WENO-9.
#include "adam_flume_fnl_gravity_edge_hybrid_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_s5_dev
#endif

   pure subroutine FACE_FLUX_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, flux)
   !< The WENO-9 flux of one face (the per-face body of the two kernels above): S = 5 a named constant.
   use :: seth, only : weno_width => seth_weno9_js
   integer(I4P), parameter :: S = 5_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_face_flux_point_body.INC"
   endsubroutine FACE_FLUX_POINT

   pure subroutine FACE_FLUX_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< The WENO-9 flux of one face written into the face array.
#include "adam_flume_fnl_face_flux_store_body.INC"
   endsubroutine FACE_FLUX_STORE

   pure function FACE_FLUX_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,     &
                                weno_sigma, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the WENO-9 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_face_flux_mass_body.INC"
   endfunction FACE_FLUX_MASS
#undef FACE_FLUX_POINT
#undef FACE_FLUX_STORE
#undef FACE_FLUX_MASS

#ifdef FNL_FACE_TENO6
#define FACE_FLUX_POINT face_flux_point_teno5
#define FACE_FLUX_STORE face_flux_store_teno5
#define FACE_FLUX_MASS face_flux_mass_teno5
   subroutine compute_face_fluxes_teno5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,                  &
                                            is_characteristic, weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_dev` for TENO-5 (`S = 3`, issue #186, 2.3).
#include "adam_flume_fnl_face_fluxes_kernel_body.INC"
   endsubroutine compute_face_fluxes_teno5_dev

   subroutine add_gravity_edge_correction_teno5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu,           &
                                                    q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_dev` for TENO-5 (`S = 3`, issue #186, 2.3).
#include "adam_flume_fnl_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_teno5_dev

#ifdef FNL_FACE_HYBRID
   subroutine compute_face_fluxes_hybrid_teno5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,           &
                                                   is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,     &
                                                   psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_hybrid_dev` for TENO-5 (`S = 3`, issue #186, 2.3).
#include "adam_flume_fnl_face_fluxes_hybrid_kernel_body.INC"
   endsubroutine compute_face_fluxes_hybrid_teno5_dev

   subroutine add_gravity_edge_correction_hybrid_teno5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,   &
                                                           is_characteristic, weno_zeps, weno_sigma, threshold,        &
                                                           faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_hybrid_dev` for TENO-5 (`S = 3`, issue #186, 2.3).
#include "adam_flume_fnl_gravity_edge_hybrid_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_teno5_dev
#endif

   pure subroutine FACE_FLUX_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, flux)
   !< The TENO-5 flux of one face (`S = 3` a named constant, issue #186, 2.3).
   use :: adam_weno_object, only : weno_width => weno_teno5_split
   integer(I4P), parameter :: S = 3_I4P !< TENO stencil half-width.
#include "adam_flume_fnl_face_flux_point_body.INC"
   endsubroutine FACE_FLUX_POINT

   pure subroutine FACE_FLUX_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< The TENO-5 flux of one face written into the face array.
#include "adam_flume_fnl_face_flux_store_body.INC"
   endsubroutine FACE_FLUX_STORE

   pure function FACE_FLUX_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,     &
                                weno_sigma, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the TENO-5 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_face_flux_mass_body.INC"
   endfunction FACE_FLUX_MASS
#undef FACE_FLUX_POINT
#undef FACE_FLUX_STORE
#undef FACE_FLUX_MASS

#define FACE_FLUX_POINT face_flux_point_teno6
#define FACE_FLUX_STORE face_flux_store_teno6
#define FACE_FLUX_MASS face_flux_mass_teno6
   subroutine compute_face_fluxes_teno6_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,                  &
                                            is_characteristic, weno_zeps, weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_dev` for TENO-6 (`S = 3`, 6-point `-2..3`, issue #186, 2.3).
#include "adam_flume_fnl_face_fluxes_kernel_body.INC"
   endsubroutine compute_face_fluxes_teno6_dev

   subroutine add_gravity_edge_correction_teno6_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno_zeps, weno_sigma, ir, gd, q_gpu,           &
                                                    q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_dev` for TENO-6 (`S = 3`, 6-point `-2..3`, issue #186, 2.3).
#include "adam_flume_fnl_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_teno6_dev

#ifdef FNL_FACE_HYBRID
   subroutine compute_face_fluxes_hybrid_teno6_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,           &
                                                   is_characteristic, weno_zeps, weno_sigma, threshold, faces_gpu,     &
                                                   psi_gpu, q_gpu, q_aux_gpu, fl_gpu)
   !< `compute_face_fluxes_hybrid_dev` for TENO-6 (`S = 3`, 6-point `-2..3`, issue #186, 2.3).
#include "adam_flume_fnl_face_fluxes_hybrid_kernel_body.INC"
   endsubroutine compute_face_fluxes_hybrid_teno6_dev

   subroutine add_gravity_edge_correction_hybrid_teno6_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,   &
                                                           is_characteristic, weno_zeps, weno_sigma, threshold,        &
                                                           faces_gpu, psi_gpu, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_hybrid_dev` for TENO-6 (`S = 3`, 6-point `-2..3`, issue #186, 2.3).
#include "adam_flume_fnl_gravity_edge_hybrid_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_teno6_dev
#endif

   pure subroutine FACE_FLUX_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, flux)
   !< The TENO-6 flux of one face (`S = 3`, 6-point `-2..3`, issue #186, 2.3).
   use :: adam_weno_object, only : weno_width => weno_teno6_split
#include "adam_flume_fnl_face_flux_point_teno6_body.INC"
   endsubroutine FACE_FLUX_POINT

   pure subroutine FACE_FLUX_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, q_gpu, q_aux_gpu, fl_gpu)
   !< The TENO-6 flux of one face written into the face array.
#include "adam_flume_fnl_face_flux_store_body.INC"
   endsubroutine FACE_FLUX_STORE

   pure function FACE_FLUX_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,     &
                                weno_sigma, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the TENO-6 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_face_flux_mass_body.INC"
   endfunction FACE_FLUX_MASS
#undef FACE_FLUX_POINT
#undef FACE_FLUX_STORE
#undef FACE_FLUX_MASS
#endif
