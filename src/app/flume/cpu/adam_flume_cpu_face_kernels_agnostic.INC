   ! Model-agnostic CPU face-flux loop: the body shared by every per-model kernel module (issue #41, section 4).
   !
   ! Included in the `contains` part of `adam_flume_cpu_<model>_kernels`, which provides, by use association:
   ! `NV_K`, `NV_AUX_K` (the model's conservative and auxiliary variables numbers, compile-time constants that size
   ! every local array: no model branching and no maximum-model buffers in the loops), the model's
   ! split adapter `face_split_fluxes(gamma, ch, ...)` (one argument list for every model: the GLM cleaning speed `ch` is
   ! ignored by the models without cleaning), `compute_face_flux_back_projection`, and `weno_object` (the WENO
   ! configuration). The host selects the model's module by `select case`, outside the loops.
   !
   ! One kernel per stencil width, as on FNL (issue #139, S3a, decision D3): each public routine is a host dispatcher that
   ! selects, by the WENO half-width S, a kernel compiled with S a named constant (`_s1` ... `_s5`, WENO-1 to WENO-9);
   ! every kernel compiles the same body (`adam_flume_cpu_face_fluxes_body.INC`, `adam_flume_cpu_gravity_edge_body.INC`)
   ! and calls SETH's WENO-JS kernel of its width, renamed `weno_width` (`seth_weno<2S-1>_js`).

   subroutine compute_face_fluxes(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, weno, &
                                  q, q_aux, fl)
   !< Compute the WENO face fluxes of direction `d`: face `(i,j,k)` lies between cells `(i,j,k)` and
   !< `(i+di,j+dj,k+dk)`, so the face array starts at index 0 along `d`.
   !<
   !< Per face: gather the stencil `m = 1-S ... S` into constant-bound locals, project and split it, reconstruct every
   !< field (the local `v` is the packed stencil of the WENO primitive), back-project.
   !<
   !< Host dispatcher: the kernel of the WENO half-width S, compiled with S a named constant (`_s1` ... `_s5`).
   integer(I4P),      intent(in)    :: d                                     !< Direction, 1=x, 2=y, 3=z.
   integer(I4P),      intent(in)    :: di, dj, dk                            !< Unit step along `d`.
   integer(I4P),      intent(in)    :: ni, nj, nk, ngc                       !< Grid dimensions.
   integer(I4P),      intent(in)    :: blocks_number                         !< Actual blocks number.
   real(R8P),         intent(in)    :: gamma                                 !< Specific heats ratio.
   real(R8P),         intent(in)    :: ch                                    !< GLM cleaning speed (models with GLM only).
   logical,           intent(in)    :: is_characteristic                     !< Characteristic (or conservative) variables.
   type(weno_object), intent(in)    :: weno                                  !< WENO coefficients.
   real(R8P),         intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)         !< Conservative variables.
   real(R8P),         intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Auxiliary variables.
   real(R8P),         intent(inout) :: fl(1:,1-di:,1-dj:,1-dk:,1:)           !< Face fluxes of direction `d`.

   select case(weno%kernel_id)
   case(1) ; call compute_face_fluxes_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                         weno, q, q_aux, fl)
   case(2) ; call compute_face_fluxes_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                         weno, q, q_aux, fl)
   case(3) ; call compute_face_fluxes_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                         weno, q, q_aux, fl)
   case(4) ; call compute_face_fluxes_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                         weno, q, q_aux, fl)
   case(5) ; call compute_face_fluxes_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                         weno, q, q_aux, fl)
#ifdef CPU_FACE_TENO6
   case(6) ; call compute_face_fluxes_teno5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                            is_characteristic, weno, q, q_aux, fl)
   case(7) ; call compute_face_fluxes_teno6(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                            is_characteristic, weno, q, q_aux, fl)
#endif
   case default ; error stop 'compute_face_fluxes: unsupported WENO/TENO kernel_id for this model'
   endselect
   endsubroutine compute_face_fluxes

#ifdef CPU_FACE_HYBRID
   subroutine compute_face_fluxes_hybrid(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                         weno, threshold, faces, psi, q, q_aux, fl)
   !< `compute_face_fluxes` of the hybrid scheme (issue #186, 2.2): skips the central faces that
   !< `overwrite_central_fluxes` writes afterwards. Host dispatcher by `weno%S`.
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

   select case(weno%kernel_id)
   case(1) ; call compute_face_fluxes_hybrid_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   case(2) ; call compute_face_fluxes_hybrid_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   case(3) ; call compute_face_fluxes_hybrid_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   case(4) ; call compute_face_fluxes_hybrid_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   case(5) ; call compute_face_fluxes_hybrid_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
#ifdef CPU_FACE_TENO6
   case(6) ; call compute_face_fluxes_hybrid_teno5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                   is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   case(7) ; call compute_face_fluxes_hybrid_teno6(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                   is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
#endif
   case default ; error stop 'compute_face_fluxes_hybrid: unsupported WENO/TENO kernel_id'
   endselect
   endsubroutine compute_face_fluxes_hybrid

   subroutine compute_face_fluxes_hybrid_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                            is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   !< `compute_face_fluxes_hybrid` for WENO-1 (S = 1).
   use :: seth, only : weno_width => seth_weno1_js
   integer(I4P), parameter :: S = 1_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_hybrid_body.INC"
   endsubroutine compute_face_fluxes_hybrid_s1

   subroutine compute_face_fluxes_hybrid_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                            is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   !< `compute_face_fluxes_hybrid` for WENO-3 (S = 2).
   use :: seth, only : weno_width => seth_weno3_js
   integer(I4P), parameter :: S = 2_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_hybrid_body.INC"
   endsubroutine compute_face_fluxes_hybrid_s2

   subroutine compute_face_fluxes_hybrid_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                            is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   !< `compute_face_fluxes_hybrid` for WENO-5 (S = 3).
   use :: seth, only : weno_width => seth_weno5_js
   integer(I4P), parameter :: S = 3_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_hybrid_body.INC"
   endsubroutine compute_face_fluxes_hybrid_s3

   subroutine compute_face_fluxes_hybrid_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                            is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   !< `compute_face_fluxes_hybrid` for WENO-7 (S = 4).
   use :: seth, only : weno_width => seth_weno7_js
   integer(I4P), parameter :: S = 4_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_hybrid_body.INC"
   endsubroutine compute_face_fluxes_hybrid_s4

   subroutine compute_face_fluxes_hybrid_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                            is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   !< `compute_face_fluxes_hybrid` for WENO-9 (S = 5).
   use :: seth, only : weno_width => seth_weno9_js
   integer(I4P), parameter :: S = 5_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_hybrid_body.INC"
   endsubroutine compute_face_fluxes_hybrid_s5

#ifdef CPU_FACE_TENO6
   subroutine compute_face_fluxes_hybrid_teno5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                               is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   !< `compute_face_fluxes_hybrid` for TENO-5 (`S = 3`, issue #186, 2.3).
   use :: adam_weno_object, only : weno_width => weno_teno5_split
   integer(I4P), parameter :: S = 3_I4P !< TENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_hybrid_body.INC"
   endsubroutine compute_face_fluxes_hybrid_teno5

   subroutine compute_face_fluxes_hybrid_teno6(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                               is_characteristic, weno, threshold, faces, psi, q, q_aux, fl)
   !< `compute_face_fluxes_hybrid` for TENO-6 (`S = 3`, 6-point `-2..3`, issue #186, 2.3).
   use :: adam_weno_object, only : weno_width => weno_teno6_split
#include "adam_flume_cpu_face_fluxes_hybrid_teno6_body.INC"
   endsubroutine compute_face_fluxes_hybrid_teno6
#endif
#endif

   subroutine compute_face_fluxes_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, weno, &
                                     q, q_aux, fl)
   !< `compute_face_fluxes` for WENO-1: the stencil half-width S = 1 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno1_js
   integer(I4P), parameter :: S = 1_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_body.INC"
   endsubroutine compute_face_fluxes_s1

   subroutine compute_face_fluxes_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, weno, &
                                     q, q_aux, fl)
   !< `compute_face_fluxes` for WENO-3: the stencil half-width S = 2 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno3_js
   integer(I4P), parameter :: S = 2_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_body.INC"
   endsubroutine compute_face_fluxes_s2

   subroutine compute_face_fluxes_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, weno, &
                                     q, q_aux, fl)
   !< `compute_face_fluxes` for WENO-5: the stencil half-width S = 3 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno5_js
   integer(I4P), parameter :: S = 3_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_body.INC"
   endsubroutine compute_face_fluxes_s3

   subroutine compute_face_fluxes_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, weno, &
                                     q, q_aux, fl)
   !< `compute_face_fluxes` for WENO-7: the stencil half-width S = 4 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno7_js
   integer(I4P), parameter :: S = 4_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_body.INC"
   endsubroutine compute_face_fluxes_s4

   subroutine compute_face_fluxes_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, weno, &
                                     q, q_aux, fl)
   !< `compute_face_fluxes` for WENO-9: the stencil half-width S = 5 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno9_js
   integer(I4P), parameter :: S = 5_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_body.INC"
   endsubroutine compute_face_fluxes_s5

#ifdef CPU_FACE_TENO6
   subroutine compute_face_fluxes_teno5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                        weno, q, q_aux, fl)
   !< `compute_face_fluxes` for TENO-5 (`S = 3`, issue #186, 2.3).
   use :: adam_weno_object, only : weno_width => weno_teno5_split
   integer(I4P), parameter :: S = 3_I4P !< TENO stencil half-width.
#include "adam_flume_cpu_face_fluxes_body.INC"
   endsubroutine compute_face_fluxes_teno5

   subroutine compute_face_fluxes_teno6(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                        weno, q, q_aux, fl)
   !< `compute_face_fluxes` for TENO-6 (`S = 3`, 6-point `-2..3`, issue #186, 2.3).
   use :: adam_weno_object, only : weno_width => weno_teno6_split
#include "adam_flume_cpu_face_fluxes_teno6_body.INC"
   endsubroutine compute_face_fluxes_teno6
#endif

   subroutine add_gravity_edge_correction(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                          weno, ir, gd, q, q_aux, gc)
   !< Add the faces beyond the block to the gravity energy correction of direction `d` (issue #73, M7-G2a): cell 1 takes
   !< `-g_d F^rho / 24` of face -1 (between cells -1 and 0), cell `n_d` that of face `n_d + 1` (between cells `n_d + 1`
   !< and `n_d + 2`), the two terms of `g_d (-F_{i-3/2} + F_{i-1/2} + F_{i+1/2} - F_{i+3/2}) / 24` whose faces the
   !< block does not hold. Each face is computed as `compute_face_fluxes` does (the same body, its mass component kept),
   !< from the ghosts: its stencil reaches `S + 1` ghost cells, which the initialisation requires with gravity.
   !<
   !< Host dispatcher: the kernel of the WENO half-width S, compiled with S a named constant (`_s1` ... `_s5`).
   integer(I4P),      intent(in)    :: d                                     !< Direction, 1=x, 2=y, 3=z.
   integer(I4P),      intent(in)    :: di, dj, dk                            !< Unit step along `d`.
   integer(I4P),      intent(in)    :: ni, nj, nk, ngc                       !< Grid dimensions.
   integer(I4P),      intent(in)    :: blocks_number                         !< Actual blocks number.
   real(R8P),         intent(in)    :: gamma                                 !< Specific heats ratio.
   real(R8P),         intent(in)    :: ch                                    !< GLM cleaning speed (models with GLM only).
   logical,           intent(in)    :: is_characteristic                     !< Characteristic (or conservative) variables.
   type(weno_object), intent(in)    :: weno                                  !< WENO coefficients.
   integer(I4P),      intent(in)    :: ir                                    !< Index of the density (mass) variable.
   real(R8P),         intent(in)    :: gd                                    !< Gravity along `d`.
   real(R8P),         intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)         !< Conservative variables.
   real(R8P),         intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Auxiliary variables.
   real(R8P),         intent(inout) :: gc(1:,1-ngc:,1-ngc:,1-ngc:,1:)        !< Gravity energy correction [1, ...].

   select case(weno%kernel_id)
   case(1) ; call add_gravity_edge_correction_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                 is_characteristic, weno, ir, gd, q, q_aux, gc)
   case(2) ; call add_gravity_edge_correction_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                 is_characteristic, weno, ir, gd, q, q_aux, gc)
   case(3) ; call add_gravity_edge_correction_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                 is_characteristic, weno, ir, gd, q, q_aux, gc)
   case(4) ; call add_gravity_edge_correction_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                 is_characteristic, weno, ir, gd, q, q_aux, gc)
   case(5) ; call add_gravity_edge_correction_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                 is_characteristic, weno, ir, gd, q, q_aux, gc)
#ifdef CPU_FACE_TENO6
   case(6) ; call add_gravity_edge_correction_teno5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                    is_characteristic, weno, ir, gd, q, q_aux, gc)
   case(7) ; call add_gravity_edge_correction_teno6(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                    is_characteristic, weno, ir, gd, q, q_aux, gc)
#endif
   case default ; error stop 'add_gravity_edge_correction: unsupported WENO/TENO kernel_id for this model'
   endselect
   endsubroutine add_gravity_edge_correction

   subroutine add_gravity_edge_correction_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                             weno, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for WENO-1: the stencil half-width S = 1 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno1_js
   integer(I4P), parameter :: S = 1_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_body.INC"
   endsubroutine add_gravity_edge_correction_s1

   subroutine add_gravity_edge_correction_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                             weno, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for WENO-3: the stencil half-width S = 2 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno3_js
   integer(I4P), parameter :: S = 2_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_body.INC"
   endsubroutine add_gravity_edge_correction_s2

   subroutine add_gravity_edge_correction_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                             weno, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for WENO-5: the stencil half-width S = 3 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno5_js
   integer(I4P), parameter :: S = 3_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_body.INC"
   endsubroutine add_gravity_edge_correction_s3

   subroutine add_gravity_edge_correction_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                             weno, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for WENO-7: the stencil half-width S = 4 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno7_js
   integer(I4P), parameter :: S = 4_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_body.INC"
   endsubroutine add_gravity_edge_correction_s4

   subroutine add_gravity_edge_correction_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, is_characteristic, &
                                             weno, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for WENO-9: the stencil half-width S = 5 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno9_js
   integer(I4P), parameter :: S = 5_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_body.INC"
   endsubroutine add_gravity_edge_correction_s5

#ifdef CPU_FACE_TENO6
   subroutine add_gravity_edge_correction_teno5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                is_characteristic, weno, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for TENO-5 (`S = 3`, issue #186, 2.3).
   use :: adam_weno_object, only : weno_width => weno_teno5_split
   integer(I4P), parameter :: S = 3_I4P !< TENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_body.INC"
   endsubroutine add_gravity_edge_correction_teno5

   subroutine add_gravity_edge_correction_teno6(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                is_characteristic, weno, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for TENO-6 (`S = 3`, 6-point `-2..3`, issue #186, 2.3).
   use :: adam_weno_object, only : weno_width => weno_teno6_split
#include "adam_flume_cpu_gravity_edge_teno6_body.INC"
   endsubroutine add_gravity_edge_correction_teno6
#endif

#ifdef CPU_FACE_HYBRID
   subroutine add_gravity_edge_correction_hybrid(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                                 is_characteristic, weno, threshold, faces, psi, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` of the hybrid scheme (issue #186, 2.2): uses `central_face_mass_flux` on central
   !< edge faces `fd = -1, nd + 1` and WENO otherwise. Host dispatcher by `weno%S`.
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
   integer(I4P),      intent(in)    :: ir                                    !< Index of the density (mass) variable.
   real(R8P),         intent(in)    :: gd                                    !< Gravity along `d`.
   real(R8P),         intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)         !< Conservative variables.
   real(R8P),         intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Auxiliary variables.
   real(R8P),         intent(inout) :: gc(1:,1-ngc:,1-ngc:,1-ngc:,1:)        !< Gravity energy correction [1, ...].

   select case(weno%kernel_id)
   case(1) ; call add_gravity_edge_correction_hybrid_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                        is_characteristic, weno, threshold, faces, psi, ir, gd,   &
                                                        q, q_aux, gc)
   case(2) ; call add_gravity_edge_correction_hybrid_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                        is_characteristic, weno, threshold, faces, psi, ir, gd,   &
                                                        q, q_aux, gc)
   case(3) ; call add_gravity_edge_correction_hybrid_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                        is_characteristic, weno, threshold, faces, psi, ir, gd,   &
                                                        q, q_aux, gc)
   case(4) ; call add_gravity_edge_correction_hybrid_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                        is_characteristic, weno, threshold, faces, psi, ir, gd,   &
                                                        q, q_aux, gc)
   case(5) ; call add_gravity_edge_correction_hybrid_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                        is_characteristic, weno, threshold, faces, psi, ir, gd,   &
                                                        q, q_aux, gc)
#ifdef CPU_FACE_TENO6
   case(6) ; call add_gravity_edge_correction_hybrid_teno5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                           is_characteristic, weno, threshold, faces, psi, ir, gd,   &
                                                           q, q_aux, gc)
   case(7) ; call add_gravity_edge_correction_hybrid_teno6(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch, &
                                                           is_characteristic, weno, threshold, faces, psi, ir, gd,   &
                                                           q, q_aux, gc)
#endif
   case default ; error stop 'add_gravity_edge_correction_hybrid: unsupported WENO/TENO kernel_id'
   endselect
   endsubroutine add_gravity_edge_correction_hybrid

   subroutine add_gravity_edge_correction_hybrid_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno, threshold, faces, psi, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction_hybrid` for WENO-1 (S = 1).
   use :: seth, only : weno_width => seth_weno1_js
   integer(I4P), parameter :: S = 1_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_hybrid_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_s1

   subroutine add_gravity_edge_correction_hybrid_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno, threshold, faces, psi, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction_hybrid` for WENO-3 (S = 2).
   use :: seth, only : weno_width => seth_weno3_js
   integer(I4P), parameter :: S = 2_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_hybrid_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_s2

   subroutine add_gravity_edge_correction_hybrid_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno, threshold, faces, psi, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction_hybrid` for WENO-5 (S = 3).
   use :: seth, only : weno_width => seth_weno5_js
   integer(I4P), parameter :: S = 3_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_hybrid_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_s3

   subroutine add_gravity_edge_correction_hybrid_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno, threshold, faces, psi, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction_hybrid` for WENO-7 (S = 4).
   use :: seth, only : weno_width => seth_weno7_js
   integer(I4P), parameter :: S = 4_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_hybrid_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_s4

   subroutine add_gravity_edge_correction_hybrid_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,          &
                                                    is_characteristic, weno, threshold, faces, psi, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction_hybrid` for WENO-9 (S = 5).
   use :: seth, only : weno_width => seth_weno9_js
   integer(I4P), parameter :: S = 5_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_hybrid_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_s5

#ifdef CPU_FACE_TENO6
   subroutine add_gravity_edge_correction_hybrid_teno5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,       &
                                                       is_characteristic, weno, threshold, faces, psi, ir, gd, q,      &
                                                       q_aux, gc)
   !< `add_gravity_edge_correction_hybrid` for TENO-5 (`S = 3`, issue #186, 2.3).
   use :: adam_weno_object, only : weno_width => weno_teno5_split
   integer(I4P), parameter :: S = 3_I4P !< TENO stencil half-width.
#include "adam_flume_cpu_gravity_edge_hybrid_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_teno5

   subroutine add_gravity_edge_correction_hybrid_teno6(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,       &
                                                       is_characteristic, weno, threshold, faces, psi, ir, gd, q,      &
                                                       q_aux, gc)
   !< `add_gravity_edge_correction_hybrid` for TENO-6 (`S = 3`, 6-point `-2..3`, issue #186, 2.3).
   use :: adam_weno_object, only : weno_width => weno_teno6_split
#include "adam_flume_cpu_gravity_edge_hybrid_teno6_body.INC"
   endsubroutine add_gravity_edge_correction_hybrid_teno6
#endif
#endif
