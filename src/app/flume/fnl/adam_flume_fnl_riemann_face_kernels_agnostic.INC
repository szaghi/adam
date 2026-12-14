   ! Model- and solver-agnostic FNL face-flux kernel of the scheme `weno-riemann` (issue #47): the body shared by every
   ! per-(model, solver) device kernel module, device twin of `adam_flume_cpu_riemann_face_kernels_agnostic.INC`.
   !
   ! Included in the `contains` part of `adam_flume_fnl_<model>_<solver>_kernels`, which provides, by use association:
   ! `NV_K`, `NV_AUX_K` and the four device adapters
   ! `face_interpolation_fields`, `face_states`, `riemann_flux`, `cell_flux` (see the CPU twin). The host selects the
   ! module by `select case` on the model and the solver, outside the kernels.
   ! A module whose solver can fall back (HLLD) defines `FNL_RIEMANN_FALLBACKS` before this include: its face kernel
   ! reduces the `fallbacks` count; the other modules compile the kernel without the reduction (issue #175, 2.5).
   !
   ! One kernel per stencil width, as for the flux-splitting kernels (`adam_flume_fnl_face_kernels_agnostic.INC`): each
   ! public routine is a host dispatcher that selects, by the WENO half-width S, the kernel compiled with S a named
   ! constant (`_s1_dev` ... `_s5_dev`, WENO-1 to WENO-9, S_MAX = 5). Every kernel compiles the same body
   ! (`adam_flume_fnl_riemann_face_fluxes_kernel_body.INC`, `adam_flume_fnl_riemann_gravity_edge_kernel_body.INC`) and
   ! calls SETH's WENO-JS interpolation kernel of its width (`seth_weno<2S-1>_js_interp_wr`, issue #139 S3b), whose
   ! coefficients are compile-time constants: no table crosses the kernel boundary.
   !
   ! Since issue #175 (the AMD step) the per-face work is a device routine per width, `riemann_face_point_s<N>`
   ! (`adam_flume_fnl_riemann_face_point_body.INC`), whose locals are the stencil, the interpolated fields, the face
   ! states and the fluxes: the kernels own no array, so a launch maps nothing per thread (LCOMPILER-3473). The kernel
   ! bodies name the routines of their width through the macros `RIEMANN_FACE_STORE` and `RIEMANN_FACE_MASS`.

   subroutine compute_riemann_face_fluxes_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, gamma, ch,             &
                                              is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu,     &
                                              fl_gpu, fallbacks)
   !< Compute the `weno-riemann` face fluxes of direction `d`: face `(i,j,k)` lies between cells `(i,j,k)` and
   !< `(i+di,j+dj,k+dk)`, so the face array starts at index 0 along `d`.
   !<
   !< Per face (device twin of the CPU `compute_riemann_face_fluxes`): gather the stencil `m = min(1-S,-1) ... max(S,2)`
   !< into constant-bound privates, WENO-interpolate its fields to the two face states (SETH's interpolation kernels),
   !< take the Riemann flux `F` and add the correction
   !< `F^ = F + s (cc(1) F + cc(2) (f_0 + f_1) + cc(3) (f_-1 + f_2) - F)`, `s = 1` where every WENO weights ratio is
   !< `>= tau`, else 0; `fallbacks` counts the faces whose Riemann solver fell back (HLLD to HLL).
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   integer(I4P), intent(in)    :: S                                       !< WENO stencil half-width.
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

   select case(S)
   case(1) ; call compute_riemann_face_fluxes_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                    is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu,          &
                                                    q_aux_gpu, fl_gpu, fallbacks)
   case(2) ; call compute_riemann_face_fluxes_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                    is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu,          &
                                                    q_aux_gpu, fl_gpu, fallbacks)
   case(3) ; call compute_riemann_face_fluxes_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                    is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu,          &
                                                    q_aux_gpu, fl_gpu, fallbacks)
   case(4) ; call compute_riemann_face_fluxes_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                    is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu,          &
                                                    q_aux_gpu, fl_gpu, fallbacks)
   case(5) ; call compute_riemann_face_fluxes_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                    is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu,          &
                                                    q_aux_gpu, fl_gpu, fallbacks)
   case default ; error stop 'compute_riemann_face_fluxes_dev: the WENO half-width S must be 1 to 5'
   endselect
   endsubroutine compute_riemann_face_fluxes_dev

   subroutine add_gravity_edge_correction_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, gamma, ch,             &
                                              is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu,        &
                                              q_aux_gpu, gc_gpu)
   !< Add the faces beyond the block to the gravity energy correction of direction `d` (issue #73, M7-G2a; device twin
   !< of the CPU `add_gravity_edge_correction` of `weno-riemann`): each face computed as
   !< `compute_riemann_face_fluxes_dev` does (the same body, its mass component kept).
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   integer(I4P), intent(in)    :: S                                       !< WENO stencil half-width.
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

   select case(S)
   case(1) ; call add_gravity_edge_correction_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                    is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu,  &
                                                    q_aux_gpu, gc_gpu)
   case(2) ; call add_gravity_edge_correction_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                    is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu,  &
                                                    q_aux_gpu, gc_gpu)
   case(3) ; call add_gravity_edge_correction_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                    is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu,  &
                                                    q_aux_gpu, gc_gpu)
   case(4) ; call add_gravity_edge_correction_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                    is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu,  &
                                                    q_aux_gpu, gc_gpu)
   case(5) ; call add_gravity_edge_correction_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,         &
                                                    is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu,  &
                                                    q_aux_gpu, gc_gpu)
   case default ; error stop 'add_gravity_edge_correction_dev: the WENO half-width S must be 1 to 5'
   endselect
   endsubroutine add_gravity_edge_correction_dev

#define RIEMANN_FACE_POINT riemann_face_point_s1
#define RIEMANN_FACE_STORE riemann_face_store_s1
#define RIEMANN_FACE_MASS riemann_face_mass_s1
   subroutine compute_riemann_face_fluxes_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                         is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu,  &
                                         fallbacks)
   !< `compute_riemann_face_fluxes_dev` for WENO-1: the kernel calling the per-face device routine of S = 1.
#include "adam_flume_fnl_riemann_face_fluxes_kernel_body.INC"
   endsubroutine compute_riemann_face_fluxes_s1_dev

   subroutine add_gravity_edge_correction_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                         is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu, q_aux_gpu,  &
                                         gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-1: the kernel calling the per-face device routine of S = 1.
#include "adam_flume_fnl_riemann_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s1_dev

   pure subroutine RIEMANN_FACE_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps, &
                                      weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl, fallback)
   !< The `weno-riemann` WENO-1 flux of one face (the per-face body of the two kernels above): S = 1 a named constant.
   use :: seth, only : weno_width => seth_weno1_js_interp_wr
   integer(I4P), parameter :: S = 1_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_riemann_face_point_body.INC"
   endsubroutine RIEMANN_FACE_POINT

   pure subroutine RIEMANN_FACE_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps, &
                                      weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu, fallback)
   !< The `weno-riemann` WENO-1 flux of one face written into the face array, the fallback flag returned.
#include "adam_flume_fnl_riemann_face_store_body.INC"
   endsubroutine RIEMANN_FACE_STORE

   pure function RIEMANN_FACE_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, cc, tau, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the `weno-riemann` WENO-1 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_riemann_face_mass_body.INC"
   endfunction RIEMANN_FACE_MASS
#undef RIEMANN_FACE_POINT
#undef RIEMANN_FACE_STORE
#undef RIEMANN_FACE_MASS

#define RIEMANN_FACE_POINT riemann_face_point_s2
#define RIEMANN_FACE_STORE riemann_face_store_s2
#define RIEMANN_FACE_MASS riemann_face_mass_s2
   subroutine compute_riemann_face_fluxes_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                         is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu,  &
                                         fallbacks)
   !< `compute_riemann_face_fluxes_dev` for WENO-3: the kernel calling the per-face device routine of S = 2.
#include "adam_flume_fnl_riemann_face_fluxes_kernel_body.INC"
   endsubroutine compute_riemann_face_fluxes_s2_dev

   subroutine add_gravity_edge_correction_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                         is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu, q_aux_gpu,  &
                                         gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-3: the kernel calling the per-face device routine of S = 2.
#include "adam_flume_fnl_riemann_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s2_dev

   pure subroutine RIEMANN_FACE_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps, &
                                      weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl, fallback)
   !< The `weno-riemann` WENO-3 flux of one face (the per-face body of the two kernels above): S = 2 a named constant.
   use :: seth, only : weno_width => seth_weno3_js_interp_wr
   integer(I4P), parameter :: S = 2_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_riemann_face_point_body.INC"
   endsubroutine RIEMANN_FACE_POINT

   pure subroutine RIEMANN_FACE_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps, &
                                      weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu, fallback)
   !< The `weno-riemann` WENO-3 flux of one face written into the face array, the fallback flag returned.
#include "adam_flume_fnl_riemann_face_store_body.INC"
   endsubroutine RIEMANN_FACE_STORE

   pure function RIEMANN_FACE_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, cc, tau, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the `weno-riemann` WENO-3 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_riemann_face_mass_body.INC"
   endfunction RIEMANN_FACE_MASS
#undef RIEMANN_FACE_POINT
#undef RIEMANN_FACE_STORE
#undef RIEMANN_FACE_MASS

#define RIEMANN_FACE_POINT riemann_face_point_s3
#define RIEMANN_FACE_STORE riemann_face_store_s3
#define RIEMANN_FACE_MASS riemann_face_mass_s3
   subroutine compute_riemann_face_fluxes_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                         is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu,  &
                                         fallbacks)
   !< `compute_riemann_face_fluxes_dev` for WENO-5: the kernel calling the per-face device routine of S = 3.
#include "adam_flume_fnl_riemann_face_fluxes_kernel_body.INC"
   endsubroutine compute_riemann_face_fluxes_s3_dev

   subroutine add_gravity_edge_correction_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                         is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu, q_aux_gpu,  &
                                         gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-5: the kernel calling the per-face device routine of S = 3.
#include "adam_flume_fnl_riemann_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s3_dev

   pure subroutine RIEMANN_FACE_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps, &
                                      weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl, fallback)
   !< The `weno-riemann` WENO-5 flux of one face (the per-face body of the two kernels above): S = 3 a named constant.
   use :: seth, only : weno_width => seth_weno5_js_interp_wr
   integer(I4P), parameter :: S = 3_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_riemann_face_point_body.INC"
   endsubroutine RIEMANN_FACE_POINT

   pure subroutine RIEMANN_FACE_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps, &
                                      weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu, fallback)
   !< The `weno-riemann` WENO-5 flux of one face written into the face array, the fallback flag returned.
#include "adam_flume_fnl_riemann_face_store_body.INC"
   endsubroutine RIEMANN_FACE_STORE

   pure function RIEMANN_FACE_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, cc, tau, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the `weno-riemann` WENO-5 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_riemann_face_mass_body.INC"
   endfunction RIEMANN_FACE_MASS
#undef RIEMANN_FACE_POINT
#undef RIEMANN_FACE_STORE
#undef RIEMANN_FACE_MASS

#define RIEMANN_FACE_POINT riemann_face_point_s4
#define RIEMANN_FACE_STORE riemann_face_store_s4
#define RIEMANN_FACE_MASS riemann_face_mass_s4
   subroutine compute_riemann_face_fluxes_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                         is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu,  &
                                         fallbacks)
   !< `compute_riemann_face_fluxes_dev` for WENO-7: the kernel calling the per-face device routine of S = 4.
#include "adam_flume_fnl_riemann_face_fluxes_kernel_body.INC"
   endsubroutine compute_riemann_face_fluxes_s4_dev

   subroutine add_gravity_edge_correction_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                         is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu, q_aux_gpu,  &
                                         gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-7: the kernel calling the per-face device routine of S = 4.
#include "adam_flume_fnl_riemann_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s4_dev

   pure subroutine RIEMANN_FACE_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps, &
                                      weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl, fallback)
   !< The `weno-riemann` WENO-7 flux of one face (the per-face body of the two kernels above): S = 4 a named constant.
   use :: seth, only : weno_width => seth_weno7_js_interp_wr
   integer(I4P), parameter :: S = 4_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_riemann_face_point_body.INC"
   endsubroutine RIEMANN_FACE_POINT

   pure subroutine RIEMANN_FACE_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps, &
                                      weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu, fallback)
   !< The `weno-riemann` WENO-7 flux of one face written into the face array, the fallback flag returned.
#include "adam_flume_fnl_riemann_face_store_body.INC"
   endsubroutine RIEMANN_FACE_STORE

   pure function RIEMANN_FACE_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, cc, tau, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the `weno-riemann` WENO-7 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_riemann_face_mass_body.INC"
   endfunction RIEMANN_FACE_MASS
#undef RIEMANN_FACE_POINT
#undef RIEMANN_FACE_STORE
#undef RIEMANN_FACE_MASS

#define RIEMANN_FACE_POINT riemann_face_point_s5
#define RIEMANN_FACE_STORE riemann_face_store_s5
#define RIEMANN_FACE_MASS riemann_face_mass_s5
   subroutine compute_riemann_face_fluxes_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                         is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu,  &
                                         fallbacks)
   !< `compute_riemann_face_fluxes_dev` for WENO-9: the kernel calling the per-face device routine of S = 5.
#include "adam_flume_fnl_riemann_face_fluxes_kernel_body.INC"
   endsubroutine compute_riemann_face_fluxes_s5_dev

   subroutine add_gravity_edge_correction_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, ch,             &
                                         is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu, q_aux_gpu,  &
                                         gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-9: the kernel calling the per-face device routine of S = 5.
#include "adam_flume_fnl_riemann_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s5_dev

   pure subroutine RIEMANN_FACE_POINT(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps, &
                                      weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl, fallback)
   !< The `weno-riemann` WENO-9 flux of one face (the per-face body of the two kernels above): S = 5 a named constant.
   use :: seth, only : weno_width => seth_weno9_js_interp_wr
   integer(I4P), parameter :: S = 5_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_riemann_face_point_body.INC"
   endsubroutine RIEMANN_FACE_POINT

   pure subroutine RIEMANN_FACE_STORE(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps, &
                                      weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu, fallback)
   !< The `weno-riemann` WENO-9 flux of one face written into the face array, the fallback flag returned.
#include "adam_flume_fnl_riemann_face_store_body.INC"
   endsubroutine RIEMANN_FACE_STORE

   pure function RIEMANN_FACE_MASS(d, di, dj, dk, ngc, b, i, j, k, gamma, ch, is_characteristic, with_mu, weno_zeps,   &
                                   weno_sigma, cc, tau, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the `weno-riemann` WENO-9 flux of one face (the gravity edge correction).
#include "adam_flume_fnl_riemann_face_mass_body.INC"
   endfunction RIEMANN_FACE_MASS
#undef RIEMANN_FACE_POINT
#undef RIEMANN_FACE_STORE
#undef RIEMANN_FACE_MASS
