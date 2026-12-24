   ! Model- and solver-agnostic FNL face-flux kernel of the scheme `weno-riemann` (issue #47): the body shared by every
   ! per-(model, solver) device kernel module, device twin of `adam_flume_cpu_riemann_face_kernels_agnostic.INC`.
   !
   ! One kernel per stencil width (`_s1_dev` ... `_s5_dev`, `S = 1..5`). Because `WENO-5` (`kernel_id = 3`), `TENO-5`
   ! (`kernel_id = 6`), and `TENO-6` (`kernel_id = 7`) share the identical stencil half-width `S = 3` (`-2..3`),
   ! `_s3_dev` handles all three via the launch-uniform scalar `weno_kind` (`#define RIEMANN_S3_TENO`, #186 2.3), and
   ! modules defining `RIEMANN_HLLC_LOWMACH` dispatch `hllc`, `hllc-thornber`, and `hllc-apc` via launch-uniform
   ! `solver`, keeping the total device fatbin within CUDA's position-independent-code (`pic`) threshold.

   subroutine compute_riemann_face_fluxes_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver, gamma, ch,     &
                                              is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu,     &
                                              fl_gpu, fallbacks)
   !< Compute the `weno-riemann` face fluxes of direction `d`.
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   integer(I4P), intent(in)    :: S                                       !< WENO/TENO `kernel_id` (`1..7`).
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

   select case(S)
   case(1)       ; call compute_riemann_face_fluxes_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver,   &
                                                           gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc,    &
                                                           tau, q_gpu, q_aux_gpu, fl_gpu, fallbacks)
   case(2)       ; call compute_riemann_face_fluxes_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver,   &
                                                           gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc,    &
                                                           tau, q_gpu, q_aux_gpu, fl_gpu, fallbacks)
   case(3, 6, 7) ; call compute_riemann_face_fluxes_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver,   &
                                                           gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc,    &
                                                           tau, q_gpu, q_aux_gpu, fl_gpu, fallbacks)
   case(4)       ; call compute_riemann_face_fluxes_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver,   &
                                                           gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc,    &
                                                           tau, q_gpu, q_aux_gpu, fl_gpu, fallbacks)
   case(5)       ; call compute_riemann_face_fluxes_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver,   &
                                                           gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc,    &
                                                           tau, q_gpu, q_aux_gpu, fl_gpu, fallbacks)
   case default  ; error stop 'compute_riemann_face_fluxes_dev: unknown WENO/TENO kernel_id'
   endselect
   endsubroutine compute_riemann_face_fluxes_dev

   subroutine add_gravity_edge_correction_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver, gamma, ch,     &
                                              is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, q_gpu,        &
                                              q_aux_gpu, gc_gpu)
   !< Add the faces beyond the block to the gravity energy correction of direction `d` (issue #73, M7-G2a).
   integer(I4P), intent(in)    :: d                                       !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                              !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                         !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                           !< Actual blocks number.
   integer(I4P), intent(in)    :: S                                       !< WENO/TENO `kernel_id` (`1..7`).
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

   select case(S)
   case(1)       ; call add_gravity_edge_correction_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver,   &
                                                           gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc,    &
                                                           tau, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   case(2)       ; call add_gravity_edge_correction_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver,   &
                                                           gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc,    &
                                                           tau, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   case(3, 6, 7) ; call add_gravity_edge_correction_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver,   &
                                                           gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc,    &
                                                           tau, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   case(4)       ; call add_gravity_edge_correction_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver,   &
                                                           gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc,    &
                                                           tau, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   case(5)       ; call add_gravity_edge_correction_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, S, solver,   &
                                                           gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc,    &
                                                           tau, ir, gd, q_gpu, q_aux_gpu, gc_gpu)
   case default  ; error stop 'add_gravity_edge_correction_dev: unknown WENO/TENO kernel_id'
   endselect
   endsubroutine add_gravity_edge_correction_dev

#define RIEMANN_FACE_POINT riemann_face_point_s1
#define RIEMANN_FACE_STORE riemann_face_store_s1
#define RIEMANN_FACE_MASS riemann_face_mass_s1
   subroutine compute_riemann_face_fluxes_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, weno_kind, solver,     &
                                                 gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu,  &
                                                 q_aux_gpu, fl_gpu, fallbacks)
   !< `compute_riemann_face_fluxes_dev` for WENO-1 (`S = 1`).
#include "adam_flume_fnl_riemann_face_fluxes_kernel_body.INC"
   endsubroutine compute_riemann_face_fluxes_s1_dev

   subroutine add_gravity_edge_correction_s1_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, weno_kind, solver,     &
                                                 gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, &
                                                 q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-1 (`S = 1`).
#include "adam_flume_fnl_riemann_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s1_dev

   pure subroutine RIEMANN_FACE_POINT(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic, &
                                      with_mu, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl, fallback)
   !< The `weno-riemann` WENO-1 flux of one face (`S = 1`).
   use :: seth, only : weno_width => seth_weno1_js_interp_wr
   integer(I4P), parameter :: S = 1_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_riemann_face_point_body.INC"
   endsubroutine RIEMANN_FACE_POINT

   pure subroutine RIEMANN_FACE_STORE(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic, &
                                      with_mu, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu, fallback)
   !< The `weno-riemann` WENO-1 flux of one face written into the face array.
#include "adam_flume_fnl_riemann_face_store_body.INC"
   endsubroutine RIEMANN_FACE_STORE

   pure function RIEMANN_FACE_MASS(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic,   &
                                   with_mu, weno_zeps, weno_sigma, cc, tau, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the `weno-riemann` WENO-1 flux of one face.
#include "adam_flume_fnl_riemann_face_mass_body.INC"
   endfunction RIEMANN_FACE_MASS
#undef RIEMANN_FACE_POINT
#undef RIEMANN_FACE_STORE
#undef RIEMANN_FACE_MASS

#define RIEMANN_FACE_POINT riemann_face_point_s2
#define RIEMANN_FACE_STORE riemann_face_store_s2
#define RIEMANN_FACE_MASS riemann_face_mass_s2
   subroutine compute_riemann_face_fluxes_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, weno_kind, solver,     &
                                                 gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu,  &
                                                 q_aux_gpu, fl_gpu, fallbacks)
   !< `compute_riemann_face_fluxes_dev` for WENO-3 (`S = 2`).
#include "adam_flume_fnl_riemann_face_fluxes_kernel_body.INC"
   endsubroutine compute_riemann_face_fluxes_s2_dev

   subroutine add_gravity_edge_correction_s2_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, weno_kind, solver,     &
                                                 gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, &
                                                 q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-3 (`S = 2`).
#include "adam_flume_fnl_riemann_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s2_dev

   pure subroutine RIEMANN_FACE_POINT(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic, &
                                      with_mu, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl, fallback)
   !< The `weno-riemann` WENO-3 flux of one face (`S = 2`).
   use :: seth, only : weno_width => seth_weno3_js_interp_wr
   integer(I4P), parameter :: S = 2_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_riemann_face_point_body.INC"
   endsubroutine RIEMANN_FACE_POINT

   pure subroutine RIEMANN_FACE_STORE(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic, &
                                      with_mu, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu, fallback)
   !< The `weno-riemann` WENO-3 flux of one face written into the face array.
#include "adam_flume_fnl_riemann_face_store_body.INC"
   endsubroutine RIEMANN_FACE_STORE

   pure function RIEMANN_FACE_MASS(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic,   &
                                   with_mu, weno_zeps, weno_sigma, cc, tau, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the `weno-riemann` WENO-3 flux of one face.
#include "adam_flume_fnl_riemann_face_mass_body.INC"
   endfunction RIEMANN_FACE_MASS
#undef RIEMANN_FACE_POINT
#undef RIEMANN_FACE_STORE
#undef RIEMANN_FACE_MASS

#define RIEMANN_FACE_POINT riemann_face_point_s3
#define RIEMANN_FACE_STORE riemann_face_store_s3
#define RIEMANN_FACE_MASS riemann_face_mass_s3
   subroutine compute_riemann_face_fluxes_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, weno_kind, solver,     &
                                                 gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu,  &
                                                 q_aux_gpu, fl_gpu, fallbacks)
   !< `compute_riemann_face_fluxes_dev` for `S = 3` (WENO-5, TENO-5, and TENO-6, issue #186, 2.3).
#include "adam_flume_fnl_riemann_face_fluxes_kernel_body.INC"
   endsubroutine compute_riemann_face_fluxes_s3_dev

   subroutine add_gravity_edge_correction_s3_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, weno_kind, solver,     &
                                                 gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, &
                                                 q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_dev` for `S = 3` (WENO-5, TENO-5, and TENO-6, issue #186, 2.3).
#include "adam_flume_fnl_riemann_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s3_dev

   pure subroutine RIEMANN_FACE_POINT(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic, &
                                      with_mu, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl, fallback)
   !< The `weno-riemann` `S = 3` flux of one face (WENO-5, TENO-5, and TENO-6, issue #186, 2.3).
   use :: seth,             only : weno_width => seth_weno5_js_interp_wr
   use :: adam_weno_object, only : weno_teno5_interp_wr, weno_teno6_interp_wr
   integer(I4P), parameter :: S = 3_I4P !< WENO/TENO stencil half-width.
#define RIEMANN_S3_TENO
#include "adam_flume_fnl_riemann_face_point_body.INC"
#undef RIEMANN_S3_TENO
   endsubroutine RIEMANN_FACE_POINT

   pure subroutine RIEMANN_FACE_STORE(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic, &
                                      with_mu, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu, fallback)
   !< The `weno-riemann` `S = 3` flux of one face written into the face array.
#include "adam_flume_fnl_riemann_face_store_body.INC"
   endsubroutine RIEMANN_FACE_STORE

   pure function RIEMANN_FACE_MASS(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic,   &
                                   with_mu, weno_zeps, weno_sigma, cc, tau, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the `weno-riemann` `S = 3` flux of one face.
#include "adam_flume_fnl_riemann_face_mass_body.INC"
   endfunction RIEMANN_FACE_MASS
#undef RIEMANN_FACE_POINT
#undef RIEMANN_FACE_STORE
#undef RIEMANN_FACE_MASS

#define RIEMANN_FACE_POINT riemann_face_point_s4
#define RIEMANN_FACE_STORE riemann_face_store_s4
#define RIEMANN_FACE_MASS riemann_face_mass_s4
   subroutine compute_riemann_face_fluxes_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, weno_kind, solver,     &
                                                 gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu,  &
                                                 q_aux_gpu, fl_gpu, fallbacks)
   !< `compute_riemann_face_fluxes_dev` for WENO-7 (`S = 4`).
#include "adam_flume_fnl_riemann_face_fluxes_kernel_body.INC"
   endsubroutine compute_riemann_face_fluxes_s4_dev

   subroutine add_gravity_edge_correction_s4_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, weno_kind, solver,     &
                                                 gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, &
                                                 q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-7 (`S = 4`).
#include "adam_flume_fnl_riemann_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s4_dev

   pure subroutine RIEMANN_FACE_POINT(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic, &
                                      with_mu, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl, fallback)
   !< The `weno-riemann` WENO-7 flux of one face (`S = 4`).
   use :: seth, only : weno_width => seth_weno7_js_interp_wr
   integer(I4P), parameter :: S = 4_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_riemann_face_point_body.INC"
   endsubroutine RIEMANN_FACE_POINT

   pure subroutine RIEMANN_FACE_STORE(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic, &
                                      with_mu, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu, fallback)
   !< The `weno-riemann` WENO-7 flux of one face written into the face array.
#include "adam_flume_fnl_riemann_face_store_body.INC"
   endsubroutine RIEMANN_FACE_STORE

   pure function RIEMANN_FACE_MASS(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic,   &
                                   with_mu, weno_zeps, weno_sigma, cc, tau, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the `weno-riemann` WENO-7 flux of one face.
#include "adam_flume_fnl_riemann_face_mass_body.INC"
   endfunction RIEMANN_FACE_MASS
#undef RIEMANN_FACE_POINT
#undef RIEMANN_FACE_STORE
#undef RIEMANN_FACE_MASS

#define RIEMANN_FACE_POINT riemann_face_point_s5
#define RIEMANN_FACE_STORE riemann_face_store_s5
#define RIEMANN_FACE_MASS riemann_face_mass_s5
   subroutine compute_riemann_face_fluxes_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, weno_kind, solver,     &
                                                 gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc, tau, q_gpu,  &
                                                 q_aux_gpu, fl_gpu, fallbacks)
   !< `compute_riemann_face_fluxes_dev` for WENO-9 (`S = 5`).
#include "adam_flume_fnl_riemann_face_fluxes_kernel_body.INC"
   endsubroutine compute_riemann_face_fluxes_s5_dev

   subroutine add_gravity_edge_correction_s5_dev(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, weno_kind, solver,     &
                                                 gamma, ch, is_characteristic, weno_zeps, weno_sigma, cc, tau, ir, gd, &
                                                 q_gpu, q_aux_gpu, gc_gpu)
   !< `add_gravity_edge_correction_dev` for WENO-9 (`S = 5`).
#include "adam_flume_fnl_riemann_gravity_edge_kernel_body.INC"
   endsubroutine add_gravity_edge_correction_s5_dev

   pure subroutine RIEMANN_FACE_POINT(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic, &
                                      with_mu, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl, fallback)
   !< The `weno-riemann` WENO-9 flux of one face (`S = 5`).
   use :: seth, only : weno_width => seth_weno9_js_interp_wr
   integer(I4P), parameter :: S = 5_I4P !< WENO stencil half-width.
#include "adam_flume_fnl_riemann_face_point_body.INC"
   endsubroutine RIEMANN_FACE_POINT

   pure subroutine RIEMANN_FACE_STORE(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic, &
                                      with_mu, weno_zeps, weno_sigma, cc, tau, q_gpu, q_aux_gpu, fl_gpu, fallback)
   !< The `weno-riemann` WENO-9 flux of one face written into the face array.
#include "adam_flume_fnl_riemann_face_store_body.INC"
   endsubroutine RIEMANN_FACE_STORE

   pure function RIEMANN_FACE_MASS(d, di, dj, dk, ngc, b, i, j, k, weno_kind, solver, gamma, ch, is_characteristic,   &
                                   with_mu, weno_zeps, weno_sigma, cc, tau, ir, q_gpu, q_aux_gpu) result(fm)
   !< The mass component of the `weno-riemann` WENO-9 flux of one face.
#include "adam_flume_fnl_riemann_face_mass_body.INC"
   endfunction RIEMANN_FACE_MASS
#undef RIEMANN_FACE_POINT
#undef RIEMANN_FACE_STORE
#undef RIEMANN_FACE_MASS
