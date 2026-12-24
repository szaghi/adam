   ! Model- and solver-agnostic CPU face-flux loop of the scheme `weno-riemann` (issue #47): the body shared by every
   ! per-(model, solver) kernel module.
   !
   ! Included in the `contains` part of `adam_flume_cpu_<model>_<solver>_kernels`, which provides, by use association:
   ! `NV_K`, `NV_AUX_K` (compile-time constants sizing every local array), `weno_object` (the WENO
   ! configuration), and four adapters with one argument list for every model (the GLM cleaning speed
   ! `ch` is ignored by the models without cleaning): `face_interpolation_fields` (the stencil fields to interpolate, in
   ! the WENO upwind layout), `face_states` (the conservative face states, with the first-order fallback),
   ! `riemann_flux` (or `riemann_flux_hllc` when `RIEMANN_HLLC_LOWMACH` is defined, #186 2.3) and `cell_flux`
   ! (the physical flux of a cell).
   !
   ! One kernel per stencil width, as on FNL (issue #139, S3a, decision D3): `_s1` ... `_s5` (`S = 1..5`). Because
   ! `WENO-5` (`kernel_id = 3`), `TENO-5` (`kernel_id = 6`), and `TENO-6` (`kernel_id = 7`) share the identical stencil
   ! half-width `S = 3` (`-2..3`), `_s3` dispatches among `seth_weno5_js_interp_wr`, `weno_teno5_interp_wr`, and
   ! `weno_teno6_interp_wr` via `weno%kernel_id` (`#define RIEMANN_S3_TENO`, #186 2.3).

   subroutine compute_riemann_face_fluxes(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                          is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   !< Compute the `weno-riemann` face fluxes of direction `d`.
   integer(I4P),      intent(in)    :: d                                 !< Direction, 1=x, 2=y, 3=z.
   integer(I4P),      intent(in)    :: di, dj, dk                        !< Unit step along `d`.
   integer(I4P),      intent(in)    :: ni, nj, nk, ngc                   !< Grid dimensions.
   integer(I4P),      intent(in)    :: blocks_number                     !< Actual blocks number.
   integer(I4P),      intent(in)    :: solver                            !< Riemann solver id (`RIEMANN_SOLVER_*`).
   real(R8P),         intent(in)    :: gamma                             !< Specific heats ratio.
   real(R8P),         intent(in)    :: ch                                !< GLM cleaning speed (models with GLM only).
   logical,           intent(in)    :: is_characteristic                 !< Characteristic (or primitive) variables.
   type(weno_object), intent(in)    :: weno                              !< WENO coefficients.
   real(R8P),         intent(in)    :: cc(3)                             !< Correction coefficients.
   real(R8P),         intent(in)    :: tau                               !< Sensor threshold.
   real(R8P),         intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Conservative variables.
   real(R8P),         intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Auxiliary variables.
   real(R8P),         intent(inout) :: fl(1:,1-di:,1-dj:,1-dk:,1:)       !< Face fluxes of direction `d`.
   integer(I4P),      intent(out)   :: fallbacks                         !< Faces whose Riemann solver fell back.

   select case(weno%kernel_id)
   case(1)       ; call compute_riemann_face_fluxes_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, &
                                                       ch, is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   case(2)       ; call compute_riemann_face_fluxes_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, &
                                                       ch, is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   case(3, 6, 7) ; call compute_riemann_face_fluxes_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, &
                                                       ch, is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   case(4)       ; call compute_riemann_face_fluxes_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, &
                                                       ch, is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   case(5)       ; call compute_riemann_face_fluxes_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, &
                                                       ch, is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   case default  ; error stop 'compute_riemann_face_fluxes: unknown WENO/TENO kernel_id'
   endselect
   endsubroutine compute_riemann_face_fluxes

   subroutine compute_riemann_face_fluxes_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                             is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   !< `compute_riemann_face_fluxes` for WENO-1 (`S = 1`).
   use :: seth, only : weno_width => seth_weno1_js_interp_wr
   integer(I4P), parameter :: S = 1_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_riemann_face_fluxes_body.INC"
   endsubroutine compute_riemann_face_fluxes_s1

   subroutine compute_riemann_face_fluxes_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                             is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   !< `compute_riemann_face_fluxes` for WENO-3 (`S = 2`).
   use :: seth, only : weno_width => seth_weno3_js_interp_wr
   integer(I4P), parameter :: S = 2_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_riemann_face_fluxes_body.INC"
   endsubroutine compute_riemann_face_fluxes_s2

   subroutine compute_riemann_face_fluxes_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                             is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   !< `compute_riemann_face_fluxes` for `S = 3` (WENO-5, TENO-5, and TENO-6, issue #186, 2.3).
   use :: seth,             only : weno_width => seth_weno5_js_interp_wr
   use :: adam_weno_object, only : weno_teno5_interp_wr, weno_teno6_interp_wr
   integer(I4P), parameter :: S = 3_I4P !< WENO/TENO stencil half-width.
#define RIEMANN_S3_TENO
#include "adam_flume_cpu_riemann_face_fluxes_body.INC"
#undef RIEMANN_S3_TENO
   endsubroutine compute_riemann_face_fluxes_s3

   subroutine compute_riemann_face_fluxes_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                             is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   !< `compute_riemann_face_fluxes` for WENO-7 (`S = 4`).
   use :: seth, only : weno_width => seth_weno7_js_interp_wr
   integer(I4P), parameter :: S = 4_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_riemann_face_fluxes_body.INC"
   endsubroutine compute_riemann_face_fluxes_s4

   subroutine compute_riemann_face_fluxes_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                             is_characteristic, weno, cc, tau, q, q_aux, fl, fallbacks)
   !< `compute_riemann_face_fluxes` for WENO-9 (`S = 5`).
   use :: seth, only : weno_width => seth_weno9_js_interp_wr
   integer(I4P), parameter :: S = 5_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_riemann_face_fluxes_body.INC"
   endsubroutine compute_riemann_face_fluxes_s5

   subroutine add_gravity_edge_correction(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                          is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   !< Add the faces beyond the block to the gravity energy correction of direction `d` (issue #73, M7-G2a).
   integer(I4P),      intent(in)    :: d                                 !< Direction, 1=x, 2=y, 3=z.
   integer(I4P),      intent(in)    :: di, dj, dk                        !< Unit step along `d`.
   integer(I4P),      intent(in)    :: ni, nj, nk, ngc                   !< Grid dimensions.
   integer(I4P),      intent(in)    :: blocks_number                     !< Actual blocks number.
   integer(I4P),      intent(in)    :: solver                            !< Riemann solver id (`RIEMANN_SOLVER_*`).
   real(R8P),         intent(in)    :: gamma                             !< Specific heats ratio.
   real(R8P),         intent(in)    :: ch                                !< GLM cleaning speed (models with GLM only).
   logical,           intent(in)    :: is_characteristic                 !< Characteristic (or primitive) variables.
   type(weno_object), intent(in)    :: weno                              !< WENO coefficients.
   real(R8P),         intent(in)    :: cc(3)                             !< Correction coefficients.
   real(R8P),         intent(in)    :: tau                               !< Sensor threshold.
   integer(I4P),      intent(in)    :: ir                                !< Index of the density (mass) variable.
   real(R8P),         intent(in)    :: gd                                !< Gravity along `d`.
   real(R8P),         intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Conservative variables.
   real(R8P),         intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Auxiliary variables.
   real(R8P),         intent(inout) :: gc(1:,1-ngc:,1-ngc:,1-ngc:,1:)    !< Gravity energy correction [1, ...].

   select case(weno%kernel_id)
   case(1)       ; call add_gravity_edge_correction_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, &
                                                       ch, is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   case(2)       ; call add_gravity_edge_correction_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, &
                                                       ch, is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   case(3, 6, 7) ; call add_gravity_edge_correction_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, &
                                                       ch, is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   case(4)       ; call add_gravity_edge_correction_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, &
                                                       ch, is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   case(5)       ; call add_gravity_edge_correction_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, &
                                                       ch, is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   case default  ; error stop 'add_gravity_edge_correction: unknown WENO/TENO kernel_id'
   endselect
   endsubroutine add_gravity_edge_correction

   subroutine add_gravity_edge_correction_s1(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                             is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for WENO-1 (`S = 1`).
   use :: seth, only : weno_width => seth_weno1_js_interp_wr
   integer(I4P), parameter :: S = 1_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_riemann_gravity_edge_body.INC"
   endsubroutine add_gravity_edge_correction_s1

   subroutine add_gravity_edge_correction_s2(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                             is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for WENO-3 (`S = 2`).
   use :: seth, only : weno_width => seth_weno3_js_interp_wr
   integer(I4P), parameter :: S = 2_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_riemann_gravity_edge_body.INC"
   endsubroutine add_gravity_edge_correction_s2

   subroutine add_gravity_edge_correction_s3(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                             is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for `S = 3` (WENO-5, TENO-5, and TENO-6, issue #186, 2.3).
   use :: seth,             only : weno_width => seth_weno5_js_interp_wr
   use :: adam_weno_object, only : weno_teno5_interp_wr, weno_teno6_interp_wr
   integer(I4P), parameter :: S = 3_I4P !< WENO/TENO stencil half-width.
#define RIEMANN_S3_TENO
#include "adam_flume_cpu_riemann_gravity_edge_body.INC"
#undef RIEMANN_S3_TENO
   endsubroutine add_gravity_edge_correction_s3

   subroutine add_gravity_edge_correction_s4(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                             is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for WENO-7 (`S = 4`).
   use :: seth, only : weno_width => seth_weno7_js_interp_wr
   integer(I4P), parameter :: S = 4_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_riemann_gravity_edge_body.INC"
   endsubroutine add_gravity_edge_correction_s4

   subroutine add_gravity_edge_correction_s5(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, solver, gamma, ch, &
                                             is_characteristic, weno, cc, tau, ir, gd, q, q_aux, gc)
   !< `add_gravity_edge_correction` for WENO-9 (`S = 5`).
   use :: seth, only : weno_width => seth_weno9_js_interp_wr
   integer(I4P), parameter :: S = 5_I4P !< WENO stencil half-width.
#include "adam_flume_cpu_riemann_gravity_edge_body.INC"
   endsubroutine add_gravity_edge_correction_s5
