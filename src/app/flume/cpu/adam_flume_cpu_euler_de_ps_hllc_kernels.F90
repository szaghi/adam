!< ADAM, FLUME CPU kernels of the Euler model with dual energy and scalars with the HLLC Riemann solver (scheme `weno-riemann`).

module adam_flume_cpu_euler_de_ps_hllc_kernels
!< ADAM, FLUME CPU kernels of the Euler model with dual energy and scalars with the HLLC Riemann solver (scheme `weno-riemann`).
!<
!< The model- and solver-agnostic face loop (`adam_flume_cpu_riemann_face_kernels_agnostic.INC`, issue #47) instantiated
!< on the Euler physics and the HLLC solver (Einfeldt and Batten speeds): the local arrays are sized by the Euler constants
!< `NV_K = NV_EULER_DE_PS`, `NV_AUX_K = NV_AUX_DE_PS`, and the four adapters call the Euler library.

! ADAM classes, libraries, parameters
use :: adam_weno_object,         only : weno_object
! FLUME modules
use :: adam_flume_euler_de_ps_library, only : compute_face_interpolation_fields, compute_face_states, compute_flux, &
                                              compute_riemann_hllc, compute_riemann_hllc_apc,                       &
                                              compute_riemann_hllc_thornber
use :: adam_flume_parameters,          only : HLLC_KIND_APC, HLLC_KIND_THORNBER, NV_AUX_K=>NV_AUX_DE_PS, &
                                              NV_K=>NV_EULER_DE_PS, S_MAX
! third party modules
use :: penf,                     only : I4P, R8P

implicit none
private
public :: add_gravity_edge_correction, compute_riemann_face_fluxes

contains
   ! public procedures
#define RIEMANN_HLLC_LOWMACH
#include "adam_flume_cpu_riemann_face_kernels_agnostic.INC"
#undef RIEMANN_HLLC_LOWMACH

   ! private procedures
   pure subroutine face_interpolation_fields(gamma, ch, d, S, is_characteristic, with_mu, qs, qas, fint, er, mu)
   !< Interpolation-fields adapter of the shared face kernel: the Euler fields, `ch` unused.
   real(R8P),    intent(in)  :: gamma                        !< Specific heats ratio.
   real(R8P),    intent(in)  :: ch                           !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d                            !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                            !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic            !< Characteristic (or primitive) variables.
   logical,      intent(in)  :: with_mu                      !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_K,1-S:S)               !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_K,1-S:S)          !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fint(2,1-S:S-1,NV_K)         !< Fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_K,NV_K)                !< Right eigenvectors.
   real(R8P),    intent(out) :: mu(NV_K)                     !< Magnitude of each field (WENO descaler).
   !$acc routine seq
   !$omp declare target

   call compute_face_interpolation_fields(gamma=gamma, d=d, S=S, is_characteristic=is_characteristic, with_mu=with_mu, qs=qs, &
                                          qas=qas, fint=fint, er=er, mu=mu)
   endsubroutine face_interpolation_fields

   pure subroutine face_states(gamma, ch, is_characteristic, er, vr, q0, q1, qL, qR)
   !< Face-states adapter of the shared face kernel: the Euler states, `ch` unused.
   real(R8P), intent(in)  :: gamma             !< Specific heats ratio.
   real(R8P), intent(in)  :: ch                !< GLM cleaning speed.
   logical,   intent(in)  :: is_characteristic !< Characteristic (or primitive) variables.
   real(R8P), intent(in)  :: er(NV_K,NV_K)     !< Right eigenvectors.
   real(R8P), intent(in)  :: vr(2,NV_K)        !< Interpolated fields.
   real(R8P), intent(in)  :: q0(NV_K)          !< Conservative variables of cell 0.
   real(R8P), intent(in)  :: q1(NV_K)          !< Conservative variables of cell 1.
   real(R8P), intent(out) :: qL(NV_K)          !< Left state.
   real(R8P), intent(out) :: qR(NV_K)          !< Right state.
   !$acc routine seq
   !$omp declare target

   call compute_face_states(gamma=gamma, is_characteristic=is_characteristic, er=er, vr=vr, q0=q0, q1=q1, qL=qL, qR=qR)
   endsubroutine face_states

   pure subroutine riemann_flux_hllc(solver, gamma, d, qL, qR, f, fallback)
   !< Riemann-solver adapter of the shared face kernel: Euler-DE-PS HLLC and low-Mach Thornber/APC variants (#186, 2.3).
   integer(I4P), intent(in)  :: solver   !< Riemann solver id (`RIEMANN_SOLVER_HLLC*`).
   real(R8P),    intent(in)  :: gamma    !< Specific heats ratio.
   integer(I4P), intent(in)  :: d        !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K) !< Right state.
   real(R8P),    intent(out) :: f(NV_K)  !< Flux.
   logical,      intent(out) :: fallback !< Fallback flag (always false).
   !$acc routine seq
   !$omp declare target

   select case(solver)
   case(HLLC_KIND_THORNBER)
      call compute_riemann_hllc_thornber(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   case(HLLC_KIND_APC)
      call compute_riemann_hllc_apc(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   case default
      call compute_riemann_hllc(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   endselect
   fallback = .false.
   endsubroutine riemann_flux_hllc

   pure subroutine cell_flux(gamma, ch, d, q, qa, f)
   !< Cell-flux adapter of the shared face kernel: the Euler physical flux, `gamma` and `ch` unused.
   real(R8P),    intent(in)  :: gamma        !< Specific heats ratio.
   real(R8P),    intent(in)  :: ch           !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d            !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: q(NV_K)      !< Conservative variables.
   real(R8P),    intent(in)  :: qa(NV_AUX_K) !< Auxiliary variables.
   real(R8P),    intent(out) :: f(NV_K)      !< Physical flux.
   !$acc routine seq
   !$omp declare target

   call compute_flux(d=d, q=q, qa=qa, f=f)
   endsubroutine cell_flux
endmodule adam_flume_cpu_euler_de_ps_hllc_kernels
