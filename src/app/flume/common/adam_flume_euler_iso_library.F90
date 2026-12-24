!< ADAM, FLUME pointwise isothermal Euler physics shared by the CPU and FNL backends (issue #100, M13).
module adam_flume_euler_iso_library
!< ADAM, FLUME pointwise isothermal Euler physics shared by the CPU and FNL backends (issue #100, M13).
!<
!< Every routine is `pure`, takes explicit-size dummies and is tagged `!$acc routine seq` + `!$omp declare target`,
!< like adam_flume_euler_library, whose public interface it repeats routine by routine (the model-agnostic kernel
!< bodies call either one). Isothermal gas, `p = c0^2 rho`, `a = c0`: the energy slot is inert (D-M13-1), and the EOS
!< argument named `gamma` carries c0^2. The eigensystem is RUTH's barotropic one (bound in the body), the Roe average, the
!< conversion and the fluxes RUTH's isothermal entry points, `ruth_euler_iso_*` with `c02 = gamma` (issue #176, 3.3): the
!< isothermal closure is RUTH's, and this module has no EOS hook.

! FLUME modules
use :: adam_flume_parameters, only : IA_A, IA_H, IA_P, IA_R, IA_S, IA_T, IA_U, IA_V, IA_W, IQ_R, IQ_RE, IQ_RU, IQ_RV, &
                                     IQ_RW, NV_AUX_K=>NV_AUX, NV_AUX_BASE=>NV_AUX, NV_BASE=>NV_EULER, NV_K=>NV_EULER, &
                                     NV_POSITIVE=>NV_EULER
! third party modules
use :: penf,                  only : I4P, R8P
! RUTH's barotropic Euler system layer (issue #167): two under ADAM's names, the rest bound in the body; the Roe average,
! the conversion and the LLF, HLL and HLLC fluxes are RUTH's isothermal entry points, which hold the closure (issue #176)
use :: ruth,                  only : compute_eigenvalues=>ruth_euler_baro_eigenvalues, compute_flux=>ruth_euler_baro_flux, &
                                     ruth_euler_baro_eigenvectors, ruth_euler_baro_primitive_to_conservative,              &
                                     ruth_euler_baro_speeds_einfeldt,                                                      &
                                     ruth_euler_iso_conservative_to_auxiliary, ruth_euler_iso_hll, ruth_euler_iso_hllc,    &
                                     ruth_euler_iso_llf, ruth_euler_iso_roe_average

implicit none
private
public :: compute_eigenvalues
public :: compute_eigenvectors
public :: compute_face_flux_back_projection
public :: compute_face_interpolation_fields
public :: compute_face_split_fluxes
public :: compute_face_split_fluxes_6
public :: compute_face_states
public :: compute_flux
public :: compute_riemann_hll
public :: compute_riemann_hllc
public :: compute_riemann_hllc_apc
public :: compute_riemann_hllc_thornber
public :: compute_riemann_llf
public :: compute_roe_average
public :: conservative_to_auxiliary
public :: primitive_to_conservative

contains
#include "adam_flume_euler_iso_library_body.INC"

   ! RUTH's isothermal entry points under ADAM's names and dummies (issue #176, 3.3)
   pure subroutine compute_roe_average(gamma, qaL, qaR, roe)
   !< Compute the Roe average of two isothermal states (RUTH's): sound speed c0, pressure `c0^2 sqrt(rho_L rho_R)`.
   real(R8P), intent(in)  :: gamma         !< c0^2 (eos_arg).
   real(R8P), intent(in)  :: qaL(NV_AUX_K) !< Left state auxiliary variables.
   real(R8P), intent(in)  :: qaR(NV_AUX_K) !< Right state auxiliary variables.
   real(R8P), intent(out) :: roe(NV_AUX_K) !< Roe average.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_iso_roe_average(c02=gamma, qaL=qaL, qaR=qaR, roe=roe)
   endsubroutine compute_roe_average

   pure subroutine compute_riemann_hll(gamma, d, qL, qR, f)
   !< Compute the HLL flux of two isothermal states in direction `d` (RUTH's, Einfeldt's speeds with `a~ = c0`).
   real(R8P),    intent(in)  :: gamma    !< c0^2 (eos_arg).
   integer(I4P), intent(in)  :: d        !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K) !< Right state.
   real(R8P),    intent(out) :: f(NV_K)  !< Flux.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_iso_hll(c02=gamma, d=d, qL=qL, qR=qR, f=f)
   endsubroutine compute_riemann_hll

   pure subroutine compute_riemann_hllc(gamma, d, qL, qR, f)
   !< Compute the HLLC flux of two isothermal states in direction `d` (RUTH's, Einfeldt's speeds with `a~ = c0`).
   real(R8P),    intent(in)  :: gamma    !< c0^2 (eos_arg).
   integer(I4P), intent(in)  :: d        !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K) !< Right state.
   real(R8P),    intent(out) :: f(NV_K)  !< Flux.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_iso_hllc(c02=gamma, d=d, qL=qL, qR=qR, f=f)
   endsubroutine compute_riemann_hllc

   pure subroutine compute_riemann_hllc_thornber(gamma, d, qL, qR, f)
   !< Isothermal HLLC flux with Thornber et al. (2008) low-Mach velocity-jump scaling (#186, 2.3).
   real(R8P),    intent(in)  :: gamma        !< c0^2 (eos_arg).
   integer(I4P), intent(in)  :: d            !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K)     !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K)     !< Right state.
   real(R8P),    intent(out) :: f(NV_K)      !< Flux.
   real(R8P)                 :: mL(NV_K), mR(NV_K) !< Corrected states.
   real(R8P)                 :: a, z         !< Sound speed, local Mach number.
   real(R8P)                 :: sL2, sR2     !< Squared speeds.
   real(R8P)                 :: vL, vR, vm, vd !< Velocity component: sides, mean, scaled half-jump.
   integer(I4P)              :: c            !< Counter.
   !$acc routine seq
   !$omp declare target

   a = sqrt(gamma)
   sL2 = (qL(IQ_RU)**2 + qL(IQ_RV)**2 + qL(IQ_RW)**2) / (qL(IQ_R) * qL(IQ_R))
   sR2 = (qR(IQ_RU)**2 + qR(IQ_RV)**2 + qR(IQ_RW)**2) / (qR(IQ_R) * qR(IQ_R))
   z = min(1._R8P, max(sqrt(sL2) / a, sqrt(sR2) / a))
   mL(IQ_R) = qL(IQ_R)
   mR(IQ_R) = qR(IQ_R)
   do c=0, 2
      vL = qL(IQ_RU+c) / qL(IQ_R)
      vR = qR(IQ_RU+c) / qR(IQ_R)
      vm = 0.5_R8P * (vL + vR)
      vd = 0.5_R8P * z * (vL - vR)
      mL(IQ_RU+c) = qL(IQ_R) * (vm + vd)
      mR(IQ_RU+c) = qR(IQ_R) * (vm - vd)
   enddo
   mL(IQ_RE) = 0._R8P
   mR(IQ_RE) = 0._R8P
   call ruth_euler_iso_hllc(c02=gamma, d=d, qL=mL, qR=mR, f=f)
   endsubroutine compute_riemann_hllc_thornber

   pure subroutine compute_riemann_hllc_apc(gamma, d, qL, qR, f)
   !< Isothermal HLLC flux with Chen et al. (2022) anti-dissipation pressure correction (#186, 2.3).
   real(R8P),    intent(in)  :: gamma            !< c0^2 (eos_arg).
   integer(I4P), intent(in)  :: d                !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K)         !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K)         !< Right state.
   real(R8P),    intent(out) :: f(NV_K)          !< Flux.
   real(R8P)                 :: qaL(NV_AUX_K), qaR(NV_AUX_K) !< Auxiliary states.
   real(R8P)                 :: sL, sR           !< Einfeldt outer speeds.
   real(R8P)                 :: uL, uR, pd, z    !< Normal velocities, pressure-dissipation term, local Mach number.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_iso_hllc(c02=gamma, d=d, qL=qL, qR=qR, f=f)
   call ruth_euler_iso_conservative_to_auxiliary(c02=gamma, R=1._R8P, q=qL, qa=qaL)
   call ruth_euler_iso_conservative_to_auxiliary(c02=gamma, R=1._R8P, q=qR, qa=qaR)
   call ruth_euler_baro_speeds_einfeldt(d=d, qaL=qaL, qaR=qaR, aRoe=qaL(IA_A), sL=sL, sR=sR)
   if (.not.(sL < 0._R8P .and. sR > 0._R8P)) return
   z = min(1._R8P, max(sqrt(qaL(IA_U)**2 + qaL(IA_V)**2 + qaL(IA_W)**2) / qaL(IA_A), &
                       sqrt(qaR(IA_U)**2 + qaR(IA_V)**2 + qaR(IA_W)**2) / qaR(IA_A)))
   uL = qaL(IA_U+d-1)
   uR = qaR(IA_U+d-1)
   pd = qL(IQ_R) * qR(IQ_R) * (sL - uL) * (sR - uR) * (uR - uL) / &
        (qR(IQ_R) * (sR - uR) - qL(IQ_R) * (sL - uL))
   f(IQ_RU+d-1) = f(IQ_RU+d-1) + (z - 1._R8P) * pd
   f(IQ_RE)     = 0._R8P
   endsubroutine compute_riemann_hllc_apc

   pure subroutine compute_riemann_llf(gamma, d, qL, qR, f)
   !< Compute the local Lax-Friedrichs (Rusanov) flux of two isothermal states in direction `d` (RUTH's, `max|u_n| + c0`).
   real(R8P),    intent(in)  :: gamma    !< c0^2 (eos_arg).
   integer(I4P), intent(in)  :: d        !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K) !< Right state.
   real(R8P),    intent(out) :: f(NV_K)  !< Flux.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_iso_llf(c02=gamma, d=d, qL=qL, qR=qR, f=f)
   endsubroutine compute_riemann_llf

   pure subroutine conservative_to_auxiliary(gamma, R, q, qa)
   !< Compute the auxiliary variables of a cell (RUTH's): `p = c0^2 rho`, `T = c0^2 / R`, `a = c0`, `H = 0`.
   real(R8P), intent(in)  :: gamma        !< c0^2 (eos_arg).
   real(R8P), intent(in)  :: R            !< Gas constant.
   real(R8P), intent(in)  :: q(NV_K)      !< Conservative variables.
   real(R8P), intent(out) :: qa(NV_AUX_K) !< Auxiliary variables.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_iso_conservative_to_auxiliary(c02=gamma, R=R, q=q, qa=qa)
   endsubroutine conservative_to_auxiliary
endmodule adam_flume_euler_iso_library
