!< ADAM, FLUME pointwise barotropic Euler physics shared by the CPU and FNL backends (issue #100, M13 P3).
module adam_flume_euler_baro_library
!< ADAM, FLUME pointwise barotropic Euler physics shared by the CPU and FNL backends (issue #100, M13 P3).
!<
!< The body of adam_flume_euler_iso_library on a piecewise polytrope, `[eos] type = barotropic`: the energy slot is
!< inert (D-M13-1) and the EOS argument named `gamma` carries the id of the realm's table in
!< adam_flume_eos_tables_library (as a real). The eigensystem is RUTH's (bound in the body); the Roe average, the
!< conversion and the LLF/HLL/HLLC fluxes are RUTH's barotropic entry points, bound below through the four EOS hooks (the
!< table is ADAM's), with c = sqrt(dP/drho) of each state (issue #176, 3.3: the isothermal library binds RUTH's
!< isothermal entry points).

! FLUME modules
use :: adam_flume_eos_tables_library, only : barotropic_c2, barotropic_pressure
use :: adam_flume_parameters, only : IA_A, IA_H, IA_P, IA_R, IA_S, IA_T, IA_U, IA_V, IA_W, IQ_R, IQ_RE, IQ_RU, IQ_RV, &
                                     IQ_RW, NV_AUX_K=>NV_AUX, NV_AUX_BASE=>NV_AUX, NV_BASE=>NV_EULER, NV_K=>NV_EULER, &
                                     NV_POSITIVE=>NV_EULER
! third party modules
use :: penf,                  only : I4P, R8P
! RUTH's barotropic Euler system layer and solvers (issue #167): two under ADAM's names, the rest bound in the body
use :: ruth,                  only : compute_eigenvalues=>ruth_euler_baro_eigenvalues, compute_flux=>ruth_euler_baro_flux, &
                                     ruth_euler_baro_conservative_to_auxiliary, ruth_euler_baro_eigenvectors,               &
                                     ruth_euler_baro_hll, ruth_euler_baro_hllc, ruth_euler_baro_llf,                         &
                                     ruth_euler_baro_mean_density, ruth_euler_baro_primitive_to_conservative,                &
                                     ruth_euler_baro_roe_average, ruth_euler_baro_secant, ruth_euler_baro_secant_ok,         &
                                     ruth_euler_baro_speeds_einfeldt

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

   ! the bindings of RUTH's barotropic entry points: they evaluate the EOS hooks below (issue #176, 3.3: the isothermal
   ! library calls RUTH's isothermal entry points instead)
   pure subroutine compute_roe_average(gamma, qaL, qaR, roe)
   !< Compute the Roe average of two barotropic states (RUTH's): the speed of `eos_roe_sound_speed` and the pressure of
   !< the average density `sqrt(rho_L rho_R)`, both from the EOS hooks.
   real(R8P), intent(in)  :: gamma         !< EOS parameter (eos_arg).
   real(R8P), intent(in)  :: qaL(NV_AUX_K) !< Left state auxiliary variables.
   real(R8P), intent(in)  :: qaR(NV_AUX_K) !< Right state auxiliary variables.
   real(R8P), intent(out) :: roe(NV_AUX_K) !< Roe average.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_baro_roe_average(qaL=qaL, qaR=qaR,                                                                  &
                                    a=eos_roe_sound_speed(gamma=gamma, rhoL=qaL(IA_R), rhoR=qaR(IA_R), pL=qaL(IA_P), &
                                                          pR=qaR(IA_P)),                                             &
                                    p=eos_pressure(gamma=gamma, rho=sqrt(qaL(IA_R)) * sqrt(qaR(IA_R))), roe=roe)
   endsubroutine compute_roe_average

   pure subroutine compute_riemann_hll(gamma, d, qL, qR, f)
   !< Compute the HLL flux of two barotropic states in direction `d` (RUTH's): the pressures, the sound speeds and the
   !< sound speed of the Roe average (`eos_roe_sound_speed`) from the EOS hooks, as FLUME's own solver took them.
   real(R8P),    intent(in)  :: gamma    !< EOS parameter (eos_arg).
   integer(I4P), intent(in)  :: d        !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K) !< Right state.
   real(R8P),    intent(out) :: f(NV_K)  !< Flux.
   real(R8P)                 :: pL, pR   !< Pressures P(rho).
   real(R8P)                 :: aL, aR   !< Sound speeds sqrt(dP/drho).
   real(R8P)                 :: aRoe     !< Sound speed of the Roe average.
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma=gamma, rho=qL(IQ_R))
   pR = eos_pressure(gamma=gamma, rho=qR(IQ_R))
   aL = eos_sound_speed(gamma=gamma, rho=qL(IQ_R))
   aR = eos_sound_speed(gamma=gamma, rho=qR(IQ_R))
   aRoe = eos_roe_sound_speed(gamma=gamma, rhoL=qL(IQ_R), rhoR=qR(IQ_R), pL=pL, pR=pR)
   call ruth_euler_baro_hll(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, aRoe=aRoe, f=f)
   endsubroutine compute_riemann_hll

   pure subroutine compute_riemann_hllc(gamma, d, qL, qR, f)
   !< Compute the HLLC flux of two barotropic states in direction `d` (RUTH's): the pressures, the sound speeds and the
   !< sound speed of the Roe average (`eos_roe_sound_speed`) from the EOS hooks, as FLUME's own solver took them.
   real(R8P),    intent(in)  :: gamma    !< EOS parameter (eos_arg).
   integer(I4P), intent(in)  :: d        !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K) !< Right state.
   real(R8P),    intent(out) :: f(NV_K)  !< Flux.
   real(R8P)                 :: pL, pR   !< Pressures P(rho).
   real(R8P)                 :: aL, aR   !< Sound speeds sqrt(dP/drho).
   real(R8P)                 :: aRoe     !< Sound speed of the Roe average.
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma=gamma, rho=qL(IQ_R))
   pR = eos_pressure(gamma=gamma, rho=qR(IQ_R))
   aL = eos_sound_speed(gamma=gamma, rho=qL(IQ_R))
   aR = eos_sound_speed(gamma=gamma, rho=qR(IQ_R))
   aRoe = eos_roe_sound_speed(gamma=gamma, rhoL=qL(IQ_R), rhoR=qR(IQ_R), pL=pL, pR=pR)
   call ruth_euler_baro_hllc(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, aRoe=aRoe, f=f)
   endsubroutine compute_riemann_hllc

   pure subroutine compute_riemann_hllc_thornber(gamma, d, qL, qR, f)
   !< Barotropic HLLC flux with Thornber et al. (2008) low-Mach/low-Froude velocity-jump scaling (#186, 2.3).
   real(R8P),    intent(in)  :: gamma            !< EOS parameter (eos_arg).
   integer(I4P), intent(in)  :: d                !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K)         !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K)         !< Right state.
   real(R8P),    intent(out) :: f(NV_K)          !< Flux.
   real(R8P)                 :: mL(NV_K), mR(NV_K) !< Corrected states.
   real(R8P)                 :: pL, pR           !< Pressures P(rho).
   real(R8P)                 :: aL, aR, aRoe     !< Sound speeds and Roe sound speed.
   real(R8P)                 :: sL2, sR2, z      !< Squared speeds, local Mach/Froude number.
   real(R8P)                 :: vL, vR, vm, vd   !< Velocity component: sides, mean, scaled half-jump.
   integer(I4P)              :: c                !< Counter.
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma=gamma, rho=qL(IQ_R))
   pR = eos_pressure(gamma=gamma, rho=qR(IQ_R))
   aL = eos_sound_speed(gamma=gamma, rho=qL(IQ_R))
   aR = eos_sound_speed(gamma=gamma, rho=qR(IQ_R))
   aRoe = eos_roe_sound_speed(gamma=gamma, rhoL=qL(IQ_R), rhoR=qR(IQ_R), pL=pL, pR=pR)
   sL2 = (qL(IQ_RU)**2 + qL(IQ_RV)**2 + qL(IQ_RW)**2) / (qL(IQ_R) * qL(IQ_R))
   sR2 = (qR(IQ_RU)**2 + qR(IQ_RV)**2 + qR(IQ_RW)**2) / (qR(IQ_R) * qR(IQ_R))
   z = min(1._R8P, max(sqrt(sL2) / aL, sqrt(sR2) / aR))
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
   call ruth_euler_baro_hllc(d=d, qL=mL, qR=mR, pL=pL, pR=pR, aL=aL, aR=aR, aRoe=aRoe, f=f)
   endsubroutine compute_riemann_hllc_thornber

   pure subroutine compute_riemann_hllc_apc(gamma, d, qL, qR, f)
   !< Barotropic HLLC flux with Chen et al. (2022) anti-dissipation pressure correction (#186, 2.3).
   real(R8P),    intent(in)  :: gamma            !< EOS parameter (eos_arg).
   integer(I4P), intent(in)  :: d                !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K)         !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K)         !< Right state.
   real(R8P),    intent(out) :: f(NV_K)          !< Flux.
   real(R8P)                 :: qaL(NV_AUX_K), qaR(NV_AUX_K) !< Auxiliary states.
   real(R8P)                 :: pL, pR           !< Pressures P(rho).
   real(R8P)                 :: aL, aR, aRoe     !< Sound speeds and Roe sound speed.
   real(R8P)                 :: sL, sR           !< Einfeldt outer speeds.
   real(R8P)                 :: uL, uR, pd, z    !< Normal velocities, pressure-dissipation term, local Mach/Froude number.
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma=gamma, rho=qL(IQ_R))
   pR = eos_pressure(gamma=gamma, rho=qR(IQ_R))
   aL = eos_sound_speed(gamma=gamma, rho=qL(IQ_R))
   aR = eos_sound_speed(gamma=gamma, rho=qR(IQ_R))
   aRoe = eos_roe_sound_speed(gamma=gamma, rhoL=qL(IQ_R), rhoR=qR(IQ_R), pL=pL, pR=pR)
   call ruth_euler_baro_hllc(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, aRoe=aRoe, f=f)
   call ruth_euler_baro_conservative_to_auxiliary(q=qL, p=pL, t=0._R8P, a=aL, qa=qaL)
   call ruth_euler_baro_conservative_to_auxiliary(q=qR, p=pR, t=0._R8P, a=aR, qa=qaR)
   call ruth_euler_baro_speeds_einfeldt(d=d, qaL=qaL, qaR=qaR, aRoe=aRoe, sL=sL, sR=sR)
   if (.not.(sL < 0._R8P .and. sR > 0._R8P)) return
   z = min(1._R8P, max(sqrt(qaL(IA_U)**2 + qaL(IA_V)**2 + qaL(IA_W)**2) / aL, &
                       sqrt(qaR(IA_U)**2 + qaR(IA_V)**2 + qaR(IA_W)**2) / aR))
   uL = qaL(IA_U+d-1)
   uR = qaR(IA_U+d-1)
   pd = qL(IQ_R) * qR(IQ_R) * (sL - uL) * (sR - uR) * (uR - uL) / &
        (qR(IQ_R) * (sR - uR) - qL(IQ_R) * (sL - uL))
   f(IQ_RU+d-1) = f(IQ_RU+d-1) + (z - 1._R8P) * pd
   f(IQ_RE)     = 0._R8P
   endsubroutine compute_riemann_hllc_apc

   pure subroutine compute_riemann_llf(gamma, d, qL, qR, f)
   !< Compute the local Lax-Friedrichs (Rusanov) flux of two barotropic states in direction `d` (RUTH's): the pressures
   !< and the sound speeds from the EOS hooks, as FLUME's own solver took them.
   real(R8P),    intent(in)  :: gamma    !< EOS parameter (eos_arg).
   integer(I4P), intent(in)  :: d        !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K) !< Right state.
   real(R8P),    intent(out) :: f(NV_K)  !< Flux.
   real(R8P)                 :: pL, pR   !< Pressures P(rho).
   real(R8P)                 :: aL, aR   !< Sound speeds sqrt(dP/drho).
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma=gamma, rho=qL(IQ_R))
   pR = eos_pressure(gamma=gamma, rho=qR(IQ_R))
   aL = eos_sound_speed(gamma=gamma, rho=qL(IQ_R))
   aR = eos_sound_speed(gamma=gamma, rho=qR(IQ_R))
   call ruth_euler_baro_llf(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, f=f)
   endsubroutine compute_riemann_llf

   pure subroutine conservative_to_auxiliary(gamma, R, q, qa)
   !< Compute the auxiliary variables of a cell from its conservative variables (RUTH's): `p = P(rho)`, `a =
   !< sqrt(dP/drho)`, `T = P / (rho R)` from the EOS hooks, `H = 0` (no energy equation).
   real(R8P), intent(in)  :: gamma        !< EOS parameter (eos_arg).
   real(R8P), intent(in)  :: R            !< Gas constant.
   real(R8P), intent(in)  :: q(NV_K)      !< Conservative variables.
   real(R8P), intent(out) :: qa(NV_AUX_K) !< Auxiliary variables.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_baro_conservative_to_auxiliary(q=q, p=eos_pressure(gamma=gamma, rho=q(IQ_R)),                     &
                                                  t=eos_temperature(gamma=gamma, R=R, rho=q(IQ_R)),                 &
                                                  a=eos_sound_speed(gamma=gamma, rho=q(IQ_R)), qa=qa)
   endsubroutine conservative_to_auxiliary

   ! EOS hooks of the body: a piecewise polytrope, `gamma` = the table id
   pure function eos_pressure(gamma, rho) result(p)
   !< P(rho) of the table.
   real(R8P), intent(in) :: gamma !< Table id.
   real(R8P), intent(in) :: rho   !< Density.
   real(R8P)             :: p     !< Pressure.
   !$acc routine seq
   !$omp declare target

   p = barotropic_pressure(id=nint(gamma, I4P), rho=rho)
   endfunction eos_pressure

   pure function eos_temperature(gamma, R, rho) result(t)
   !< T = P / (rho R).
   real(R8P), intent(in) :: gamma !< Table id.
   real(R8P), intent(in) :: R     !< Gas constant.
   real(R8P), intent(in) :: rho   !< Density.
   real(R8P)             :: t     !< Temperature.
   !$acc routine seq
   !$omp declare target

   t = barotropic_pressure(id=nint(gamma, I4P), rho=rho) / (rho * R)
   endfunction eos_temperature

   pure function eos_sound_speed(gamma, rho) result(a)
   !< a = sqrt(dP/drho).
   real(R8P), intent(in) :: gamma !< Table id.
   real(R8P), intent(in) :: rho   !< Density.
   real(R8P)             :: a     !< Speed of sound.
   !$acc routine seq
   !$omp declare target

   a = sqrt(barotropic_c2(id=nint(gamma, I4P), rho=rho))
   endfunction eos_sound_speed

   pure function eos_roe_sound_speed(gamma, rhoL, rhoR, pL, pR) result(a)
   !< The speed of the Roe average, the secant sqrt([P] / [rho]): with it the Roe matrix satisfies [F] = A~ [U] for
   !< any P(rho). P increases with rho, so the secant is positive, between the two one-sided speeds of a segment and
   !< across breaks too. Below a relative density gap (RUTH's RUTH_BARO_SECANT_MIN, 1e-6 at double precision) the secant
   !< loses digits to cancellation (about eps / gap) while the mid-point speed errs by O(gap^2): there the speed is
   !< c(rho mean), both errors below 2e-10. The rule is RUTH's (`ruth_euler_baro_secant_ok`, `_secant`, `_mean_density`,
   !< issue #176, 3.2); the table's c^2 is evaluated only on the mean branch, as before.
   real(R8P), intent(in) :: gamma      !< Table id.
   real(R8P), intent(in) :: rhoL, rhoR !< Densities.
   real(R8P), intent(in) :: pL, pR     !< Pressures.
   real(R8P)             :: a          !< Speed of sound of the average.
   !$acc routine seq
   !$omp declare target

   if (ruth_euler_baro_secant_ok(rhoL=rhoL, rhoR=rhoR)) then
      a = ruth_euler_baro_secant(rhoL=rhoL, rhoR=rhoR, pL=pL, pR=pR)
   else
      a = sqrt(barotropic_c2(id=nint(gamma, I4P), rho=ruth_euler_baro_mean_density(rhoL=rhoL, rhoR=rhoR)))
   endif
   endfunction eos_roe_sound_speed
endmodule adam_flume_euler_baro_library
