!< ADAM, FLUME FNL device kernels of the ideal MHD with GLM cleaning model.

#include "fundal.H"

module adam_flume_fnl_mhd_glm_kernels
!< ADAM, FLUME FNL device kernels of the ideal MHD with GLM cleaning model.
!<
!< The model-agnostic auxiliary-variables kernel (`adam_flume_fnl_aux_kernels_agnostic.INC`) and the MHD dt and
!< conservation kernels (`adam_flume_fnl_mhd_kernels_agnostic.INC`) instantiated with `NV_K = NV_MHD_GLM`,
!< `NV_AUX_K = NV_AUX_MHD` (issue #41, section 4). The face-flux kernel is the shared body with the MHD
!< split (M2-P3). Same kernel rules as `adam_flume_fnl_kernels` (issue #35, D-11/D-12).

! ADAM classes, libraries, parameters
use :: gideon,                     only : gideon_fd_d1_c
! ADAM FNL classes, libraries
! FLUME modules
use :: adam_flume_dissipation_library, only : dissipative_diffusivity
use :: adam_flume_mhd_library, only : compute_face_flux_back_projection=>mhd_glm_face_flux_back_projection, &
                                      conservative_to_auxiliary=>mhd_conservative_to_auxiliary,             &
                                      mhd_fast_speed, mhd_glm_face_split_fluxes, mhd_sum3
use :: adam_flume_parameters,  only : IA_P, IA_R, IA_T, IA_U, IA_V, IA_W, IQ_BX, IQ_BY, IQ_BZ, IQ_PSI, IQ_R, IQ_RE, IQ_RU, IQ_RV, &
                                      IQ_RW, NV_AUX_K=>NV_AUX_MHD, NV_K=>NV_MHD_GLM,                         &
                                      POSITIVITY_LIMITER_KAPPA, S_MAX
! third party modules
use :: penf,                   only : I4P, I8P, R8P

implicit none
private
public :: add_glm_damping_dev
public :: apply_floors_dev
public :: blend_inadmissible_ghosts_dev
public :: compute_conservation_dev
public :: compute_divb_norms_dev
public :: add_gravity_edge_correction_dev
public :: compute_face_fluxes_dev
public :: compute_lambda_max_dev
public :: compute_lambda_max_dissipative_dev
public :: compute_q_aux_dev
public :: count_nonfinite_dev
public :: compute_speed_max_dev

contains
   ! public procedures
#include "adam_flume_fnl_face_kernels_agnostic.INC"

#include "adam_flume_fnl_aux_kernels_agnostic.INC"

#include "adam_flume_fnl_mhd_kernels_agnostic.INC"

#include "adam_flume_fnl_ghost_kernels_agnostic.INC"

   subroutine add_glm_damping_dev(ni, nj, nk, ngc, blocks_number, damping, q_gpu, dq_gpu)
   !< Add the GLM damping source to the residuals of the interior cells, `dq(psi) = dq(psi) - (c_h^2 / c_p^2) psi`
   !< (mixed GLM, Dedner et al. 2002; issue #41, section 3.1): a local source, in every Runge-Kutta stage and never in
   !< the fluxes, so the reflux and the conservation of the other variables are untouched.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                    !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                      !< Actual blocks number.
   real(R8P),    intent(in)    :: damping                            !< Damping rate c_h^2 / c_p^2.
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Conservative variables.
   real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Residuals.
   integer(I4P)                :: b, i, j, k                         !< Counters.

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu,dq_gpu) &
   !$acc& firstprivate(ni,nj,nk,blocks_number,damping)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu,dq_gpu) &
   !$omp& firstprivate(ni,nj,nk,blocks_number,damping)
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, blocks_number
      dq_gpu(b,i,j,k,IQ_PSI) = dq_gpu(b,i,j,k,IQ_PSI) - damping * q_gpu(b,i,j,k,IQ_PSI)
   enddo
   enddo
   enddo
   enddo
   endsubroutine add_glm_damping_dev

   ! private procedures
   pure subroutine face_split_fluxes(gamma, ch, d, S, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< Split adapter of the shared face kernel (issue #41, M2-P3): the MHD split with GLM cleaning.
   real(R8P),    intent(in)  :: gamma                          !< Specific heats ratio.
   real(R8P),    intent(in)  :: ch                             !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d                              !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                              !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic              !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                        !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_K,1-S:S)                 !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_K,1-S:S)            !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_K)         !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_K,NV_K)                  !< Right eigenvectors.
   real(R8P),    intent(out) :: mu(NV_K)                       !< Magnitude of each field (WENO descaler).
   !$acc routine seq
   !$omp declare target

   call mhd_glm_face_split_fluxes(ch=ch, gamma=gamma, d=d, S=S, is_characteristic=is_characteristic, with_mu=with_mu, qs=qs, &
                                  qas=qas, fsplit=fsplit, er=er, mu=mu)
   endsubroutine face_split_fluxes

   pure function cleaning_energy(q) result(e)
   !< Cleaning-energy adapter of the floors kernel: zero, `psi` (if any) is not part of the energy of this model.
   real(R8P), intent(in) :: q(NV_K) !< Conservative variables.
   real(R8P)             :: e       !< Cleaning energy.
   !$acc routine seq
   !$omp declare target

   e = 0._R8P
   endfunction cleaning_energy

   pure function internal_energy(q) result(e)
   !< Internal-energy adapter of the ghost positivity blend: `E` minus the kinetic and magnetic energies, per unit volume
   !< (the mixed GLM keeps `psi` out of the energy).
   real(R8P), intent(in) :: q(NV_K) !< Conservative variables.
   real(R8P)             :: e       !< Internal energy per unit volume.
   !$acc routine seq
   !$omp declare target

   e = q(IQ_RE) - 0.5_R8P * mhd_sum3(q(IQ_RU)**2, q(IQ_RV)**2, q(IQ_RW)**2) / q(IQ_R) - &
       0.5_R8P * mhd_sum3(q(IQ_BX)**2, q(IQ_BY)**2, q(IQ_BZ)**2)
   endfunction internal_energy
endmodule adam_flume_fnl_mhd_glm_kernels
