!< ADAM, FLUME pointwise barotropic MHD physics and Riemann solvers shared by the CPU and FNL backends (issue #100, M13 P5).
module adam_flume_mhd_baro_library
!< ADAM, FLUME pointwise barotropic MHD physics and Riemann solvers shared by the CPU and FNL backends (issue #100, M13 P5).
!<
!< Every routine is `pure`, takes explicit-size dummies and is tagged `!$acc routine seq` + `!$omp declare target`. The
!< public interface repeats, routine by routine, the one adam_flume_mhd_library and adam_flume_mhd_riemann_library give
!< the MHD kernels and objects without divergence control and with the mixed GLM (EGLM is refused for these gases). A
!< piecewise polytrope, `[eos] type = barotropic`: the energy slot is inert (D-M13-1), and the EOS argument named
!< `gamma` carries the id of the realm's table in adam_flume_eos_tables_library (as a real). The body
!< (adam_flume_mhd_iso_library_body.INC) documents the eigensystem (Kim et al. 1999) and the HLLD solver (Mignone 2007),
!< both RUTH's (issue #167).

! FLUME modules
use :: adam_flume_eos_tables_library, only : barotropic_c2, barotropic_pressure
use :: adam_flume_parameters, only : IA_A, IA_BX, IA_BY, IA_BZ, IA_H, IA_P, IA_R, IA_T, IA_U, IA_V, IA_W, IQ_BX, &
                                     IQ_BY, IQ_BZ, IQ_PSI, IQ_R, IQ_RE, IQ_RU, IQ_RV, IQ_RW, NV_AUX_MHD, NV_MHD,      &
                                     NV_MHD_GLM, S_MAX
! third party modules
use :: penf,                  only : I4P, R8P
! RUTH's barotropic MHD system layer and solvers (issue #167): five under ADAM's names, the rest bound in the body; the
! frame order and the three-term sum are RUTH's MHD ones (issue #176, 3.1)
use :: ruth,                  only : mhd_eigenvalues=>ruth_mhd_baro_eigenvalues, mhd_fast_speed=>ruth_mhd_baro_fast_speed, &
                                     mhd_flux=>ruth_mhd_baro_flux, mhd_glm_eigenvalues=>ruth_mhd_baro_glm_eigenvalues,     &
                                     mhd_glm_flux=>ruth_mhd_baro_glm_flux, mhd_frame_indexes=>ruth_mhd_frame_indexes,      &
                                     mhd_sum3=>ruth_mhd_sum3, ruth_mhd_baro_backbone_flux,                                 &
                                     ruth_mhd_baro_conservative_to_auxiliary, ruth_mhd_baro_eigenvectors,                  &
                                     ruth_mhd_baro_face_average, ruth_mhd_baro_glm_eigenvectors, ruth_mhd_baro_glm_hll,    &
                                     ruth_mhd_baro_glm_hlld, ruth_mhd_baro_glm_llf, ruth_mhd_baro_hll, ruth_mhd_baro_hlld,  &
                                     ruth_mhd_baro_llf, ruth_mhd_baro_primitive_to_conservative

implicit none
private
public :: mhd_backbone_flux
public :: mhd_conservative_to_auxiliary
public :: mhd_eigenvalues
public :: mhd_eigenvectors
public :: mhd_face_average
public :: mhd_face_flux_back_projection
public :: mhd_face_interpolation_fields
public :: mhd_face_split_fluxes
public :: mhd_face_states
public :: mhd_fast_speed
public :: mhd_flux
public :: mhd_frame_indexes
public :: mhd_glm_eigenvalues
public :: mhd_glm_eigenvectors
public :: mhd_glm_face_flux_back_projection
public :: mhd_glm_face_interpolation_fields
public :: mhd_glm_face_split_fluxes
public :: mhd_glm_face_states
public :: mhd_glm_flux
public :: mhd_glm_riemann_hll
public :: mhd_glm_riemann_hlld
public :: mhd_glm_riemann_llf
public :: mhd_primitive_to_conservative
public :: mhd_riemann_hll
public :: mhd_riemann_hlld
public :: mhd_riemann_llf
public :: mhd_state_magnitudes
public :: mhd_sum3

contains
#include "adam_flume_mhd_iso_library_body.INC"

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
endmodule adam_flume_mhd_baro_library
