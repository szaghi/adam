!< ADAM, FLUME shock and smoothness sensors as diagnostic fields (issue #165).

module adam_flume_sensor_library
!< ADAM, FLUME shock and smoothness sensors as diagnostic fields (issue #165).
!<
!< With `[numerics] hybrid_sensor_diagnostics = .true.` each field output also holds, per cell, SETH's four stencil sensors
!< (`s_lcr`, `s_tau`, `s_teno`, `s_ren`, 1 smooth, below 1 not, the papers' thresholds) and the Ducros sensor the hybrid
!< scheme switches on (`ducros`, with the density-jump override, and `ducros0`, the ratio alone). A stencil sensor is the
!< minimum over the two faces of the cell along every active direction and over the density and the pressure (D2 = A),
!< each multiplied by the inverse of its range over the realm (D3 = A): the sensors are not scale invariant without it.
!< A field constant to a relative RANGE_MIN keeps the normalisation of that range, so its round-off is not seen as data.
!< Host code for both backends, called at output time only (the derived fields of `save_xh5f` are the precedent): the flux
!< is never switched by these fields and nothing is computed with the key off.

! FLUME modules
use :: adam_flume_parameters, only : IA_A, IA_P, IA_R, IA_U
! third party modules
use :: penf,                  only : I4P, R8P
use :: seth,                  only : seth_ducros, seth_sensor_lcr, seth_sensor_ren, seth_sensor_tau, seth_sensor_teno, &
                                     SETH_SENSOR_LCR_PSIC, SETH_SENSOR_REN_PSIC, SETH_SENSOR_TAU_ETA, SETH_SENSOR_TENO_CT

implicit none
private
public :: NV_SENSOR
public :: SENSOR_NAME
public :: compute_sensor_fields
public :: sensor_inverse_range
public :: sensor_range

real(R8P),        parameter :: RANGE_MIN=1.e-10_R8P !< Smallest range of a field, relative to its magnitude.
integer(I4P),     parameter :: NV_SENSOR=6_I4P !< Number of sensor fields.
character(len=7), parameter :: SENSOR_NAME(NV_SENSOR)=['s_lcr  ', 's_tau  ', 's_teno ', 's_ren  ', 'ducros ', 'ducros0'] !< Names.

contains
   pure function sensor_inverse_range(lo, hi) result(rmu)
   !< Return the inverse range of the density and of the pressure, `1 / max(hi - lo, RANGE_MIN max(|lo|, |hi|))`.
   real(R8P), intent(in) :: lo(2)  !< Smallest density and pressure.
   real(R8P), intent(in) :: hi(2)  !< Largest density and pressure.
   real(R8P)             :: rmu(2) !< Inverse ranges.

   rmu = 1._R8P / max(hi - lo, RANGE_MIN * max(abs(lo), abs(hi)))
   endfunction sensor_inverse_range

   pure subroutine sensor_range(ni, nj, nk, ngc, qa, lo, hi)
   !< Update the range of the density and the pressure with the interior cells of one block.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc            !< Block dimensions.
   real(R8P),    intent(in)    :: qa(1:,1-ngc:,1-ngc:,1-ngc:) !< Auxiliary variables of the block.
   real(R8P),    intent(inout) :: lo(2)                      !< Smallest density and pressure.
   real(R8P),    intent(inout) :: hi(2)                      !< Largest density and pressure.

   lo(1) = min(lo(1), minval(qa(IA_R,1:ni,1:nj,1:nk)))
   lo(2) = min(lo(2), minval(qa(IA_P,1:ni,1:nj,1:nk)))
   hi(1) = max(hi(1), maxval(qa(IA_R,1:ni,1:nj,1:nk)))
   hi(2) = max(hi(2), maxval(qa(IA_P,1:ni,1:nj,1:nk)))
   endsubroutine sensor_range

   pure subroutine compute_sensor_fields(ni, nj, nk, ngc, dxyz, is_null, floor, jump_max, rmu, qa, s, rho_eq)
   !< Compute the sensor fields of one block on its interior cells (its ghost cells: 1 the stencil sensors, 0 Ducros).
   !< When `rho_eq` is present (`[gravity] equilibrium = atmosphere`, issue #186, 2.2), the density-jump contact
   !< override evaluates perturbation density `rho' = rho - rho_eq` normalized by `rho_+ + rho_-`.
   integer(I4P), intent(in)           :: ni, nj, nk, ngc              !< Block dimensions, `ngc >= 3`.
   real(R8P),    intent(in)           :: dxyz(3)                      !< Space steps.
   logical,      intent(in)           :: is_null(3)                   !< Null directions.
   real(R8P),    intent(in)           :: floor                        !< Floor of the Ducros denominator over `(a / dx_min)^2`.
   real(R8P),    intent(in)           :: jump_max                     !< Density jump beyond which the hybrid flags a cell.
   real(R8P),    intent(in)           :: rmu(2)                       !< Inverse range of the density and of the pressure.
   real(R8P),    intent(in)           :: qa(1:,1-ngc:,1-ngc:,1-ngc:)  !< Auxiliary variables of the block.
   real(R8P),    intent(out)          :: s(1:,1-ngc:,1-ngc:,1-ngc:)   !< Sensor fields [NV_SENSOR].
   real(R8P),    intent(in), optional :: rho_eq(1-ngc:,1-ngc:,1-ngc:) !< Hydrostatic equilibrium density of the block.
   integer(I4P), parameter            :: IV(2)=[IA_R, IA_P]           !< Fields the stencil sensors read.
   real(R8P)                          :: g(3,3)                       !< Velocity gradient.
   real(R8P)                          :: rdx(3)                       !< Inverse steps, 0 along null directions.
   real(R8P)                          :: jump, dr                     !< Relative density jump, numerator difference.
   real(R8P)                 :: v(-2:3)                    !< Values around a face.
   real(R8P)                 :: w(4)                       !< Stencil sensors of a face.
   integer(I4P)              :: e(3)                       !< Unit step along a direction, 0 if null.
   integer(I4P)              :: i, j, k, d, f, m, a, c     !< Counters.

   rdx = merge(0._R8P, 1._R8P / dxyz, is_null)
   s(1:4,:,:,:) = 1._R8P
   s(5:6,:,:,:) = 0._R8P
   do k=1, nk
      do j=1, nj
         do i=1, ni
            g = 0._R8P
            jump = 0._R8P
            do d=1, 3
               if (is_null(d)) cycle
               e = 0_I4P ; e(d) = 1_I4P
               do a=1, 3
                  g(a,d) = 0.5_R8P * rdx(d) * (qa(IA_U+a-1,i+e(1),j+e(2),k+e(3)) - qa(IA_U+a-1,i-e(1),j-e(2),k-e(3)))
               enddo
               dr = qa(IA_R,i+e(1),j+e(2),k+e(3)) - qa(IA_R,i-e(1),j-e(2),k-e(3))
               if (present(rho_eq)) dr = dr - (rho_eq(i+e(1),j+e(2),k+e(3)) - rho_eq(i-e(1),j-e(2),k-e(3)))
               jump = max(jump, abs(dr) / (qa(IA_R,i+e(1),j+e(2),k+e(3)) + qa(IA_R,i-e(1),j-e(2),k-e(3))))
               do f=-1, 0 ! the faces i-1/2 and i+1/2 of the cell
                  do c=1, 2
                     do m=-2, 3
                        v(m) = qa(IV(c),i+(f+m)*e(1),j+(f+m)*e(2),k+(f+m)*e(3))
                     enddo
                     call seth_sensor_lcr( v=v, rmu=rmu(c), thr=SETH_SENSOR_LCR_PSIC, s=w(1))
                     call seth_sensor_tau( v=v, rmu=rmu(c), thr=SETH_SENSOR_TAU_ETA,  s=w(2))
                     call seth_sensor_teno(v=v, rmu=rmu(c), thr=SETH_SENSOR_TENO_CT,  s=w(3))
                     call seth_sensor_ren( v=v, rmu=rmu(c), thr=SETH_SENSOR_REN_PSIC, s=w(4))
                     s(1:4,i,j,k) = min(s(1:4,i,j,k), w)
                  enddo
               enddo
            enddo
            call seth_ducros(eps=floor * (qa(IA_A,i,j,k) * maxval(rdx))**2, g=g, phi=s(6,i,j,k))
            s(5,i,j,k) = s(6,i,j,k)
            if (jump > jump_max) s(5,i,j,k) = 1._R8P
         enddo
      enddo
   enddo
   endsubroutine compute_sensor_fields
endmodule adam_flume_sensor_library
