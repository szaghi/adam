!< ADAM, FLUME CPU kernels of the hybrid central/WENO scheme (issue #119, T2; issue #186, 2.2).

module adam_flume_cpu_hybrid_kernels
!< ADAM, FLUME CPU kernels of the hybrid central/WENO scheme (issue #119, T2; issue #186, 2.2).
!<
!< `compute_hybrid_sensor` fills `psi` on the interior and `min(3, ngc - 1)` ghost layers per active direction (2 layers
!< for `ngc = 3`, 3 layers for `ngc >= 4` so the gravity edge-correction faces `-1` and `n_d + 1` also read populated
!< sensor values); `compute_hybrid_sensor_perturbation` evaluates the density-jump contact override on perturbation
!< density `rho - rho_eq` when `[gravity] equilibrium = atmosphere` is active. `is_central_face` is shared by the hybrid
!< WENO skip kernels, `overwrite_central_fluxes`, and `add_gravity_edge_correction_hybrid`.

! FLUME modules
use :: seth,                      only : seth_ducros, seth_keep_pe6
use :: adam_flume_parameters,     only : IA_A, IA_P, IA_R, IA_U, IA_V, IA_W
! third party modules
use :: penf,                      only : I4P, R8P

implicit none
private
public :: central_face_mass_flux
public :: compute_hybrid_sensor
public :: compute_hybrid_sensor_perturbation
public :: is_central_face
public :: mask_mu_t
public :: overwrite_central_fluxes

contains
   subroutine compute_hybrid_sensor(ni, nj, nk, ngc, blocks_number, floor, jump_max, dxyz, is_null, q_aux, psi)
   !< Compute the sensor from 2nd-order central velocity gradients; the floor of the denominator is `floor (a / dx_min)^2` per cell.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                   !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                     !< Actual blocks number.
   real(R8P),    intent(in)    :: floor                             !< Dimensionless floor.
   real(R8P),    intent(in)    :: jump_max                          !< Bound of the relative density jump.
   real(R8P),    intent(in)    :: dxyz(1:,1:)                       !< Blocks space steps [3, nb].
   logical,      intent(in)    :: is_null(3)                        !< Null directions.
   real(R8P),    intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Auxiliary variables.
   real(R8P),    intent(inout) :: psi(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Sensor, component 1.
   integer(I4P)                :: s(3), ng_psi                      !< Active-axis steps (1 or 0), sensor ghost layers.
   real(R8P)                   :: rdx(3)                            !< Inverse steps, 0 along null.
   real(R8P)                   :: g(3,3)                            !< Velocity gradient.
   real(R8P)                   :: rmax                              !< Largest inverse step.
   real(R8P)                   :: jump                              !< Relative density jump of the cell.
   integer(I4P)                :: b, i, j, k, a                     !< Counters.

   s = merge(0_I4P, 1_I4P, is_null)
   ng_psi = min(3_I4P, ngc - 1_I4P)
   !$omp parallel do collapse(4) default(firstprivate) shared(dxyz, q_aux, psi)
   do b=1, blocks_number
      do k=1-ng_psi*s(3), nk+ng_psi*s(3)
         do j=1-ng_psi*s(2), nj+ng_psi*s(2)
            do i=1-ng_psi*s(1), ni+ng_psi*s(1)
               rdx = real(s, R8P) / dxyz(:,b)
               rmax = maxval(rdx)
               do a=1, 3
                  g(a,1) = 0.5_R8P * rdx(1) * (q_aux(IA_U+a-1,i+s(1),j,k,b) - q_aux(IA_U+a-1,i-s(1),j,k,b))
                  g(a,2) = 0.5_R8P * rdx(2) * (q_aux(IA_U+a-1,i,j+s(2),k,b) - q_aux(IA_U+a-1,i,j-s(2),k,b))
                  g(a,3) = 0.5_R8P * rdx(3) * (q_aux(IA_U+a-1,i,j,k+s(3),b) - q_aux(IA_U+a-1,i,j,k-s(3),b))
               enddo
               jump = 0._R8P
               jump = max(jump, abs(q_aux(IA_R,i+s(1),j,k,b) - q_aux(IA_R,i-s(1),j,k,b)) / &
                                (q_aux(IA_R,i+s(1),j,k,b) + q_aux(IA_R,i-s(1),j,k,b)))
               jump = max(jump, abs(q_aux(IA_R,i,j+s(2),k,b) - q_aux(IA_R,i,j-s(2),k,b)) / &
                                (q_aux(IA_R,i,j+s(2),k,b) + q_aux(IA_R,i,j-s(2),k,b)))
               jump = max(jump, abs(q_aux(IA_R,i,j,k+s(3),b) - q_aux(IA_R,i,j,k-s(3),b)) / &
                                (q_aux(IA_R,i,j,k+s(3),b) + q_aux(IA_R,i,j,k-s(3),b)))
               call seth_ducros(eps=floor * (q_aux(IA_A,i,j,k,b) * rmax)**2, g=g, phi=psi(1,i,j,k,b))
               if (jump > jump_max) psi(1,i,j,k,b) = 1._R8P ! a contact: the Ducros ratio cannot see it, a central flux rings
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine compute_hybrid_sensor

   subroutine compute_hybrid_sensor_perturbation(ni, nj, nk, ngc, blocks_number, floor, jump_max, dxyz, is_null, &
                                                 rho_eq, q_aux, psi)
   !< `compute_hybrid_sensor` for balanced hydrostatic atmospheres (`[gravity] equilibrium = atmosphere`, issue #186,
   !< 2.2): evaluates the contact jump on perturbation density `rho' = rho - rho_eq` normalized by `rho_+ + rho_-`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                   !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                     !< Actual blocks number.
   real(R8P),    intent(in)    :: floor                             !< Dimensionless floor.
   real(R8P),    intent(in)    :: jump_max                          !< Bound of the relative density jump.
   real(R8P),    intent(in)    :: dxyz(1:,1:)                       !< Blocks space steps [3, nb].
   logical,      intent(in)    :: is_null(3)                        !< Null directions.
   real(R8P),    intent(in)    :: rho_eq(1-ngc:,1-ngc:,1-ngc:,1:)   !< Equilibrium density.
   real(R8P),    intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Auxiliary variables.
   real(R8P),    intent(inout) :: psi(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Sensor, component 1.
   integer(I4P)                :: s(3), ng_psi                      !< Active-axis steps (1 or 0), sensor ghost layers.
   real(R8P)                   :: rdx(3)                            !< Inverse steps, 0 along null.
   real(R8P)                   :: g(3,3)                            !< Velocity gradient.
   real(R8P)                   :: rmax                              !< Largest inverse step.
   real(R8P)                   :: jump, dr                          !< Relative perturbation density jump, difference.
   integer(I4P)                :: b, i, j, k, a                     !< Counters.

   s = merge(0_I4P, 1_I4P, is_null)
   ng_psi = min(3_I4P, ngc - 1_I4P)
   !$omp parallel do collapse(4) default(firstprivate) shared(dxyz, rho_eq, q_aux, psi)
   do b=1, blocks_number
      do k=1-ng_psi*s(3), nk+ng_psi*s(3)
         do j=1-ng_psi*s(2), nj+ng_psi*s(2)
            do i=1-ng_psi*s(1), ni+ng_psi*s(1)
               rdx = real(s, R8P) / dxyz(:,b)
               rmax = maxval(rdx)
               do a=1, 3
                  g(a,1) = 0.5_R8P * rdx(1) * (q_aux(IA_U+a-1,i+s(1),j,k,b) - q_aux(IA_U+a-1,i-s(1),j,k,b))
                  g(a,2) = 0.5_R8P * rdx(2) * (q_aux(IA_U+a-1,i,j+s(2),k,b) - q_aux(IA_U+a-1,i,j-s(2),k,b))
                  g(a,3) = 0.5_R8P * rdx(3) * (q_aux(IA_U+a-1,i,j,k+s(3),b) - q_aux(IA_U+a-1,i,j,k-s(3),b))
               enddo
               jump = 0._R8P
               dr = (q_aux(IA_R,i+s(1),j,k,b) - rho_eq(i+s(1),j,k,b)) - &
                    (q_aux(IA_R,i-s(1),j,k,b) - rho_eq(i-s(1),j,k,b))
               jump = max(jump, abs(dr) / (q_aux(IA_R,i+s(1),j,k,b) + q_aux(IA_R,i-s(1),j,k,b)))
               dr = (q_aux(IA_R,i,j+s(2),k,b) - rho_eq(i,j+s(2),k,b)) - &
                    (q_aux(IA_R,i,j-s(2),k,b) - rho_eq(i,j-s(2),k,b))
               jump = max(jump, abs(dr) / (q_aux(IA_R,i,j+s(2),k,b) + q_aux(IA_R,i,j-s(2),k,b)))
               dr = (q_aux(IA_R,i,j,k+s(3),b) - rho_eq(i,j,k+s(3),b)) - &
                    (q_aux(IA_R,i,j,k-s(3),b) - rho_eq(i,j,k-s(3),b))
               jump = max(jump, abs(dr) / (q_aux(IA_R,i,j,k+s(3),b) + q_aux(IA_R,i,j,k-s(3),b)))
               call seth_ducros(eps=floor * (q_aux(IA_A,i,j,k,b) * rmax)**2, g=g, phi=psi(1,i,j,k,b))
               if (jump > jump_max) psi(1,i,j,k,b) = 1._R8P
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine compute_hybrid_sensor_perturbation

   subroutine mask_mu_t(ni, nj, nk, ngc, blocks_number, threshold, is_null, psi, mu_t)
   !< Zero the eddy viscosity of the cells the sensor flags (issue #119, T2.6): there WENO supplies the dissipation.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                   !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                     !< Actual blocks number.
   real(R8P),    intent(in)    :: threshold                         !< Sensor threshold.
   logical,      intent(in)    :: is_null(3)                        !< Null directions.
   real(R8P),    intent(in)    :: psi(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Sensor, component 1.
   real(R8P),    intent(inout) :: mu_t(1-ngc:,1-ngc:,1-ngc:,1:)     !< Eddy viscosity.
   integer(I4P)                :: s(3)                              !< Steps along x, y, z: 1 active, 0 null.
   integer(I4P)                :: b, i, j, k                        !< Counters.

   s = merge(0_I4P, 1_I4P, is_null)
   !$omp parallel do collapse(4) default(firstprivate) shared(psi, mu_t)
   do b=1, blocks_number
      do k=1-2*s(3), nk+2*s(3)
         do j=1-2*s(2), nj+2*s(2)
            do i=1-2*s(1), ni+2*s(1)
               if (psi(1,i,j,k,b) >= threshold) mu_t(i,j,k,b) = 0._R8P
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine mask_mu_t

   pure function is_central_face(di, dj, dk, nd, lo, hi, ngc, b, i, j, k, threshold, faces, psi) result(yes)
   !< Host twin of `is_central_face_dev`: true when face `(i,j,k)` of block `b` takes SETH's `seth_keep_pe6` central flux.
   integer(I4P), intent(in) :: di, dj, dk                         !< Unit step along the direction.
   integer(I4P), intent(in) :: nd                                 !< Cells along the direction.
   integer(I4P), intent(in) :: lo, hi                             !< Flag indexes of the two block faces of the direction.
   integer(I4P), intent(in) :: ngc                                !< Ghost cells.
   integer(I4P), intent(in) :: b, i, j, k                         !< Block and face.
   real(R8P),    intent(in) :: threshold                          !< Sensor threshold.
   integer(I4P), intent(in) :: faces(1:,1:)                       !< Block faces not to read across [nb, 6].
   real(R8P),    intent(in) :: psi(1:,1-ngc:,1-ngc:,1-ngc:,1:)    !< Sensor, component 1.
   logical                  :: yes                                !< Central face.
   integer(I4P)             :: l                                  !< Face index along the direction.

   l = i * di + j * dj + k * dk
   yes = .not.((l <= 2_I4P .and. faces(b,lo) /= 0_I4P) .or. (l >= nd - 2_I4P .and. faces(b,hi) /= 0_I4P)) .and. &
         psi(1,i-di,j-dj,k-dk,b) < threshold .and. psi(1,i,j,k,b) < threshold .and.                             &
         psi(1,i+di,j+dj,k+dk,b) < threshold .and. psi(1,i+2*di,j+2*dj,k+2*dk,b) < threshold
   endfunction is_central_face

   pure function central_face_mass_flux(d, di, dj, dk, ngc, b, i, j, k, gamma, q_aux) result(fm)
   !< Return the mass component of SETH's `seth_keep_pe6` central flux at face `(i,j,k)` (for `add_gravity_edge_correction_hybrid`).
   integer(I4P), intent(in) :: d                                  !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in) :: di, dj, dk                         !< Unit step along `d`.
   integer(I4P), intent(in) :: ngc                                !< Ghost cells.
   integer(I4P), intent(in) :: b, i, j, k                         !< Block and face.
   real(R8P),    intent(in) :: gamma                              !< Specific heats ratio.
   real(R8P),    intent(in) :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Auxiliary variables.
   real(R8P)                :: fm                                 !< Central mass flux.
   real(R8P)                :: w(5,-2:3)                          !< Stencil primitive states.
   real(R8P)                :: f(5)                               !< Central flux.
   integer(I4P)             :: m                                  !< Stencil counter.

   do m=-2, 3
      w(1,m) = q_aux(IA_R,i+m*di,j+m*dj,k+m*dk,b)
      w(2,m) = q_aux(IA_U,i+m*di,j+m*dj,k+m*dk,b)
      w(3,m) = q_aux(IA_V,i+m*di,j+m*dj,k+m*dk,b)
      w(4,m) = q_aux(IA_W,i+m*di,j+m*dj,k+m*dk,b)
      w(5,m) = q_aux(IA_P,i+m*di,j+m*dj,k+m*dk,b)
   enddo
   call seth_keep_pe6(d=d, gamma=gamma, w=w, f=f)
   fm = f(1)
   endfunction central_face_mass_flux

   subroutine overwrite_central_fluxes(d, di, dj, dk, ni, nj, nk, ngc, blocks_number, gamma, threshold, faces, q_aux, psi, &
                                       fl)
   !< Replace the flux of direction `d` by the central one where the sensor allows it.
   integer(I4P), intent(in)    :: d                                 !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)    :: di, dj, dk                        !< Unit step along `d`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                   !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                     !< Actual blocks number.
   real(R8P),    intent(in)    :: gamma                             !< Specific heats ratio.
   real(R8P),    intent(in)    :: threshold                         !< Sensor threshold.
   real(R8P),    intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Auxiliary variables.
   real(R8P),    intent(in)    :: psi(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Sensor, component 1.
   integer(I4P), intent(in)    :: faces(1:,1:)                      !< Block faces not to read across [nb, 6].
   real(R8P),    intent(inout) :: fl(1:,1-di:,1-dj:,1-dk:,1:)       !< Face fluxes of direction `d`.
   real(R8P)                   :: w(5,-2:3)                         !< Cell states.
   real(R8P)                   :: f(5)                              !< Central flux.
   integer(I4P)                :: nd, lo, hi                        !< Cells along `d`, face-flag indexes.
   integer(I4P)                :: b, i, j, k, m                     !< Counters.

   nd = ni * di + nj * dj + nk * dk ; lo = 2_I4P * d - 1_I4P ; hi = 2_I4P * d
   !$omp parallel do collapse(4) default(firstprivate) shared(faces, q_aux, psi, fl)
   do b=1, blocks_number
      do k=1-dk, nk
         do j=1-dj, nj
            do i=1-di, ni
               if (.not.is_central_face(di=di, dj=dj, dk=dk, nd=nd, lo=lo, hi=hi, ngc=ngc, b=b, i=i, j=j, k=k, &
                                        threshold=threshold, faces=faces, psi=psi)) cycle
               do m=-2, 3
                  w(1,m) = q_aux(IA_R,i+m*di,j+m*dj,k+m*dk,b)
                  w(2,m) = q_aux(IA_U,i+m*di,j+m*dj,k+m*dk,b)
                  w(3,m) = q_aux(IA_V,i+m*di,j+m*dj,k+m*dk,b)
                  w(4,m) = q_aux(IA_W,i+m*di,j+m*dj,k+m*dk,b)
                  w(5,m) = q_aux(IA_P,i+m*di,j+m*dj,k+m*dk,b)
               enddo
               call seth_keep_pe6(d=d, gamma=gamma, w=w, f=f)
               fl(1:5,i,j,k,b) = f
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine overwrite_central_fluxes
endmodule adam_flume_cpu_hybrid_kernels
