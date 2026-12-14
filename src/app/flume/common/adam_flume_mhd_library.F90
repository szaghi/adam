!< ADAM, FLUME pointwise ideal MHD physics shared by the CPU and FNL backends.
module adam_flume_mhd_library
!< ADAM, FLUME pointwise ideal MHD physics shared by the CPU and FNL backends.
!<
!< Same contract as `adam_flume_euler_library`: every routine is `pure`, takes explicit-size dummies and is tagged
!< `!$acc routine seq` + `!$omp declare target`, and never branches on the model (issue #41, D-5). Code units
!< (issue #41, D-2): `B` is rationalised (`B_SI / sqrt(mu0)`), so the magnetic pressure is `|B|^2 / 2` and
!<```
!< E = p/(gamma-1) + rho |u|^2 / 2 + |B|^2 / 2,     p = (gamma-1) (E - rho |u|^2 / 2 - |B|^2 / 2),     T = p / (rho R)
!<```
!< The routines work on the first `NV_MHD` conservative variables: the GLM variant (`NV_MHD_GLM`) passes its whole
!< state, whose leading `NV_MHD` entries are the same (sequence association); `psi` is not part of the energy (D-3).
!< The EGLM variant (`mhd_eglm_*`, `NV_MHD_EGLM`; Derigs et al. 2018, issue #47 D-8) puts `psi^2 / 2` in `E` and
!< passes the MHD routines its state with that energy removed (`mhd_eglm_conservative_to_auxiliary`).
!<
!< Two model variants (issue #41, D-1/D-14): without divergence control (`mhd_*`, `NV_MHD`) and with mixed GLM cleaning
!< (`mhd_glm_*`, `NV_MHD_GLM`, the cleaning speed `ch` an explicit argument). Their eigensystems share the 7x7
!< Roe-Balsara core of Stone et al. (2008, ApJS 178, appendix B) evaluated at the arithmetic face average, a physical
!< state (so the Roe-matrix factors are `X = 0`, `Y = 1`): the `B_n` row is decoupled (speed 0) without cleaning, the
!< `(B_n, psi)` pair is the 2x2 block of speeds `-+c_h` with GLM (block-diagonal eigenvectors). The face split and the
!< back-projection follow the Euler library (`compute_face_split_fluxes`), each variant at its own compile-time size.
!<
!< The system layer (conversions, physical fluxes, fast speed, eigenvalues, eigenvectors, face average, frame indexes,
!< `mhd_sum3`) is RUTH's (issue #167), imported under these names and re-exported; the face split, the
!< back-projection and the descaler magnitudes stay here (RUTH's decision D1: projecting a stencil is the caller's).

! FLUME modules
use :: adam_flume_parameters, only : IA_A, IA_BX, IA_BY, IA_BZ, IA_H, IA_P, IA_R, IA_T, IA_U, IA_V, IA_W,  &
                                     IQ_BX, IQ_BY, IQ_BZ, IQ_PSI, IQ_R, IQ_RE, IQ_RU, IQ_RV, IQ_RW, NV_AUX_MHD, &
                                     NV_MHD, NV_MHD_EGLM, NV_MHD_GLM, S_MAX
! third party modules
use :: penf,                  only : I4P, R8P
! RUTH's ideal MHD system layer under ADAM's names (issue #167), and its degenerate-eigensystem thresholds
use :: ruth,                  only : EPS_BT=>RUTH_MHD_EPS_BT, EPS_FS=>RUTH_MHD_EPS_FS,                               &
                                     mhd_conservative_to_auxiliary=>ruth_mhd_conservative_to_auxiliary,           &
                                     mhd_eglm_conservative_to_auxiliary=>ruth_mhd_eglm_conservative_to_auxiliary, &
                                     mhd_eglm_eigenvectors=>ruth_mhd_eglm_eigenvectors,                           &
                                     mhd_eglm_flux=>ruth_mhd_eglm_flux,                                           &
                                     mhd_eigenvalues=>ruth_mhd_eigenvalues,                                       &
                                     mhd_eigenvectors=>ruth_mhd_eigenvectors,                                     &
                                     mhd_face_average=>ruth_mhd_face_average,                                     &
                                     mhd_fast_speed=>ruth_mhd_fast_speed,                                         &
                                     mhd_flux=>ruth_mhd_flux,                                                     &
                                     mhd_frame_indexes=>ruth_mhd_frame_indexes,                                   &
                                     mhd_glm_eigenvalues=>ruth_mhd_glm_eigenvalues,                               &
                                     mhd_glm_eigenvectors=>ruth_mhd_glm_eigenvectors,                             &
                                     mhd_glm_flux=>ruth_mhd_glm_flux,                                             &
                                     mhd_primitive_to_conservative=>ruth_mhd_primitive_to_conservative,           &
                                     mhd_sum3=>ruth_mhd_sum3

implicit none
private
public :: EPS_BT
public :: EPS_FS
public :: mhd_conservative_to_auxiliary
public :: mhd_eglm_conservative_to_auxiliary
public :: mhd_eglm_eigenvectors
public :: mhd_eglm_face_split_fluxes
public :: mhd_eglm_flux
public :: mhd_eigenvalues
public :: mhd_eigenvectors
public :: mhd_face_average
public :: mhd_face_flux_back_projection
public :: mhd_face_split_fluxes
public :: mhd_fast_speed
public :: mhd_flux
public :: mhd_frame_indexes
public :: mhd_glm_eigenvalues
public :: mhd_glm_eigenvectors
public :: mhd_glm_face_flux_back_projection
public :: mhd_glm_face_split_fluxes
public :: mhd_glm_flux
public :: mhd_primitive_to_conservative
public :: mhd_state_magnitudes
public :: mhd_sum3

contains
   ! public procedures
   pure subroutine mhd_eglm_face_split_fluxes(ch, gamma, d, S, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< `mhd_eglm_face_split_fluxes_d` for the direction `d` (#175, 2.3): `d` is launch-uniform in the face kernels, and each
   !< case calls the body with a literal, so the direction-indexed accesses of the inlined body (the eigensystem's
   !< frame, the normal velocity, the MHD frame order) are resolved at compile time.
   real(R8P),    intent(in)  :: ch                                    !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma                                 !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                     !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                     !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                     !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                               !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD_EGLM,1-S:S)                 !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)                 !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_MHD_EGLM)         !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD_EGLM,NV_MHD_EGLM)            !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_MHD_EGLM)                        !< Magnitude of each field (WENO descaler).
   !$acc routine seq
   !$omp declare target

   select case(d)
   case(1)      ; call mhd_eglm_face_split_fluxes_d(ch=ch, gamma=gamma, d=1_I4P, S=S, is_characteristic=is_characteristic, &
                                                    with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   case(2)      ; call mhd_eglm_face_split_fluxes_d(ch=ch, gamma=gamma, d=2_I4P, S=S, is_characteristic=is_characteristic, &
                                                    with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   case default ; call mhd_eglm_face_split_fluxes_d(ch=ch, gamma=gamma, d=3_I4P, S=S, is_characteristic=is_characteristic, &
                                                    with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   endselect
   endsubroutine mhd_eglm_face_split_fluxes

   pure subroutine mhd_eglm_face_split_fluxes_d(ch, gamma, d, S, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< Project and Lax-Friedrichs-split the stencil of face `i+1/2` (MHD with EGLM cleaning): as
   !< `mhd_glm_face_split_fluxes`, with the EGLM flux and eigenvectors (`psi` the average of cells 0 and 1).
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: ch                                    !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma                                 !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                     !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                     !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                     !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                               !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD_EGLM,1-S:S)                 !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)                 !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_MHD_EGLM)         !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD_EGLM,NV_MHD_EGLM)            !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_MHD_EGLM)                        !< Magnitude of each field (WENO descaler).
   real(R8P)                 :: el(NV_MHD_EGLM,NV_MHD_EGLM)            !< Left eigenvectors (identity if conservative).
   real(R8P)                 :: avg(NV_AUX_MHD)                       !< Face average of cells 0 and 1.
   real(R8P)                 :: lambda(NV_MHD_EGLM)                   !< Eigenvalues of one cell.
   real(R8P)                 :: alpha(NV_MHD_EGLM)                    !< Lax-Friedrichs speeds.
   real(R8P)                 :: a1                                    !< Largest Lax-Friedrichs speed of the stencil.
   real(R8P)                 :: f(NV_MHD_EGLM)                        !< Physical flux of one cell.
   real(R8P)                 :: w, g, fp                              !< Projected state, projected flux, split flux.
   real(R8P)                 :: a                                     !< Absolute projection of one cell (descaler).
   real(R8P)                 :: qm(NV_MHD_EGLM)                       !< Reference magnitudes of one cell (descaler).
   real(R8P)                 :: amax                                  !< Fast speed bound of the stencil (descaler).
   integer(I4P)              :: pv(NV_MHD_EGLM)                       !< State in the frame order of direction `d`.
   real(R8P)                 :: mu_c(NV_MHD_EGLM)                     !< Descaler contribution of one cell.
   real(R8P)                 :: mu_p(NV_MHD_EGLM)                     !< Contribution of a mirror pair's first cell.
   integer(I4P)              :: k, m, v, ip, ih                       !< Counters.
   !$acc routine seq
   !$omp declare target

   call mhd_frame_indexes(d=d, pv=pv)
   pv(NV_MHD_EGLM) = IQ_PSI
   if (is_characteristic) then
      call mhd_face_average(gamma=gamma, qaL=qas(:,0), qaR=qas(:,1), avg=avg)
      call mhd_eglm_eigenvectors(gamma=gamma, d=d, qa=avg, psi=0.5_R8P * (qs(IQ_PSI,0) + qs(IQ_PSI,1)), el=el, er=er)
      alpha = 0._R8P
      do m=1-S, S
         call mhd_glm_eigenvalues(ch=ch, d=d, qa=qas(:,m), lambda=lambda)
         do k=1, NV_MHD_EGLM
            alpha(k) = max(alpha(k), abs(lambda(k)))
         enddo
      enddo
   else
      el = 0._R8P
      er = 0._R8P
      do k=1, NV_MHD_EGLM
         el(k,k) = 1._R8P
         er(k,k) = 1._R8P
      enddo
      a1 = ch ! the maximum in a scalar: `alpha = alpha(1)` is a device heap temporary (issue #184)
      do m=1-S, S
         a1 = max(a1, abs(qas(IA_U+d-1,m)) + mhd_fast_speed(d=d, qa=qas(:,m)))
      enddo
      alpha = a1
   endif
   if (with_mu) then ! the fast speed bound of the stencil is read by the descaler only
      amax = 0._R8P
      do m=1-S, S
         amax = max(amax, abs(qas(IA_U+d-1,m)) + mhd_fast_speed(d=d, qa=qas(:,m)))
      enddo
   endif
   ! the descaler sums the stencil's cells in mirror pairs (ip, 1-ip), ip = 1 ... S, as SETH's descalers do: a face
   ! and its mirror image (cells m <-> 1-m) give the same mu bit for bit, so the scale-invariant weights keep the
   ! mirror symmetry of SETH's kernels (issue #138)
   mu = 0._R8P
   do ip=1, S
   do ih=0, 1
      m = ip + ih*(1 - 2*ip) ! cell ip, then its mirror image 1-ip
      mu_c = 0._R8P
      call mhd_eglm_flux(ch=ch, d=d, q=qs(:,m), qa=qas(:,m), f=f)
      if (with_mu) call mhd_state_magnitudes(q=qs(1:NV_MHD,m), qa=qas(:,m), qm=qm(1:NV_MHD))
      if (with_mu) qm(IQ_PSI) = abs(qs(IQ_PSI,m)) + qm(IQ_BX)
      do k=1, NV_MHD_EGLM
         w = 0._R8P
         g = 0._R8P
         a = 0._R8P
         do v=1, NV_MHD_EGLM
            w = w + el(k,pv(v)) * qs(pv(v),m)
            g = g + el(k,pv(v)) * f(pv(v))
            if (with_mu) a = a + abs(el(k,pv(v))) * (abs(f(pv(v))) + amax * qm(pv(v)))
         enddo
         fp = 0.5_R8P * (g + alpha(k) * w)
         if (m < S)     fsplit(2,m,k)   = fp
         if (m > 1 - S) fsplit(1,m-1,k) = g - fp
         mu_c(k) = 0.5_R8P * a
      enddo
      if (ih == 0) then
         mu_p = mu_c
      else
         mu = mu + (mu_p + mu_c)
      endif
   enddo
   enddo
   if (with_mu) then
      mu = max(mu / real(2*S, R8P), tiny(1._R8P))
   else
      mu = 1._R8P
   endif
   endsubroutine mhd_eglm_face_split_fluxes_d

   pure subroutine mhd_face_flux_back_projection(is_characteristic, er, vr, flux)
   !< Return the face flux in conservative variables from the reconstructed split fields, `F = R (f+ + f-)`.
   logical,   intent(in)  :: is_characteristic !< Reconstruction variables: characteristic or conservative.
   real(R8P), intent(in)  :: er(NV_MHD,NV_MHD) !< Right eigenvectors, er(:,k) = r_k (unused if conservative).
   real(R8P), intent(in)  :: vr(2,NV_MHD)      !< Reconstructed split fields at the face.
   real(R8P), intent(out) :: flux(NV_MHD)      !< Face flux.
   integer(I4P)           :: k, v              !< Counters.
   !$acc routine seq
   !$omp declare target

   if (is_characteristic) then
      ! the waves are summed in mirror pairs (u_n - c, u_n + c): a face and its mirror image, whose pairs swap, round alike
      ! (issue #166)
      do v=1, NV_MHD
         flux(v) = 0._R8P
         do k=1, 3 ! the mirror pairs of waves
            flux(v) = flux(v) + (er(v,k) * (vr(1,k) + vr(2,k)) + er(v,8-k) * (vr(1,8-k) + vr(2,8-k)))
         enddo
         flux(v) = flux(v) + er(v,4) * (vr(1,4) + vr(2,4))
         flux(v) = flux(v) + er(v,8) * (vr(1,8) + vr(2,8))
      enddo
   else
      do v=1, NV_MHD
         flux(v) = vr(1,v) + vr(2,v)
      enddo
   endif
   endsubroutine mhd_face_flux_back_projection

   pure subroutine mhd_face_split_fluxes(gamma, d, S, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< `mhd_face_split_fluxes_d` for the direction `d` (#175, 2.3): `d` is launch-uniform in the face kernels, and each
   !< case calls the body with a literal, so the direction-indexed accesses of the inlined body (the eigensystem's
   !< frame, the normal velocity, the MHD frame order) are resolved at compile time.
   real(R8P),    intent(in)  :: gamma                            !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                          !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD,1-S:S)                      !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)                 !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_MHD)              !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD,NV_MHD)                !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_MHD)                       !< Magnitude of each field (WENO descaler).
   !$acc routine seq
   !$omp declare target

   select case(d)
   case(1)      ; call mhd_face_split_fluxes_d(gamma=gamma, d=1_I4P, S=S, is_characteristic=is_characteristic, with_mu=with_mu, &
                                               qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   case(2)      ; call mhd_face_split_fluxes_d(gamma=gamma, d=2_I4P, S=S, is_characteristic=is_characteristic, with_mu=with_mu, &
                                               qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   case default ; call mhd_face_split_fluxes_d(gamma=gamma, d=3_I4P, S=S, is_characteristic=is_characteristic, with_mu=with_mu, &
                                               qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   endselect
   endsubroutine mhd_face_split_fluxes

   pure subroutine mhd_face_split_fluxes_d(gamma, d, S, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< Project and Lax-Friedrichs-split the stencil of face `i+1/2` (MHD without divergence control), ready for the WENO
   !< upwind reconstruction: the algorithm and layout of the Euler `compute_face_split_fluxes`, with the eigenvectors of
   !< the arithmetic face average. The `B_n` row has speed 0 in both variants, so its face flux is exactly zero.
   !< The WENO descaler `mu` takes the fast speed bound `max_m (|u_n| + c_f)` where the Euler library takes the largest
   !< `alpha_k`, in every MHD variant: the cleaning speed `c_h` never enters it, so the weights of the physical fields do
   !< not depend on `c_h` (GLM and EGLM equal the run without cleaning where `psi = 0`, RJ2a).
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: gamma                            !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                          !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD,1-S:S)                      !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)                 !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_MHD)              !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD,NV_MHD)                !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_MHD)                       !< Magnitude of each field (WENO descaler).
   real(R8P)                 :: el(NV_MHD,NV_MHD)                !< Left eigenvectors (identity if conservative).
   real(R8P)                 :: avg(NV_AUX_MHD)                  !< Face average of cells 0 and 1.
   real(R8P)                 :: lambda(NV_MHD)                   !< Eigenvalues of one cell.
   real(R8P)                 :: alpha(NV_MHD)                    !< Lax-Friedrichs speeds.
   real(R8P)                 :: a1                               !< Largest Lax-Friedrichs speed of the stencil.
   real(R8P)                 :: f(NV_MHD)                        !< Physical flux of one cell.
   real(R8P)                 :: w, g, fp                         !< Projected state, projected flux, split flux.
   real(R8P)                 :: a                                !< Absolute projection of one cell (descaler).
   real(R8P)                 :: qm(NV_MHD)                       !< Reference magnitudes of one cell (descaler).
   real(R8P)                 :: amax                             !< Fast speed bound of the stencil (descaler).
   integer(I4P)              :: pv(NV_MHD)                       !< State in the frame order of direction `d`.
   real(R8P)                 :: mu_c(NV_MHD)                     !< Descaler contribution of one cell.
   real(R8P)                 :: mu_p(NV_MHD)                     !< Contribution of a mirror pair's first cell.
   integer(I4P)              :: k, m, v, ip, ih                  !< Counters.
   !$acc routine seq
   !$omp declare target

   call mhd_frame_indexes(d=d, pv=pv)
   if (is_characteristic) then
      call mhd_face_average(gamma=gamma, qaL=qas(:,0), qaR=qas(:,1), avg=avg)
      call mhd_eigenvectors(gamma=gamma, d=d, qa=avg, el=el, er=er)
      alpha = 0._R8P
      do m=1-S, S
         call mhd_eigenvalues(d=d, qa=qas(:,m), lambda=lambda)
         do k=1, NV_MHD
            alpha(k) = max(alpha(k), abs(lambda(k)))
         enddo
      enddo
   else
      el = 0._R8P
      er = 0._R8P
      do k=1, NV_MHD
         el(k,k) = 1._R8P
         er(k,k) = 1._R8P
      enddo
      a1 = 0._R8P ! the maximum in a scalar: `alpha = alpha(1)` is a device heap temporary (issue #184)
      do m=1-S, S
         a1 = max(a1, abs(qas(IA_U+d-1,m)) + mhd_fast_speed(d=d, qa=qas(:,m)))
      enddo
      alpha = a1
      alpha(IQ_BX+d-1) = 0._R8P
   endif
   if (with_mu) then ! the fast speed bound of the stencil is read by the descaler only
      amax = 0._R8P
      do m=1-S, S
         amax = max(amax, abs(qas(IA_U+d-1,m)) + mhd_fast_speed(d=d, qa=qas(:,m)))
      enddo
   endif
   ! the descaler sums the stencil's cells in mirror pairs (ip, 1-ip), ip = 1 ... S, as SETH's descalers do: a face
   ! and its mirror image (cells m <-> 1-m) give the same mu bit for bit, so the scale-invariant weights keep the
   ! mirror symmetry of SETH's kernels (issue #138)
   mu = 0._R8P
   do ip=1, S
   do ih=0, 1
      m = ip + ih*(1 - 2*ip) ! cell ip, then its mirror image 1-ip
      mu_c = 0._R8P
      call mhd_flux(d=d, q=qs(:,m), qa=qas(:,m), f=f)
      if (with_mu) call mhd_state_magnitudes(q=qs(:,m), qa=qas(:,m), qm=qm)
      do k=1, NV_MHD
         w = 0._R8P
         g = 0._R8P
         a = 0._R8P
         do v=1, NV_MHD
            w = w + el(k,pv(v)) * qs(pv(v),m)
            g = g + el(k,pv(v)) * f(pv(v))
            if (with_mu) a = a + abs(el(k,pv(v))) * (abs(f(pv(v))) + amax * qm(pv(v)))
         enddo
         fp = 0.5_R8P * (g + alpha(k) * w)
         if (m < S)     fsplit(2,m,k)   = fp
         if (m > 1 - S) fsplit(1,m-1,k) = g - fp
         mu_c(k) = 0.5_R8P * a
      enddo
      if (ih == 0) then
         mu_p = mu_c
      else
         mu = mu + (mu_p + mu_c)
      endif
   enddo
   enddo
   if (with_mu) then
      mu = max(mu / real(2*S, R8P), tiny(1._R8P))
   else
      mu = 1._R8P
   endif
   endsubroutine mhd_face_split_fluxes_d

   pure subroutine mhd_glm_face_flux_back_projection(is_characteristic, er, vr, flux)
   !< Return the face flux in conservative variables from the reconstructed split fields, `F = R (f+ + f-)` (GLM).
   logical,   intent(in)  :: is_characteristic         !< Reconstruction variables: characteristic or conservative.
   real(R8P), intent(in)  :: er(NV_MHD_GLM,NV_MHD_GLM) !< Right eigenvectors, er(:,k) = r_k (unused if conservative).
   real(R8P), intent(in)  :: vr(2,NV_MHD_GLM)          !< Reconstructed split fields at the face.
   real(R8P), intent(out) :: flux(NV_MHD_GLM)          !< Face flux.
   integer(I4P)           :: k, v                      !< Counters.
   !$acc routine seq
   !$omp declare target

   if (is_characteristic) then
      ! the waves are summed in mirror pairs (u_n - c, u_n + c): a face and its mirror image, whose pairs swap, round alike
      ! (issue #166)
      do v=1, NV_MHD_GLM
         flux(v) = 0._R8P
         do k=1, 3 ! the mirror pairs of waves
            flux(v) = flux(v) + (er(v,k) * (vr(1,k) + vr(2,k)) + er(v,8-k) * (vr(1,8-k) + vr(2,8-k)))
         enddo
         flux(v) = flux(v) + er(v,4) * (vr(1,4) + vr(2,4))
         flux(v) = flux(v) + (er(v,8) * (vr(1,8) + vr(2,8)) + er(v,9) * (vr(1,9) + vr(2,9)))
      enddo
   else
      do v=1, NV_MHD_GLM
         flux(v) = vr(1,v) + vr(2,v)
      enddo
   endif
   endsubroutine mhd_glm_face_flux_back_projection

   pure subroutine mhd_glm_face_split_fluxes(ch, gamma, d, S, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< `mhd_glm_face_split_fluxes_d` for the direction `d` (#175, 2.3): `d` is launch-uniform in the face kernels, and each
   !< case calls the body with a literal, so the direction-indexed accesses of the inlined body (the eigensystem's
   !< frame, the normal velocity, the MHD frame order) are resolved at compile time.
   real(R8P),    intent(in)  :: ch                                   !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma                                !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                    !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                    !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                    !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                              !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD_GLM,1-S:S)                  !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)                 !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_MHD_GLM)          !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD_GLM,NV_MHD_GLM)            !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_MHD_GLM)                       !< Magnitude of each field (WENO descaler).
   !$acc routine seq
   !$omp declare target

   select case(d)
   case(1)      ; call mhd_glm_face_split_fluxes_d(ch=ch, gamma=gamma, d=1_I4P, S=S, is_characteristic=is_characteristic, &
                                                   with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   case(2)      ; call mhd_glm_face_split_fluxes_d(ch=ch, gamma=gamma, d=2_I4P, S=S, is_characteristic=is_characteristic, &
                                                   with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   case default ; call mhd_glm_face_split_fluxes_d(ch=ch, gamma=gamma, d=3_I4P, S=S, is_characteristic=is_characteristic, &
                                                   with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   endselect
   endsubroutine mhd_glm_face_split_fluxes

   pure subroutine mhd_glm_face_split_fluxes_d(ch, gamma, d, S, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< Project and Lax-Friedrichs-split the stencil of face `i+1/2` (MHD with GLM cleaning): as `mhd_face_split_fluxes`,
   !< with the `(B_n, psi)` pair at speeds `-+c_h` (conservative variant: one speed, `max(|u_n| + c_f, c_h)`).
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: ch                                   !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma                                !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                    !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                    !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                    !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                              !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD_GLM,1-S:S)                  !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)                 !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_MHD_GLM)          !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD_GLM,NV_MHD_GLM)            !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_MHD_GLM)                       !< Magnitude of each field (WENO descaler).
   real(R8P)                 :: el(NV_MHD_GLM,NV_MHD_GLM)            !< Left eigenvectors (identity if conservative).
   real(R8P)                 :: avg(NV_AUX_MHD)                      !< Face average of cells 0 and 1.
   real(R8P)                 :: lambda(NV_MHD_GLM)                   !< Eigenvalues of one cell.
   real(R8P)                 :: alpha(NV_MHD_GLM)                    !< Lax-Friedrichs speeds.
   real(R8P)                 :: a1                                   !< Largest Lax-Friedrichs speed of the stencil.
   real(R8P)                 :: f(NV_MHD_GLM)                        !< Physical flux of one cell.
   real(R8P)                 :: w, g, fp                             !< Projected state, projected flux, split flux.
   real(R8P)                 :: a                                    !< Absolute projection of one cell (descaler).
   real(R8P)                 :: qm(NV_MHD_GLM)                       !< Reference magnitudes of one cell (descaler).
   real(R8P)                 :: amax                                 !< Fast speed bound of the stencil (descaler).
   integer(I4P)              :: pv(NV_MHD_GLM)                       !< State in the frame order of direction `d`.
   real(R8P)                 :: mu_c(NV_MHD_GLM)                     !< Descaler contribution of one cell.
   real(R8P)                 :: mu_p(NV_MHD_GLM)                     !< Contribution of a mirror pair's first cell.
   integer(I4P)              :: k, m, v, ip, ih                      !< Counters.
   !$acc routine seq
   !$omp declare target

   call mhd_frame_indexes(d=d, pv=pv)
   pv(NV_MHD_GLM) = IQ_PSI
   if (is_characteristic) then
      call mhd_face_average(gamma=gamma, qaL=qas(:,0), qaR=qas(:,1), avg=avg)
      call mhd_glm_eigenvectors(ch=ch, gamma=gamma, d=d, qa=avg, el=el, er=er)
      alpha = 0._R8P
      do m=1-S, S
         call mhd_glm_eigenvalues(ch=ch, d=d, qa=qas(:,m), lambda=lambda)
         do k=1, NV_MHD_GLM
            alpha(k) = max(alpha(k), abs(lambda(k)))
         enddo
      enddo
   else
      el = 0._R8P
      er = 0._R8P
      do k=1, NV_MHD_GLM
         el(k,k) = 1._R8P
         er(k,k) = 1._R8P
      enddo
      a1 = ch ! the maximum in a scalar: `alpha = alpha(1)` is a device heap temporary (issue #184)
      do m=1-S, S
         a1 = max(a1, abs(qas(IA_U+d-1,m)) + mhd_fast_speed(d=d, qa=qas(:,m)))
      enddo
      alpha = a1
   endif
   if (with_mu) then ! the fast speed bound of the stencil is read by the descaler only
      amax = 0._R8P
      do m=1-S, S
         amax = max(amax, abs(qas(IA_U+d-1,m)) + mhd_fast_speed(d=d, qa=qas(:,m)))
      enddo
   endif
   ! the descaler sums the stencil's cells in mirror pairs (ip, 1-ip), ip = 1 ... S, as SETH's descalers do: a face
   ! and its mirror image (cells m <-> 1-m) give the same mu bit for bit, so the scale-invariant weights keep the
   ! mirror symmetry of SETH's kernels (issue #138)
   mu = 0._R8P
   do ip=1, S
   do ih=0, 1
      m = ip + ih*(1 - 2*ip) ! cell ip, then its mirror image 1-ip
      mu_c = 0._R8P
      call mhd_glm_flux(ch=ch, d=d, q=qs(:,m), qa=qas(:,m), f=f)
      if (with_mu) call mhd_state_magnitudes(q=qs(1:NV_MHD,m), qa=qas(:,m), qm=qm(1:NV_MHD))
      if (with_mu) qm(IQ_PSI) = abs(qs(IQ_PSI,m)) + ch * qm(IQ_BX)
      do k=1, NV_MHD_GLM
         w = 0._R8P
         g = 0._R8P
         a = 0._R8P
         do v=1, NV_MHD_GLM
            w = w + el(k,pv(v)) * qs(pv(v),m)
            g = g + el(k,pv(v)) * f(pv(v))
            if (with_mu) a = a + abs(el(k,pv(v))) * (abs(f(pv(v))) + amax * qm(pv(v)))
         enddo
         fp = 0.5_R8P * (g + alpha(k) * w)
         if (m < S)     fsplit(2,m,k)   = fp
         if (m > 1 - S) fsplit(1,m-1,k) = g - fp
         mu_c(k) = 0.5_R8P * a
      enddo
      if (ih == 0) then
         mu_p = mu_c
      else
         mu = mu + (mu_p + mu_c)
      endif
   enddo
   enddo
   if (with_mu) then
      mu = max(mu / real(2*S, R8P), tiny(1._R8P))
   else
      mu = 1._R8P
   endif
   endsubroutine mhd_glm_face_split_fluxes_d

   pure subroutine mhd_state_magnitudes(q, qa, qm)
   !< Return the reference magnitude of each conservative variable of a cell (MHD core variables, without `psi`), the
   !< scale entering the WENO descaler `mu` in place of `|q_v|`: `|rho|`, `|E|`, every momentum component
   !< `|rho u|_1 + sqrt(rho p)`, every field component `|B|_1 + sqrt(p)`. The GLM/EGLM callers add `psi` themselves.
   !<
   !< Why: in a 2-D problem the Alfven rows touch only the out-of-plane momentum and field, which vanish identically; with
   !< `|q_v|` their descaler is round-off and the scale-invariant weights treat round-off as data: full nonlinear weights
   !< on noise, which nothing damps, and the noise grows into the solution (issue #49, MV-7). The vector magnitudes plus
   !< `sqrt(rho p)` and `sqrt(p)` never vanish on a physical state and scale exactly like their components under
   !< power-of-two scaling (`rho p`, `p` by powers of four); `mhd_sum3` keeps rotations bitwise invariant.
   real(R8P), intent(in)  :: q(NV_MHD)      !< Conservative variables.
   real(R8P), intent(in)  :: qa(NV_AUX_MHD) !< Auxiliary variables.
   real(R8P), intent(out) :: qm(NV_MHD)     !< Reference magnitudes.
   real(R8P)              :: pm, bm         !< Momentum and field magnitudes.
   !$acc routine seq
   !$omp declare target

   pm = mhd_sum3(abs(q(IQ_RU)), abs(q(IQ_RV)), abs(q(IQ_RW))) + sqrt(abs(qa(IA_R) * qa(IA_P)))
   bm = mhd_sum3(abs(q(IQ_BX)), abs(q(IQ_BY)), abs(q(IQ_BZ))) + sqrt(abs(qa(IA_P)))
   qm(IQ_R)  = abs(q(IQ_R))
   qm(IQ_RU) = pm
   qm(IQ_RV) = pm
   qm(IQ_RW) = pm
   qm(IQ_RE) = abs(q(IQ_RE))
   qm(IQ_BX) = bm
   qm(IQ_BY) = bm
   qm(IQ_BZ) = bm
   endsubroutine mhd_state_magnitudes
endmodule adam_flume_mhd_library
