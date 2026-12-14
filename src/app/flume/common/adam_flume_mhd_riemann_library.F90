!< ADAM, FLUME pointwise ideal MHD Riemann solvers and face states of the scheme `weno-riemann` (issue #47).
module adam_flume_mhd_riemann_library
!< ADAM, FLUME pointwise ideal MHD Riemann solvers and face states of the scheme `weno-riemann` (issue #47).
!<
!< Same contract as `adam_flume_mhd_library`: `pure`, explicit-size dummies, `!$acc routine seq` + `!$omp declare target`,
!< no branching on the model; one set of public routines per model variant (`mhd_*`: `NV_MHD`, no divergence control;
!< `mhd_glm_*`: `NV_MHD_GLM`, mixed GLM cleaning with speed `ch`; `mhd_eglm_*`: `NV_MHD_EGLM`, EGLM cleaning, `psi` in B
!< units and `psi^2 / 2` in the energy).
!<
!< **Frame.** Every solver works in the frame of direction `d`, primitive `w = (rho, u_n, u_t1, u_t2, p, B_n, B_t1, B_t2)`
!< and conservative `u = (rho, rho u_n, rho u_t1, rho u_t2, E, B_n, B_t1, B_t2)`, tangents cyclic
!< (`mhd_frame_indexes`), every three-term sum through `mhd_sum3`: a problem rotated from x to y or z runs the same
!< arithmetic, so the rotated runs are bitwise equal (issue #41, MV-4).
!<
!< **Solvers** (issue #47, section 3.2), wave speeds `S_L = min(u_nL, u_nR) - max(c_fL, c_fR)`,
!< `S_R = max(u_nL, u_nR) + max(c_fL, c_fR)` (Miyoshi & Kusano 2005, eq. 67):
!< * LLF (Rusanov), speed `max(|u_n| + c_f)`;
!< * HLL (Harten, Lax & van Leer 1983);
!< * HLLD (Miyoshi & Kusano 2005, J. Comput. Phys. 208), one normal field `B_n` for both states. Degenerate cases: when
!<   `rho_a (S_a - u_na)(S_a - S_M) - B_n^2` is negligible the star state takes the outer transverse velocity and field;
!<   `B_n = 0` gives `S*_L = S*_R = S_M` and no double-star region. HLL is used instead, and `fallback` is set, when a
!<   star state has non-positive density or pressure (the pressure of the conservative star state, from its energy)
!<   or the speeds are out of order (`S_L < S*_L <= S_M <= S*_R < S_R`); measured on random pairs whose density,
!<   pressure and field ratios are within 10, 10^2: 0.4%, 1.8% of the faces, mostly `S*_L <= S_L` (the speed
!<   estimate no longer bounds the Alfven wave).
!<
!< **Normal field.** Without divergence control LLF and HLL take each state's own `B_n` (the `B_n` flux is zero, the
!< jump is dissipated), HLLD the average. With GLM the linear `(B_n, psi)` subsystem is solved exactly at the face
!< (Dedner et al. 2002, eq. 42): `B~_n = (B_nL + B_nR)/2 - (psi_R - psi_L)/(2 c_h)`,
!< `psi~ = (psi_L + psi_R)/2 - c_h (B_nR - B_nL)/2`; both states take `B~_n` (pressure kept, energy recomputed: `psi`
!< is not in the energy of the mixed GLM), the `B_n` flux is `psi~` and the `psi` flux `c_h^2 B~_n`. With EGLM (issue
!< #47, section 3.2) the subsystem in B units, `B~_n = (B_nL + B_nR)/2 - (psi_R - psi_L)/2`,
!< `psi~ = (psi_L + psi_R)/2 - (B_nR - B_nL)/2`; the solvers see the MHD states (energy without `psi^2 / 2`); the `B_n`
!< flux is `c_h psi~`, the `psi` flux `c_h B~_n`, and the energy flux gains `c_h psi~ B~_n` plus the advected cleaning
!< energy, a passive scalar carried by the mass flux, `F_rho psi~^2 / (2 rho_up)` with the upwind density of the sign of
!< `F_rho` (Larrouturou 1991): the flux of two equal states is the physical flux.
!<
!< **Positivity backbone** (issue #47, D-9): the first-order Lax-Friedrichs flux of the cell states, `(f(qL) + f(qR)) /
!< 2 - sigma (qR - qL) / 2`, each state with its own `B_n`, `sigma` the Wu (2018, doi:10.1137/18M1168017) speed
!< `max(s_L, s_R, |u~_n| + max(c_fL, c_fR)) + |B_L - B_R| / (sqrt(rho_L) + sqrt(rho_R))`, `s = |u_n| + c_f`, `u~_n` the
!< sqrt(rho)-weighted normal velocity (with EGLM at least `c_h`): with the Godunov-Powell (EGLM) sources it keeps the
!< first-order update admissible (Wu & Shu 2018, doi:10.1137/18M1168042), the backbone of the M3 limiter (prototype
!< M3-P0).
!<
!< **Face states.** Interpolated fields: characteristic (the eigenvectors of the arithmetic face average, projected in the
!< frame order; the MHD default, #47 D-5) or primitive `(rho, u, v, w, p, B_x, B_y, B_z[, psi])`, `p` the thermal
!< pressure; a face state with non-positive density or pressure is replaced by the adjacent cell's state.
!<
!< **RUTH** (issue #167). The LLF, HLL and HLLD solvers of the three variants, their frame routines and the two
!< positivity backbones are RUTH's (`ruth_mhd_solvers`), imported under these names and re-exported; the face fields
!< and the face states stay here (RUTH's decision D1: projecting a stencil is the caller's).

! FLUME modules
use :: adam_flume_mhd_library, only : mhd_eglm_eigenvectors, mhd_eigenvectors, mhd_face_average, mhd_frame_indexes, &
                                      mhd_glm_eigenvectors, mhd_primitive_to_conservative, mhd_state_magnitudes, mhd_sum3
use :: adam_flume_parameters,  only : IA_BX, IA_BY, IA_BZ, IA_P, IA_R, IA_U, IA_V, IA_W, IQ_BX, IQ_BY, IQ_BZ, IQ_PSI, &
                                      IQ_R, IQ_RE, IQ_RU, IQ_RV, IQ_RW, NV_AUX_MHD, NV_MHD, NV_MHD_EGLM, NV_MHD_GLM
! third party modules
use :: penf,                   only : I4P, R8P
! RUTH's ideal MHD solvers and positivity backbones under ADAM's names (issue #167), and the HLLD threshold
use :: ruth,                   only : EPS_HLLD=>RUTH_MHD_EPS_HLLD,                                            &
                                      mhd_backbone_flux=>ruth_mhd_backbone_flux,                              &
                                      mhd_eglm_backbone_flux=>ruth_mhd_eglm_backbone_flux,                    &
                                      mhd_eglm_riemann_hll=>ruth_mhd_eglm_hll,                                &
                                      mhd_eglm_riemann_hlld=>ruth_mhd_eglm_hlld,                              &
                                      mhd_eglm_riemann_llf=>ruth_mhd_eglm_llf,                                &
                                      mhd_glm_riemann_hll=>ruth_mhd_glm_hll,                                  &
                                      mhd_glm_riemann_hlld=>ruth_mhd_glm_hlld,                                &
                                      mhd_glm_riemann_llf=>ruth_mhd_glm_llf,                                  &
                                      mhd_riemann_hll=>ruth_mhd_hll,                                          &
                                      mhd_riemann_hlld=>ruth_mhd_hlld,                                        &
                                      mhd_riemann_llf=>ruth_mhd_llf

implicit none
private
public :: EPS_HLLD
public :: mhd_backbone_flux
public :: mhd_eglm_backbone_flux
public :: mhd_eglm_face_interpolation_fields
public :: mhd_eglm_face_states
public :: mhd_eglm_riemann_hll
public :: mhd_eglm_riemann_hlld
public :: mhd_eglm_riemann_llf
public :: mhd_face_interpolation_fields
public :: mhd_face_states
public :: mhd_glm_face_interpolation_fields
public :: mhd_glm_face_states
public :: mhd_glm_riemann_hll
public :: mhd_glm_riemann_hlld
public :: mhd_glm_riemann_llf
public :: mhd_riemann_hll
public :: mhd_riemann_hlld
public :: mhd_riemann_llf

contains
   ! public procedures
   pure subroutine mhd_eglm_face_interpolation_fields(gamma, d, S, is_characteristic, with_mu, qs, qas, fint, er, mu)
   !< Compute the fields of the stencil of face `i+1/2` to interpolate (MHD with EGLM): as
   !< `mhd_glm_face_interpolation_fields`, with the EGLM eigenvectors (`psi` the average of cells 0 and 1) or the
   !< primitive fields with the thermal pressure.
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: gamma                               !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                   !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                   !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                   !< Characteristic (or primitive) variables.
   logical,      intent(in)  :: with_mu                             !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD_EGLM,1-S:S)               !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)               !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fint(2,1-S:S-1,NV_MHD_EGLM)         !< Fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD_EGLM,NV_MHD_EGLM)          !< Right eigenvectors (unused if primitive).
   real(R8P),    intent(out) :: mu(NV_MHD_EGLM)                      !< Magnitude of each field (WENO descaler).
   real(R8P)                 :: el(NV_MHD_EGLM,NV_MHD_EGLM)          !< Left eigenvectors.
   real(R8P)                 :: avg(NV_AUX_MHD)                     !< Face average of cells 0 and 1.
   real(R8P)                 :: w(NV_MHD_EGLM)                      !< Fields of one cell.
   real(R8P)                 :: qm(NV_MHD_EGLM)                     !< Reference magnitudes of one cell (descaler).
   integer(I4P)              :: pv(NV_MHD_EGLM)                     !< State in the frame order of direction `d`.
   real(R8P)                 :: mu_c(NV_MHD_EGLM)                   !< Descaler contribution of one cell.
   real(R8P)                 :: mu_p(NV_MHD_EGLM)                   !< Contribution of a mirror pair's first cell.
   integer(I4P)              :: k, m, v, ip, ih                     !< Counters.
   !$acc routine seq
   !$omp declare target

   call mhd_frame_indexes(d=d, pv=pv)
   pv(NV_MHD_EGLM) = IQ_PSI
   if (is_characteristic) then
      call mhd_face_average(gamma=gamma, qaL=qas(:,0), qaR=qas(:,1), avg=avg)
      call mhd_eglm_eigenvectors(gamma=gamma, d=d, qa=avg, psi=0.5_R8P * (qs(IQ_PSI,0) + qs(IQ_PSI,1)), el=el, er=er)
   else
      er = 0._R8P
   endif
   ! the descaler sums the stencil's cells in mirror pairs (ip, 1-ip), ip = 1 ... S, as SETH's descalers do: a face
   ! and its mirror image (cells m <-> 1-m) give the same mu bit for bit, so the scale-invariant weights keep the
   ! mirror symmetry of SETH's kernels (issue #138)
   mu = 0._R8P
   do ip=1, S
   do ih=0, 1
      m = ip + ih*(1 - 2*ip) ! cell ip, then its mirror image 1-ip
      mu_c = 0._R8P
      if (is_characteristic) then
         if (with_mu) call mhd_state_magnitudes(q=qs(1:NV_MHD,m), qa=qas(:,m), qm=qm(1:NV_MHD))
         if (with_mu) qm(IQ_PSI) = abs(qs(IQ_PSI,m)) + qm(IQ_BX)
         do k=1, NV_MHD_EGLM
            w(k) = 0._R8P
            do v=1, NV_MHD_EGLM
               w(k) = w(k) + el(k,pv(v)) * qs(pv(v),m)
               if (with_mu) mu_c(k) = mu_c(k) + abs(el(k,pv(v))) * qm(pv(v))
            enddo
         enddo
      else
         w(1) = qas(IA_R,m)
         w(2) = qas(IA_U,m)
         w(3) = qas(IA_V,m)
         w(4) = qas(IA_W,m)
         w(5) = qas(IA_P,m)
         w(6) = qas(IA_BX,m)
         w(7) = qas(IA_BY,m)
         w(8) = qas(IA_BZ,m)
         w(9) = qs(IQ_PSI,m)
      endif
      do k=1, NV_MHD_EGLM
         if (m < S)     fint(2,m,k)   = w(k)
         if (m > 1 - S) fint(1,m-1,k) = w(k)
         if (with_mu .and. .not.is_characteristic) mu_c(k) = abs(w(k))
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
   endsubroutine mhd_eglm_face_interpolation_fields

   pure subroutine mhd_eglm_face_states(gamma, is_characteristic, er, vr, q0, q1, qL, qR)
   !< Compute the two face states from the interpolated fields (MHD with EGLM): as `mhd_glm_face_states`, the primitive
   !< states with `psi^2 / 2` in the energy; the admissibility is that of the thermal pressure.
   real(R8P), intent(in)  :: gamma                       !< Specific heats ratio.
   logical,   intent(in)  :: is_characteristic           !< Characteristic (or primitive) variables.
   real(R8P), intent(in)  :: er(NV_MHD_EGLM,NV_MHD_EGLM) !< Right eigenvectors (unused if primitive).
   real(R8P), intent(in)  :: vr(2,NV_MHD_EGLM)          !< Interpolated fields.
   real(R8P), intent(in)  :: q0(NV_MHD_EGLM)            !< Conservative variables of cell 0.
   real(R8P), intent(in)  :: q1(NV_MHD_EGLM)            !< Conservative variables of cell 1.
   real(R8P), intent(out) :: qL(NV_MHD_EGLM)            !< Left state.
   real(R8P), intent(out) :: qR(NV_MHD_EGLM)            !< Right state.
   integer(I4P)           :: k, v                        !< Counters.
   !$acc routine seq
   !$omp declare target

   if (is_characteristic) then
      ! the waves are summed in mirror pairs (u_n - c, u_n + c): a face and its mirror image, whose pairs swap, round alike
      ! (issue #166)
      do v=1, NV_MHD_EGLM
         qL(v) = 0._R8P
         qR(v) = 0._R8P
         do k=1, 3 ! the mirror pairs of waves
            qL(v) = qL(v) + (er(v,k) * vr(2,k) + er(v,8-k) * vr(2,8-k))
            qR(v) = qR(v) + (er(v,k) * vr(1,k) + er(v,8-k) * vr(1,8-k))
         enddo
         qL(v) = qL(v) + er(v,4) * vr(2,4)
         qR(v) = qR(v) + er(v,4) * vr(1,4)
         qL(v) = qL(v) + (er(v,8) * vr(2,8) + er(v,9) * vr(2,9))
         qR(v) = qR(v) + (er(v,8) * vr(1,8) + er(v,9) * vr(1,9))
      enddo
   else
      call mhd_primitive_to_conservative(gamma=gamma, r=vr(2,1), u=vr(2,2), v=vr(2,3), w=vr(2,4), p=vr(2,5), &
                                         bx=vr(2,6), by=vr(2,7), bz=vr(2,8), q=qL)
      call mhd_primitive_to_conservative(gamma=gamma, r=vr(1,1), u=vr(1,2), v=vr(1,3), w=vr(1,4), p=vr(1,5), &
                                         bx=vr(1,6), by=vr(1,7), bz=vr(1,8), q=qR)
      qL(IQ_PSI) = vr(2,9)
      qR(IQ_PSI) = vr(1,9)
      qL(IQ_RE)  = qL(IQ_RE) + 0.5_R8P * qL(IQ_PSI)**2
      qR(IQ_RE)  = qR(IQ_RE) + 0.5_R8P * qR(IQ_PSI)**2
   endif
   if (.not.eglm_is_admissible(q=qL)) qL = q0
   if (.not.eglm_is_admissible(q=qR)) qR = q1
   endsubroutine mhd_eglm_face_states

   pure subroutine mhd_face_interpolation_fields(gamma, d, S, is_characteristic, with_mu, qs, qas, fint, er, mu)
   !< Compute the fields of the stencil of face `i+1/2` to interpolate (MHD without divergence control), in the WENO
   !< upwind layout of the Euler `compute_face_interpolation_fields`: `fint(2,m,k)` and `fint(1,m-1,k)` hold field `k`
   !< of cell `m`.
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: gamma                          !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                              !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                              !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic              !< Characteristic (or primitive) variables.
   logical,      intent(in)  :: with_mu                        !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD,1-S:S)                    !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)               !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fint(2,1-S:S-1,NV_MHD)              !< Fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD,NV_MHD)              !< Right eigenvectors (unused if primitive).
   real(R8P),    intent(out) :: mu(NV_MHD)                     !< Magnitude of each field (WENO descaler).
   real(R8P)                 :: el(NV_MHD,NV_MHD)              !< Left eigenvectors.
   real(R8P)                 :: avg(NV_AUX_MHD)                !< Face average of cells 0 and 1.
   real(R8P)                 :: w(NV_MHD)                      !< Fields of one cell.
   real(R8P)                 :: qm(NV_MHD)                     !< Reference magnitudes of one cell (descaler).
   integer(I4P)              :: pv(NV_MHD)                     !< State in the frame order of direction `d`.
   real(R8P)                 :: mu_c(NV_MHD)                   !< Descaler contribution of one cell.
   real(R8P)                 :: mu_p(NV_MHD)                   !< Contribution of a mirror pair's first cell.
   integer(I4P)              :: k, m, v, ip, ih                !< Counters.
   !$acc routine seq
   !$omp declare target

   call mhd_frame_indexes(d=d, pv=pv)
   if (is_characteristic) then
      call mhd_face_average(gamma=gamma, qaL=qas(:,0), qaR=qas(:,1), avg=avg)
      call mhd_eigenvectors(gamma=gamma, d=d, qa=avg, el=el, er=er)
   else
      er = 0._R8P
   endif
   ! the descaler sums the stencil's cells in mirror pairs (ip, 1-ip), ip = 1 ... S, as SETH's descalers do: a face
   ! and its mirror image (cells m <-> 1-m) give the same mu bit for bit, so the scale-invariant weights keep the
   ! mirror symmetry of SETH's kernels (issue #138)
   mu = 0._R8P
   do ip=1, S
   do ih=0, 1
      m = ip + ih*(1 - 2*ip) ! cell ip, then its mirror image 1-ip
      mu_c = 0._R8P
      if (is_characteristic) then
         if (with_mu) call mhd_state_magnitudes(q=qs(:,m), qa=qas(:,m), qm=qm)
         do k=1, NV_MHD
            w(k) = 0._R8P
            do v=1, NV_MHD
               w(k) = w(k) + el(k,pv(v)) * qs(pv(v),m)
               if (with_mu) mu_c(k) = mu_c(k) + abs(el(k,pv(v))) * qm(pv(v))
            enddo
         enddo
      else
         w(1) = qas(IA_R,m)
         w(2) = qas(IA_U,m)
         w(3) = qas(IA_V,m)
         w(4) = qas(IA_W,m)
         w(5) = qas(IA_P,m)
         w(6) = qas(IA_BX,m)
         w(7) = qas(IA_BY,m)
         w(8) = qas(IA_BZ,m)
      endif
      do k=1, NV_MHD
         if (m < S)     fint(2,m,k)   = w(k)
         if (m > 1 - S) fint(1,m-1,k) = w(k)
         if (with_mu .and. .not.is_characteristic) mu_c(k) = abs(w(k))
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
   endsubroutine mhd_face_interpolation_fields

   pure subroutine mhd_face_states(gamma, is_characteristic, er, vr, q0, q1, qL, qR)
   !< Compute the two face states from the interpolated fields (MHD without divergence control): the left state from
   !< `vr(2,:)`, the right one from `vr(1,:)`; a state with non-positive density or pressure falls back to its cell.
   real(R8P), intent(in)  :: gamma             !< Specific heats ratio.
   logical,   intent(in)  :: is_characteristic !< Characteristic (or primitive) variables.
   real(R8P), intent(in)  :: er(NV_MHD,NV_MHD) !< Right eigenvectors (unused if primitive).
   real(R8P), intent(in)  :: vr(2,NV_MHD)      !< Interpolated fields.
   real(R8P), intent(in)  :: q0(NV_MHD)        !< Conservative variables of cell 0.
   real(R8P), intent(in)  :: q1(NV_MHD)        !< Conservative variables of cell 1.
   real(R8P), intent(out) :: qL(NV_MHD)        !< Left state.
   real(R8P), intent(out) :: qR(NV_MHD)        !< Right state.
   integer(I4P)           :: k, v              !< Counters.
   !$acc routine seq
   !$omp declare target

   if (is_characteristic) then
      ! the waves are summed in mirror pairs (u_n - c, u_n + c): a face and its mirror image, whose pairs swap, round alike
      ! (issue #166)
      do v=1, NV_MHD
         qL(v) = 0._R8P
         qR(v) = 0._R8P
         do k=1, 3 ! the mirror pairs of waves
            qL(v) = qL(v) + (er(v,k) * vr(2,k) + er(v,8-k) * vr(2,8-k))
            qR(v) = qR(v) + (er(v,k) * vr(1,k) + er(v,8-k) * vr(1,8-k))
         enddo
         qL(v) = qL(v) + er(v,4) * vr(2,4)
         qR(v) = qR(v) + er(v,4) * vr(1,4)
         qL(v) = qL(v) + er(v,8) * vr(2,8)
         qR(v) = qR(v) + er(v,8) * vr(1,8)
      enddo
   else
      call mhd_primitive_to_conservative(gamma=gamma, r=vr(2,1), u=vr(2,2), v=vr(2,3), w=vr(2,4), p=vr(2,5), &
                                         bx=vr(2,6), by=vr(2,7), bz=vr(2,8), q=qL)
      call mhd_primitive_to_conservative(gamma=gamma, r=vr(1,1), u=vr(1,2), v=vr(1,3), w=vr(1,4), p=vr(1,5), &
                                         bx=vr(1,6), by=vr(1,7), bz=vr(1,8), q=qR)
   endif
   if (.not.is_admissible(q=qL)) qL = q0
   if (.not.is_admissible(q=qR)) qR = q1
   endsubroutine mhd_face_states

   pure subroutine mhd_glm_face_interpolation_fields(ch, gamma, d, S, is_characteristic, with_mu, qs, qas, fint, er, mu)
   !< Compute the fields of the stencil of face `i+1/2` to interpolate (MHD with GLM): as
   !< `mhd_face_interpolation_fields`, `psi` the ninth field (primitive) or the GLM eigenvectors (characteristic).
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: ch                                 !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma                              !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                  !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                  !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                  !< Characteristic (or primitive) variables.
   logical,      intent(in)  :: with_mu                            !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD_GLM,1-S:S)                !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)               !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fint(2,1-S:S-1,NV_MHD_GLM)          !< Fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD_GLM,NV_MHD_GLM)          !< Right eigenvectors (unused if primitive).
   real(R8P),    intent(out) :: mu(NV_MHD_GLM)                     !< Magnitude of each field (WENO descaler).
   real(R8P)                 :: el(NV_MHD_GLM,NV_MHD_GLM)          !< Left eigenvectors.
   real(R8P)                 :: avg(NV_AUX_MHD)                    !< Face average of cells 0 and 1.
   real(R8P)                 :: w(NV_MHD_GLM)                      !< Fields of one cell.
   real(R8P)                 :: qm(NV_MHD_GLM)                     !< Reference magnitudes of one cell (descaler).
   integer(I4P)              :: pv(NV_MHD_GLM)                     !< State in the frame order of direction `d`.
   real(R8P)                 :: mu_c(NV_MHD_GLM)                   !< Descaler contribution of one cell.
   real(R8P)                 :: mu_p(NV_MHD_GLM)                   !< Contribution of a mirror pair's first cell.
   integer(I4P)              :: k, m, v, ip, ih                    !< Counters.
   !$acc routine seq
   !$omp declare target

   call mhd_frame_indexes(d=d, pv=pv)
   pv(NV_MHD_GLM) = IQ_PSI
   if (is_characteristic) then
      call mhd_face_average(gamma=gamma, qaL=qas(:,0), qaR=qas(:,1), avg=avg)
      call mhd_glm_eigenvectors(ch=ch, gamma=gamma, d=d, qa=avg, el=el, er=er)
   else
      er = 0._R8P
   endif
   ! the descaler sums the stencil's cells in mirror pairs (ip, 1-ip), ip = 1 ... S, as SETH's descalers do: a face
   ! and its mirror image (cells m <-> 1-m) give the same mu bit for bit, so the scale-invariant weights keep the
   ! mirror symmetry of SETH's kernels (issue #138)
   mu = 0._R8P
   do ip=1, S
   do ih=0, 1
      m = ip + ih*(1 - 2*ip) ! cell ip, then its mirror image 1-ip
      mu_c = 0._R8P
      if (is_characteristic) then
         if (with_mu) call mhd_state_magnitudes(q=qs(1:NV_MHD,m), qa=qas(:,m), qm=qm(1:NV_MHD))
         if (with_mu) qm(IQ_PSI) = abs(qs(IQ_PSI,m)) + ch * qm(IQ_BX)
         do k=1, NV_MHD_GLM
            w(k) = 0._R8P
            do v=1, NV_MHD_GLM
               w(k) = w(k) + el(k,pv(v)) * qs(pv(v),m)
               if (with_mu) mu_c(k) = mu_c(k) + abs(el(k,pv(v))) * qm(pv(v))
            enddo
         enddo
      else
         w(1) = qas(IA_R,m)
         w(2) = qas(IA_U,m)
         w(3) = qas(IA_V,m)
         w(4) = qas(IA_W,m)
         w(5) = qas(IA_P,m)
         w(6) = qas(IA_BX,m)
         w(7) = qas(IA_BY,m)
         w(8) = qas(IA_BZ,m)
         w(9) = qs(IQ_PSI,m)
      endif
      do k=1, NV_MHD_GLM
         if (m < S)     fint(2,m,k)   = w(k)
         if (m > 1 - S) fint(1,m-1,k) = w(k)
         if (with_mu .and. .not.is_characteristic) mu_c(k) = abs(w(k))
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
   endsubroutine mhd_glm_face_interpolation_fields

   pure subroutine mhd_glm_face_states(gamma, is_characteristic, er, vr, q0, q1, qL, qR)
   !< Compute the two face states from the interpolated fields (MHD with GLM): as `mhd_face_states`, `psi` included.
   real(R8P), intent(in)  :: gamma                     !< Specific heats ratio.
   logical,   intent(in)  :: is_characteristic         !< Characteristic (or primitive) variables.
   real(R8P), intent(in)  :: er(NV_MHD_GLM,NV_MHD_GLM) !< Right eigenvectors (unused if primitive).
   real(R8P), intent(in)  :: vr(2,NV_MHD_GLM)          !< Interpolated fields.
   real(R8P), intent(in)  :: q0(NV_MHD_GLM)            !< Conservative variables of cell 0.
   real(R8P), intent(in)  :: q1(NV_MHD_GLM)            !< Conservative variables of cell 1.
   real(R8P), intent(out) :: qL(NV_MHD_GLM)            !< Left state.
   real(R8P), intent(out) :: qR(NV_MHD_GLM)            !< Right state.
   integer(I4P)           :: k, v                      !< Counters.
   !$acc routine seq
   !$omp declare target

   if (is_characteristic) then
      ! the waves are summed in mirror pairs (u_n - c, u_n + c): a face and its mirror image, whose pairs swap, round alike
      ! (issue #166)
      do v=1, NV_MHD_GLM
         qL(v) = 0._R8P
         qR(v) = 0._R8P
         do k=1, 3 ! the mirror pairs of waves
            qL(v) = qL(v) + (er(v,k) * vr(2,k) + er(v,8-k) * vr(2,8-k))
            qR(v) = qR(v) + (er(v,k) * vr(1,k) + er(v,8-k) * vr(1,8-k))
         enddo
         qL(v) = qL(v) + er(v,4) * vr(2,4)
         qR(v) = qR(v) + er(v,4) * vr(1,4)
         qL(v) = qL(v) + (er(v,8) * vr(2,8) + er(v,9) * vr(2,9))
         qR(v) = qR(v) + (er(v,8) * vr(1,8) + er(v,9) * vr(1,9))
      enddo
   else
      call mhd_primitive_to_conservative(gamma=gamma, r=vr(2,1), u=vr(2,2), v=vr(2,3), w=vr(2,4), p=vr(2,5), &
                                         bx=vr(2,6), by=vr(2,7), bz=vr(2,8), q=qL)
      call mhd_primitive_to_conservative(gamma=gamma, r=vr(1,1), u=vr(1,2), v=vr(1,3), w=vr(1,4), p=vr(1,5), &
                                         bx=vr(1,6), by=vr(1,7), bz=vr(1,8), q=qR)
      qL(IQ_PSI) = vr(2,9)
      qR(IQ_PSI) = vr(1,9)
   endif
   if (.not.is_admissible(q=qL)) qL = q0
   if (.not.is_admissible(q=qR)) qR = q1
   endsubroutine mhd_glm_face_states

   ! private procedures
   pure function eglm_is_admissible(q) result(ok)
   !< Return true when an EGLM state has positive density and thermal pressure (energy without `psi^2 / 2`).
   real(R8P), intent(in) :: q(NV_MHD_EGLM) !< Conservative variables.
   logical               :: ok             !< Admissible state.
   real(R8P)             :: q8(NV_MHD)     !< MHD state.
   !$acc routine seq
   !$omp declare target

   q8 = q(1:NV_MHD)
   q8(IQ_RE) = q(IQ_RE) - 0.5_R8P * q(IQ_PSI)**2
   ok = is_admissible(q=q8)
   endfunction eglm_is_admissible

   pure function is_admissible(q) result(ok)
   !< Return true when a state (its leading `NV_MHD` entries) has positive density and pressure (the pressure up to the
   !< positive factor `gamma - 1`).
   real(R8P), intent(in) :: q(NV_MHD) !< Conservative variables.
   logical               :: ok        !< Admissible state.
   !$acc routine seq
   !$omp declare target

   ok = q(IQ_R) > 0._R8P
   if (ok) ok = q(IQ_RE) - 0.5_R8P * mhd_sum3(q(IQ_RU)**2, q(IQ_RV)**2, q(IQ_RW)**2) / q(IQ_R) - &
                0.5_R8P * mhd_sum3(q(IQ_BX)**2, q(IQ_BY)**2, q(IQ_BZ)**2) > 0._R8P
   endfunction is_admissible
endmodule adam_flume_mhd_riemann_library
