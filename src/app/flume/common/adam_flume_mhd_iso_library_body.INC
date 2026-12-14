   ! Body of the isothermal and barotropic MHD libraries (issue #100, M13 P5): adam_flume_mhd_iso_library and
   ! adam_flume_mhd_baro_library contain it and differ only in their EOS hooks (`eos_pressure`, `eos_temperature`,
   ! `eos_sound_speed` of the argument named `gamma`: c0^2, or the id of the barotropic table).
   !
   ! The public interface repeats, routine by routine, the one adam_flume_mhd_library and adam_flume_mhd_riemann_library
   ! give the MHD kernels and objects (the model-agnostic kernel bodies call either). The system is ideal MHD without
   ! an energy equation (Mignone 2007, eqs. 1-6), the total pressure `P(rho) + |B|^2 / 2`; the energy slot is inert
   ! (D-M13-1): zero flux, zero state, its eigenvector the unit vector at speed 0. The normal field is a parameter of
   ! the 1-D core (decoupled at speed 0, or the GLM pair at -+c_h), as in the adiabatic library.
   !
   ! **Eigensystem**: the six waves of Kim et al. (1999, ApJ 514, 506, eqs. 2-9..2-53) on `(rho, rho u_n, rho u_t1,
   ! rho u_t2, B_t1, B_t2)`, with `a^2 = dP/drho` (the Jacobian holds the gas law only there, so the isothermal vectors
   ! are the barotropic ones). Kim's `alpha_f = sqrt(c_f^2 - b_n^2) / sqrt(c_f^2 - c_s^2)` is the Ryu-Jones `alpha_f`
   ! times `c_f / a`, `alpha_s` the same: both come from the cancellation-free pair of the adiabatic core (issue #79),
   ! with its degenerate values (`beta = (1, 0)` at `|B_t| = 0`, `(1, 0)` for the pair at the triple umbilic) and the
   ! continuity sign of Kim's eq. 2-53. eos/mhd_oracle.py checks this form (L R = I, R Lambda L = dF/dU) at random and
   ! degenerate states, both gases.
   !
   ! **HLLD** (Mignone 2007, J. Comput. Phys. 225, 1427, section 3): three states between the outer speeds (those of
   ! the adiabatic library, Miyoshi & Kusano 2005 eq. 67) and the rotational speeds `S*_{L,R} = u* -+ |B_n| /
   ! sqrt(rho*)`; `rho*`, `m_n*` and the first two flux components the HLL averages, `u* = F_rho^hll / rho^hll`, the
   ! transverse components from eqs. 30-37, the flux by eq. 38. `(S - S*_L)(S - S*_R) -> 0` keeps the outer transverse
   ! state (Mignone's degenerate case). HLL is used, and `fallback` set, when `rho* <= 0` or the speeds are out of order
   ! (`S_L < S*_L <= S*_R < S_R`). An isolated rotational discontinuity is resolved exactly, and with `B = 0` the flux is
   ! the isothermal HLLC's (eos/mhd_oracle.py).
   !
   ! **RUTH** (issue #167; RUTH's decision D5: the EOS is the caller's). The eigensystem, the conversions, the fluxes,
   ! the face average, the LLF, HLL and HLLD solvers and the Wu backbone are RUTH's barotropic MHD kernels: the including
   ! module imports `mhd_eigenvalues`, `mhd_fast_speed`, `mhd_flux`, `mhd_glm_eigenvalues` and `mhd_glm_flux` under these
   ! names, and every other routine RUTH holds is a binding here, with this interface, that evaluates the EOS hooks as
   ! FLUME's own body did (pressure and sound speed of each state, of the average density) and passes them to RUTH.
   ! `mhd_frame_indexes` and `mhd_sum3` stay here (RUTH keeps its barotropic copies private), with the face routines and
   ! the descaler magnitudes.

   ! public procedures
   pure subroutine mhd_conservative_to_auxiliary(gamma, R, q, qa)
   !< Compute the auxiliary variables of a cell (RUTH's): `qa(IA_P) = P(rho)`, `qa(IA_A) = sqrt(dP/drho)` and the
   !< temperature from the EOS hooks, `qa(IA_H)` the total pressure over the density, the field copied into
   !< `qa(IA_BX:IA_BZ)`.
   real(R8P), intent(in)  :: gamma          !< EOS parameter.
   real(R8P), intent(in)  :: R              !< Gas constant.
   real(R8P), intent(in)  :: q(NV_MHD)      !< Conservative variables.
   real(R8P), intent(out) :: qa(NV_AUX_MHD) !< Auxiliary variables.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_conservative_to_auxiliary(q=q, p=eos_pressure(gamma, q(IQ_R)), t=eos_temperature(gamma, R, q(IQ_R)), &
                                                a=eos_sound_speed(gamma, q(IQ_R)), qa=qa)
   endsubroutine mhd_conservative_to_auxiliary

   pure subroutine mhd_eigenvectors(gamma, d, qa, el, er)
   !< Compute the left (rows) and right (columns) eigenvectors in direction `d` at state `qa` (RUTH's): the 6x6 core of
   !< Kim et al., the inert energy slot and the decoupled `B_n` (unit rows).
   real(R8P),    intent(in)  :: gamma             !< EOS parameter (unused: the core reads `qa(IA_A)`).
   integer(I4P), intent(in)  :: d                 !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qa(NV_AUX_MHD)    !< Auxiliary variables (e.g. a face average).
   real(R8P),    intent(out) :: el(NV_MHD,NV_MHD) !< Left eigenvectors, el(k,:) = l_k.
   real(R8P),    intent(out) :: er(NV_MHD,NV_MHD) !< Right eigenvectors, er(:,k) = r_k.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_eigenvectors(d=d, qa=qa, el=el, er=er)
   endsubroutine mhd_eigenvectors

   pure subroutine mhd_face_average(gamma, qaL, qaR, avg)
   !< Compute the arithmetic average of two states for the face eigenvectors (RUTH's): density, velocity and field
   !< averaged, the pressure and the speed of sound of the averaged density from the EOS hooks (a physical state, so its
   !< eigensystem is exact).
   real(R8P), intent(in)  :: gamma           !< EOS parameter.
   real(R8P), intent(in)  :: qaL(NV_AUX_MHD) !< Left state auxiliary variables.
   real(R8P), intent(in)  :: qaR(NV_AUX_MHD) !< Right state auxiliary variables.
   real(R8P), intent(out) :: avg(NV_AUX_MHD) !< Average state auxiliary variables.
   real(R8P)              :: rho             !< Average density.
   !$acc routine seq
   !$omp declare target

   rho = 0.5_R8P * (qaL(IA_R) + qaR(IA_R))
   call ruth_mhd_baro_face_average(qaL=qaL, qaR=qaR, p=eos_pressure(gamma, rho), a=eos_sound_speed(gamma, rho), avg=avg)
   endsubroutine mhd_face_average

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
            flux(v) = flux(v) + (er(v,k) * (vr(1,k) + vr(2,k)) + er(v,7-k) * (vr(1,7-k) + vr(2,7-k)))
         enddo
         flux(v) = flux(v) + er(v,7) * (vr(1,7) + vr(2,7))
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
   real(R8P),    intent(in)  :: gamma                            !< EOS parameter.
   integer(I4P), intent(in)  :: d                                !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                          !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD,1-S:S)                 !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)            !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_MHD)         !< Split fields in the WENO upwind layout.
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
   !< Project and Lax-Friedrichs-split the stencil of face `i+1/2` (no divergence control), as the adiabatic library:
   !< the eigenvectors of the arithmetic face average; the energy slot and the `B_n` row have speed 0 and zero flux.
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: gamma                            !< EOS parameter.
   integer(I4P), intent(in)  :: d                                !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                          !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD,1-S:S)                 !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)            !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_MHD)         !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD,NV_MHD)                !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_MHD)                       !< Magnitude of each field (WENO descaler).
   real(R8P)                 :: el(NV_MHD,NV_MHD)                !< Left eigenvectors (identity if conservative).
   real(R8P)                 :: avg(NV_AUX_MHD)                  !< Face average of cells 0 and 1.
   real(R8P)                 :: lambda(NV_MHD)                   !< Eigenvalues of one cell.
   real(R8P)                 :: alpha(NV_MHD)                    !< Lax-Friedrichs speeds.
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
      alpha = 0._R8P
      do m=1-S, S
         alpha(1) = max(alpha(1), abs(qas(IA_U+d-1,m)) + mhd_fast_speed(d=d, qa=qas(:,m)))
      enddo
      alpha = alpha(1)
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

   pure subroutine mhd_frame_indexes(d, pv)
   !< Return the conservative variables in the frame order of direction `d`, `(rho, rho u_n, rho u_t1, rho u_t2, slot5,
   !< B_n, B_t1, B_t2)`, tangents cyclic (bitwise rotation invariance, issue #41, MV-4).
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(out) :: pv(NV_MHD) !< Full-state index of each frame variable.
   integer(I4P)              :: d1, d2     !< Tangential directions.
   !$acc routine seq
   !$omp declare target

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   pv(1) = IQ_R
   pv(2) = IQ_RU + d  - 1
   pv(3) = IQ_RU + d1 - 1
   pv(4) = IQ_RU + d2 - 1
   pv(5) = IQ_RE
   pv(6) = IQ_BX + d  - 1
   pv(7) = IQ_BX + d1 - 1
   pv(8) = IQ_BX + d2 - 1
   endsubroutine mhd_frame_indexes

   pure subroutine mhd_glm_eigenvectors(ch, gamma, d, qa, el, er)
   !< Compute the left (rows) and right (columns) eigenvectors with GLM cleaning in direction `d` (RUTH's): block-diagonal,
   !< the core, the energy slot and the `(B_n, psi)` pair of the flux `(psi, c_h^2 B_n)`.
   real(R8P),    intent(in)  :: ch                        !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma                     !< EOS parameter (unused: the core reads `qa(IA_A)`).
   integer(I4P), intent(in)  :: d                         !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qa(NV_AUX_MHD)            !< Auxiliary variables (e.g. a face average).
   real(R8P),    intent(out) :: el(NV_MHD_GLM,NV_MHD_GLM) !< Left eigenvectors, el(k,:) = l_k.
   real(R8P),    intent(out) :: er(NV_MHD_GLM,NV_MHD_GLM) !< Right eigenvectors, er(:,k) = r_k.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_glm_eigenvectors(ch=ch, d=d, qa=qa, el=el, er=er)
   endsubroutine mhd_glm_eigenvectors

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
            flux(v) = flux(v) + (er(v,k) * (vr(1,k) + vr(2,k)) + er(v,7-k) * (vr(1,7-k) + vr(2,7-k)))
         enddo
         flux(v) = flux(v) + er(v,7) * (vr(1,7) + vr(2,7))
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
   real(R8P),    intent(in)  :: gamma                                !< EOS parameter.
   integer(I4P), intent(in)  :: d                                    !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                    !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                    !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                              !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD_GLM,1-S:S)             !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)            !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_MHD_GLM)     !< Split fields in the WENO upwind layout.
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
   !< Project and Lax-Friedrichs-split the stencil of face `i+1/2` (GLM cleaning): as `mhd_face_split_fluxes`, with the
   !< `(B_n, psi)` pair at speeds `-+c_h` (conservative variant: one speed, `max(|u_n| + c_f, c_h)`).
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: ch                                   !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma                                !< EOS parameter.
   integer(I4P), intent(in)  :: d                                    !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                    !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                    !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                              !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD_GLM,1-S:S)             !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)            !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_MHD_GLM)     !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_MHD_GLM,NV_MHD_GLM)            !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_MHD_GLM)                       !< Magnitude of each field (WENO descaler).
   real(R8P)                 :: el(NV_MHD_GLM,NV_MHD_GLM)            !< Left eigenvectors (identity if conservative).
   real(R8P)                 :: avg(NV_AUX_MHD)                      !< Face average of cells 0 and 1.
   real(R8P)                 :: lambda(NV_MHD_GLM)                   !< Eigenvalues of one cell.
   real(R8P)                 :: alpha(NV_MHD_GLM)                    !< Lax-Friedrichs speeds.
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
      alpha = ch
      do m=1-S, S
         alpha(1) = max(alpha(1), abs(qas(IA_U+d-1,m)) + mhd_fast_speed(d=d, qa=qas(:,m)))
      enddo
      alpha = alpha(1)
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

   pure subroutine mhd_primitive_to_conservative(gamma, r, u, v, w, p, bx, by, bz, q)
   !< Compute the conservative variables of a cell from its primitive variables (RUTH's): the energy slot is inert (0),
   !< the pressure `p` is that of the gas law and is not read (`psi`, if any, is set by the caller).
   real(R8P), intent(in)  :: gamma      !< EOS parameter (unused).
   real(R8P), intent(in)  :: r          !< Density.
   real(R8P), intent(in)  :: u, v, w    !< Velocity components.
   real(R8P), intent(in)  :: p          !< Pressure (unused: P(rho)).
   real(R8P), intent(in)  :: bx, by, bz !< Magnetic field components.
   real(R8P), intent(out) :: q(NV_MHD)  !< Conservative variables.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_primitive_to_conservative(r=r, u=u, v=v, w=w, bx=bx, by=by, bz=bz, q=q)
   endsubroutine mhd_primitive_to_conservative

   pure function mhd_sum3(a, b, c) result(s)
   !< Return `a + b + c` summed as (smallest + largest) + median, as the adiabatic library's: rotation-invariant (issue
   !< #41, MV-4) and odd under negation (issue #166), bit for bit.
   real(R8P), intent(in) :: a, b, c !< Terms.
   real(R8P)             :: s       !< Sum.
   !$acc routine seq
   !$omp declare target

   s = (min(a, b, c) + max(a, b, c)) + max(min(a, b), min(max(a, b), c))
   endfunction mhd_sum3

   pure subroutine mhd_state_magnitudes(q, qa, qm)
   !< Return the reference magnitude of each conservative variable of a cell (the WENO descaler scales, as the adiabatic
   !< library: momentum `|rho u|_1 + sqrt(rho p)`, field `|B|_1 + sqrt(p)`, `p = P(rho)`; the inert slot its own value).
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

   ! public procedures, Riemann solvers and face states of `weno-riemann`
   pure subroutine mhd_backbone_flux(gamma, d, qL, qR, f)
   !< Compute the positivity backbone flux of two states in direction `d` (no divergence control, RUTH's):
   !< the Lax-Friedrichs flux with the Wu speed, the pressures and sound speeds of the two states from the EOS hooks.
   real(R8P),    intent(in)  :: gamma      !< EOS parameter.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_MHD) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_MHD) !< Right state.
   real(R8P),    intent(out) :: f(NV_MHD)  !< Flux.
   real(R8P)                 :: pL, pR     !< Pressures P(rho).
   real(R8P)                 :: aL, aR     !< Sound speeds sqrt(dP/drho).
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma, qL(IQ_R))
   pR = eos_pressure(gamma, qR(IQ_R))
   aL = eos_sound_speed(gamma, qL(IQ_R))
   aR = eos_sound_speed(gamma, qR(IQ_R))
   call ruth_mhd_baro_backbone_flux(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, f=f)
   endsubroutine mhd_backbone_flux

   pure subroutine mhd_face_interpolation_fields(gamma, d, S, is_characteristic, with_mu, qs, qas, fint, er, mu)
   !< Compute the fields of the stencil of face `i+1/2` to interpolate (no divergence control), in the WENO upwind
   !< layout: characteristic, or primitive `(rho, u, v, w, 0, B_x, B_y, B_z)` (the inert slot in place of `p`).
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: gamma                          !< EOS parameter.
   integer(I4P), intent(in)  :: d                              !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                              !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic              !< Characteristic (or primitive) variables.
   logical,      intent(in)  :: with_mu                        !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD,1-S:S)                 !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)            !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fint(2,1-S:S-1,NV_MHD)         !< Fields in the WENO upwind layout.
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
         w(5) = 0._R8P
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
   !< Compute the two face states from the interpolated fields (no divergence control): the left state from `vr(2,:)`,
   !< the right one from `vr(1,:)`; a state with non-positive density falls back to its cell.
   real(R8P), intent(in)  :: gamma             !< EOS parameter.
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
            qL(v) = qL(v) + (er(v,k) * vr(2,k) + er(v,7-k) * vr(2,7-k))
            qR(v) = qR(v) + (er(v,k) * vr(1,k) + er(v,7-k) * vr(1,7-k))
         enddo
         qL(v) = qL(v) + er(v,7) * vr(2,7)
         qR(v) = qR(v) + er(v,7) * vr(1,7)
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
   !< Compute the fields of the stencil of face `i+1/2` to interpolate (GLM): as `mhd_face_interpolation_fields`, `psi`
   !< the ninth field (primitive) or the GLM eigenvectors (characteristic).
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: ch                                 !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma                              !< EOS parameter.
   integer(I4P), intent(in)  :: d                                  !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                  !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                  !< Characteristic (or primitive) variables.
   logical,      intent(in)  :: with_mu                            !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_MHD_GLM,1-S:S)             !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_MHD,1-S:S)            !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fint(2,1-S:S-1,NV_MHD_GLM)     !< Fields in the WENO upwind layout.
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
         w(5) = 0._R8P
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
   !< Compute the two face states from the interpolated fields (GLM): as `mhd_face_states`, `psi` included.
   real(R8P), intent(in)  :: gamma                     !< EOS parameter.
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
            qL(v) = qL(v) + (er(v,k) * vr(2,k) + er(v,7-k) * vr(2,7-k))
            qR(v) = qR(v) + (er(v,k) * vr(1,k) + er(v,7-k) * vr(1,7-k))
         enddo
         qL(v) = qL(v) + er(v,7) * vr(2,7)
         qR(v) = qR(v) + er(v,7) * vr(1,7)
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

   pure subroutine mhd_glm_riemann_hll(ch, gamma, d, qL, qR, f)
   !< Compute the HLL flux of two states in direction `d` (GLM, RUTH's),
   !< the pressures and sound speeds of the two states from the EOS hooks.
   real(R8P),    intent(in)  :: ch             !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma          !< EOS parameter.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_MHD_GLM) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_MHD_GLM) !< Right state.
   real(R8P),    intent(out) :: f(NV_MHD_GLM)  !< Flux.
   real(R8P)                 :: pL, pR         !< Pressures P(rho).
   real(R8P)                 :: aL, aR         !< Sound speeds sqrt(dP/drho).
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma, qL(IQ_R))
   pR = eos_pressure(gamma, qR(IQ_R))
   aL = eos_sound_speed(gamma, qL(IQ_R))
   aR = eos_sound_speed(gamma, qR(IQ_R))
   call ruth_mhd_baro_glm_hll(ch=ch, d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, f=f)
   endsubroutine mhd_glm_riemann_hll

   pure subroutine mhd_glm_riemann_hlld(ch, gamma, d, qL, qR, f, fallback)
   !< Compute the HLLD flux of two states in direction `d` (GLM, RUTH's),
   !< the pressures and sound speeds of the two states from the EOS hooks. `fallback` is set when HLL replaced HLLD.
   real(R8P),    intent(in)  :: ch             !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma          !< EOS parameter.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_MHD_GLM) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_MHD_GLM) !< Right state.
   real(R8P),    intent(out) :: f(NV_MHD_GLM)  !< Flux.
   logical,      intent(out) :: fallback       !< HLL used instead of HLLD.
   real(R8P)                 :: pL, pR         !< Pressures P(rho).
   real(R8P)                 :: aL, aR         !< Sound speeds sqrt(dP/drho).
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma, qL(IQ_R))
   pR = eos_pressure(gamma, qR(IQ_R))
   aL = eos_sound_speed(gamma, qL(IQ_R))
   aR = eos_sound_speed(gamma, qR(IQ_R))
   call ruth_mhd_baro_glm_hlld(ch=ch, d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, f=f, fallback=fallback)
   endsubroutine mhd_glm_riemann_hlld

   pure subroutine mhd_glm_riemann_llf(ch, gamma, d, qL, qR, f)
   !< Compute the LLF flux of two states in direction `d` (GLM, RUTH's),
   !< the pressures and sound speeds of the two states from the EOS hooks.
   real(R8P),    intent(in)  :: ch             !< GLM cleaning speed.
   real(R8P),    intent(in)  :: gamma          !< EOS parameter.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_MHD_GLM) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_MHD_GLM) !< Right state.
   real(R8P),    intent(out) :: f(NV_MHD_GLM)  !< Flux.
   real(R8P)                 :: pL, pR         !< Pressures P(rho).
   real(R8P)                 :: aL, aR         !< Sound speeds sqrt(dP/drho).
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma, qL(IQ_R))
   pR = eos_pressure(gamma, qR(IQ_R))
   aL = eos_sound_speed(gamma, qL(IQ_R))
   aR = eos_sound_speed(gamma, qR(IQ_R))
   call ruth_mhd_baro_glm_llf(ch=ch, d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, f=f)
   endsubroutine mhd_glm_riemann_llf

   pure subroutine mhd_riemann_hll(gamma, d, qL, qR, f)
   !< Compute the HLL flux of two states in direction `d` (no divergence control, RUTH's),
   !< the pressures and sound speeds of the two states from the EOS hooks.
   real(R8P),    intent(in)  :: gamma      !< EOS parameter.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_MHD) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_MHD) !< Right state.
   real(R8P),    intent(out) :: f(NV_MHD)  !< Flux.
   real(R8P)                 :: pL, pR     !< Pressures P(rho).
   real(R8P)                 :: aL, aR     !< Sound speeds sqrt(dP/drho).
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma, qL(IQ_R))
   pR = eos_pressure(gamma, qR(IQ_R))
   aL = eos_sound_speed(gamma, qL(IQ_R))
   aR = eos_sound_speed(gamma, qR(IQ_R))
   call ruth_mhd_baro_hll(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, f=f)
   endsubroutine mhd_riemann_hll

   pure subroutine mhd_riemann_hlld(gamma, d, qL, qR, f, fallback)
   !< Compute the HLLD flux of two states in direction `d` (no divergence control, RUTH's),
   !< the pressures and sound speeds of the two states from the EOS hooks. `fallback` is set when HLL replaced HLLD.
   real(R8P),    intent(in)  :: gamma      !< EOS parameter.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_MHD) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_MHD) !< Right state.
   real(R8P),    intent(out) :: f(NV_MHD)  !< Flux.
   logical,      intent(out) :: fallback   !< HLL used instead of HLLD.
   real(R8P)                 :: pL, pR     !< Pressures P(rho).
   real(R8P)                 :: aL, aR     !< Sound speeds sqrt(dP/drho).
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma, qL(IQ_R))
   pR = eos_pressure(gamma, qR(IQ_R))
   aL = eos_sound_speed(gamma, qL(IQ_R))
   aR = eos_sound_speed(gamma, qR(IQ_R))
   call ruth_mhd_baro_hlld(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, f=f, fallback=fallback)
   endsubroutine mhd_riemann_hlld

   pure subroutine mhd_riemann_llf(gamma, d, qL, qR, f)
   !< Compute the LLF flux of two states in direction `d` (no divergence control, RUTH's),
   !< the pressures and sound speeds of the two states from the EOS hooks.
   real(R8P),    intent(in)  :: gamma      !< EOS parameter.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_MHD) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_MHD) !< Right state.
   real(R8P),    intent(out) :: f(NV_MHD)  !< Flux.
   real(R8P)                 :: pL, pR     !< Pressures P(rho).
   real(R8P)                 :: aL, aR     !< Sound speeds sqrt(dP/drho).
   !$acc routine seq
   !$omp declare target

   pL = eos_pressure(gamma, qL(IQ_R))
   pR = eos_pressure(gamma, qR(IQ_R))
   aL = eos_sound_speed(gamma, qL(IQ_R))
   aR = eos_sound_speed(gamma, qR(IQ_R))
   call ruth_mhd_baro_llf(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, f=f)
   endsubroutine mhd_riemann_llf

   ! private procedures
   pure function is_admissible(q) result(ok)
   !< Return true when a state has positive density (the one positive quantity without an energy equation).
   real(R8P), intent(in) :: q(NV_MHD) !< Conservative variables.
   logical               :: ok        !< Admissible state.
   !$acc routine seq
   !$omp declare target

   ok = q(IQ_R) > 0._R8P
   endfunction is_admissible
