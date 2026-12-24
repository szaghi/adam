!< ADAM, FLUME pointwise Euler physics, the body shared by adam_flume_euler_library (NV_K = NV_EULER) and
!< adam_flume_euler_de_library (NV_K = NV_EULER_DE, the advected entropy of issue #91).
!<
!< The including module renames NV_K, NV_AUX_K (its widths) and NV_BASE = NV_EULER, NV_AUX_BASE = NV_AUX (the Euler
!< widths): the components NV_BASE+1 ... NV_K are advected scalars, `rho s` carried by the velocity, their specific
!< values in the auxiliary slots IA_S ... (NV_AUX_BASE+1 ... NV_AUX_K). With NV_K = NV_BASE every scalar loop is
!< empty, and the Euler module is the pure Euler physics. NV_POSITIVE is the last slot that must stay positive (the
!< entropy); the slots beyond it are passive scalars, which may vanish (issue #92).
!<
!< The conversions, the physical flux, the eigenvalues and eigenvectors, the Roe average and the LLF, HLL and HLLC
!< solvers are RUTH's (https://github.com/szaghi/RUTH, issue #167): each including module imports RUTH's instance of its
!< width under ADAM's name. This body holds what RUTH does not: the WENO face pipeline and the state magnitudes.
   ! public procedures
   pure subroutine compute_face_flux_back_projection(is_characteristic, er, vr, flux)
   !< Return the face flux in conservative variables from the reconstructed split fields, `F = R (f+ + f-)`.
   logical,   intent(in)  :: is_characteristic     !< Reconstruction variables: characteristic or conservative.
   real(R8P), intent(in)  :: er(NV_K,NV_K) !< Right eigenvectors, er(:,k) = r_k (unused if conservative).
   real(R8P), intent(in)  :: vr(2,NV_K)        !< Reconstructed split fields at the face.
   real(R8P), intent(out) :: flux(NV_K)        !< Face flux.
   integer(I4P)           :: k, v                  !< Counters.
   !$acc routine seq
   !$omp declare target

   if (is_characteristic) then
      ! the waves are summed in mirror pairs (u_n - c, u_n + c): a face and its mirror image, whose pairs swap, round alike
      ! (issue #166)
      do v=1, NV_K
         flux(v) = er(v,1) * (vr(1,1) + vr(2,1)) + er(v,5) * (vr(1,5) + vr(2,5)) ! the mirror pair of waves
         do k=2, 4
            flux(v) = flux(v) + er(v,k) * (vr(1,k) + vr(2,k))
         enddo
         do k=NV_BASE+1, NV_K ! advected scalars
            flux(v) = flux(v) + er(v,k) * (vr(1,k) + vr(2,k))
         enddo
      enddo
   else
      do v=1, NV_K
         flux(v) = vr(1,v) + vr(2,v)
      enddo
   endif
   endsubroutine compute_face_flux_back_projection

   pure subroutine compute_face_interpolation_fields(gamma, d, S, is_characteristic, with_mu, qs, qas, fint, er, mu)
   !< Return the fields of the stencil of face `i+1/2` to be WENO-interpolated to the face (scheme `weno-riemann`).
   !<
   !< The stencil holds cells `m = 1-S ... S` relative to cell `i` (cell `i+1` is `m = 1`). Characteristic variant: the
   !< conservative states projected on the left eigenvectors of the Roe average of cells 0 and 1, `w = L q`; primitive
   !< variant: `(rho, u, v, w, p)`. Stored in the layout of the WENO upwind primitive: `fint(2,m,k)` = field `k` of cell
   !< `m` for `m = 1-S ... S-1` (interpolated toward the left state), `fint(1,m,k)` = field `k` of cell `m+1` (toward the
   !< right state). `er` returns the right eigenvectors for `compute_face_states`. `mu` returns the magnitude of each field,
   !< the stencil mean of the absolute projection `sum_v |l_kv| qm_v` (`qm` the reference magnitudes of
   !< `compute_state_magnitudes`; `|w_k|` for the primitive fields), floored at `tiny`: the descaler of the
   !< scale-invariant WENO weights (issue #49). It scales exactly like the field and, unlike the field, does not vanish
   !< where the projection on the local state does.
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: gamma                              !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                  !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                  !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                  !< Characteristic (or primitive) variables.
   logical,      intent(in)  :: with_mu                            !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_K,1-S:S)                 !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_K,1-S:S)                  !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fint(2,1-S:S-1,NV_K)           !< Fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_K,NV_K)              !< Right eigenvectors (unused if primitive).
   real(R8P),    intent(out) :: mu(NV_K)                       !< Magnitude of each field (WENO descaler).
   real(R8P)                 :: el(NV_K,NV_K)              !< Left eigenvectors.
   real(R8P)                 :: roe(NV_AUX_K)                        !< Roe average of cells 0 and 1.
   real(R8P)                 :: w(NV_K)                        !< Fields of one cell.
   real(R8P)                 :: qm(NV_K)                       !< Reference magnitudes of one cell (descaler).
   real(R8P)                 :: mu_c(NV_K)                         !< Descaler contribution of one cell.
   real(R8P)                 :: mu_p(NV_K)                         !< Contribution of a mirror pair's first cell.
   integer(I4P)              :: k, m, v, ip, ih                    !< Counters.
   !$acc routine seq
   !$omp declare target

   if (is_characteristic) then
      call compute_roe_average(gamma=gamma, qaL=qas(:,0), qaR=qas(:,1), roe=roe)
      call compute_eigenvectors(gamma=gamma, d=d, qa=roe, el=el, er=er)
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
         if (with_mu) call compute_state_magnitudes(q=qs(:,m), qa=qas(:,m), qm=qm)
         do k=1, NV_K
            w(k) = 0._R8P
            do v=1, NV_K
               w(k) = w(k) + el(k,v) * qs(v,m)
               if (with_mu) mu_c(k) = mu_c(k) + abs(el(k,v)) * qm(v)
            enddo
         enddo
      else
         w(1) = qas(IA_R,m)
         w(2) = qas(IA_U,m)
         w(3) = qas(IA_V,m)
         w(4) = qas(IA_W,m)
         w(5) = qas(IA_P,m)
         do v=NV_BASE+1, NV_K ! advected scalars: the specific value
            w(v) = qas(IA_S+v-NV_BASE-1,m)
         enddo
      endif
      do k=1, NV_K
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
   endsubroutine compute_face_interpolation_fields

   pure subroutine compute_face_split_fluxes(gamma, d, S, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< `compute_face_split_fluxes_d` for the direction `d` (#175, 2.3): `d` is launch-uniform in the face kernels, and each
   !< case calls the body with a literal, so the direction-indexed accesses of the inlined body (the eigensystem's
   !< frame, the normal velocity, the MHD frame order) are resolved at compile time.
   real(R8P),    intent(in)  :: gamma                                !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                    !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                    !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                    !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                              !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_K,1-S:S)                 !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_K,1-S:S)                  !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_K)           !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_K,NV_K)                !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_K)                         !< Magnitude of each field (WENO descaler).
   !$acc routine seq
   !$omp declare target

   select case(d)
   case(1)      ; call compute_face_split_fluxes_d(gamma=gamma, d=1_I4P, S=S, is_characteristic=is_characteristic, &
                                                   with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   case(2)      ; call compute_face_split_fluxes_d(gamma=gamma, d=2_I4P, S=S, is_characteristic=is_characteristic, &
                                                   with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   case default ; call compute_face_split_fluxes_d(gamma=gamma, d=3_I4P, S=S, is_characteristic=is_characteristic, &
                                                   with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   endselect
   endsubroutine compute_face_split_fluxes

   pure subroutine compute_face_split_fluxes_d(gamma, d, S, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< Project and Lax-Friedrichs-split the stencil of face `i+1/2`, ready for the WENO upwind reconstruction.
   !<
   !< The stencil holds cells `m = 1-S ... S` relative to cell `i` (cell `i+1` is `m = 1`). Characteristic variant:
   !< Roe eigenvectors of cells 0 and 1, per-wave speeds `alpha_k = max_m |lambda_k(m)|`, `w = L q`, `g = L f_d(q)`;
   !< conservative variant: no projection, one speed `alpha = max_m (|u_n| + a)`. Split `f+ = (g + alpha w) / 2`,
   !< `f- = g - f+`, stored in the layout of the WENO upwind primitive: `fsplit(2,m,k)` = f+ of cell `m` for
   !< `m = 1-S ... S-1`, `fsplit(1,m,k)` = f- of cell `m+1`. `er` returns the right eigenvectors for the back-projection.
   !< `mu` returns the magnitude of each split field, the stencil mean of `sum_v |l_kv| (|f_v| + alpha_max qm_v) / 2`,
   !< `alpha_max` the largest of the speeds `alpha_k` and `qm_v >= |q_v|` the reference magnitudes of
   !< `compute_state_magnitudes`: an upper bound of `|f+-|` cell by cell, floored at `tiny`, the descaler of the
   !< scale-invariant WENO weights (issue #49). It is exact under power-of-two scaling and never zero on a physical state,
   !< even for a field that vanishes identically or travels at zero speed, so round-off is never weighted as data.
   !< With `with_mu` false the descaler is skipped and `mu` = 1: the kernels use it when `weno_sigma = 0`, where the
   !< weights ratio is exactly 1 (szaghi/adam#175, 2.4).
   real(R8P),    intent(in)  :: gamma                                !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                                    !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: S                                    !< WENO stencil half-width, S <= S_MAX.
   logical,      intent(in)  :: is_characteristic                    !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                              !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_K,1-S:S)                 !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_K,1-S:S)                  !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,1-S:S-1,NV_K)           !< Split fields in the WENO upwind layout.
   real(R8P),    intent(out) :: er(NV_K,NV_K)                !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_K)                         !< Magnitude of each field (WENO descaler).
   real(R8P)                 :: el(NV_K,NV_K)                !< Left eigenvectors (identity if conservative).
   real(R8P)                 :: roe(NV_AUX_K)                          !< Roe average of cells 0 and 1.
   real(R8P)                 :: lambda(NV_K)                     !< Eigenvalues of one cell.
   real(R8P)                 :: alpha(NV_K)                      !< Lax-Friedrichs speeds.
   real(R8P)                 :: a1                               !< Largest Lax-Friedrichs speed of the stencil.
   real(R8P)                 :: f(NV_K)                          !< Physical flux of one cell.
   real(R8P)                 :: w, g, fp                             !< Projected state, projected flux, split flux.
   real(R8P)                 :: a                                    !< Absolute projection of one cell (descaler).
   real(R8P)                 :: qm(NV_K)                         !< Reference magnitudes of one cell (descaler).
   real(R8P)                 :: amax                                 !< Largest speed of the stencil (descaler).
   real(R8P)                 :: mu_c(NV_K)                           !< Descaler contribution of one cell.
   real(R8P)                 :: mu_p(NV_K)                           !< Contribution of a mirror pair's first cell.
   integer(I4P)              :: k, m, v, ip, ih                      !< Counters.
   !$acc routine seq
   !$omp declare target

   if (is_characteristic) then
      call compute_roe_average(gamma=gamma, qaL=qas(:,0), qaR=qas(:,1), roe=roe)
      call compute_eigenvectors(gamma=gamma, d=d, qa=roe, el=el, er=er)
      alpha = 0._R8P
      do m=1-S, S
         call compute_eigenvalues(d=d, qa=qas(:,m), lambda=lambda)
         do k=1, NV_K
            alpha(k) = max(alpha(k), abs(lambda(k)))
         enddo
      enddo
   else
      el = 0._R8P
      er = 0._R8P
      do k=1, NV_K
         el(k,k) = 1._R8P
         er(k,k) = 1._R8P
      enddo
      a1 = 0._R8P ! the maximum in a scalar: `alpha = alpha(1)` is a device heap temporary (issue #184)
      do m=1-S, S
         a1 = max(a1, abs(qas(IA_U+d-1,m)) + qas(IA_A,m))
      enddo
      alpha = a1
   endif
   amax = maxval(alpha)
   ! the descaler sums the stencil's cells in mirror pairs (ip, 1-ip), ip = 1 ... S, as SETH's descalers do: a face
   ! and its mirror image (cells m <-> 1-m) give the same mu bit for bit, so the scale-invariant weights keep the
   ! mirror symmetry of SETH's kernels (issue #138)
   mu = 0._R8P
   do ip=1, S
   do ih=0, 1
      m = ip + ih*(1 - 2*ip) ! cell ip, then its mirror image 1-ip
      mu_c = 0._R8P
      call compute_flux(d=d, q=qs(:,m), qa=qas(:,m), f=f)
      if (with_mu) call compute_state_magnitudes(q=qs(:,m), qa=qas(:,m), qm=qm)
      do k=1, NV_K
         w = 0._R8P
         g = 0._R8P
         a = 0._R8P
         do v=1, NV_K
            w = w + el(k,v) * qs(v,m)
            g = g + el(k,v) * f(v)
            if (with_mu) a = a + abs(el(k,v)) * (abs(f(v)) + amax * qm(v))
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
   endsubroutine compute_face_split_fluxes_d

   pure subroutine compute_face_split_fluxes_6(gamma, d, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< Six-point Lax-Friedrichs split of cells `-2 ... 3` around face `i+1/2` (`S = 3`, issue #186, 2.3): both `f+`
   !< (`fsplit(2,-2:3,k)`) and `f-` (`fsplit(1,-2:3,k)`) are populated at all six cells so SETH's 6-point `seth_teno6`
   !< reconstructs both biases without shifting.
   real(R8P),    intent(in)  :: gamma                  !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                      !< Direction, 1=x, 2=y, 3=z.
   logical,      intent(in)  :: is_characteristic      !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_K,-2:3)          !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_K,-2:3)     !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,-2:3,NV_K)    !< Split fields at all six stencil cells (`2`: `f+`, `1`: `f-`).
   real(R8P),    intent(out) :: er(NV_K,NV_K)          !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_K)               !< Magnitude of each field (WENO/TENO descaler).
   !$acc routine seq
   !$omp declare target

   select case(d)
   case(1)      ; call compute_face_split_fluxes_6_d(gamma=gamma, d=1_I4P, is_characteristic=is_characteristic, &
                                                     with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   case(2)      ; call compute_face_split_fluxes_6_d(gamma=gamma, d=2_I4P, is_characteristic=is_characteristic, &
                                                     with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   case default ; call compute_face_split_fluxes_6_d(gamma=gamma, d=3_I4P, is_characteristic=is_characteristic, &
                                                     with_mu=with_mu, qs=qs, qas=qas, fsplit=fsplit, er=er, mu=mu)
   endselect
   endsubroutine compute_face_split_fluxes_6

   pure subroutine compute_face_split_fluxes_6_d(gamma, d, is_characteristic, with_mu, qs, qas, fsplit, er, mu)
   !< Direction-specialised body of `compute_face_split_fluxes_6` (`S = 3`, cells `-2 ... 3`; issue #186, 2.3).
   real(R8P),    intent(in)  :: gamma                  !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                      !< Direction, 1=x, 2=y, 3=z.
   logical,      intent(in)  :: is_characteristic      !< Characteristic (or conservative) variables.
   logical,      intent(in)  :: with_mu                !< Descaler wanted (false: `mu` = 1).
   real(R8P),    intent(in)  :: qs(NV_K,-2:3)          !< Stencil conservative variables.
   real(R8P),    intent(in)  :: qas(NV_AUX_K,-2:3)     !< Stencil auxiliary variables.
   real(R8P),    intent(out) :: fsplit(2,-2:3,NV_K)    !< Split fields at all six stencil cells.
   real(R8P),    intent(out) :: er(NV_K,NV_K)          !< Right eigenvectors (identity if conservative).
   real(R8P),    intent(out) :: mu(NV_K)               !< Magnitude of each field (WENO/TENO descaler).
   real(R8P)                 :: el(NV_K,NV_K)          !< Left eigenvectors.
   real(R8P)                 :: roe(NV_AUX_K)          !< Roe average of cells 0 and 1.
   real(R8P)                 :: lambda(NV_K)           !< Eigenvalues of one cell.
   real(R8P)                 :: alpha(NV_K)            !< Lax-Friedrichs speeds.
   real(R8P)                 :: a1                     !< Largest Lax-Friedrichs speed of the stencil.
   real(R8P)                 :: f(NV_K)                !< Physical flux of one cell.
   real(R8P)                 :: w, g, fp               !< Projected state, projected flux, split flux.
   real(R8P)                 :: a                      !< Absolute projection of one cell (descaler).
   real(R8P)                 :: qm(NV_K)               !< Reference magnitudes of one cell (descaler).
   real(R8P)                 :: amax                   !< Largest speed of the stencil (descaler).
   real(R8P)                 :: mu_c(NV_K)             !< Descaler contribution of one cell.
   real(R8P)                 :: mu_p(NV_K)             !< Contribution of a mirror pair's first cell.
   integer(I4P)              :: k, m, v, ip, ih        !< Counters.
   !$acc routine seq
   !$omp declare target

   if (is_characteristic) then
      call compute_roe_average(gamma=gamma, qaL=qas(:,0), qaR=qas(:,1), roe=roe)
      call compute_eigenvectors(gamma=gamma, d=d, qa=roe, el=el, er=er)
      alpha = 0._R8P
      do m=-2, 3
         call compute_eigenvalues(d=d, qa=qas(:,m), lambda=lambda)
         do k=1, NV_K
            alpha(k) = max(alpha(k), abs(lambda(k)))
         enddo
      enddo
   else
      el = 0._R8P
      er = 0._R8P
      do k=1, NV_K
         el(k,k) = 1._R8P
         er(k,k) = 1._R8P
      enddo
      a1 = 0._R8P
      do m=-2, 3
         a1 = max(a1, abs(qas(IA_U+d-1,m)) + qas(IA_A,m))
      enddo
      alpha = a1
   endif
   amax = maxval(alpha)
   mu = 0._R8P
   do ip=1, 3
   do ih=0, 1
      m = ip + ih*(1 - 2*ip)
      mu_c = 0._R8P
      call compute_flux(d=d, q=qs(:,m), qa=qas(:,m), f=f)
      if (with_mu) call compute_state_magnitudes(q=qs(:,m), qa=qas(:,m), qm=qm)
      do k=1, NV_K
         w = 0._R8P
         g = 0._R8P
         a = 0._R8P
         do v=1, NV_K
            w = w + el(k,v) * qs(v,m)
            g = g + el(k,v) * f(v)
            if (with_mu) a = a + abs(el(k,v)) * (abs(f(v)) + amax * qm(v))
         enddo
         fp = 0.5_R8P * (g + alpha(k) * w)
         fsplit(2,m,k) = fp
         fsplit(1,m,k) = g - fp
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
      mu = max(mu / 6._R8P, tiny(1._R8P))
   else
      mu = 1._R8P
   endif
   endsubroutine compute_face_split_fluxes_6_d

   pure subroutine compute_riemann_hllc_thornber(gamma, d, qL, qR, f)
   !< Low-Mach HLLC flux with Thornber et al. (2008) velocity-jump scaling (RUTH `ruth_euler_hllc_thornber`; #186, 2.3).
   real(R8P),    intent(in)  :: gamma    !< Specific heats ratio.
   integer(I4P), intent(in)  :: d        !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K) !< Right state.
   real(R8P),    intent(out) :: f(NV_K)  !< Flux.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_hllc_thornber(nv=NV_K, gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   endsubroutine compute_riemann_hllc_thornber

   pure subroutine compute_riemann_hllc_apc(gamma, d, qL, qR, f)
   !< Low-Mach HLLC flux with Chen et al. (2022) anti-dissipation pressure correction (RUTH `ruth_euler_hllc_apc`; #186, 2.3).
   real(R8P),    intent(in)  :: gamma    !< Specific heats ratio.
   integer(I4P), intent(in)  :: d        !< Direction, 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: qL(NV_K) !< Left state.
   real(R8P),    intent(in)  :: qR(NV_K) !< Right state.
   real(R8P),    intent(out) :: f(NV_K)  !< Flux.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_hllc_apc(nv=NV_K, gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   endsubroutine compute_riemann_hllc_apc

   pure subroutine compute_face_states(gamma, is_characteristic, er, vr, q0, q1, qL, qR)
   !< Return the conservative left and right states of face `i+1/2` from the WENO-interpolated fields.
   !<
   !< `vr(2,k)` is field `k` interpolated from the left (left state), `vr(1,k)` from the right (right state), as returned
   !< by the WENO primitive on the layout of `compute_face_interpolation_fields`. A state with non-positive density or
   !< pressure is replaced by the state of its cell (`q0` left, `q1` right): the face falls back to first order.
   real(R8P), intent(in)  :: gamma                 !< Specific heats ratio.
   logical,   intent(in)  :: is_characteristic     !< Characteristic (or primitive) variables.
   real(R8P), intent(in)  :: er(NV_K,NV_K) !< Right eigenvectors (unused if primitive).
   real(R8P), intent(in)  :: vr(2,NV_K)        !< Interpolated fields.
   real(R8P), intent(in)  :: q0(NV_K)          !< Conservative variables of cell 0 (left of the face).
   real(R8P), intent(in)  :: q1(NV_K)          !< Conservative variables of cell 1 (right of the face).
   real(R8P), intent(out) :: qL(NV_K)          !< Left state.
   real(R8P), intent(out) :: qR(NV_K)          !< Right state.
   integer(I4P)           :: k, v                  !< Counters.
   logical                :: ok                    !< Admissibility of a state.
   !$acc routine seq
   !$omp declare target

   if (is_characteristic) then
      ! the waves are summed in mirror pairs (u_n - c, u_n + c): a face and its mirror image, whose pairs swap, round alike
      ! (issue #166)
      do v=1, NV_K
         qL(v) = er(v,1) * vr(2,1) + er(v,5) * vr(2,5) ! the mirror pair of waves
         qR(v) = er(v,1) * vr(1,1) + er(v,5) * vr(1,5)
         do k=2, 4
            qL(v) = qL(v) + er(v,k) * vr(2,k)
            qR(v) = qR(v) + er(v,k) * vr(1,k)
         enddo
         do k=NV_BASE+1, NV_K ! advected scalars
            qL(v) = qL(v) + er(v,k) * vr(2,k)
            qR(v) = qR(v) + er(v,k) * vr(1,k)
         enddo
      enddo
   else
      call primitive_to_conservative(gamma=gamma, r=vr(2,1), u=vr(2,2), v=vr(2,3), w=vr(2,4), p=vr(2,5), q=qL)
      call primitive_to_conservative(gamma=gamma, r=vr(1,1), u=vr(1,2), v=vr(1,3), w=vr(1,4), p=vr(1,5), q=qR)
      do v=NV_BASE+1, NV_K ! advected scalars
         qL(v) = vr(2,1) * vr(2,v)
         qR(v) = vr(1,1) * vr(1,v)
      enddo
   endif
   ! positive density and pressure (false for NaN too); no internal procedure: device routine
   ok = qL(IQ_R) > 0._R8P
   if (ok) ok = qL(IQ_RE) - 0.5_R8P * (qL(IQ_RU)**2 + qL(IQ_RV)**2 + qL(IQ_RW)**2) / qL(IQ_R) > 0._R8P
   do v=NV_BASE+1, NV_K ! advected scalars: the entropy positive, a passive scalar non-negative (issue #92, D-M10-2)
      if (ok) ok = qL(v) > 0._R8P .or. (v > NV_POSITIVE .and. qL(v) >= 0._R8P)
   enddo
   if (.not.ok) qL = q0
   ok = qR(IQ_R) > 0._R8P
   if (ok) ok = qR(IQ_RE) - 0.5_R8P * (qR(IQ_RU)**2 + qR(IQ_RV)**2 + qR(IQ_RW)**2) / qR(IQ_R) > 0._R8P
   do v=NV_BASE+1, NV_K
      if (ok) ok = qR(v) > 0._R8P .or. (v > NV_POSITIVE .and. qR(v) >= 0._R8P)
   enddo
   if (.not.ok) qR = q1
   endsubroutine compute_face_states

   ! private procedures
   pure subroutine compute_state_magnitudes(q, qa, qm)
   !< Return the reference magnitude of each conservative variable of a cell, the scale entering the WENO descaler `mu`
   !< in place of `|q_v|`: `|rho|`, `|E|` and, for every momentum component, `|rho u|_1 + sqrt(rho p)`.
   !<
   !< Why: a characteristic row that touches only components vanishing identically (the shear field of the out-of-plane
   !< momentum of a 2-D flow) would otherwise get a descaler of round-off size, and the scale-invariant weights would
   !< treat round-off as data: full nonlinear weights on noise, which nothing damps (issue #49, MV-7). The magnitude of
   !< the whole vector plus `sqrt(rho p)` never vanishes and scales exactly like a momentum component under power-of-two
   !< scaling (`rho p` scales by a power of four); the three terms are summed in increasing order, so rotations of the
   !< problem are bitwise invariant.
   real(R8P), intent(in)  :: q(NV_K)  !< Conservative variables.
   real(R8P), intent(in)  :: qa(NV_AUX_K)   !< Auxiliary variables.
   real(R8P), intent(out) :: qm(NV_K) !< Reference magnitudes.
   real(R8P)              :: a, b, c      !< Absolute momentum components.
   real(R8P)              :: pm           !< Momentum magnitude.
   integer(I4P)           :: v            !< Counter.
   !$acc routine seq
   !$omp declare target

   a = abs(q(IQ_RU))
   b = abs(q(IQ_RV))
   c = abs(q(IQ_RW))
   pm = ((min(a, b, c) + max(min(a, b), min(max(a, b), c))) + max(a, b, c)) + sqrt(abs(qa(IA_R) * qa(IA_P)))
   qm(IQ_R)  = abs(q(IQ_R))
   qm(IQ_RU) = pm
   qm(IQ_RV) = pm
   qm(IQ_RW) = pm
   qm(IQ_RE) = abs(q(IQ_RE))
   do v=NV_BASE+1, NV_K ! advected scalars
      qm(v) = abs(q(v))
   enddo
   endsubroutine compute_state_magnitudes
