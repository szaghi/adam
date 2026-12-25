!< ADAM, FLUME FNL (OpenACC/OpenMP target) warp-coalesced batched 1-D vertical HEVI-IMEX kernels (issue #186, 3.3).

#include "fundal.H"

module adam_flume_fnl_hevi_kernels
!< ADAM, FLUME FNL (OpenACC/OpenMP target) warp-coalesced batched 1-D vertical HEVI-IMEX kernels (issue #186, 3.3).
!<
!< Warp-coalesced device twin of `adam_flume_cpu_hevi_kernels` on `LAYOUT_V_LAST` (`q_gpu(b, i, j, k, v)`):
!< outer loops `(j, i, b)` collapsed (`!$acc parallel loop independent gang vector collapse(3)`, `b` innermost for
!< 100% stride-1 warp coalescing across every vertical read and write), module-level non-contained kernels with
!< compile-time `HEVI_NK_MAX = 160` private 1-D arrays, `DEVICEVAR`/`DEVICEPTR` raw device pointer clauses, zero
!< configuration `select case` inside device code, and zero device heap calls.

use :: adam_flume_hevi_object,       only : HEVI_NK_MAX
use :: adam_flume_parameters,        only : IQ_R, IQ_RU, IQ_RV, IQ_RW, IQ_RE, NS_MAX
use :: adam_flume_planetary_library, only : PLANETARY_NCOEF, planetary_clenshaw
use :: penf,                         only : I4P, R8P

implicit none
private
public :: hevi_build_equilibrium_dev
public :: hevi_eval_columns_dev
public :: hevi_solve_columns_dev

real(R8P), parameter :: HALF_PI = 0.5_R8P * acos(-1.0_R8P) !< `pi / 2`.

contains
   subroutine hevi_build_equilibrium_dev(ni, nj, nk, ngc, blocks_number, gamma, R_gas, g_z, alpha_ac, &
                                         dxyz_gpu, q_eq_gpu, dp_eq_gpu, s_eq_gpu, t_eq_gpu)
   !< Precompute per-column vertical face pressure jumps `dp_eq_gpu(b,i,j,k)`, cell momentum defect `s_eq_gpu(b,i,j,k)`
   !< (`R^I(q_eq) == 0` across all `k = 1..nk`), and local equilibrium temperature `t_eq_gpu(b,i,j,k)` on the device.
   integer(I4P), intent(in)  :: ni, nj, nk, ngc, blocks_number
   real(R8P),    intent(in)  :: gamma, R_gas, g_z, alpha_ac
   real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)
   real(R8P),    intent(in)  :: q_eq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(out) :: dp_eq_gpu(1:,1:,1:,1:)
   real(R8P),    intent(out) :: s_eq_gpu(1:,1:,1:,1:)
   real(R8P),    intent(out) :: t_eq_gpu(1:,1:,1:,1:)
   real(R8P)                 :: gm1, inv_r, dz, inv_dz, p_col(HEVI_NK_MAX), rho_col(HEVI_NK_MAX), mz_col(HEVI_NK_MAX)
   real(R8P)                 :: c_col(HEVI_NK_MAX), wz_col(HEVI_NK_MAX), ke, fmz_dn, fmz_up, cf, frho, dmz
   integer(I4P)              :: j, i, b, k

   gm1 = gamma - 1.0_R8P
   !$acc parallel loop independent gang vector collapse(3) DEVICEVAR(dxyz_gpu,q_eq_gpu,dp_eq_gpu,s_eq_gpu,t_eq_gpu) &
   !$acc& firstprivate(ni,nj,nk,blocks_number,gamma,gm1,R_gas,g_z,alpha_ac)                                         &
   !$acc& private(k,p_col,rho_col,mz_col,c_col,wz_col,inv_r,dz,inv_dz,ke,fmz_dn,fmz_up,cf,frho,dmz)
   !$omp OMPLOOP collapse(3) DEVICEPTR(dxyz_gpu,q_eq_gpu,dp_eq_gpu,s_eq_gpu,t_eq_gpu)                               &
   !$omp& firstprivate(ni,nj,nk,blocks_number,gamma,gm1,R_gas,g_z,alpha_ac)                                         &
   !$omp& private(k,p_col,rho_col,mz_col,c_col,wz_col,inv_r,dz,inv_dz,ke,fmz_dn,fmz_up,cf,frho,dmz)
   do j = 1, nj
      do i = 1, ni
         do b = 1, blocks_number
            dz     = dxyz_gpu(b, 3)
            inv_dz = 1.0_R8P / dz
            !$acc loop seq
            do k = 1, nk
               rho_col(k) = q_eq_gpu(b, i, j, k, IQ_R)
               mz_col(k)  = q_eq_gpu(b, i, j, k, IQ_RW)
               inv_r      = 1.0_R8P / rho_col(k)
               wz_col(k)  = mz_col(k) * inv_r
               ke         = 0.5_R8P * (q_eq_gpu(b,i,j,k,IQ_RU)**2 + q_eq_gpu(b,i,j,k,IQ_RV)**2 + mz_col(k)**2) * inv_r
               p_col(k)   = gm1 * (q_eq_gpu(b, i, j, k, IQ_RE) - ke)
               c_col(k)   = sqrt(gamma * p_col(k) * inv_r)
               t_eq_gpu(b, i, j, k) = p_col(k) * inv_r / R_gas
            enddo
            !$acc loop seq
            do k = 1, nk - 1_I4P
               dp_eq_gpu(b, i, j, k) = (p_col(k + 1_I4P) - p_col(k)) / (0.5_R8P * (rho_col(k) + rho_col(k + 1_I4P))) - g_z * dz
            enddo
            dp_eq_gpu(b, i, j, nk) = 0.0_R8P

            fmz_dn = p_col(1) - 0.5_R8P * g_z * rho_col(1) * dz
            !$acc loop seq
            do k = 1, nk
               if (k < nk) then
                  cf     = 0.5_R8P * (c_col(k) + c_col(k + 1_I4P))
                  frho   = 0.5_R8P * (mz_col(k) + mz_col(k + 1_I4P))
                  dmz    = -0.5_R8P * alpha_ac * cf * (mz_col(k + 1_I4P) - mz_col(k))
                  fmz_up = 0.5_R8P * (wz_col(k) + wz_col(k + 1_I4P)) * frho + 0.5_R8P * (p_col(k) + p_col(k + 1_I4P)) + dmz
               else
                  fmz_up = p_col(nk) + 0.5_R8P * g_z * rho_col(nk) * dz
               endif
               s_eq_gpu(b, i, j, k) = (-(fmz_up - fmz_dn) * inv_dz + g_z * rho_col(k)) / rho_col(k)
               fmz_dn = fmz_up
            enddo
         enddo
      enddo
   enddo
   endsubroutine hevi_build_equilibrium_dev

   subroutine hevi_eval_columns_dev(ni, nj, nk, ngc, nv, blocks_number, nscalars, iq_scalar1, gamma, R_gas, g_z,     &
                                    alpha_ac, is_balanced, has_sponge, sponge_rate, sponge_z_start, inv_sponge_thick, &
                                    has_thermal, thermal_rate, thermal_t_const, has_drag, drag_rate, z_min,           &
                                    basal_z_end, inv_basal_depth, has_drag_prof, x0, y0, inv_rmax2, com_drag,         &
                                    dxyz_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dp_eq_gpu, s_eq_gpu, t_eq_gpu,      &
                                    u_gpu, ri_gpu)
   !< Evaluate the 1-D vertical HEVI operator `R^I(u_gpu)` into `ri_gpu` across all `(b, i, j)` columns on the device.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, nv, blocks_number, nscalars, iq_scalar1
   real(R8P),    intent(in)    :: gamma, R_gas, g_z, alpha_ac
   logical,      intent(in)    :: is_balanced, has_sponge, has_thermal, has_drag, has_drag_prof
   real(R8P),    intent(in)    :: sponge_rate, sponge_z_start, inv_sponge_thick
   real(R8P),    intent(in)    :: thermal_rate, thermal_t_const
   real(R8P),    intent(in)    :: drag_rate, z_min, basal_z_end, inv_basal_depth, x0, y0, inv_rmax2
   real(R8P),    intent(in)    :: com_drag(PLANETARY_NCOEF)
   real(R8P),    intent(in)    :: dxyz_gpu(1:,1:), x_cell_gpu(1:,1-ngc:), y_cell_gpu(1:,1-ngc:), z_cell_gpu(1:,1-ngc:)
   real(R8P),    intent(in)    :: dp_eq_gpu(1:,1:,1:,1:), s_eq_gpu(1:,1:,1:,1:), t_eq_gpu(1:,1:,1:,1:)
   real(R8P),    intent(in)    :: u_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: ri_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: gm1, inv_gm1, dz, inv_dz, dxp, dyp, u_cheb, om_t, ut, vt
   real(R8P)                   :: rL, mxL, myL, mzL, reL, irL, uxL, uyL, wzL, pL, hL, cL, scL(NS_MAX)
   real(R8P)                   :: rR, mxR, myR, mzR, reR, irR, uxR, uyR, wzR, pR, hR, cR, scR(NS_MAX)
   real(R8P)                   :: fr_dn, fx_dn, fy_dn, fz_dn, fe_dn, fs_dn(NS_MAX)
   real(R8P)                   :: fr_up, fx_up, fy_up, fz_up, fe_up, fs_up(NS_MAX)
   real(R8P)                   :: cf, dpeq, dmz, zc, sig_sp, sig_dr, seq_k, teq_k, ri_e
   integer(I4P)                :: j, i, b, k, m, iv

   gm1     = gamma - 1.0_R8P
   inv_gm1 = 1.0_R8P / gm1
   !$acc parallel loop independent gang vector collapse(3)                                                          &
   !$acc& DEVICEVAR(dxyz_gpu,x_cell_gpu,y_cell_gpu,z_cell_gpu,dp_eq_gpu,s_eq_gpu,t_eq_gpu,u_gpu,ri_gpu)             &
   !$acc& firstprivate(ni,nj,nk,nv,blocks_number,nscalars,iq_scalar1,gamma,gm1,inv_gm1,R_gas,g_z,alpha_ac,          &
   !$acc&              is_balanced,has_sponge,sponge_rate,sponge_z_start,inv_sponge_thick,has_thermal,thermal_rate, &
   !$acc&              thermal_t_const,has_drag,drag_rate,z_min,basal_z_end,inv_basal_depth,has_drag_prof,x0,y0,    &
   !$acc&              inv_rmax2,com_drag)                                                                          &
   !$acc& private(k,m,iv,scL,scR,fs_dn,fs_up,dz,inv_dz,dxp,dyp,u_cheb,om_t,ut,vt,                                   &
   !$acc&         rL,mxL,myL,mzL,reL,irL,uxL,uyL,wzL,pL,hL,cL,                                                      &
   !$acc&         rR,mxR,myR,mzR,reR,irR,uxR,uyR,wzR,pR,hR,cR,                                                      &
   !$acc&         fr_dn,fx_dn,fy_dn,fz_dn,fe_dn,fr_up,fx_up,fy_up,fz_up,fe_up,                                      &
   !$acc&         cf,dpeq,dmz,zc,sig_sp,sig_dr,seq_k,teq_k,ri_e)
   !$omp OMPLOOP collapse(3)                                                                                        &
   !$omp& DEVICEPTR(dxyz_gpu,x_cell_gpu,y_cell_gpu,z_cell_gpu,dp_eq_gpu,s_eq_gpu,t_eq_gpu,u_gpu,ri_gpu)             &
   !$omp& map(to:com_drag)                                                                                          &
   !$omp& firstprivate(ni,nj,nk,nv,blocks_number,nscalars,iq_scalar1,gamma,gm1,inv_gm1,R_gas,g_z,alpha_ac,          &
   !$omp&              is_balanced,has_sponge,sponge_rate,sponge_z_start,inv_sponge_thick,has_thermal,thermal_rate, &
   !$omp&              thermal_t_const,has_drag,drag_rate,z_min,basal_z_end,inv_basal_depth,has_drag_prof,x0,y0,    &
   !$omp&              inv_rmax2)                                                                                   &
   !$omp& private(k,m,iv,scL,scR,fs_dn,fs_up,dz,inv_dz,dxp,dyp,u_cheb,om_t,ut,vt,                                   &
   !$omp&         rL,mxL,myL,mzL,reL,irL,uxL,uyL,wzL,pL,hL,cL,                                                      &
   !$omp&         rR,mxR,myR,mzR,reR,irR,uxR,uyR,wzR,pR,hR,cR,                                                      &
   !$omp&         fr_dn,fx_dn,fy_dn,fz_dn,fe_dn,fr_up,fx_up,fy_up,fz_up,fe_up,                                      &
   !$omp&         cf,dpeq,dmz,zc,sig_sp,sig_dr,seq_k,teq_k,ri_e)
   do j = 1, nj
      do i = 1, ni
         do b = 1, blocks_number
            dz     = dxyz_gpu(b, 3)
            inv_dz = 1.0_R8P / dz
            ut     = 0.0_R8P
            vt     = 0.0_R8P
            if (has_drag .and. has_drag_prof) then
               dxp    = x_cell_gpu(b, i) - x0
               dyp    = y_cell_gpu(b, j) - y0
               u_cheb = min(1.0_R8P, max(-1.0_R8P, 2.0_R8P * (dxp * dxp + dyp * dyp) * inv_rmax2 - 1.0_R8P))
               om_t   = planetary_clenshaw(u=u_cheb, c=com_drag)
               ut     = -om_t * dyp
               vt     =  om_t * dxp
            endif

            rL  = u_gpu(b, i, j, 1, IQ_R)  ; mxL = u_gpu(b, i, j, 1, IQ_RU) ; myL = u_gpu(b, i, j, 1, IQ_RV)
            mzL = u_gpu(b, i, j, 1, IQ_RW) ; reL = u_gpu(b, i, j, 1, IQ_RE)
            irL = 1.0_R8P / rL
            uxL = mxL * irL ; uyL = myL * irL ; wzL = mzL * irL
            pL  = gm1 * (reL - 0.5_R8P * (mxL * mxL + myL * myL + mzL * mzL) * irL)
            hL  = (reL + pL) * irL
            cL  = sqrt(gamma * pL * irL)
            !$acc loop seq
            do m = 1, nscalars
               scL(m) = u_gpu(b, i, j, 1, iq_scalar1 + m - 1_I4P) * irL
               fs_dn(m) = 0.0_R8P
            enddo

            fr_dn = 0.0_R8P ; fx_dn = 0.0_R8P ; fy_dn = 0.0_R8P ; fe_dn = 0.0_R8P
            fz_dn = pL - 0.5_R8P * g_z * rL * dz

            !$acc loop seq
            do k = 1, nk
               if (k < nk) then
                  rR  = u_gpu(b, i, j, k + 1_I4P, IQ_R)  ; mxR = u_gpu(b, i, j, k + 1_I4P, IQ_RU)
                  myR = u_gpu(b, i, j, k + 1_I4P, IQ_RV) ; mzR = u_gpu(b, i, j, k + 1_I4P, IQ_RW)
                  reR = u_gpu(b, i, j, k + 1_I4P, IQ_RE)
                  irR = 1.0_R8P / rR
                  uxR = mxR * irR ; uyR = myR * irR ; wzR = mzR * irR
                  pR  = gm1 * (reR - 0.5_R8P * (mxR * mxR + myR * myR + mzR * mzR) * irR)
                  hR  = (reR + pR) * irR
                  cR  = sqrt(gamma * pR * irR)
                  cf  = 0.5_R8P * (cL + cR)
                  dpeq = 0.5_R8P * g_z * dz * (rL + rR)
                  if (is_balanced) dpeq = dpeq + 0.5_R8P * (rL + rR) * dp_eq_gpu(b, i, j, k)
                  fr_up = 0.5_R8P * (mzL + mzR) - 0.5_R8P * alpha_ac * ((pR - pL) - dpeq) / cf
                  fx_up = 0.5_R8P * (uxL + uxR) * fr_up - 0.5_R8P * abs(fr_up) * (uxR - uxL)
                  fy_up = 0.5_R8P * (uyL + uyR) * fr_up - 0.5_R8P * abs(fr_up) * (uyR - uyL)
                  dmz   = -0.5_R8P * alpha_ac * cf * (mzR - mzL)
                  fz_up = 0.5_R8P * (wzL + wzR) * fr_up + 0.5_R8P * (pL + pR) + dmz
                  fe_up = 0.5_R8P * (hL + hR) * fr_up + 0.5_R8P * (wzL + wzR) * dmz
                  !$acc loop seq
                  do m = 1, nscalars
                     scR(m)   = u_gpu(b, i, j, k + 1_I4P, iq_scalar1 + m - 1_I4P) * irR
                     fs_up(m) = 0.5_R8P * (scL(m) + scR(m)) * fr_up - 0.5_R8P * abs(fr_up) * (scR(m) - scL(m))
                  enddo
               else
                  fr_up = 0.0_R8P ; fx_up = 0.0_R8P ; fy_up = 0.0_R8P ; fe_up = 0.0_R8P
                  fz_up = pL + 0.5_R8P * g_z * rL * dz
                  !$acc loop seq
                  do m = 1, nscalars
                     fs_up(m) = 0.0_R8P
                  enddo
               endif

               zc     = z_cell_gpu(b, k)
               sig_sp = 0.0_R8P
               if (has_sponge .and. zc > sponge_z_start) then
                  sig_sp = sponge_rate * sin(HALF_PI * min(1.0_R8P, (zc - sponge_z_start) * inv_sponge_thick))**2
               endif
               sig_dr = 0.0_R8P
               if (has_drag .and. zc < basal_z_end) then
                  sig_dr = drag_rate * cos(HALF_PI * max(0.0_R8P, (zc - z_min) * inv_basal_depth))**2
               endif
               seq_k = 0.0_R8P
               if (is_balanced) seq_k = s_eq_gpu(b, i, j, k)
               teq_k = thermal_t_const
               if (has_thermal .and. .not.(thermal_t_const > 0.0_R8P)) teq_k = t_eq_gpu(b, i, j, k)

               !$acc loop seq
               do iv = 1, nv
                  ri_gpu(b, i, j, k, iv) = 0.0_R8P
               enddo
               ri_gpu(b, i, j, k, IQ_R)  = -(fr_up - fr_dn) * inv_dz
               ri_gpu(b, i, j, k, IQ_RU) = -(fx_up - fx_dn) * inv_dz - sig_dr * (mxL - rL * ut)
               ri_gpu(b, i, j, k, IQ_RV) = -(fy_up - fy_dn) * inv_dz - sig_dr * (myL - rL * vt)
               ri_gpu(b, i, j, k, IQ_RW) = -(fz_up - fz_dn) * inv_dz + (g_z - seq_k) * rL - sig_sp * mzL
               ri_e = -(fe_up - fe_dn) * inv_dz + 0.5_R8P * g_z * (fr_dn + fr_up) &
                    - sig_sp * (mzL * mzL) * irL                                  &
                    - sig_dr * (uxL * (mxL - rL * ut) + uyL * (myL - rL * vt))
               if (has_thermal) ri_e = ri_e - thermal_rate * inv_gm1 * (pL - rL * R_gas * teq_k)
               ri_gpu(b, i, j, k, IQ_RE) = ri_e
               !$acc loop seq
               do m = 1, nscalars
                  ri_gpu(b, i, j, k, iq_scalar1 + m - 1_I4P) = -(fs_up(m) - fs_dn(m)) * inv_dz
               enddo

               fr_dn = fr_up ; fx_dn = fx_up ; fy_dn = fy_up ; fz_dn = fz_up ; fe_dn = fe_up
               rL = rR ; mxL = mxR ; myL = myR ; mzL = mzR ; reL = reR
               irL = irR ; uxL = uxR ; uyL = uyR ; wzL = wzR ; pL = pR ; hL = hR ; cL = cR
               !$acc loop seq
               do m = 1, nscalars
                  fs_dn(m) = fs_up(m)
                  scL(m)   = scR(m)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine hevi_eval_columns_dev

   subroutine hevi_solve_columns_dev(ni, nj, nk, ngc, nv, blocks_number, nscalars, iq_scalar1, newton_iters,         &
                                     gamma, R_gas, g_z, alpha_ac, tau, is_balanced, has_sponge, sponge_rate,         &
                                     sponge_z_start, inv_sponge_thick, has_thermal, thermal_rate, thermal_t_const,   &
                                     has_drag, drag_rate, z_min, basal_z_end, inv_basal_depth, has_drag_prof,        &
                                     x0, y0, inv_rmax2, com_drag, dxyz_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu,      &
                                     dp_eq_gpu, s_eq_gpu, t_eq_gpu, e_gpu, u_gpu)
   !< Warp-coalesced batched solve of `Y - tau * R^I(Y) = E` in place on `u_gpu` across all `(b, i, j)` columns.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, nv, blocks_number, nscalars, iq_scalar1, newton_iters
   real(R8P),    intent(in)    :: gamma, R_gas, g_z, alpha_ac, tau
   logical,      intent(in)    :: is_balanced, has_sponge, has_thermal, has_drag, has_drag_prof
   real(R8P),    intent(in)    :: sponge_rate, sponge_z_start, inv_sponge_thick
   real(R8P),    intent(in)    :: thermal_rate, thermal_t_const
   real(R8P),    intent(in)    :: drag_rate, z_min, basal_z_end, inv_basal_depth, x0, y0, inv_rmax2
   real(R8P),    intent(in)    :: com_drag(PLANETARY_NCOEF)
   real(R8P),    intent(in)    :: dxyz_gpu(1:,1:), x_cell_gpu(1:,1-ngc:), y_cell_gpu(1:,1-ngc:), z_cell_gpu(1:,1-ngc:)
   real(R8P),    intent(in)    :: dp_eq_gpu(1:,1:,1:,1:), s_eq_gpu(1:,1:,1:,1:), t_eq_gpu(1:,1:,1:,1:)
   real(R8P),    intent(in)    :: e_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: u_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: gm1, inv_gm1, inv_rad, dz, inv_dz, th, bg, dxp, dyp, u_cheb, om_t, ut, vt
   real(R8P)                   :: p_rhs(HEVI_NK_MAX), c_k(HEVI_NK_MAX)
   real(R8P)                   :: c1(HEVI_NK_MAX), c2(HEVI_NK_MAX), df(HEVI_NK_MAX)
   real(R8P)                   :: a2_f, a1_f, d0_f, c1_f, c2_f, df_f, inv_d0, res_r1, res_rn
   real(R8P)                   :: rL, mxL, myL, mzL, reL, irL, uxL, uyL, wzL, pL, hL, cL, scL(NS_MAX)
   real(R8P)                   :: rR, mxR, myR, mzR, reR, irR, uxR, uyR, wzR, pR, hR, cR, scR(NS_MAX)
   real(R8P)                   :: fr_dn, fx_dn, fy_dn, fz_dn, fe_dn, fs_dn(NS_MAX)
   real(R8P)                   :: fr_up, fx_up, fy_up, fz_up, fe_up, fs_up(NS_MAX)
   real(R8P)                   :: uxf_dn, uyf_dn, hf_dn, scf_dn(NS_MAX), uxf_up, uyf_up, hf_up, scf_up(NS_MAX)
   real(R8P)                   :: cf, dpeq, dmz, zc, sig_sp, sig_dr, seq_k, teq_k, u2
   real(R8P)                   :: ri_r, ri_x, ri_y, ri_z, ri_e, res_r, res_x, res_y, res_z, res_e, res_s
   real(R8P)                   :: mz0_L, gl2_L, gl1_L, gr1_L, gr2_L, gpl_L, gpr_L, iden_L
   real(R8P)                   :: mz0_R, gl2_R, gl1_R, gr1_R, gr2_R, gpl_R, gpr_R, iden_R
   real(R8P)                   :: bp_k, bp_m1, bp_p1, dp_L, dp_R, dfmz_dn, dfmz_up
   real(R8P)                   :: rc, df_dn, df_up, drho_k, dmx_k, dmy_k, dmz_k, dre_k, dsc_k
   integer(I4P)                :: j, i, b, k, f, mf, m, iv, it

   gm1     = gamma - 1.0_R8P
   inv_gm1 = 1.0_R8P / gm1
   inv_rad = 1.0_R8P / (1.0_R8P + tau * thermal_rate)
   bg      = 0.5_R8P * tau * gm1 * g_z * inv_rad
   mf      = nk - 1_I4P

   !$acc parallel loop independent gang vector collapse(3)                                                          &
   !$acc& DEVICEVAR(dxyz_gpu,x_cell_gpu,y_cell_gpu,z_cell_gpu,dp_eq_gpu,s_eq_gpu,t_eq_gpu,e_gpu,u_gpu)              &
   !$acc& firstprivate(ni,nj,nk,mf,nv,blocks_number,nscalars,iq_scalar1,newton_iters,gamma,gm1,inv_gm1,inv_rad,bg,  &
   !$acc&              R_gas,g_z,alpha_ac,tau,is_balanced,has_sponge,sponge_rate,sponge_z_start,inv_sponge_thick,   &
   !$acc&              has_thermal,thermal_rate,thermal_t_const,has_drag,drag_rate,z_min,basal_z_end,               &
   !$acc&              inv_basal_depth,has_drag_prof,x0,y0,inv_rmax2,com_drag)                                      &
   !$acc& private(k,f,m,iv,it,p_rhs,c_k,c1,c2,df,a2_f,a1_f,d0_f,c1_f,c2_f,df_f,inv_d0,res_r1,res_rn,                &
   !$acc&         scL,scR,fs_dn,fs_up,scf_dn,scf_up,                                                                &
   !$acc&         dz,inv_dz,th,dxp,dyp,u_cheb,om_t,ut,vt,                                                           &
   !$acc&         rL,mxL,myL,mzL,reL,irL,uxL,uyL,wzL,pL,hL,cL,                                                      &
   !$acc&         rR,mxR,myR,mzR,reR,irR,uxR,uyR,wzR,pR,hR,cR,                                                      &
   !$acc&         fr_dn,fx_dn,fy_dn,fz_dn,fe_dn,fr_up,fx_up,fy_up,fz_up,fe_up,                                      &
   !$acc&         uxf_dn,uyf_dn,hf_dn,uxf_up,uyf_up,hf_up,cf,dpeq,dmz,zc,sig_sp,sig_dr,seq_k,teq_k,                 &
   !$acc&         u2,ri_r,ri_x,ri_y,ri_z,ri_e,res_r,res_x,res_y,res_z,res_e,res_s,                                  &
   !$acc&         mz0_L,gl2_L,gl1_L,gr1_L,gr2_L,gpl_L,gpr_L,iden_L,                                                 &
   !$acc&         mz0_R,gl2_R,gl1_R,gr1_R,gr2_R,gpl_R,gpr_R,iden_R,                                                 &
   !$acc&         bp_k,bp_m1,bp_p1,dp_L,dp_R,dfmz_dn,dfmz_up,                                                       &
   !$acc&         rc,df_dn,df_up,drho_k,dmx_k,dmy_k,dmz_k,dre_k,dsc_k)
   !$omp OMPLOOP collapse(3)                                                                                        &
   !$omp& DEVICEPTR(dxyz_gpu,x_cell_gpu,y_cell_gpu,z_cell_gpu,dp_eq_gpu,s_eq_gpu,t_eq_gpu,e_gpu,u_gpu)              &
   !$omp& map(to:com_drag)                                                                                          &
   !$omp& firstprivate(ni,nj,nk,mf,nv,blocks_number,nscalars,iq_scalar1,newton_iters,gamma,gm1,inv_gm1,inv_rad,bg,  &
   !$omp&              R_gas,g_z,alpha_ac,tau,is_balanced,has_sponge,sponge_rate,sponge_z_start,inv_sponge_thick,   &
   !$omp&              has_thermal,thermal_rate,thermal_t_const,has_drag,drag_rate,z_min,basal_z_end,               &
   !$omp&              inv_basal_depth,has_drag_prof,x0,y0,inv_rmax2)                                               &
   !$omp& private(k,f,m,iv,it,p_rhs,c_k,c1,c2,df,a2_f,a1_f,d0_f,c1_f,c2_f,df_f,inv_d0,res_r1,res_rn,                &
   !$omp&         scL,scR,fs_dn,fs_up,scf_dn,scf_up,                                                                &
   !$omp&         dz,inv_dz,th,dxp,dyp,u_cheb,om_t,ut,vt,                                                           &
   !$omp&         rL,mxL,myL,mzL,reL,irL,uxL,uyL,wzL,pL,hL,cL,                                                      &
   !$omp&         rR,mxR,myR,mzR,reR,irR,uxR,uyR,wzR,pR,hR,cR,                                                      &
   !$omp&         fr_dn,fx_dn,fy_dn,fz_dn,fe_dn,fr_up,fx_up,fy_up,fz_up,fe_up,                                      &
   !$omp&         uxf_dn,uyf_dn,hf_dn,uxf_up,uyf_up,hf_up,cf,dpeq,dmz,zc,sig_sp,sig_dr,seq_k,teq_k,                 &
   !$omp&         u2,ri_r,ri_x,ri_y,ri_z,ri_e,res_r,res_x,res_y,res_z,res_e,res_s,                                  &
   !$omp&         mz0_L,gl2_L,gl1_L,gr1_L,gr2_L,gpl_L,gpr_L,iden_L,                                                 &
   !$omp&         mz0_R,gl2_R,gl1_R,gr1_R,gr2_R,gpl_R,gpr_R,iden_R,                                                 &
   !$omp&         bp_k,bp_m1,bp_p1,dp_L,dp_R,dfmz_dn,dfmz_up,                                                       &
   !$omp&         rc,df_dn,df_up,drho_k,dmx_k,dmy_k,dmz_k,dre_k,dsc_k)
   do j = 1, nj
      do i = 1, ni
         do b = 1, blocks_number
            dz     = dxyz_gpu(b, 3)
            inv_dz = 1.0_R8P / dz
            th     = tau * inv_dz
            ut     = 0.0_R8P
            vt     = 0.0_R8P
            if (has_drag .and. has_drag_prof) then
               dxp    = x_cell_gpu(b, i) - x0
               dyp    = y_cell_gpu(b, j) - y0
               u_cheb = min(1.0_R8P, max(-1.0_R8P, 2.0_R8P * (dxp * dxp + dyp * dyp) * inv_rmax2 - 1.0_R8P))
               om_t   = planetary_clenshaw(u=u_cheb, c=com_drag)
               ut     = -om_t * dyp
               vt     =  om_t * dxp
            endif

            !$acc loop seq
            do it = 1, newton_iters
               ! Pass 1: stream vertical faces k = 1..nk to build (res_rho, res_mz, p_rhs, c2_k)
               rL  = u_gpu(b, i, j, 1, IQ_R)  ; mxL = u_gpu(b, i, j, 1, IQ_RU) ; myL = u_gpu(b, i, j, 1, IQ_RV)
               mzL = u_gpu(b, i, j, 1, IQ_RW) ; reL = u_gpu(b, i, j, 1, IQ_RE)
               irL = 1.0_R8P / rL
               uxL = mxL * irL ; uyL = myL * irL ; wzL = mzL * irL
               pL  = gm1 * (reL - 0.5_R8P * (mxL * mxL + myL * myL + mzL * mzL) * irL)
               hL  = (reL + pL) * irL
               cL     = sqrt(gamma * pL * irL)
               c_k(1) = cL

               fr_dn = 0.0_R8P ; fx_dn = 0.0_R8P ; fy_dn = 0.0_R8P ; fe_dn = 0.0_R8P
               fz_dn = pL - 0.5_R8P * g_z * rL * dz

               !$acc loop seq
               do k = 1, nk
                  if (k < nk) then
                     rR  = u_gpu(b, i, j, k + 1_I4P, IQ_R)  ; mxR = u_gpu(b, i, j, k + 1_I4P, IQ_RU)
                     myR = u_gpu(b, i, j, k + 1_I4P, IQ_RV) ; mzR = u_gpu(b, i, j, k + 1_I4P, IQ_RW)
                     reR = u_gpu(b, i, j, k + 1_I4P, IQ_RE)
                     irR = 1.0_R8P / rR
                     uxR = mxR * irR ; uyR = myR * irR ; wzR = mzR * irR
                     pR  = gm1 * (reR - 0.5_R8P * (mxR * mxR + myR * myR + mzR * mzR) * irR)
                     hR  = (reR + pR) * irR
                     cR  = sqrt(gamma * pR * irR)
                     c_k(k + 1_I4P) = cR
                     cf  = 0.5_R8P * (cL + cR)
                     dpeq = 0.5_R8P * g_z * dz * (rL + rR)
                     if (is_balanced) dpeq = dpeq + 0.5_R8P * (rL + rR) * dp_eq_gpu(b, i, j, k)
                     fr_up = 0.5_R8P * (mzL + mzR) - 0.5_R8P * alpha_ac * ((pR - pL) - dpeq) / cf
                     fx_up = 0.5_R8P * (uxL + uxR) * fr_up - 0.5_R8P * abs(fr_up) * (uxR - uxL)
                     fy_up = 0.5_R8P * (uyL + uyR) * fr_up - 0.5_R8P * abs(fr_up) * (uyR - uyL)
                     dmz   = -0.5_R8P * alpha_ac * cf * (mzR - mzL)
                     fz_up = 0.5_R8P * (wzL + wzR) * fr_up + 0.5_R8P * (pL + pR) + dmz
                     fe_up = 0.5_R8P * (hL + hR) * fr_up + 0.5_R8P * (wzL + wzR) * dmz
                  else
                     fr_up = 0.0_R8P ; fx_up = 0.0_R8P ; fy_up = 0.0_R8P ; fe_up = 0.0_R8P
                     fz_up = pL + 0.5_R8P * g_z * rL * dz
                  endif

                  sig_sp = 0.0_R8P
                  sig_dr = 0.0_R8P
                  if (has_sponge .or. has_drag) then
                     zc = z_cell_gpu(b, k)
                     if (has_sponge .and. zc > sponge_z_start) then
                        sig_sp = sponge_rate * sin(HALF_PI * min(1.0_R8P, (zc - sponge_z_start) * inv_sponge_thick))**2
                     endif
                     if (has_drag .and. zc < basal_z_end) then
                        sig_dr = drag_rate * cos(HALF_PI * max(0.0_R8P, (zc - z_min) * inv_basal_depth))**2
                     endif
                  endif
                  seq_k = 0.0_R8P
                  if (is_balanced) seq_k = s_eq_gpu(b, i, j, k)
                  teq_k = thermal_t_const
                  if (has_thermal .and. .not.(thermal_t_const > 0.0_R8P)) teq_k = t_eq_gpu(b, i, j, k)

                  ri_r = -(fr_up - fr_dn) * inv_dz
                  ri_x = -(fx_up - fx_dn) * inv_dz - sig_dr * (mxL - rL * ut)
                  ri_y = -(fy_up - fy_dn) * inv_dz - sig_dr * (myL - rL * vt)
                  ri_z = -(fz_up - fz_dn) * inv_dz + (g_z - seq_k) * rL - sig_sp * mzL
                  ri_e = -(fe_up - fe_dn) * inv_dz + 0.5_R8P * g_z * (fr_dn + fr_up) &
                       - sig_sp * (mzL * mzL) * irL                                  &
                       - sig_dr * (uxL * (mxL - rL * ut) + uyL * (myL - rL * vt))
                  if (has_thermal) ri_e = ri_e - thermal_rate * inv_gm1 * (pL - rL * R_gas * teq_k)

                  res_r = e_gpu(b, i, j, k, IQ_R)  + tau * ri_r - rL
                  res_x = e_gpu(b, i, j, k, IQ_RU) + tau * ri_x - mxL
                  res_y = e_gpu(b, i, j, k, IQ_RV) + tau * ri_y - myL
                  res_z = e_gpu(b, i, j, k, IQ_RW) + tau * ri_z - mzL
                  res_e = e_gpu(b, i, j, k, IQ_RE) + tau * ri_e - reL
                  if (k == 1_I4P) res_r1 = res_r
                  if (k == nk)    res_rn = res_r
                  df(k) = res_z + tau * g_z * res_r

                  u2 = uxL * uxL + uyL * uyL + wzL * wzL
                  p_rhs(k) = gm1 * (res_e - uxL * res_x - uyL * res_y - wzL * res_z + 0.5_R8P * u2 * res_r)
                  if (has_thermal) p_rhs(k) = (p_rhs(k) + tau * thermal_rate * R_gas * teq_k * res_r) * inv_rad

                  fr_dn = fr_up ; fx_dn = fx_up ; fy_dn = fy_up ; fz_dn = fz_up ; fe_dn = fe_up
                  rL = rR ; mxL = mxR ; myL = myR ; mzL = mzR ; reL = reR
                  irL = irR ; uxL = uxR ; uyL = uyR ; wzL = wzR ; pL = pR ; hL = hR ; cL = cR
               enddo

               ! Pass 2: assemble and solve in-place scalar pentadiagonal system on face flux increments df(1:mf)
               !$acc loop seq
               do k = 1, nk
                  sig_sp = 0.0_R8P
                  if (has_sponge) then
                     zc = z_cell_gpu(b, k)
                     if (zc > sponge_z_start) then
                        sig_sp = sponge_rate * sin(HALF_PI * min(1.0_R8P, (zc - sponge_z_start) * inv_sponge_thick))**2
                     endif
                  endif
                  iden_R = 1.0_R8P / (1.0_R8P + tau * sig_sp)
                  bp_k   = th * (c_k(k) * c_k(k)) * inv_rad
                  gpl_R  = bp_k + bg
                  gpr_R  = -bp_k + bg
                  gl2_R  = 0.0_R8P ; gl1_R = 0.0_R8P ; gr1_R = 0.0_R8P ; gr2_R = 0.0_R8P
                  mz0_R  = df(k)
                  if (k >= 2_I4P) gl1_R = gl1_R + tau * g_z * th
                  if (k <= mf)    gr1_R = gr1_R - tau * g_z * th
                  if (k <= mf) then
                     bp_p1 = th * (c_k(k + 1_I4P) * c_k(k + 1_I4P)) * inv_rad
                     mz0_R = mz0_R - 0.5_R8P * th * (p_rhs(k) + p_rhs(k + 1_I4P))
                     if (k >= 2_I4P) gl1_R = gl1_R - 0.5_R8P * th * gpl_R
                     gr1_R = gr1_R - 0.5_R8P * th * (gpr_R + bp_p1 + bg)
                     if (k + 1_I4P <= mf) gr2_R = gr2_R - 0.5_R8P * th * (-bp_p1 + bg)
                  else
                     mz0_R = mz0_R - th * (p_rhs(k) + 0.5_R8P * g_z * dz * res_rn)
                     gl1_R = gl1_R - th * (gpl_R + 0.5_R8P * g_z * dz * th)
                  endif
                  if (k >= 2_I4P) then
                     bp_m1 = th * (c_k(k - 1_I4P) * c_k(k - 1_I4P)) * inv_rad
                     mz0_R = mz0_R + 0.5_R8P * th * (p_rhs(k - 1_I4P) + p_rhs(k))
                     if (k >= 3_I4P) gl2_R = gl2_R + 0.5_R8P * th * (bp_m1 + bg)
                     gl1_R = gl1_R + 0.5_R8P * th * (-bp_m1 + bg + gpl_R)
                     if (k <= mf) gr1_R = gr1_R + 0.5_R8P * th * gpr_R
                  else
                     mz0_R = mz0_R + th * (p_rhs(1) - 0.5_R8P * g_z * dz * res_r1)
                     gr1_R = gr1_R + th * (gpr_R + 0.5_R8P * g_z * dz * th)
                  endif
                  mz0_R = mz0_R * iden_R
                  gl2_R = gl2_R * iden_R ; gl1_R = gl1_R * iden_R ; gr1_R = gr1_R * iden_R ; gr2_R = gr2_R * iden_R

                  if (k >= 2_I4P) then
                     f    = k - 1_I4P
                     cf   = 0.5_R8P * (c_k(f) + c_k(k))
                     rc   = 0.5_R8P * alpha_ac / cf
                     a2_f = 0.0_R8P ; a1_f = 0.0_R8P ; c1_f = 0.0_R8P ; c2_f = 0.0_R8P
                     df_f = 0.5_R8P * (mz0_L + mz0_R) - rc * (p_rhs(k) - p_rhs(f))
                     if (f >= 3_I4P) a2_f = -0.5_R8P * gl2_L
                     if (f >= 2_I4P) a1_f = -0.5_R8P * gl1_L - 0.5_R8P * gl2_R - rc * gpl_L
                     d0_f = 1.0_R8P - 0.5_R8P * gr1_L - 0.5_R8P * gl1_R + rc * (gpl_R - gpr_L) &
                          + alpha_ac * cf * th * 0.5_R8P * (iden_L + iden_R)
                     if (f + 1_I4P <= mf) c1_f = -0.5_R8P * gr2_L - 0.5_R8P * gr1_R + rc * gpr_R
                     if (f + 2_I4P <= mf) c2_f = -0.5_R8P * gr2_R
                     if (f >= 3_I4P) then
                        d0_f = d0_f - a2_f * c2(f - 2_I4P)
                        a1_f = a1_f - a2_f * c1(f - 2_I4P)
                        df_f = df_f - a2_f * df(f - 2_I4P)
                     endif
                     if (f >= 2_I4P) then
                        d0_f = d0_f - a1_f * c1(f - 1_I4P)
                        if (f < mf) c1_f = c1_f - a1_f * c2(f - 1_I4P)
                        df_f = df_f - a1_f * df(f - 1_I4P)
                     endif
                     inv_d0 = 1.0_R8P / d0_f
                     c1(f)  = c1_f * inv_d0
                     c2(f)  = c2_f * inv_d0
                     df(f)  = df_f * inv_d0
                  endif
                  mz0_L = mz0_R ; gl2_L = gl2_R ; gl1_L = gl1_R ; gr1_L = gr1_R ; gr2_L = gr2_R
                  gpl_L = gpl_R ; gpr_L = gpr_R ; iden_L = iden_R
               enddo

               if (mf >= 2_I4P) df(mf - 1_I4P) = df(mf - 1_I4P) - c1(mf - 1_I4P) * df(mf)
               !$acc loop seq
               do f = mf - 2_I4P, 1, -1
                  df(f) = df(f) - c1(f) * df(f + 1_I4P) - c2(f) * df(f + 2_I4P)
               enddo

               ! Pass 3: stream pre-update state k = 1..nk and update u_gpu(b, i, j, k, :) in place
               rL  = u_gpu(b, i, j, 1, IQ_R)  ; mxL = u_gpu(b, i, j, 1, IQ_RU) ; myL = u_gpu(b, i, j, 1, IQ_RV)
               mzL = u_gpu(b, i, j, 1, IQ_RW) ; reL = u_gpu(b, i, j, 1, IQ_RE)
               irL = 1.0_R8P / rL
               uxL = mxL * irL ; uyL = myL * irL ; wzL = mzL * irL
               pL  = gm1 * (reL - 0.5_R8P * (mxL * mxL + myL * myL + mzL * mzL) * irL)
               hL  = (reL + pL) * irL
               cL  = c_k(1)
               !$acc loop seq
               do m = 1, nscalars
                  scL(m)    = u_gpu(b, i, j, 1, iq_scalar1 + m - 1_I4P) * irL
                  fs_dn(m)  = 0.0_R8P
                  scf_dn(m) = 0.0_R8P
               enddo
               fr_dn = 0.0_R8P ; fx_dn = 0.0_R8P ; fy_dn = 0.0_R8P ; fe_dn = 0.0_R8P
               fz_dn = pL - 0.5_R8P * g_z * rL * dz
               uxf_dn = 0.0_R8P ; uyf_dn = 0.0_R8P ; hf_dn = 0.0_R8P
               bp_k    = th * (c_k(1) * c_k(1)) * inv_rad
               dp_L    = p_rhs(1) + (-bp_k + bg) * df(1)
               dfmz_dn = dp_L - 0.5_R8P * g_z * dz * (res_r1 - th * df(1))

               !$acc loop seq
               do k = 1, nk
                  if (k < nk) then
                     rR  = u_gpu(b, i, j, k + 1_I4P, IQ_R)  ; mxR = u_gpu(b, i, j, k + 1_I4P, IQ_RU)
                     myR = u_gpu(b, i, j, k + 1_I4P, IQ_RV) ; mzR = u_gpu(b, i, j, k + 1_I4P, IQ_RW)
                     reR = u_gpu(b, i, j, k + 1_I4P, IQ_RE)
                     irR = 1.0_R8P / rR
                     uxR = mxR * irR ; uyR = myR * irR ; wzR = mzR * irR
                     pR  = gm1 * (reR - 0.5_R8P * (mxR * mxR + myR * myR + mzR * mzR) * irR)
                     hR  = (reR + pR) * irR
                     cR  = c_k(k + 1_I4P)
                     cf  = 0.5_R8P * (cL + cR)
                     dpeq = 0.5_R8P * g_z * dz * (rL + rR)
                     if (is_balanced) dpeq = dpeq + 0.5_R8P * (rL + rR) * dp_eq_gpu(b, i, j, k)
                     fr_up  = 0.5_R8P * (mzL + mzR) - 0.5_R8P * alpha_ac * ((pR - pL) - dpeq) / cf
                     uxf_up = 0.5_R8P * (uxL + uxR)
                     uyf_up = 0.5_R8P * (uyL + uyR)
                     hf_up  = 0.5_R8P * (hL + hR)
                     fx_up  = uxf_up * fr_up - 0.5_R8P * abs(fr_up) * (uxR - uxL)
                     fy_up  = uyf_up * fr_up - 0.5_R8P * abs(fr_up) * (uyR - uyL)
                     dmz    = -0.5_R8P * alpha_ac * cf * (mzR - mzL)
                     fz_up  = 0.5_R8P * (wzL + wzR) * fr_up + 0.5_R8P * (pL + pR) + dmz
                     fe_up  = hf_up * fr_up + 0.5_R8P * (wzL + wzR) * dmz
                     !$acc loop seq
                     do m = 1, nscalars
                        scR(m)    = u_gpu(b, i, j, k + 1_I4P, iq_scalar1 + m - 1_I4P) * irR
                        scf_up(m) = 0.5_R8P * (scL(m) + scR(m))
                        fs_up(m)  = scf_up(m) * fr_up - 0.5_R8P * abs(fr_up) * (scR(m) - scL(m))
                     enddo
                  else
                     fr_up = 0.0_R8P ; fx_up = 0.0_R8P ; fy_up = 0.0_R8P ; fe_up = 0.0_R8P
                     fz_up = pL + 0.5_R8P * g_z * rL * dz
                     uxf_up = 0.0_R8P ; uyf_up = 0.0_R8P ; hf_up = 0.0_R8P
                     !$acc loop seq
                     do m = 1, nscalars
                        scf_up(m) = 0.0_R8P
                        fs_up(m)  = 0.0_R8P
                     enddo
                  endif

                  sig_sp = 0.0_R8P
                  sig_dr = 0.0_R8P
                  if (has_sponge .or. has_drag) then
                     zc = z_cell_gpu(b, k)
                     if (has_sponge .and. zc > sponge_z_start) then
                        sig_sp = sponge_rate * sin(HALF_PI * min(1.0_R8P, (zc - sponge_z_start) * inv_sponge_thick))**2
                     endif
                     if (has_drag .and. zc < basal_z_end) then
                        sig_dr = drag_rate * cos(HALF_PI * max(0.0_R8P, (zc - z_min) * inv_basal_depth))**2
                     endif
                  endif
                  seq_k = 0.0_R8P
                  if (is_balanced) seq_k = s_eq_gpu(b, i, j, k)
                  teq_k = thermal_t_const
                  if (has_thermal .and. .not.(thermal_t_const > 0.0_R8P)) teq_k = t_eq_gpu(b, i, j, k)

                  ri_r  = -(fr_up - fr_dn) * inv_dz
                  ri_x  = -(fx_up - fx_dn) * inv_dz - sig_dr * (mxL - rL * ut)
                  ri_y  = -(fy_up - fy_dn) * inv_dz - sig_dr * (myL - rL * vt)
                  ri_z  = -(fz_up - fz_dn) * inv_dz + (g_z - seq_k) * rL - sig_sp * mzL
                  ri_e  = -(fe_up - fe_dn) * inv_dz + 0.5_R8P * g_z * (fr_dn + fr_up) &
                        - sig_sp * (mzL * mzL) * irL                                  &
                        - sig_dr * (uxL * (mxL - rL * ut) + uyL * (myL - rL * vt))
                  if (has_thermal) ri_e = ri_e - thermal_rate * inv_gm1 * (pL - rL * R_gas * teq_k)
                  res_r = e_gpu(b, i, j, k, IQ_R)  + tau * ri_r - rL
                  res_x = e_gpu(b, i, j, k, IQ_RU) + tau * ri_x - mxL
                  res_y = e_gpu(b, i, j, k, IQ_RV) + tau * ri_y - myL
                  res_z = e_gpu(b, i, j, k, IQ_RW) + tau * ri_z - mzL
                  res_e = e_gpu(b, i, j, k, IQ_RE) + tau * ri_e - reL

                  df_dn = 0.0_R8P ; if (k >= 2_I4P) df_dn = df(k - 1_I4P)
                  df_up = 0.0_R8P ; if (k <= mf)    df_up = df(k)
                  if (k < nk) then
                     bp_p1   = th * (c_k(k + 1_I4P) * c_k(k + 1_I4P)) * inv_rad
                     dp_R    = p_rhs(k + 1_I4P) + (bp_p1 + bg) * df(k)
                     if (k + 1_I4P <= mf) dp_R = dp_R + (-bp_p1 + bg) * df(k + 1_I4P)
                     dfmz_up = 0.5_R8P * (dp_L + dp_R)
                  else
                     dp_R    = 0.0_R8P
                     dfmz_up = dp_L + 0.5_R8P * g_z * dz * (res_rn + th * df(mf))
                  endif

                  drho_k = res_r - th * (df_up - df_dn)
                  dmz_k  = (res_z + tau * g_z * drho_k - th * (dfmz_up - dfmz_dn)) / (1.0_R8P + tau * sig_sp)

                  dmx_k = (res_x - th * (uxf_up * df_up - uxf_dn * df_dn)) / (1.0_R8P + tau * sig_dr)
                  dmy_k = (res_y - th * (uyf_up * df_up - uyf_dn * df_dn)) / (1.0_R8P + tau * sig_dr)
                  dre_k = res_e - th * (hf_up * df_up - hf_dn * df_dn) + 0.5_R8P * tau * g_z * (df_dn + df_up)
                  if (has_thermal) then
                     u2    = uxL * uxL + uyL * uyL + wzL * wzL
                     dre_k = dre_k - tau * thermal_rate * inv_rad * inv_gm1 * (                             &
                             gm1 * (dre_k - uxL * dmx_k - uyL * dmy_k - wzL * dmz_k + 0.5_R8P * u2 * drho_k) &
                             - R_gas * teq_k * drho_k)
                  endif

                  u_gpu(b, i, j, k, IQ_R)  = rL  + drho_k
                  u_gpu(b, i, j, k, IQ_RU) = mxL + dmx_k
                  u_gpu(b, i, j, k, IQ_RV) = myL + dmy_k
                  u_gpu(b, i, j, k, IQ_RW) = mzL + dmz_k
                  u_gpu(b, i, j, k, IQ_RE) = reL + dre_k
                  !$acc loop seq
                  do m = 1, nscalars
                     iv    = iq_scalar1 + m - 1_I4P
                     res_s = e_gpu(b, i, j, k, iv) - tau * (fs_up(m) - fs_dn(m)) * inv_dz - u_gpu(b, i, j, k, iv)
                     dsc_k = res_s - th * (scf_up(m) * df_up - scf_dn(m) * df_dn)
                     u_gpu(b, i, j, k, iv) = u_gpu(b, i, j, k, iv) + dsc_k
                     fs_dn(m)  = fs_up(m)
                     scf_dn(m) = scf_up(m)
                     scL(m)    = scR(m)
                  enddo

                  fr_dn = fr_up ; fx_dn = fx_up ; fy_dn = fy_up ; fz_dn = fz_up ; fe_dn = fe_up
                  uxf_dn = uxf_up ; uyf_dn = uyf_up ; hf_dn = hf_up
                  dfmz_dn = dfmz_up ; dp_L = dp_R
                  rL = rR ; mxL = mxR ; myL = myR ; mzL = mzR ; reL = reR
                  irL = irR ; uxL = uxR ; uyL = uyR ; wzL = wzR ; pL = pR ; hL = hR ; cL = cR
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine hevi_solve_columns_dev

endmodule adam_flume_fnl_hevi_kernels
