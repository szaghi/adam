!< ADAM, FLUME FNL (OpenACC/OpenMP target) kernels for in-situ polar FFT, Ertel PV, Lorenz budget, and storm heating (#186, 4.1).

#include "fundal.H"

module adam_flume_fnl_polar_diag_kernels
!< ADAM, FLUME FNL (OpenACC/OpenMP target) kernels for in-situ polar FFT, Ertel PV, Lorenz budget, and storm heating (#186, 4.1).
!<
!< Device twin of `adam_flume_cpu_polar_diag_kernels` on `LAYOUT_V_LAST` (`q_gpu(b, i, j, k, v)`): atomic-free,
!< race-free, zero temporary device allocations, zero configuration `select case` inside device code, and zero device
!< heap calls.

use :: adam_flume_parameters,        only : IQ_R, IQ_RU, IQ_RV, IQ_RW, IQ_RE
use :: adam_flume_planetary_library, only : PLANETARY_NCOEF, planetary_metric_point
use :: adam_flume_polar_diag_object, only : lagrange_weights_1d, POLAR_NEDDY, POLAR_NFLD, POLAR_NSAMP, &
                                            POLAR_NZM, POLAR_STENCIL_MAX
use :: penf,                         only : I4P, R8P

implicit none
private
public :: polar_diag_sample_rings_dev
public :: polar_diag_dft_dev
public :: polar_diag_eddy_dev
public :: add_hevi_storm_heating_dev

contains
   subroutine polar_diag_sample_rings_dev(ni, nj, nk, ngc, n_theta, nr_bins, nz_bins, is_2d, is_rsw, is_conformal,    &
                                          hemisphere_sign, gamma, R_gas, p_ref, x0, y0, inv_rmax2, two_omega_sgn,     &
                                          cm, cdm, cs, dxyz_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, ring_blk_gpu,    &
                                          x_pt_gpu, y_pt_gpu, ct_pt_gpu, st_pt_gpu, z_lev_gpu, q_gpu, ring_q_gpu)
   !< Interpolate `(rho, u_r, u_east, w, p_or_H, theta, PV)` directly from `q_gpu` onto owned polar ring points
   !< `(itheta, ir, ik)` on the device without transferring 3-D fields to the host.
   integer(I4P), intent(in)  :: ni, nj, nk, ngc, n_theta, nr_bins, nz_bins
   logical,      intent(in)  :: is_2d, is_rsw, is_conformal
   real(R8P),    intent(in)  :: hemisphere_sign, gamma, R_gas, p_ref, x0, y0, inv_rmax2, two_omega_sgn
   real(R8P),    intent(in)  :: cm(PLANETARY_NCOEF), cdm(PLANETARY_NCOEF), cs(PLANETARY_NCOEF)
   real(R8P),    intent(in)  :: dxyz_gpu(1:,1:), x_cell_gpu(1:,1-ngc:), y_cell_gpu(1:,1-ngc:), z_cell_gpu(1:,1-ngc:)
   integer(I4P), intent(in)  :: ring_blk_gpu(1:,1:,1:)
   real(R8P),    intent(in)  :: x_pt_gpu(1:,1:), y_pt_gpu(1:,1:), ct_pt_gpu(1:), st_pt_gpu(1:), z_lev_gpu(1:)
   real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(out) :: ring_q_gpu(1:,1:,1:,1:)
   integer(I4P)              :: npxy, npz, half_xy, ik, ir, itheta, b, i_st, j_st, k_st, ia, jb, kc, ii, jj, kk, iv
   real(R8P)                 :: gm1, r_over_cp, xp, yp, zp, dx, dy, dz, sx, sy, sz, xi_x, xi_y, xi_z
   real(R8P)                 :: wx(POLAR_STENCIL_MAX), dwx(POLAR_STENCIL_MAX)
   real(R8P)                 :: wy(POLAR_STENCIL_MAX), dwy(POLAR_STENCIL_MAX)
   real(R8P)                 :: wz(POLAR_STENCIL_MAX), dwz(POLAR_STENCIL_MAX)
   real(R8P)                 :: w_xy, dwx_xy, dwy_xy, w_xyz, dwx_xyz, dwy_xyz, dwz_xyz
   real(R8P)                 :: rc, ir_c, uc, vc, wc, pc, th_c
   real(R8P)                 :: rho_p, u_p, v_p, w_p, p_p, th_p
   real(R8P)                 :: ux_p, uy_p, uz_p, vx_p, vy_p, vz_p, wx_p, wy_p, thx_p, thy_p, thz_p
   real(R8P)                 :: m_map, mx, my, f_cor, ct, st, ur_p, ul_p, zeta_x, zeta_y, zeta_z, pv_p

   npxy      = min(2_I4P * ngc, POLAR_STENCIL_MAX)
   half_xy   = npxy / 2_I4P - 1_I4P
   npz       = merge(1_I4P, min(nk, 5_I4P), is_2d)
   gm1       = max(gamma - 1.0_R8P, 1.0e-30_R8P)
   r_over_cp = merge(0.0_R8P, gm1 / max(gamma, 1.0e-30_R8P), is_rsw)

   !$acc parallel loop independent gang vector collapse(3)                                                          &
   !$acc& DEVICEVAR(dxyz_gpu,x_cell_gpu,y_cell_gpu,z_cell_gpu,ring_blk_gpu,x_pt_gpu,y_pt_gpu,ct_pt_gpu,st_pt_gpu)   &
   !$acc& DEVICEVAR(z_lev_gpu,q_gpu,ring_q_gpu)                                                                     &
   !$acc& firstprivate(ni,nj,nk,n_theta,nr_bins,nz_bins,npxy,npz,half_xy,is_2d,is_rsw,is_conformal,                 &
   !$acc&              hemisphere_sign,gm1,r_over_cp,R_gas,p_ref,x0,y0,inv_rmax2,two_omega_sgn,cm,cdm,cs)           &
   !$acc& private(b,xp,yp,zp,dx,dy,dz,sx,sy,sz,i_st,j_st,k_st,xi_x,xi_y,xi_z,wx,dwx,wy,dwy,wz,dwz,                  &
   !$acc&         ia,jb,kc,ii,jj,kk,iv,w_xy,dwx_xy,dwy_xy,w_xyz,dwx_xyz,dwy_xyz,dwz_xyz,                            &
   !$acc&         rc,ir_c,uc,vc,wc,pc,th_c,rho_p,u_p,v_p,w_p,p_p,th_p,                                              &
   !$acc&         ux_p,uy_p,uz_p,vx_p,vy_p,vz_p,wx_p,wy_p,thx_p,thy_p,thz_p,                                        &
   !$acc&         m_map,mx,my,f_cor,ct,st,ur_p,ul_p,zeta_x,zeta_y,zeta_z,pv_p)
   !$omp OMPLOOP collapse(3)                                                                                        &
   !$omp& DEVICEPTR(dxyz_gpu,x_cell_gpu,y_cell_gpu,z_cell_gpu,ring_blk_gpu,x_pt_gpu,y_pt_gpu,ct_pt_gpu,st_pt_gpu)   &
   !$omp& DEVICEPTR(z_lev_gpu,q_gpu,ring_q_gpu)                                                                     &
   !$omp& map(to:cm,cdm,cs)                                                                                         &
   !$omp& firstprivate(ni,nj,nk,n_theta,nr_bins,nz_bins,npxy,npz,half_xy,is_2d,is_rsw,is_conformal,                 &
   !$omp&              hemisphere_sign,gm1,r_over_cp,R_gas,p_ref,x0,y0,inv_rmax2,two_omega_sgn)                     &
   !$omp& private(b,xp,yp,zp,dx,dy,dz,sx,sy,sz,i_st,j_st,k_st,xi_x,xi_y,xi_z,wx,dwx,wy,dwy,wz,dwz,                  &
   !$omp&         ia,jb,kc,ii,jj,kk,iv,w_xy,dwx_xy,dwy_xy,w_xyz,dwx_xyz,dwy_xyz,dwz_xyz,                            &
   !$omp&         rc,ir_c,uc,vc,wc,pc,th_c,rho_p,u_p,v_p,w_p,p_p,th_p,                                              &
   !$omp&         ux_p,uy_p,uz_p,vx_p,vy_p,vz_p,wx_p,wy_p,thx_p,thy_p,thz_p,                                        &
   !$omp&         m_map,mx,my,f_cor,ct,st,ur_p,ul_p,zeta_x,zeta_y,zeta_z,pv_p)
   do ik = 1, nz_bins
      do ir = 1, nr_bins
         do itheta = 1, n_theta
            b = ring_blk_gpu(itheta, ir, ik)
            if (b <= 0_I4P) then
               !$acc loop seq
               do iv = 1, POLAR_NSAMP
                  ring_q_gpu(iv, itheta, ir, ik) = 0.0_R8P
               enddo
            else
               xp = x_pt_gpu(itheta, ir)
               yp = y_pt_gpu(itheta, ir)
               zp = z_lev_gpu(ik)
               dx = dxyz_gpu(b, 1)
               dy = dxyz_gpu(b, 2)
               dz = dxyz_gpu(b, 3)

               sx   = min(real(ni, R8P) + 0.5_R8P - 1.0e-13_R8P, max(0.5_R8P, (xp - x_cell_gpu(b, 1)) / dx + 1.0_R8P))
               sy   = min(real(nj, R8P) + 0.5_R8P - 1.0e-13_R8P, max(0.5_R8P, (yp - y_cell_gpu(b, 1)) / dy + 1.0_R8P))
               i_st = int(floor(sx), I4P) - half_xy
               j_st = int(floor(sy), I4P) - half_xy
               xi_x = sx - real(i_st, R8P)
               xi_y = sy - real(j_st, R8P)
               call lagrange_weights_1d(npts=npxy, xi=xi_x, w=wx, dw=dwx)
               call lagrange_weights_1d(npts=npxy, xi=xi_y, w=wy, dw=dwy)
               !$acc loop seq
               do ia = 1, npxy
                  dwx(ia) = dwx(ia) / dx
                  dwy(ia) = dwy(ia) / dy
               enddo

               if (is_2d) then
                  k_st   = 1_I4P
                  wz(1)  = 1.0_R8P
                  dwz(1) = 0.0_R8P
               else
                  sz   = min(real(nk, R8P) + 0.5_R8P, max(0.5_R8P, (zp - z_cell_gpu(b, 1)) / dz + 1.0_R8P))
                  k_st = min(max(1_I4P, nint(sz, I4P) - npz / 2_I4P), nk - npz + 1_I4P)
                  xi_z = sz - real(k_st, R8P)
                  call lagrange_weights_1d(npts=npz, xi=xi_z, w=wz, dw=dwz)
                  !$acc loop seq
                  do kc = 1, npz
                     dwz(kc) = dwz(kc) / dz
                  enddo
               endif

               rho_p = 0.0_R8P ; u_p   = 0.0_R8P ; v_p   = 0.0_R8P ; w_p   = 0.0_R8P
               p_p   = 0.0_R8P ; th_p  = 0.0_R8P
               ux_p  = 0.0_R8P ; uy_p  = 0.0_R8P ; uz_p  = 0.0_R8P
               vx_p  = 0.0_R8P ; vy_p  = 0.0_R8P ; vz_p  = 0.0_R8P
               wx_p  = 0.0_R8P ; wy_p  = 0.0_R8P
               thx_p = 0.0_R8P ; thy_p = 0.0_R8P ; thz_p = 0.0_R8P

               !$acc loop seq
               do kc = 1, npz
                  kk = k_st + kc - 1_I4P
                  !$acc loop seq
                  do jb = 1, npxy
                     jj = j_st + jb - 1_I4P
                     !$acc loop seq
                     do ia = 1, npxy
                        ii      = i_st + ia - 1_I4P
                        w_xy    = wx(ia)  * wy(jb)
                        dwx_xy  = dwx(ia) * wy(jb)
                        dwy_xy  = wx(ia)  * dwy(jb)
                        w_xyz   = w_xy   * wz(kc)
                        dwx_xyz = dwx_xy * wz(kc)
                        dwy_xyz = dwy_xy * wz(kc)
                        dwz_xyz = w_xy   * dwz(kc)

                        rc   = q_gpu(b, ii, jj, kk, IQ_R)
                        ir_c = 1.0_R8P / rc
                        uc   = q_gpu(b, ii, jj, kk, IQ_RU) * ir_c
                        vc   = q_gpu(b, ii, jj, kk, IQ_RV) * ir_c
                        wc   = q_gpu(b, ii, jj, kk, IQ_RW) * ir_c
                        if (is_rsw) then
                           pc   = rc
                           th_c = 1.0_R8P
                        else
                           pc   = gm1 * (q_gpu(b, ii, jj, kk, IQ_RE) - 0.5_R8P * rc * (uc * uc + vc * vc + wc * wc))
                           pc   = max(pc, 1.0e-30_R8P)
                           th_c = (pc * ir_c / R_gas) * ((p_ref / pc)**r_over_cp)
                        endif

                        rho_p = rho_p + w_xyz   * rc
                        u_p   = u_p   + w_xyz   * uc
                        v_p   = v_p   + w_xyz   * vc
                        w_p   = w_p   + w_xyz   * wc
                        p_p   = p_p   + w_xyz   * pc
                        th_p  = th_p  + w_xyz   * th_c
                        ux_p  = ux_p  + dwx_xyz * uc
                        uy_p  = uy_p  + dwy_xyz * uc
                        uz_p  = uz_p  + dwz_xyz * uc
                        vx_p  = vx_p  + dwx_xyz * vc
                        vy_p  = vy_p  + dwy_xyz * vc
                        vz_p  = vz_p  + dwz_xyz * vc
                        wx_p  = wx_p  + dwx_xyz * wc
                        wy_p  = wy_p  + dwy_xyz * wc
                        thx_p = thx_p + dwx_xyz * th_c
                        thy_p = thy_p + dwy_xyz * th_c
                        thz_p = thz_p + dwz_xyz * th_c
                     enddo
                  enddo
               enddo

               call planetary_metric_point(x=xp, y=yp, x0=x0, y0=y0, inv_rmax2=inv_rmax2,                  &
                                           two_omega_sgn=two_omega_sgn, is_conformal=is_conformal, cm=cm,  &
                                           cdm=cdm, cs=cs, m_map=m_map, mx=mx, my=my, f_cor=f_cor)
               ct     = ct_pt_gpu(itheta)
               st     = st_pt_gpu(itheta)
               ur_p   = u_p * ct + v_p * st
               ul_p   = hemisphere_sign * (-u_p * st + v_p * ct)
               zeta_z = f_cor + m_map * (vx_p - uy_p) - v_p * mx + u_p * my
               if (is_rsw) then
                  pv_p = zeta_z / max(rho_p, 1.0e-30_R8P)
               else
                  zeta_x = m_map * wy_p - vz_p
                  zeta_y = uz_p - m_map * wx_p
                  pv_p   = (zeta_x * (m_map * thx_p) + zeta_y * (m_map * thy_p) + zeta_z * thz_p) / &
                           max(rho_p, 1.0e-30_R8P)
               endif

               ring_q_gpu(1, itheta, ir, ik) = rho_p
               ring_q_gpu(2, itheta, ir, ik) = ur_p
               ring_q_gpu(3, itheta, ir, ik) = ul_p
               ring_q_gpu(4, itheta, ir, ik) = w_p
               ring_q_gpu(5, itheta, ir, ik) = p_p
               ring_q_gpu(6, itheta, ir, ik) = th_p
               ring_q_gpu(7, itheta, ir, ik) = pv_p
            endif
         enddo
      enddo
   enddo
   endsubroutine polar_diag_sample_rings_dev

   subroutine polar_diag_dft_dev(n_theta, nr_bins, nz_bins, m_max, cos_tab_gpu, sin_tab_gpu, ring_q_gpu, &
                                 spec_gpu, zmean_gpu)
   !< Device-side azimuthal DFT (`m = 0..m_max`) and partial zonal-mean accumulation across `itheta = 1..n_theta`.
   integer(I4P), intent(in)  :: n_theta, nr_bins, nz_bins, m_max
   real(R8P),    intent(in)  :: cos_tab_gpu(1:,0:), sin_tab_gpu(1:,0:)
   real(R8P),    intent(in)  :: ring_q_gpu(1:,1:,1:,1:)
   real(R8P),    intent(out) :: spec_gpu(1:,1:,0:,1:,1:)
   real(R8P),    intent(out) :: zmean_gpu(1:,1:,1:)
   real(R8P)                 :: inv_nt, fac_m, cm_val, sm_val, c_acc(POLAR_NFLD), s_acc(POLAR_NFLD)
   real(R8P)                 :: zm1, zm2, zm3, zm4, zm5, zm6, rho_v, ur_v, ul_v, w_v, p_v, pv_v
   integer(I4P)              :: ik, ir, m, itheta, iv

   inv_nt = 1.0_R8P / real(n_theta, R8P)
   !$acc parallel loop independent gang vector collapse(3)                                                    &
   !$acc& DEVICEVAR(cos_tab_gpu,sin_tab_gpu,ring_q_gpu,spec_gpu,zmean_gpu)                                    &
   !$acc& firstprivate(n_theta,nr_bins,nz_bins,m_max,inv_nt)                                                  &
   !$acc& private(itheta,iv,fac_m,cm_val,sm_val,c_acc,s_acc,zm1,zm2,zm3,zm4,zm5,zm6,rho_v,ur_v,ul_v,w_v,p_v,pv_v)
   !$omp OMPLOOP collapse(3)                                                                                  &
   !$omp& DEVICEPTR(cos_tab_gpu,sin_tab_gpu,ring_q_gpu,spec_gpu,zmean_gpu)                                    &
   !$omp& firstprivate(n_theta,nr_bins,nz_bins,m_max,inv_nt)                                                  &
   !$omp& private(itheta,iv,fac_m,cm_val,sm_val,c_acc,s_acc,zm1,zm2,zm3,zm4,zm5,zm6,rho_v,ur_v,ul_v,w_v,p_v,pv_v)
   do ik = 1, nz_bins
      do ir = 1, nr_bins
         do m = 0, m_max
            fac_m = merge(inv_nt, 2.0_R8P * inv_nt, m == 0_I4P)
            !$acc loop seq
            do iv = 1, POLAR_NFLD
               c_acc(iv) = 0.0_R8P
               s_acc(iv) = 0.0_R8P
            enddo
            zm1 = 0.0_R8P ; zm2 = 0.0_R8P ; zm3 = 0.0_R8P
            zm4 = 0.0_R8P ; zm5 = 0.0_R8P ; zm6 = 0.0_R8P
            !$acc loop seq
            do itheta = 1, n_theta
               cm_val = cos_tab_gpu(itheta, m)
               sm_val = sin_tab_gpu(itheta, m)
               rho_v  = ring_q_gpu(1, itheta, ir, ik)
               ur_v   = ring_q_gpu(2, itheta, ir, ik)
               ul_v   = ring_q_gpu(3, itheta, ir, ik)
               w_v    = ring_q_gpu(4, itheta, ir, ik)
               p_v    = ring_q_gpu(5, itheta, ir, ik)
               pv_v   = ring_q_gpu(7, itheta, ir, ik)

               c_acc(1) = c_acc(1) + ur_v * cm_val ; s_acc(1) = s_acc(1) + ur_v * sm_val
               c_acc(2) = c_acc(2) + ul_v * cm_val ; s_acc(2) = s_acc(2) + ul_v * sm_val
               c_acc(3) = c_acc(3) + p_v  * cm_val ; s_acc(3) = s_acc(3) + p_v  * sm_val
               c_acc(4) = c_acc(4) + pv_v * cm_val ; s_acc(4) = s_acc(4) + pv_v * sm_val

               if (m == 0_I4P) then
                  zm1 = zm1 + rho_v
                  zm2 = zm2 + rho_v * ur_v
                  zm3 = zm3 + rho_v * ul_v
                  zm4 = zm4 + rho_v * w_v
                  zm5 = zm5 + p_v
                  zm6 = zm6 + w_v
               endif
            enddo
            !$acc loop seq
            do iv = 1, POLAR_NFLD
               spec_gpu(1, iv, m, ir, ik) = fac_m * c_acc(iv)
               spec_gpu(2, iv, m, ir, ik) = fac_m * s_acc(iv)
            enddo
            if (m == 0_I4P) then
               zmean_gpu(1, ir, ik) = inv_nt * zm1
               zmean_gpu(2, ir, ik) = inv_nt * zm2
               zmean_gpu(3, ir, ik) = inv_nt * zm3
               zmean_gpu(4, ir, ik) = inv_nt * zm4
               zmean_gpu(5, ir, ik) = inv_nt * zm5
               zmean_gpu(6, ir, ik) = inv_nt * zm6
            endif
         enddo
      enddo
   enddo
   endsubroutine polar_diag_dft_dev

   subroutine polar_diag_eddy_dev(n_theta, nr_bins, nz_bins, ring_blk_gpu, ring_q_gpu, zmean_gpu, eddy_gpu)
   !< Device-side accumulation of second-order eddy covariance moments around each `(ir, ik)` ring.
   integer(I4P), intent(in)  :: n_theta, nr_bins, nz_bins
   integer(I4P), intent(in)  :: ring_blk_gpu(1:,1:,1:)
   real(R8P),    intent(in)  :: ring_q_gpu(1:,1:,1:,1:)
   real(R8P),    intent(in)  :: zmean_gpu(1:,1:,1:)
   real(R8P),    intent(out) :: eddy_gpu(1:,1:,1:)
   real(R8P)                 :: inv_nt, rho_m, ur_m, ul_m, wf_m, p_m, wr_m
   real(R8P)                 :: rho_v, ur_p, ul_p, wf_p, wr_p, rho_p, p_p
   real(R8P)                 :: e1, e2, e3, e4, e5, e6, e7
   integer(I4P)              :: ik, ir, itheta

   inv_nt = 1.0_R8P / real(n_theta, R8P)
   !$acc parallel loop independent gang vector collapse(2)                                              &
   !$acc& DEVICEVAR(ring_blk_gpu,ring_q_gpu,zmean_gpu,eddy_gpu)                                         &
   !$acc& firstprivate(n_theta,nr_bins,nz_bins,inv_nt)                                                  &
   !$acc& private(itheta,rho_m,ur_m,ul_m,wf_m,p_m,wr_m,rho_v,ur_p,ul_p,wf_p,wr_p,rho_p,p_p,e1,e2,e3,e4,e5,e6,e7)
   !$omp OMPLOOP collapse(2)                                                                            &
   !$omp& DEVICEPTR(ring_blk_gpu,ring_q_gpu,zmean_gpu,eddy_gpu)                                         &
   !$omp& firstprivate(n_theta,nr_bins,nz_bins,inv_nt)                                                  &
   !$omp& private(itheta,rho_m,ur_m,ul_m,wf_m,p_m,wr_m,rho_v,ur_p,ul_p,wf_p,wr_p,rho_p,p_p,e1,e2,e3,e4,e5,e6,e7)
   do ik = 1, nz_bins
      do ir = 1, nr_bins
         rho_m = zmean_gpu(1, ir, ik)
         ur_m  = zmean_gpu(2, ir, ik)
         ul_m  = zmean_gpu(3, ir, ik)
         wf_m  = zmean_gpu(4, ir, ik)
         p_m   = zmean_gpu(5, ir, ik)
         wr_m  = zmean_gpu(6, ir, ik)
         e1 = 0.0_R8P ; e2 = 0.0_R8P ; e3 = 0.0_R8P ; e4 = 0.0_R8P
         e5 = 0.0_R8P ; e6 = 0.0_R8P ; e7 = 0.0_R8P
         !$acc loop seq
         do itheta = 1, n_theta
            if (ring_blk_gpu(itheta, ir, ik) > 0_I4P) then
               rho_v = ring_q_gpu(1, itheta, ir, ik)
               ur_p  = ring_q_gpu(2, itheta, ir, ik) - ur_m
               ul_p  = ring_q_gpu(3, itheta, ir, ik) - ul_m
               wf_p  = ring_q_gpu(4, itheta, ir, ik) - wf_m
               wr_p  = ring_q_gpu(4, itheta, ir, ik) - wr_m
               rho_p = rho_v - rho_m
               p_p   = ring_q_gpu(5, itheta, ir, ik) - p_m

               e1 = e1 + rho_v * (ur_p * ur_p + ul_p * ul_p + wf_p * wf_p)
               e2 = e2 + rho_v * ur_p * ul_p
               e3 = e3 + rho_v * ur_p * ur_p
               e4 = e4 + rho_v * ul_p * wf_p
               e5 = e5 + rho_v * ur_p * wf_p
               e6 = e6 + rho_p * wr_p
               e7 = e7 + p_p   * wr_p
            endif
         enddo
         eddy_gpu(1, ir, ik) = inv_nt * e1
         eddy_gpu(2, ir, ik) = inv_nt * e2
         eddy_gpu(3, ir, ik) = inv_nt * e3
         eddy_gpu(4, ir, ik) = inv_nt * e4
         eddy_gpu(5, ir, ik) = inv_nt * e5
         eddy_gpu(6, ir, ik) = inv_nt * e6
         eddy_gpu(7, ir, ik) = inv_nt * e7
      enddo
   enddo
   endsubroutine polar_diag_eddy_dev

   subroutine add_hevi_storm_heating_dev(ni, nj, nk, ngc, blocks_number, q_pref, xs, ys, zs, inv_2sxy2, inv_2sz2, &
                                         x_cell_gpu, y_cell_gpu, z_cell_gpu, q_gpu, dq_gpu)
   !< Warp-coalesced device twin of `add_hevi_storm_heating_cpu` on `LAYOUT_V_LAST` (`b` innermost).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   real(R8P),    intent(in)    :: q_pref, xs, ys, zs, inv_2sxy2, inv_2sz2
   real(R8P),    intent(in)    :: x_cell_gpu(1:,1-ngc:), y_cell_gpu(1:,1-ngc:), z_cell_gpu(1:,1-ngc:)
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: dx, dy, dz, arg
   integer(I4P)                :: k, j, i, b

   !$acc parallel loop independent gang vector collapse(4)                                        &
   !$acc& DEVICEVAR(x_cell_gpu,y_cell_gpu,z_cell_gpu,q_gpu,dq_gpu)                                &
   !$acc& firstprivate(ni,nj,nk,blocks_number,q_pref,xs,ys,zs,inv_2sxy2,inv_2sz2)                 &
   !$acc& private(dx,dy,dz,arg)
   !$omp OMPLOOP collapse(4)                                                                      &
   !$omp& DEVICEPTR(x_cell_gpu,y_cell_gpu,z_cell_gpu,q_gpu,dq_gpu)                                &
   !$omp& firstprivate(ni,nj,nk,blocks_number,q_pref,xs,ys,zs,inv_2sxy2,inv_2sz2)                 &
   !$omp& private(dx,dy,dz,arg)
   do k = 1, nk
      do j = 1, nj
         do i = 1, ni
            do b = 1, blocks_number
               dx  = x_cell_gpu(b, i) - xs
               dy  = y_cell_gpu(b, j) - ys
               dz  = z_cell_gpu(b, k) - zs
               arg = (dx * dx + dy * dy) * inv_2sxy2 + (dz * dz) * inv_2sz2
               if (arg < 40.0_R8P) dq_gpu(b, i, j, k, IQ_RE) = dq_gpu(b, i, j, k, IQ_RE) + &
                                                               q_pref * q_gpu(b, i, j, k, IQ_R) * exp(-arg)
            enddo
         enddo
      enddo
   enddo
   endsubroutine add_hevi_storm_heating_dev

endmodule adam_flume_fnl_polar_diag_kernels
