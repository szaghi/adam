#include "fundal.H"
!< FLUME, the device kernels of the sharp immersed-boundary closure's Euler slip wall (issue #178 4.1).
module adam_flume_fnl_silw_kernels
!< FLUME, the device kernels of the sharp immersed-boundary closure's Euler slip wall (issue #178 4.1).
!<
!< The CPU fill (`flume_common_object%silw_fill`) on the device, in its two passes (#64 section 5.3): one thread per ghost
!< point accumulates its cloud straight from the field and the gathered buffer (`silw_node_accumulate`, the nodes in the
!< cloud's order) and finishes the ghost value (`silw_euler_finish`) into `gp_val`; a second kernel scatters the values
!< into the field. No fill reads another's result, whatever the order of the threads (MFC #1901: a one-pass scatter
!< races). The field is [b, i, j, k, v].
use :: adam_flume_silw_euler_library, only : silw_euler_finish, silw_node_accumulate
use :: penf,                          only : I4P, I8P, R8P

implicit none
private
public :: silw_fill_dev
public :: silw_scatter_dev
public :: silw_wall_mass_dev
public :: silw_domain_outflow_dev

contains
   subroutine silw_fill_dev(ngp, ngc, gamma, mode, gp_solid_gpu, gp_frame_gpu, gp_geom_gpu, cl_off_gpu, cl_cell_gpu, &
                            cl_slot_gpu, cl_w_gpu, q_gpu, buf_gpu, gp_val_gpu, fallbacks, switches)
   !< The ghost values of the ghost points into gp_val (first pass): a ghost point without weights (`gp_solid < 1`) is
   !< skipped. `fallbacks`, `switches`: the ghost points filled with the fallback, with the nonlinear weights.
   integer(I4P), intent(in)    :: ngp                                !< Ghost points.
   integer(I4P), intent(in)    :: ngc                                !< Ghost cells.
   real(R8P),    intent(in)    :: gamma                              !< Specific heats ratio.
   integer(I4P), intent(in)    :: mode                               !< Extrapolation weights.
   integer(I4P), intent(in)    :: gp_solid_gpu(1:)                   !< Owning solid [ngp].
   real(R8P),    intent(in)    :: gp_frame_gpu(1:,1:)                !< n, t1, t2 [9, ngp].
   real(R8P),    intent(in)    :: gp_geom_gpu(1:,1:)                 !< h, auxiliary spacing, distance [3, ngp].
   integer(I4P), intent(in)    :: cl_off_gpu(1:)                     !< Cloud offsets [ngp+1].
   integer(I4P), intent(in)    :: cl_cell_gpu(1:,1:)                 !< Cloud node cells [4, ncl].
   integer(I4P), intent(in)    :: cl_slot_gpu(1:)                    !< Gather slots [ncl].
   real(R8P),    intent(in)    :: cl_w_gpu(1:,1:)                    !< Weights [11, ncl].
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< State.
   real(R8P),    intent(in)    :: buf_gpu(1:,1:)                     !< Gathered remote nodes [nv, nslots].
   real(R8P),    intent(inout) :: gp_val_gpu(1:,1:)                  !< Ghost values [5, ngp].
   integer(I8P), intent(out)   :: fallbacks                          !< Ghost points with the fallback.
   integer(I8P), intent(out)   :: switches                           !< Ghost points with the nonlinear weights.
   real(R8P)                   :: s(5,0:4), u_q0(5), ua(5,3)         !< Private sums: samples, degree 0, auxiliary values.
   real(R8P)                   :: ubar(5), dt1, dt2, s_cap           !< Private sums: states, derivatives, wave speed.
   real(R8P)                   :: qn(5), w(11), qg(5)                !< Private node state, weights, ghost state.
   real(R8P)                   :: nrm(3), t1(3), t2(3)               !< Private wall frame.
   real(R8P)                   :: h, a, d, theta                     !< Private spacings, distance, blend.
   logical                     :: ok, switched                       !< Private outcome.
   integer(I4P)                :: g, c, v, f, m                      !< Counters, cloud size.

   fallbacks = 0_I8P
   switches = 0_I8P
   !$acc parallel loop independent gang vector reduction(+:fallbacks,switches)                          &
   !$acc& DEVICEVAR(gp_solid_gpu, gp_frame_gpu, gp_geom_gpu, cl_off_gpu, cl_cell_gpu, cl_slot_gpu,      &
   !$acc&           cl_w_gpu, q_gpu, buf_gpu, gp_val_gpu)                                               &
   !$acc& private(s, u_q0, ua, ubar, dt1, dt2, s_cap, qn, w, qg, nrm, t1, t2, h, a, d, theta, ok, switched, m)
   !$omp OMPLOOP reduction(+:fallbacks,switches)                                                        &
   !$omp& DEVICEPTR(gp_solid_gpu, gp_frame_gpu, gp_geom_gpu, cl_off_gpu, cl_cell_gpu, cl_slot_gpu,      &
   !$omp&           cl_w_gpu, q_gpu, buf_gpu, gp_val_gpu)                                               &
   !$omp& private(s, u_q0, ua, ubar, dt1, dt2, s_cap, qn, w, qg, nrm, t1, t2, h, a, d, theta, ok, switched, m)
   do g=1, ngp
      if (gp_solid_gpu(g) < 1_I4P) cycle
      s = 0._R8P ; u_q0 = 0._R8P ; ua = 0._R8P ; dt1 = 0._R8P ; dt2 = 0._R8P ; ubar = 0._R8P ; s_cap = 0._R8P
      nrm = gp_frame_gpu(1:3,g) ; t1 = gp_frame_gpu(4:6,g) ; t2 = gp_frame_gpu(7:9,g)
      h = gp_geom_gpu(1,g) ; a = gp_geom_gpu(2,g) ; d = gp_geom_gpu(3,g)
      m = cl_off_gpu(g+1) - cl_off_gpu(g)
      !$acc loop seq
      do c=cl_off_gpu(g), cl_off_gpu(g+1)-1
         if (cl_slot_gpu(c) == 0_I4P) then
            !$acc loop seq
            do v=1, 5
               qn(v) = q_gpu(cl_cell_gpu(4,c),cl_cell_gpu(1,c),cl_cell_gpu(2,c),cl_cell_gpu(3,c),v)
            enddo
         else
            !$acc loop seq
            do v=1, 5
               qn(v) = buf_gpu(v,cl_slot_gpu(c))
            enddo
         endif
         !$acc loop seq
         do f=1, 11
            w(f) = cl_w_gpu(f,c)
         enddo
         call silw_node_accumulate(gamma=gamma, n=nrm, t1=t1, t2=t2, qn=qn, w=w, s=s, u_q0=u_q0, ua=ua, dt1=dt1, &
                                   dt2=dt2, ubar=ubar, s_cap=s_cap)
      enddo
      call silw_euler_finish(gamma=gamma, n=nrm, t1=t1, t2=t2, h=h, a=a, d=d, m=m, s=s, u_q0=u_q0, ua=ua, dt1=dt1, &
                             dt2=dt2, ubar=ubar, s_cap=s_cap, mode=mode, qg=qg, theta=theta, ok=ok, switched=switched)
      !$acc loop seq
      do v=1, 5
         gp_val_gpu(v,g) = qg(v)
      enddo
      if (.not.ok) fallbacks = fallbacks + 1_I8P
      if (switched) switches = switches + 1_I8P
   enddo
   endsubroutine silw_fill_dev

   subroutine silw_scatter_dev(ngp, ngc, gp_cell_gpu, gp_solid_gpu, gp_val_gpu, q_gpu)
   !< Scatter the ghost values into the field (second pass).
   integer(I4P), intent(in)    :: ngp                                !< Ghost points.
   integer(I4P), intent(in)    :: ngc                                !< Ghost cells.
   integer(I4P), intent(in)    :: gp_cell_gpu(1:,1:)                 !< Ghost point cells (i, j, k, b) [4, ngp].
   integer(I4P), intent(in)    :: gp_solid_gpu(1:)                   !< Owning solid [ngp].
   real(R8P),    intent(in)    :: gp_val_gpu(1:,1:)                  !< Ghost values [5, ngp].
   real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< State.
   integer(I4P)                :: g, v                               !< Counters.

   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(gp_cell_gpu, gp_solid_gpu, gp_val_gpu, q_gpu)
   !$omp OMPLOOP collapse(2) DEVICEPTR(gp_cell_gpu, gp_solid_gpu, gp_val_gpu, q_gpu)
   do g=1, ngp
      do v=1, 5
         if (gp_solid_gpu(g) >= 1_I4P) q_gpu(gp_cell_gpu(4,g),gp_cell_gpu(1,g),gp_cell_gpu(2,g),gp_cell_gpu(3,g),v) = &
                                       gp_val_gpu(v,g)
      enddo
   enddo
   endsubroutine silw_scatter_dev
   subroutine silw_wall_mass_dev(ni, nj, nk, ngc, blocks_number, solids, body, is_null, dxyz_gpu, phi_gpu, flx_gpu, &
                                 fly_gpu, flz_gpu, outflow)
   !< The net mass outflow of one rank through the wall faces of solid `body` (issue #178 5.1): the CPU's
   !< `silw_wall_budget` (its R of the mass), the same faces, owners and signs; the sums in another order.
   integer(I4P), intent(in)  :: ni, nj, nk, ngc                        !< Cells per direction, ghost cells.
   integer(I4P), intent(in)  :: blocks_number                          !< Blocks.
   integer(I4P), intent(in)  :: solids                                 !< Number of solids.
   integer(I4P), intent(in)  :: body                                   !< The solid.
   logical,      intent(in)  :: is_null(3)                             !< Null axes.
   real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)                        !< Spacings [nb, 3].
   real(R8P),    intent(in)  :: phi_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)    !< Distance functions [b, i, j, k, s].
   real(R8P),    intent(in)  :: flx_gpu(1:,0:,1:,1:,1:)                !< X-face fluxes.
   real(R8P),    intent(in)  :: fly_gpu(1:,1:,0:,1:,1:)                !< Y-face fluxes.
   real(R8P),    intent(in)  :: flz_gpu(1:,1:,1:,0:,1:)                !< Z-face fluxes.
   real(R8P),    intent(out) :: outflow                                !< Net outflow.
   real(R8P)                 :: rx, ry, rz, a, sg                      !< Partial sums, area, sign.
   integer(I4P)              :: b, i, j, k, bd, s                      !< Counters, body of the face.
   logical                   :: sl, sr                                 !< The two cells are solid.

   rx = 0._R8P ; ry = 0._R8P ; rz = 0._R8P
   if (.not.is_null(1)) then
      !$acc parallel loop independent gang vector collapse(4) reduction(+:rx) private(a, sg, bd, sl, sr) &
      !$acc& DEVICEVAR(dxyz_gpu, phi_gpu, flx_gpu)
      !$omp OMPLOOP collapse(4) reduction(+:rx) private(a, sg, bd, sl, sr) DEVICEPTR(dxyz_gpu, phi_gpu, flx_gpu)
      do k=1, nk
         do j=1, nj
            do i=0, ni
               do b=1, blocks_number
                  sl = .false. ; sr = .false. ; bd = 0_I4P ; sg = 0._R8P
                  !$acc loop seq
                  do s=1, solids
                     if (phi_gpu(b,i,j,k,s) > 0._R8P) sl = .true.
                     if (phi_gpu(b,i+1,j,k,s) > 0._R8P) sr = .true.
                  enddo
                  if (sl .eqv. sr) cycle
                  !$acc loop seq
                  do s=solids, 1, -1 ! the first solid of the solid cell (the CPU's wall_face)
                     if (sr) then
                        if (phi_gpu(b,i+1,j,k,s) > 0._R8P) then
                           bd = s ; sg = 1._R8P
                        endif
                     else
                        if (phi_gpu(b,i,j,k,s) > 0._R8P) then
                           bd = s ; sg = -1._R8P
                        endif
                     endif
                  enddo
                  if (bd /= body) cycle
                  if (sg > 0._R8P .and. i < 1) cycle
                  if (sg < 0._R8P .and. i + 1 > ni) cycle
                  a = merge(1._R8P, dxyz_gpu(b,2), is_null(2)) * merge(1._R8P, dxyz_gpu(b,3), is_null(3))
                  rx = rx + sg * flx_gpu(b,i,j,k,1) * a
               enddo
            enddo
         enddo
      enddo
   endif
   if (.not.is_null(2)) then
      !$acc parallel loop independent gang vector collapse(4) reduction(+:ry) private(a, sg, bd, sl, sr) &
      !$acc& DEVICEVAR(dxyz_gpu, phi_gpu, fly_gpu)
      !$omp OMPLOOP collapse(4) reduction(+:ry) private(a, sg, bd, sl, sr) DEVICEPTR(dxyz_gpu, phi_gpu, fly_gpu)
      do k=1, nk
         do j=0, nj
            do i=1, ni
               do b=1, blocks_number
                  sl = .false. ; sr = .false. ; bd = 0_I4P ; sg = 0._R8P
                  !$acc loop seq
                  do s=1, solids
                     if (phi_gpu(b,i,j,k,s) > 0._R8P) sl = .true.
                     if (phi_gpu(b,i,j+1,k,s) > 0._R8P) sr = .true.
                  enddo
                  if (sl .eqv. sr) cycle
                  !$acc loop seq
                  do s=solids, 1, -1 ! the first solid of the solid cell (the CPU's wall_face)
                     if (sr) then
                        if (phi_gpu(b,i,j+1,k,s) > 0._R8P) then
                           bd = s ; sg = 1._R8P
                        endif
                     else
                        if (phi_gpu(b,i,j,k,s) > 0._R8P) then
                           bd = s ; sg = -1._R8P
                        endif
                     endif
                  enddo
                  if (bd /= body) cycle
                  if (sg > 0._R8P .and. j < 1) cycle
                  if (sg < 0._R8P .and. j + 1 > nj) cycle
                  a = merge(1._R8P, dxyz_gpu(b,1), is_null(1)) * merge(1._R8P, dxyz_gpu(b,3), is_null(3))
                  ry = ry + sg * fly_gpu(b,i,j,k,1) * a
               enddo
            enddo
         enddo
      enddo
   endif
   if (.not.is_null(3)) then
      !$acc parallel loop independent gang vector collapse(4) reduction(+:rz) private(a, sg, bd, sl, sr) &
      !$acc& DEVICEVAR(dxyz_gpu, phi_gpu, flz_gpu)
      !$omp OMPLOOP collapse(4) reduction(+:rz) private(a, sg, bd, sl, sr) DEVICEPTR(dxyz_gpu, phi_gpu, flz_gpu)
      do k=0, nk
         do j=1, nj
            do i=1, ni
               do b=1, blocks_number
                  sl = .false. ; sr = .false. ; bd = 0_I4P ; sg = 0._R8P
                  !$acc loop seq
                  do s=1, solids
                     if (phi_gpu(b,i,j,k,s) > 0._R8P) sl = .true.
                     if (phi_gpu(b,i,j,k+1,s) > 0._R8P) sr = .true.
                  enddo
                  if (sl .eqv. sr) cycle
                  !$acc loop seq
                  do s=solids, 1, -1 ! the first solid of the solid cell (the CPU's wall_face)
                     if (sr) then
                        if (phi_gpu(b,i,j,k+1,s) > 0._R8P) then
                           bd = s ; sg = 1._R8P
                        endif
                     else
                        if (phi_gpu(b,i,j,k,s) > 0._R8P) then
                           bd = s ; sg = -1._R8P
                        endif
                     endif
                  enddo
                  if (bd /= body) cycle
                  if (sg > 0._R8P .and. k < 1) cycle
                  if (sg < 0._R8P .and. k + 1 > nk) cycle
                  a = merge(1._R8P, dxyz_gpu(b,1), is_null(1)) * merge(1._R8P, dxyz_gpu(b,2), is_null(2))
                  rz = rz + sg * flz_gpu(b,i,j,k,1) * a
               enddo
            enddo
         enddo
      enddo
   endif
   outflow = rx + ry + rz
   endsubroutine silw_wall_mass_dev

   subroutine silw_domain_outflow_dev(ni, nj, nk, ngc, blocks_number, ns, is_null, dxyz_gpu, on_gpu, phi_gpu, flx_gpu, &
                                      fly_gpu, flz_gpu, outflow)
   !< The CPU's `silw_domain_outflow` on the device (issue #178 5.1): `on_gpu(b, d)` 1 on the low domain face of axis d,
   !< `on_gpu(b, 3+d)` 1 on the high one.
   integer(I4P), intent(in)  :: ni, nj, nk, ngc                        !< Cells per direction, ghost cells.
   integer(I4P), intent(in)  :: blocks_number                          !< Blocks.
   integer(I4P), intent(in)  :: ns                                     !< All-solids slot of phi.
   logical,      intent(in)  :: is_null(3)                             !< Null axes.
   real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)                        !< Spacings [nb, 3].
   integer(I4P), intent(in)  :: on_gpu(1:,1:)                          !< Block faces on the domain faces [nb, 6].
   real(R8P),    intent(in)  :: phi_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)    !< Distance functions.
   real(R8P),    intent(in)  :: flx_gpu(1:,0:,1:,1:,1:)                !< X-face fluxes.
   real(R8P),    intent(in)  :: fly_gpu(1:,1:,0:,1:,1:)                !< Y-face fluxes.
   real(R8P),    intent(in)  :: flz_gpu(1:,1:,1:,0:,1:)                !< Z-face fluxes.
   real(R8P),    intent(out) :: outflow                                !< Net outflow.
   real(R8P)                 :: r1, r2, r3, a                          !< Partial sums, area.
   integer(I4P)              :: b, i, j, k                             !< Counters.

   r1 = 0._R8P ; r2 = 0._R8P ; r3 = 0._R8P
   if (.not.is_null(1)) then
      !$acc parallel loop independent gang vector collapse(3) reduction(+:r1) private(a) DEVICEVAR(dxyz_gpu, on_gpu, phi_gpu, flx_gpu)
      !$omp OMPLOOP collapse(3) reduction(+:r1) private(a) DEVICEPTR(dxyz_gpu, on_gpu, phi_gpu, flx_gpu)
      do k=1, nk
         do j=1, nj
            do b=1, blocks_number
               a = merge(1._R8P, dxyz_gpu(b,2), is_null(2)) * merge(1._R8P, dxyz_gpu(b,3), is_null(3))
               if (on_gpu(b,1) == 1 .and. phi_gpu(b,1,j,k,ns) <= 0._R8P) r1 = r1 - flx_gpu(b,0,j,k,1) * a
               if (on_gpu(b,4) == 1 .and. phi_gpu(b,ni,j,k,ns) <= 0._R8P) r1 = r1 + flx_gpu(b,ni,j,k,1) * a
            enddo
         enddo
      enddo
   endif
   if (.not.is_null(2)) then
      !$acc parallel loop independent gang vector collapse(3) reduction(+:r2) private(a) DEVICEVAR(dxyz_gpu, on_gpu, phi_gpu, fly_gpu)
      !$omp OMPLOOP collapse(3) reduction(+:r2) private(a) DEVICEPTR(dxyz_gpu, on_gpu, phi_gpu, fly_gpu)
      do k=1, nk
         do i=1, ni
            do b=1, blocks_number
               a = merge(1._R8P, dxyz_gpu(b,1), is_null(1)) * merge(1._R8P, dxyz_gpu(b,3), is_null(3))
               if (on_gpu(b,2) == 1 .and. phi_gpu(b,i,1,k,ns) <= 0._R8P) r2 = r2 - fly_gpu(b,i,0,k,1) * a
               if (on_gpu(b,5) == 1 .and. phi_gpu(b,i,nj,k,ns) <= 0._R8P) r2 = r2 + fly_gpu(b,i,nj,k,1) * a
            enddo
         enddo
      enddo
   endif
   if (.not.is_null(3)) then
      !$acc parallel loop independent gang vector collapse(3) reduction(+:r3) private(a) DEVICEVAR(dxyz_gpu, on_gpu, phi_gpu, flz_gpu)
      !$omp OMPLOOP collapse(3) reduction(+:r3) private(a) DEVICEPTR(dxyz_gpu, on_gpu, phi_gpu, flz_gpu)
      do j=1, nj
         do i=1, ni
            do b=1, blocks_number
               a = merge(1._R8P, dxyz_gpu(b,1), is_null(1)) * merge(1._R8P, dxyz_gpu(b,2), is_null(2))
               if (on_gpu(b,3) == 1 .and. phi_gpu(b,i,j,1,ns) <= 0._R8P) r3 = r3 - flz_gpu(b,i,j,0,1) * a
               if (on_gpu(b,6) == 1 .and. phi_gpu(b,i,j,nk,ns) <= 0._R8P) r3 = r3 + flz_gpu(b,i,j,nk,1) * a
            enddo
         enddo
      enddo
   endif
   outflow = r1 + r2 + r3
   endsubroutine silw_domain_outflow_dev
endmodule adam_flume_fnl_silw_kernels
