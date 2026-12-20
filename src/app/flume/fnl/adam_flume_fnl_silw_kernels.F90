#include "fundal.H"
!< FLUME, the device kernels of the sharp immersed-boundary closure's Euler slip wall (issue #178 4.1).
module adam_flume_fnl_silw_kernels
!< FLUME, the device kernels of the sharp immersed-boundary closure's Euler slip wall (issue #178 4.1).
!<
!< The CPU fill (`flume_common_object%silw_fill`) on the device, in its two passes (#64 section 5.3): the cloud sums
!< straight from the field and the gathered buffer (`silw_node_accumulate`), the ghost value finished
!< (`silw_euler_finish`) into `gp_val`; a second kernel scatters the values into the field. No fill reads another's result, whatever the order of the threads (MFC #1901: a one-pass scatter
!< races). The field is [b, i, j, k, v].
!<
!< The first pass runs in two kernels (#178, the fill's device cost): `silw_accumulate_dev` spreads each ghost point's
!< cloud over SILW_LANES threads, lane l adding the nodes l, l + SILW_LANES, ... into its own SILW_NSUM sums
!< (`part`). One thread per ghost point walking its whole cloud (about a hundred nodes) left the GPU nearly idle: 88 % of
!< the device time of a 32^3 sphere on an A30. The sums are those of the CPU in another order (a cloud of at most
!< SILW_LANES nodes adds them in the CPU's order): the results differ from the CPU's at round-off, the same on every
!< run and rank count.
!<
!< The finish (`silw_euler_finish` on the CPU) runs in four kernels, its parts in the CPU's order, through a work array
!< [SILW_NWORK, ngp]: `silw_sum_dev` (a thread per ghost point: the lanes' sums in lane order, the switch to the nonlinear
!< weights), `silw_wall_extrapolate_dev` (a thread per component: the wall state's extrapolation),
!< `silw_characteristic_dev` (a thread per characteristic), `silw_close_dev` (a thread per ghost point: the wall state,
!< the Hermite fill). One thread per ghost point ran ten MR-WENO extrapolations one after another: a sphere's few
!< hundred ghost points kept ten warps of the GPU busy for 9 ms a fill, 87 % of an A30 step (#178 night
!< i178-finish-ncu, Nsight Compute), most of it in device heap temporaries of the extrapolation's nonlinear path
!< (`mr_weno_extrapolate`, now free of them), whose serialised malloc and free the slowest warp waited for. Each part is the CPU's routine (but
!< `silw_characteristic`, whose body the third kernel repeats: called as a routine there, its value came out NaN under
!< nvfortran 26.9 -gpu=lto), the values pass through memory unchanged: the ghost values are those of one thread per
!< ghost point bit for bit.
use :: adam_flume_silw_euler_library, only : left_eigenvectors, silw_linear, silw_node_accumulate, silw_switch, &
                                         silw_wall_close
use :: adam_ib_silw_library,          only : mr_weno_extrapolate
use :: penf,                          only : I4P, I8P, R8P

implicit none
private
public :: SILW_LANES, SILW_NSUM, SILW_NWORK
public :: silw_accumulate_dev
public :: silw_characteristic_dev
public :: silw_close_dev
public :: silw_sum_dev
public :: silw_wall_extrapolate_dev
public :: silw_scatter_dev
public :: silw_wall_mass_dev
public :: silw_domain_outflow_dev

integer(I4P), parameter :: SILW_LANES = 16_I4P !< Threads per ghost point's cloud.
integer(I4P), parameter :: SILW_NSUM = 53_I4P  !< Sums of a lane: s(5,0:4), u_q0(5), ua(5,3), dt1, dt2, ubar(5), s_cap.
integer(I4P), parameter :: W_UEXT = SILW_NSUM      !< The finish's work: the extrapolated wall state, W_UEXT + 1..5;
integer(I4P), parameter :: W_VEXT = W_UEXT + 5_I4P !< the characteristic values at the wall, W_VEXT + 1..5;
integer(I4P), parameter :: W_DVEXT = W_VEXT + 5_I4P !< their x^ derivatives, W_DVEXT + 1..5;
integer(I4P), parameter :: W_SWITCH = W_DVEXT + 6_I4P !< 1 where the ghost point takes the nonlinear weights, else 0.
integer(I4P), parameter :: SILW_NWORK = W_SWITCH   !< Values of a ghost point in the finish's work.

contains
   subroutine silw_accumulate_dev(ngp, ngc, gamma, gp_solid_gpu, gp_frame_gpu, cl_off_gpu, cl_cell_gpu, cl_slot_gpu, &
                                  cl_w_gpu, q_gpu, buf_gpu, part_gpu)
   !< The cloud sums of the ghost points (the first pass, its reduction): thread (g, l) adds the nodes
   !< cl_off(g) + l - 1 + k SILW_LANES of ghost point g's cloud, in that order, into part(:, l, g). A ghost point without
   !< weights (`gp_solid < 1`) is skipped.
   integer(I4P), intent(in)    :: ngp                                !< Ghost points.
   integer(I4P), intent(in)    :: ngc                                !< Ghost cells.
   real(R8P),    intent(in)    :: gamma                              !< Specific heats ratio.
   integer(I4P), intent(in)    :: gp_solid_gpu(1:)                   !< Owning solid [ngp].
   real(R8P),    intent(in)    :: gp_frame_gpu(1:,1:)                !< n, t1, t2 [9, ngp].
   integer(I4P), intent(in)    :: cl_off_gpu(1:)                     !< Cloud offsets [ngp+1].
   integer(I4P), intent(in)    :: cl_cell_gpu(1:,1:)                 !< Cloud node cells [4, ncl].
   integer(I4P), intent(in)    :: cl_slot_gpu(1:)                    !< Gather slots [ncl].
   real(R8P),    intent(in)    :: cl_w_gpu(1:,1:)                    !< Weights [11, ncl].
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< State.
   real(R8P),    intent(in)    :: buf_gpu(1:,1:)                     !< Gathered remote nodes [nv, nslots].
   real(R8P),    intent(inout) :: part_gpu(1:,1:,1:)                 !< Lanes' sums [SILW_NSUM, SILW_LANES, ngp].
   real(R8P)                   :: s(5,0:4), u_q0(5), ua(5,3)         !< Private sums: samples, degree 0, auxiliary values.
   real(R8P)                   :: ubar(5), dt1, dt2, s_cap           !< Private sums: states, derivatives, wave speed.
   real(R8P)                   :: qn(5), w(11)                       !< Private node state, weights.
   real(R8P)                   :: nrm(3), t1(3), t2(3)               !< Private wall frame.
   integer(I4P)                :: g, l, c, v, f, j                   !< Counters.

   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(gp_solid_gpu, gp_frame_gpu, cl_off_gpu,       &
   !$acc&                                                             cl_cell_gpu, cl_slot_gpu, cl_w_gpu, q_gpu,     &
   !$acc&                                                             buf_gpu, part_gpu)                             &
   !$acc& private(s, u_q0, ua, ubar, dt1, dt2, s_cap, qn, w, nrm, t1, t2)
   !$omp OMPLOOP collapse(2) DEVICEPTR(gp_solid_gpu, gp_frame_gpu, cl_off_gpu, cl_cell_gpu, cl_slot_gpu, cl_w_gpu,    &
   !$omp&                              q_gpu, buf_gpu, part_gpu)                                                       &
   !$omp& private(s, u_q0, ua, ubar, dt1, dt2, s_cap, qn, w, nrm, t1, t2)
   do g=1, ngp
      do l=1, SILW_LANES
         if (gp_solid_gpu(g) < 1_I4P) cycle
         s = 0._R8P ; u_q0 = 0._R8P ; ua = 0._R8P ; dt1 = 0._R8P ; dt2 = 0._R8P ; ubar = 0._R8P ; s_cap = 0._R8P
         nrm = gp_frame_gpu(1:3,g) ; t1 = gp_frame_gpu(4:6,g) ; t2 = gp_frame_gpu(7:9,g)
         !$acc loop seq
         do c=cl_off_gpu(g)+l-1, cl_off_gpu(g+1)-1, SILW_LANES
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
         !$acc loop seq
         do j=0, 4
            !$acc loop seq
            do v=1, 5
               part_gpu(5*j+v,l,g) = s(v,j)
            enddo
         enddo
         !$acc loop seq
         do v=1, 5
            part_gpu(25+v,l,g) = u_q0(v)
            part_gpu(30+v,l,g) = ua(v,1)
            part_gpu(35+v,l,g) = ua(v,2)
            part_gpu(40+v,l,g) = ua(v,3)
            part_gpu(47+v,l,g) = ubar(v)
         enddo
         part_gpu(46,l,g) = dt1
         part_gpu(47,l,g) = dt2
         part_gpu(53,l,g) = s_cap
      enddo
   enddo
   endsubroutine silw_accumulate_dev

   subroutine silw_sum_dev(ngp, gamma, mode, gp_solid_gpu, part_gpu, work_gpu)
   !< The finish, its first kernel: thread g adds ghost point g's lane sums in lane order (the wave speed: their largest)
   !< into work(1:SILW_NSUM, g), in part's layout, and flags in work(W_SWITCH, g) (1 or 0) whether it takes the nonlinear
   !< weights (`silw_switch`).
   integer(I4P), intent(in)    :: ngp                                !< Ghost points.
   real(R8P),    intent(in)    :: gamma                              !< Specific heats ratio.
   integer(I4P), intent(in)    :: mode                               !< Extrapolation weights.
   integer(I4P), intent(in)    :: gp_solid_gpu(1:)                   !< Owning solid [ngp].
   real(R8P),    intent(in)    :: part_gpu(1:,1:,1:)                 !< Lanes' sums [SILW_NSUM, SILW_LANES, ngp].
   real(R8P),    intent(inout) :: work_gpu(1:,1:)                    !< The finish's work [SILW_NWORK, ngp].
   real(R8P)                   :: s(5,0:4), u_q0(5), ua(5,3)         !< Private sums: samples, degree 0, auxiliary values.
   real(R8P)                   :: ubar(5), dt1, dt2, s_cap           !< Private sums: states, derivatives, wave speed.
   integer(I4P)                :: g, l, v, j                         !< Counters.

   !$acc parallel loop independent gang vector vector_length(32) DEVICEVAR(gp_solid_gpu, part_gpu, work_gpu)        &
   !$acc& private(s, u_q0, ua, ubar, dt1, dt2, s_cap)
   !$omp OMPLOOP DEVICEPTR(gp_solid_gpu, part_gpu, work_gpu) private(s, u_q0, ua, ubar, dt1, dt2, s_cap)
   do g=1, ngp
      if (gp_solid_gpu(g) < 1_I4P) cycle
      s = 0._R8P ; u_q0 = 0._R8P ; ua = 0._R8P ; dt1 = 0._R8P ; dt2 = 0._R8P ; ubar = 0._R8P ; s_cap = 0._R8P
      !$acc loop seq
      do l=1, SILW_LANES
         !$acc loop seq
         do j=0, 4
            !$acc loop seq
            do v=1, 5
               s(v,j) = s(v,j) + part_gpu(5*j+v,l,g)
            enddo
         enddo
         !$acc loop seq
         do v=1, 5
            u_q0(v) = u_q0(v) + part_gpu(25+v,l,g)
            ua(v,1) = ua(v,1) + part_gpu(30+v,l,g)
            ua(v,2) = ua(v,2) + part_gpu(35+v,l,g)
            ua(v,3) = ua(v,3) + part_gpu(40+v,l,g)
            ubar(v) = ubar(v) + part_gpu(47+v,l,g)
         enddo
         dt1 = dt1 + part_gpu(46,l,g)
         dt2 = dt2 + part_gpu(47,l,g)
         s_cap = max(s_cap, part_gpu(53,l,g))
      enddo
      !$acc loop seq
      do j=0, 4
         !$acc loop seq
         do v=1, 5
            work_gpu(5*j+v,g) = s(v,j)
         enddo
      enddo
      !$acc loop seq
      do v=1, 5
         work_gpu(25+v,g) = u_q0(v)
         work_gpu(30+v,g) = ua(v,1)
         work_gpu(35+v,g) = ua(v,2)
         work_gpu(40+v,g) = ua(v,3)
         work_gpu(47+v,g) = ubar(v)
      enddo
      work_gpu(46,g) = dt1
      work_gpu(47,g) = dt2
      work_gpu(53,g) = s_cap
      work_gpu(W_SWITCH,g) = 0._R8P
      if (silw_switch(gamma=gamma, s=s, mode=mode)) work_gpu(W_SWITCH,g) = 1._R8P
   enddo
   endsubroutine silw_sum_dev

   subroutine silw_wall_extrapolate_dev(ngp, mode, gp_solid_gpu, work_gpu)
   !< The finish, its second kernel: thread (k, g) extrapolates component k of ghost point g's samples to the wall
   !< (`mr_weno_extrapolate`, the weights `silw_linear`) into work(W_UEXT + k, g).
   integer(I4P), intent(in)    :: ngp                                !< Ghost points.
   integer(I4P), intent(in)    :: mode                               !< Extrapolation weights.
   integer(I4P), intent(in)    :: gp_solid_gpu(1:)                   !< Owning solid [ngp].
   real(R8P),    intent(inout) :: work_gpu(1:,1:)                    !< The finish's work [SILW_NWORK, ngp].
   real(R8P)                   :: vk(0:4), q0, value, slope          !< Private samples, degree-0 value, results.
   logical                     :: linear                             !< Private weights.
   integer(I4P)                :: g, k, j                            !< Counters.

   !$acc parallel loop independent gang vector collapse(2) vector_length(32) DEVICEVAR(gp_solid_gpu, work_gpu)      &
   !$acc& private(vk, q0, value, slope, linear)
   !$omp OMPLOOP collapse(2) DEVICEPTR(gp_solid_gpu, work_gpu) private(vk, q0, value, slope, linear)
   do g=1, ngp
      do k=1, 5
         if (gp_solid_gpu(g) < 1_I4P) cycle
         linear = silw_linear(mode=mode, switched=work_gpu(W_SWITCH,g) > 0._R8P)
         !$acc loop seq
         do j=0, 4
            vk(j) = work_gpu(5*j+k,g)
         enddo
         q0 = work_gpu(25+k,g)
         call mr_weno_extrapolate(v=vk, q0=q0, value=value, slope=slope, linear=linear)
         work_gpu(W_UEXT+k,g) = value
      enddo
   enddo
   endsubroutine silw_wall_extrapolate_dev

   subroutine silw_characteristic_dev(ngp, gamma, mode, gp_solid_gpu, gp_geom_gpu, work_gpu)
   !< The finish, its third kernel: thread (k, g) forms the left eigenvectors at ghost point g's extrapolated wall state
   !< (each of the five threads the same ones) and extrapolates characteristic k (`silw_characteristic`'s body) into
   !< work(W_VEXT + k, g) and its x^ derivative into work(W_DVEXT + k, g); nothing where the wall state has no sound speed.
   integer(I4P), intent(in)    :: ngp                                !< Ghost points.
   real(R8P),    intent(in)    :: gamma                              !< Specific heats ratio.
   integer(I4P), intent(in)    :: mode                               !< Extrapolation weights.
   integer(I4P), intent(in)    :: gp_solid_gpu(1:)                   !< Owning solid [ngp].
   real(R8P),    intent(in)    :: gp_geom_gpu(1:,1:)                 !< h, auxiliary spacing, distance [3, ngp].
   real(R8P),    intent(inout) :: work_gpu(1:,1:)                    !< The finish's work [SILW_NWORK, ngp].
   real(R8P)                   :: s(5,0:4), u_q0(5), u_ext(5)        !< Private samples, degree-0 value, wall state.
   real(R8P)                   :: el(5,5), elk(5), h, v_ext, dv_ext  !< Private eigenvectors, spacing, results.
   real(R8P)                   :: vs(0:4), vq0, slope                !< Private projected samples, degree-0 value, slope.
   logical                     :: linear, ok                         !< Private weights, outcome.
   integer(I4P)                :: g, k, j, v                         !< Counters.

   !$acc parallel loop independent gang vector collapse(2) vector_length(32)                                         &
   !$acc& DEVICEVAR(gp_solid_gpu, gp_geom_gpu, work_gpu)                                                            &
   !$acc& private(s, u_q0, u_ext, el, elk, h, v_ext, dv_ext, vs, vq0, slope, linear, ok)
   !$omp OMPLOOP collapse(2) DEVICEPTR(gp_solid_gpu, gp_geom_gpu, work_gpu)                                          &
   !$omp& private(s, u_q0, u_ext, el, elk, h, v_ext, dv_ext, vs, vq0, slope, linear, ok)
   do g=1, ngp
      do k=1, 5
         if (gp_solid_gpu(g) < 1_I4P) cycle
         !$acc loop seq
         do v=1, 5
            u_ext(v) = work_gpu(W_UEXT+v,g)
         enddo
         call left_eigenvectors(gamma=gamma, u=u_ext, el=el, ok=ok)
         if (.not.ok) cycle
         linear = silw_linear(mode=mode, switched=work_gpu(W_SWITCH,g) > 0._R8P)
         !$acc loop seq
         do j=0, 4
            !$acc loop seq
            do v=1, 5
               s(v,j) = work_gpu(5*j+v,g)
            enddo
         enddo
         !$acc loop seq
         do v=1, 5
            u_q0(v) = work_gpu(25+v,g)
            elk(v) = el(k,v)
         enddo
         h = gp_geom_gpu(1,g)
         ! `silw_characteristic`'s body: called as a routine, its value came out NaN under nvfortran 26.9 -gpu=lto
         ! (its slope right; #178 night i178-finish-ncu)
         !$acc loop seq
         do j=0, 4
            vs(j) = dot_product(elk, s(:,j))
         enddo
         vq0 = dot_product(elk, u_q0)
         call mr_weno_extrapolate(v=vs, q0=vq0, value=v_ext, slope=slope, linear=linear)
         dv_ext = -slope / h
         work_gpu(W_VEXT+k,g) = v_ext
         work_gpu(W_DVEXT+k,g) = dv_ext
      enddo
   enddo
   endsubroutine silw_characteristic_dev

   subroutine silw_close_dev(ngp, gamma, gp_solid_gpu, gp_frame_gpu, gp_geom_gpu, cl_off_gpu, work_gpu, gp_val_gpu, &
                             fallbacks, switches)
   !< The finish, its last kernel: thread g forms the left eigenvectors at ghost point g's extrapolated wall state again
   !< and closes the ghost value (`silw_wall_close`) into gp_val. `fallbacks`, `switches`: the ghost points filled with
   !< the fallback, with the nonlinear weights.
   integer(I4P), intent(in)    :: ngp                                !< Ghost points.
   real(R8P),    intent(in)    :: gamma                              !< Specific heats ratio.
   integer(I4P), intent(in)    :: gp_solid_gpu(1:)                   !< Owning solid [ngp].
   real(R8P),    intent(in)    :: gp_frame_gpu(1:,1:)                !< n, t1, t2 [9, ngp].
   real(R8P),    intent(in)    :: gp_geom_gpu(1:,1:)                 !< h, auxiliary spacing, distance [3, ngp].
   integer(I4P), intent(in)    :: cl_off_gpu(1:)                     !< Cloud offsets [ngp+1].
   real(R8P),    intent(in)    :: work_gpu(1:,1:)                    !< The finish's work [SILW_NWORK, ngp].
   real(R8P),    intent(inout) :: gp_val_gpu(1:,1:)                  !< Ghost values [5, ngp].
   integer(I8P), intent(out)   :: fallbacks                          !< Ghost points with the fallback.
   integer(I8P), intent(out)   :: switches                           !< Ghost points with the nonlinear weights.
   real(R8P)                   :: u_ext(5), el(5,5), v_ext(5), dv_ext(5) !< Private wall state, eigenvectors, characteristics.
   real(R8P)                   :: u_q0(5), ua(5,3), ubar(5), dt1, dt2, s_cap !< Private sums.
   real(R8P)                   :: qg(5)                              !< Private ghost state.
   real(R8P)                   :: nrm(3), t1(3), t2(3)               !< Private wall frame.
   real(R8P)                   :: a, d, theta                        !< Private spacing, distance, blend.
   logical                     :: ok                                 !< Private outcome.
   integer(I4P)                :: g, v, m                            !< Counters, cloud size.

   fallbacks = 0_I8P
   switches = 0_I8P
   !$acc parallel loop independent gang vector vector_length(32) reduction(+:fallbacks,switches)                    &
   !$acc& DEVICEVAR(gp_solid_gpu, gp_frame_gpu, gp_geom_gpu, cl_off_gpu, work_gpu, gp_val_gpu)                      &
   !$acc& private(u_ext, el, v_ext, dv_ext, u_q0, ua, ubar, dt1, dt2, s_cap, qg, nrm, t1, t2, a, d, theta, ok, m)
   !$omp OMPLOOP reduction(+:fallbacks,switches)                                                                    &
   !$omp& DEVICEPTR(gp_solid_gpu, gp_frame_gpu, gp_geom_gpu, cl_off_gpu, work_gpu, gp_val_gpu)                      &
   !$omp& private(u_ext, el, v_ext, dv_ext, u_q0, ua, ubar, dt1, dt2, s_cap, qg, nrm, t1, t2, a, d, theta, ok, m)
   do g=1, ngp
      if (gp_solid_gpu(g) < 1_I4P) cycle
      !$acc loop seq
      do v=1, 5
         u_ext(v) = work_gpu(W_UEXT+v,g)
         v_ext(v) = work_gpu(W_VEXT+v,g)
         dv_ext(v) = work_gpu(W_DVEXT+v,g)
         u_q0(v) = work_gpu(25+v,g)
         ua(v,1) = work_gpu(30+v,g)
         ua(v,2) = work_gpu(35+v,g)
         ua(v,3) = work_gpu(40+v,g)
         ubar(v) = work_gpu(47+v,g)
      enddo
      dt1 = work_gpu(46,g)
      dt2 = work_gpu(47,g)
      s_cap = work_gpu(53,g)
      nrm = gp_frame_gpu(1:3,g) ; t1 = gp_frame_gpu(4:6,g) ; t2 = gp_frame_gpu(7:9,g)
      a = gp_geom_gpu(2,g) ; d = gp_geom_gpu(3,g)
      m = cl_off_gpu(g+1) - cl_off_gpu(g)
      call left_eigenvectors(gamma=gamma, u=u_ext, el=el, ok=ok)
      call silw_wall_close(gamma=gamma, n=nrm, t1=t1, t2=t2, a=a, d=d, m=m, el=el, v_ext=v_ext, dv_ext=dv_ext,       &
                           u_q0=u_q0, ua=ua, dt1=dt1, dt2=dt2, ubar=ubar, s_cap=s_cap, qg=qg, theta=theta, ok=ok)
      !$acc loop seq
      do v=1, 5
         gp_val_gpu(v,g) = qg(v)
      enddo
      if (.not.ok) fallbacks = fallbacks + 1_I8P
      if (work_gpu(W_SWITCH,g) > 0._R8P) switches = switches + 1_I8P
   enddo
   endsubroutine silw_close_dev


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
