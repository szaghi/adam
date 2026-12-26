!< Standalone CPU & FNL GPU verification driver for FLUME in-situ polar diagnostics (issue #186, Step 4.1).

#include "fundal.H"

program test_polar_diag
!< Verify in-situ polar azimuthal FFT (`m = 0..m_max`), dual-frame vertex phase speeds (`Omega_hex` and `Omega_int`),
!< 3-D oblate conformal Ertel potential vorticity `Q_E = (zeta_a . grad theta)/rho`, and Lorenz barotropic/baroclinic
!< eddy-mean kinetic-energy conversion budgets on synthetic rotating `m = 6` and `m = 10` wave fields across CPU and
!< OpenACC FNL GPU backends and multi-rank MPI decompositions.

use :: adam_mpih_global,                  only : mpih
use :: adam_flume_parameters,             only : IQ_R, IQ_RU, IQ_RV, IQ_RW, IQ_RE, MODEL_EULER
use :: adam_flume_planetary_library,      only : planetary_metric_point, SATURN_PERIOD_HEX_S, SATURN_PERIOD_INT_S, &
                                                 snyder_axis_distance, snyder_conformal_factor,                    &
                                                 snyder_phi_abs_of_radius, snyder_stereographic_radius
use :: adam_flume_planetary_object,       only : flume_planetary_object
use :: adam_flume_polar_diag_object,      only : flume_polar_diag_object, polar_diag_finalize_zmean,               &
                                                 POLAR_NEDDY, POLAR_NFLD, POLAR_NSAMP, POLAR_NZM
use :: adam_flume_reference_object,       only : flume_reference_object
use :: adam_flume_cpu_polar_diag_kernels, only : polar_diag_dft_cpu, polar_diag_eddy_cpu, polar_diag_sample_rings_cpu
#ifdef _FNL
use :: adam_fnl_device,                   only : bind_device
use :: adam_flume_fnl_polar_diag_kernels, only : polar_diag_dft_dev, polar_diag_eddy_dev, polar_diag_sample_rings_dev
use :: fundal,                            only : dev_alloc, dev_assign_to_device, dev_free, &
                                                 dev_memcpy_from_device, dev_memcpy_to_device, mydev
#endif
use :: finer,                             only : file_ini
use :: mpi
use :: penf,                              only : I4P, R8P, str

implicit none

real(R8P),    parameter :: PI        = acos(-1.0_R8P)
real(R8P),    parameter :: SAT_A     = 6.0268e7_R8P
real(R8P),    parameter :: SAT_B     = 5.4364e7_R8P
real(R8P),    parameter :: GAMMA_GAS = 1.4_R8P
real(R8P),    parameter :: R_GAS     = 3890.0_R8P
real(R8P),    parameter :: P_REF     = 1.0e5_R8P
real(R8P),    parameter :: G_Z       = -11.15_R8P
real(R8P),    parameter :: L_XY      = 2.20e7_R8P
real(R8P),    parameter :: L_Z       = 2.40e5_R8P
integer(I4P), parameter :: NBX       = 4_I4P
integer(I4P), parameter :: NBY       = 4_I4P
integer(I4P), parameter :: NI_B      = 36_I4P
integer(I4P), parameter :: NJ_B      = 36_I4P
integer(I4P), parameter :: NK_B      = 12_I4P
integer(I4P), parameter :: NGC_B     = 4_I4P
integer(I4P), parameter :: NV_B      = 5_I4P

integer(I4P)              :: failures, nargs, ia
character(512)            :: arg_val, csv_prefix
logical                   :: do_dump_csv

#ifdef _FNL
call bind_device(verbose=.false.)
if (mpih%myrank == 0_I4P) print '(A)', 'BACKEND: fnl'
#else
call mpih%initialize(do_mpi_init=.true., verbose=.false.)
if (mpih%myrank == 0_I4P) print '(A)', 'BACKEND: cpu'
#endif

do_dump_csv = .false.
csv_prefix  = ''
nargs       = command_argument_count()
ia          = 1_I4P
do while (ia <= nargs)
   call get_command_argument(ia, arg_val)
   if (trim(arg_val) == '--dump-csv' .and. ia < nargs) then
      call get_command_argument(ia + 1_I4P, csv_prefix)
      do_dump_csv = .true.
      ia = ia + 2_I4P
   else
      ia = ia + 1_I4P
   endif
enddo

failures = 0_I4P

call test_north_rotating_m6_m10_and_ertel_pv(dump_csv=do_dump_csv, prefix=trim(csv_prefix))
call test_south_hemisphere_m10_parity()
call test_lorenz_energy_budget_exact()

call MPI_ALLREDUCE(MPI_IN_PLACE, failures, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, mpih%error)
if (mpih%myrank == 0_I4P) then
   if (failures == 0_I4P) then
      print '(A)', 'ALL POLAR DIAGNOSTIC TESTS PASSED'
   else
      print '(A,I0,A)', 'POLAR DIAGNOSTIC TESTS FAILED (', failures, ' checks)'
   endif
endif
call mpih%finalize
if (failures /= 0_I4P) error stop 1

contains
   subroutine check(cond, label)
   !< Record pass/fail status for assertion `label`.
   logical,      intent(in) :: cond
   character(*), intent(in) :: label

   if (.not.cond) then
      failures = failures + 1_I4P
      if (mpih%myrank == 0_I4P) print '(A)', 'FAIL: '//label
   else
      if (mpih%myrank == 0_I4P) print '(A)', 'PASS: '//label
   endif
   endsubroutine check

   subroutine build_distributed_grid(nb_loc, dxyz, x_cell, y_cell, z_cell)
   !< Partition a `NBX x NBY` horizontal Cartesian block grid across `mpih%procs_number` MPI ranks.
   integer(I4P),          intent(out) :: nb_loc
   real(R8P), allocatable, intent(out) :: dxyz(:,:), x_cell(:,:), y_cell(:,:), z_cell(:,:)
   real(R8P)                          :: dx_blk, dy_blk, dx, dy, dz, xb0, yb0
   integer(I4P)                       :: g_id, bx, by, loc_b, i, j, k

   nb_loc = 0_I4P
   do g_id = 1, NBX * NBY
      if (mod(g_id - 1_I4P, mpih%procs_number) == mpih%myrank) nb_loc = nb_loc + 1_I4P
   enddo
   allocate(dxyz(3, max(1_I4P, nb_loc)),                      &
            x_cell(1 - NGC_B:NI_B + NGC_B, max(1_I4P, nb_loc)), &
            y_cell(1 - NGC_B:NJ_B + NGC_B, max(1_I4P, nb_loc)), &
            z_cell(1 - NGC_B:NK_B + NGC_B, max(1_I4P, nb_loc)))
   dx_blk = (2.0_R8P * L_XY) / real(NBX, R8P)
   dy_blk = (2.0_R8P * L_XY) / real(NBY, R8P)
   dx     = dx_blk / real(NI_B, R8P)
   dy     = dy_blk / real(NJ_B, R8P)
   dz     = L_Z / real(NK_B, R8P)

   loc_b = 0_I4P
   g_id  = 0_I4P
   do by = 1, NBY
      do bx = 1, NBX
         g_id = g_id + 1_I4P
         if (mod(g_id - 1_I4P, mpih%procs_number) /= mpih%myrank) cycle
         loc_b          = loc_b + 1_I4P
         dxyz(1, loc_b) = dx
         dxyz(2, loc_b) = dy
         dxyz(3, loc_b) = dz
         xb0            = -L_XY + real(bx - 1_I4P, R8P) * dx_blk
         yb0            = -L_XY + real(by - 1_I4P, R8P) * dy_blk
         do i = 1 - NGC_B, NI_B + NGC_B
            x_cell(i, loc_b) = xb0 + (real(i, R8P) - 0.5_R8P) * dx
         enddo
         do j = 1 - NGC_B, NJ_B + NGC_B
            y_cell(j, loc_b) = yb0 + (real(j, R8P) - 0.5_R8P) * dy
         enddo
         do k = 1 - NGC_B, NK_B + NGC_B
            z_cell(k, loc_b) = (real(k, R8P) - 0.5_R8P) * dz
         enddo
      enddo
   enddo
   endsubroutine build_distributed_grid

   subroutine evaluate_polar_step(pd, p, units, it, time, gz, nb_loc, dxyz, x_cell, y_cell, z_cell, q_host)
   !< Run the active backend's polar-diagnostic pipeline (CPU host arrays or FNL device buffers) and MPI reductions.
   type(flume_polar_diag_object), intent(inout) :: pd
   type(flume_planetary_object),  intent(in)    :: p
   type(flume_reference_object),  intent(in)    :: units
   integer(I4P),                  intent(in)    :: it, nb_loc
   real(R8P),                     intent(in)    :: time, gz
   real(R8P),                     intent(in)    :: dxyz(1:,1:)
   real(R8P),                     intent(in)    :: x_cell(1-NGC_B:,1:), y_cell(1-NGC_B:,1:), z_cell(1-NGC_B:,1:)
   real(R8P),                     intent(in)    :: q_host(1:,1-NGC_B:,1-NGC_B:,1-NGC_B:,1:)
   real(R8P), allocatable                       :: spec(:,:,:,:,:), zmean(:,:,:), eddy(:,:,:)
   integer(I4P)                                 :: n_spec, n_zm, n_ed
#ifdef _FNL
   integer(I4P)                                 :: cap_b, b, k, j, i, v, ierr
   real(R8P), allocatable                       :: dxyz_t(:,:), xc_t(:,:), yc_t(:,:), zc_t(:,:), qt(:,:,:,:,:)
   integer(I4P), pointer                        :: ring_blk_gpu(:,:,:)=>null()
   real(R8P), pointer                           :: dxyz_gpu(:,:)=>null(), xc_gpu(:,:)=>null()
   real(R8P), pointer                           :: yc_gpu(:,:)=>null(), zc_gpu(:,:)=>null()
   real(R8P), pointer                           :: x_pt_gpu(:,:)=>null(), y_pt_gpu(:,:)=>null()
   real(R8P), pointer                           :: ct_gpu(:)=>null(), st_gpu(:)=>null(), zl_gpu(:)=>null()
   real(R8P), pointer                           :: cos_gpu(:,:)=>null(), sin_gpu(:,:)=>null()
   real(R8P), pointer                           :: q_gpu(:,:,:,:,:)=>null(), ring_q_gpu(:,:,:,:)=>null()
   real(R8P), pointer                           :: spec_gpu(:,:,:,:,:)=>null(), zm_gpu(:,:,:)=>null(), ed_gpu(:,:,:)=>null()
#else
   real(R8P), allocatable                       :: ring_q(:,:,:,:)
#endif

   if (pd%mapped_build < 0_I4P) then
      call pd%rebuild_ring_map(ni=NI_B, nj=NJ_B, nk=NK_B, ngc=NGC_B, blocks_number=nb_loc, dxyz=dxyz, &
                               x_cell=x_cell, y_cell=y_cell, z_cell=z_cell, ghost_maps_build=1_I4P)
   endif

   allocate(spec(2, POLAR_NFLD, 0:pd%m_max, pd%nr_bins, pd%nz_bins), &
            zmean(POLAR_NZM, pd%nr_bins, pd%nz_bins),                &
            eddy(POLAR_NEDDY, pd%nr_bins, pd%nz_bins))
   n_spec = 2_I4P * POLAR_NFLD * (pd%m_max + 1_I4P) * pd%nr_bins * pd%nz_bins
   n_zm   = POLAR_NZM * pd%nr_bins * pd%nz_bins
   n_ed   = POLAR_NEDDY * pd%nr_bins * pd%nz_bins

#ifdef _FNL
   cap_b = max(1_I4P, nb_loc)
   allocate(dxyz_t(cap_b, 3), xc_t(cap_b, 1 - NGC_B:NI_B + NGC_B), yc_t(cap_b, 1 - NGC_B:NJ_B + NGC_B), &
            zc_t(cap_b, 1 - NGC_B:NK_B + NGC_B),                                                        &
            qt(cap_b, 1 - NGC_B:NI_B + NGC_B, 1 - NGC_B:NJ_B + NGC_B, 1 - NGC_B:NK_B + NGC_B, NV_B))
   dxyz_t = 0.0_R8P ; xc_t = 0.0_R8P ; yc_t = 0.0_R8P ; zc_t = 0.0_R8P ; qt = 1.0_R8P
   do b = 1, nb_loc
      dxyz_t(b, :) = dxyz(:, b)
      xc_t(b, :)   = x_cell(:, b)
      yc_t(b, :)   = y_cell(:, b)
      zc_t(b, :)   = z_cell(:, b)
      do v = 1, NV_B
         do k = 1 - NGC_B, NK_B + NGC_B
            do j = 1 - NGC_B, NJ_B + NGC_B
               do i = 1 - NGC_B, NI_B + NGC_B
                  qt(b, i, j, k, v) = q_host(v, i, j, k, b)
               enddo
            enddo
         enddo
      enddo
   enddo

   call dev_assign_to_device(src=dxyz_t,      dst=dxyz_gpu)
   call dev_alloc(fptr_dev=xc_gpu, lbounds=[1, 1 - NGC_B], ubounds=[cap_b, NI_B + NGC_B], init_value=0.0_R8P, ierr=ierr)
   call dev_alloc(fptr_dev=yc_gpu, lbounds=[1, 1 - NGC_B], ubounds=[cap_b, NJ_B + NGC_B], init_value=0.0_R8P, ierr=ierr)
   call dev_alloc(fptr_dev=zc_gpu, lbounds=[1, 1 - NGC_B], ubounds=[cap_b, NK_B + NGC_B], init_value=0.0_R8P, ierr=ierr)
   call dev_alloc(fptr_dev=q_gpu,  lbounds=[1, 1 - NGC_B, 1 - NGC_B, 1 - NGC_B, 1], &
                  ubounds=[cap_b, NI_B + NGC_B, NJ_B + NGC_B, NK_B + NGC_B, NV_B], init_value=0.0_R8P, ierr=ierr)
   call dev_memcpy_to_device(dst=xc_gpu, src=xc_t)
   call dev_memcpy_to_device(dst=yc_gpu, src=yc_t)
   call dev_memcpy_to_device(dst=zc_gpu, src=zc_t)
   call dev_memcpy_to_device(dst=q_gpu,  src=qt)

   call dev_assign_to_device(src=pd%ring_blk, dst=ring_blk_gpu)
   call dev_assign_to_device(src=pd%x_pt,     dst=x_pt_gpu)
   call dev_assign_to_device(src=pd%y_pt,     dst=y_pt_gpu)
   call dev_assign_to_device(src=pd%ct_pt,    dst=ct_gpu)
   call dev_assign_to_device(src=pd%st_pt,    dst=st_gpu)
   call dev_assign_to_device(src=pd%z_lev,    dst=zl_gpu)
   call dev_alloc(fptr_dev=cos_gpu, lbounds=[1, 0], ubounds=[pd%n_theta, pd%m_max], init_value=0.0_R8P, ierr=ierr)
   call dev_alloc(fptr_dev=sin_gpu, lbounds=[1, 0], ubounds=[pd%n_theta, pd%m_max], init_value=0.0_R8P, ierr=ierr)
   call dev_memcpy_to_device(dst=cos_gpu, src=pd%cos_tab)
   call dev_memcpy_to_device(dst=sin_gpu, src=pd%sin_tab)
   call dev_alloc(fptr_dev=ring_q_gpu, lbounds=[1, 1, 1, 1], &
                  ubounds=[POLAR_NSAMP, pd%n_theta, pd%nr_bins, pd%nz_bins], init_value=0.0_R8P, ierr=ierr)
   call dev_alloc(fptr_dev=spec_gpu, lbounds=[1, 1, 0, 1, 1], &
                  ubounds=[2, POLAR_NFLD, pd%m_max, pd%nr_bins, pd%nz_bins], init_value=0.0_R8P, ierr=ierr)
   call dev_alloc(fptr_dev=zm_gpu, lbounds=[1, 1, 1], &
                  ubounds=[POLAR_NZM, pd%nr_bins, pd%nz_bins], init_value=0.0_R8P, ierr=ierr)
   call dev_alloc(fptr_dev=ed_gpu, lbounds=[1, 1, 1], &
                  ubounds=[POLAR_NEDDY, pd%nr_bins, pd%nz_bins], init_value=0.0_R8P, ierr=ierr)

   call polar_diag_sample_rings_dev(ni=NI_B, nj=NJ_B, nk=NK_B, ngc=NGC_B, n_theta=pd%n_theta, nr_bins=pd%nr_bins,      &
                                    nz_bins=pd%nz_bins, is_2d=pd%is_2d, is_rsw=pd%is_rsw, is_conformal=p%is_conformal, &
                                    hemisphere_sign=p%hemisphere_sign, gamma=GAMMA_GAS, R_gas=R_GAS, p_ref=pd%p_ref,   &
                                    x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2, two_omega_sgn=p%two_omega_sgn,            &
                                    cm=p%cm, cdm=p%cdm, cs=p%cs, dxyz_gpu=dxyz_gpu, x_cell_gpu=xc_gpu,                 &
                                    y_cell_gpu=yc_gpu, z_cell_gpu=zc_gpu, ring_blk_gpu=ring_blk_gpu,                   &
                                    x_pt_gpu=x_pt_gpu, y_pt_gpu=y_pt_gpu, ct_pt_gpu=ct_gpu, st_pt_gpu=st_gpu,          &
                                    z_lev_gpu=zl_gpu, q_gpu=q_gpu, ring_q_gpu=ring_q_gpu)
   call polar_diag_dft_dev(n_theta=pd%n_theta, nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, m_max=pd%m_max,                 &
                           cos_tab_gpu=cos_gpu, sin_tab_gpu=sin_gpu, ring_q_gpu=ring_q_gpu,                            &
                           spec_gpu=spec_gpu, zmean_gpu=zm_gpu)
   call dev_memcpy_from_device(dst=spec,  src=spec_gpu)
   call dev_memcpy_from_device(dst=zmean, src=zm_gpu)
   call MPI_ALLREDUCE(MPI_IN_PLACE, spec,  n_spec, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, zmean, n_zm,   MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call polar_diag_finalize_zmean(nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, zmean=zmean)
   call dev_memcpy_to_device(dst=zm_gpu, src=zmean)
   call polar_diag_eddy_dev(n_theta=pd%n_theta, nr_bins=pd%nr_bins, nz_bins=pd%nz_bins,                                &
                            ring_blk_gpu=ring_blk_gpu, ring_q_gpu=ring_q_gpu, zmean_gpu=zm_gpu, eddy_gpu=ed_gpu)
   call dev_memcpy_from_device(dst=eddy, src=ed_gpu)
   call MPI_ALLREDUCE(MPI_IN_PLACE, eddy, n_ed, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)

   call dev_free(dxyz_gpu, mydev) ; call dev_free(xc_gpu, mydev) ; call dev_free(yc_gpu, mydev)
   call dev_free(zc_gpu, mydev)   ; call dev_free(q_gpu, mydev)  ; call dev_free(ring_blk_gpu, mydev)
   call dev_free(x_pt_gpu, mydev) ; call dev_free(y_pt_gpu, mydev) ; call dev_free(ct_gpu, mydev)
   call dev_free(st_gpu, mydev)   ; call dev_free(zl_gpu, mydev) ; call dev_free(cos_gpu, mydev)
   call dev_free(sin_gpu, mydev)  ; call dev_free(ring_q_gpu, mydev) ; call dev_free(spec_gpu, mydev)
   call dev_free(zm_gpu, mydev)   ; call dev_free(ed_gpu, mydev)
   deallocate(dxyz_t, xc_t, yc_t, zc_t, qt)
#else
   allocate(ring_q(POLAR_NSAMP, pd%n_theta, pd%nr_bins, pd%nz_bins))
   call polar_diag_sample_rings_cpu(ni=NI_B, nj=NJ_B, nk=NK_B, ngc=NGC_B, n_theta=pd%n_theta, nr_bins=pd%nr_bins,      &
                                    nz_bins=pd%nz_bins, is_2d=pd%is_2d, is_rsw=pd%is_rsw, is_conformal=p%is_conformal, &
                                    hemisphere_sign=p%hemisphere_sign, gamma=GAMMA_GAS, R_gas=R_GAS, p_ref=pd%p_ref,   &
                                    x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2, two_omega_sgn=p%two_omega_sgn,            &
                                    cm=p%cm, cdm=p%cdm, cs=p%cs, dxyz=dxyz, x_cell=x_cell, y_cell=y_cell,              &
                                    z_cell=z_cell, ring_blk=pd%ring_blk, x_pt=pd%x_pt, y_pt=pd%y_pt,                   &
                                    ct_pt=pd%ct_pt, st_pt=pd%st_pt, z_lev=pd%z_lev, q=q_host, ring_q=ring_q)
   call polar_diag_dft_cpu(n_theta=pd%n_theta, nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, m_max=pd%m_max,                 &
                           cos_tab=pd%cos_tab, sin_tab=pd%sin_tab, ring_q=ring_q, spec=spec, zmean=zmean)
   call MPI_ALLREDUCE(MPI_IN_PLACE, spec,  n_spec, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, zmean, n_zm,   MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call polar_diag_finalize_zmean(nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, zmean=zmean)
   call polar_diag_eddy_cpu(n_theta=pd%n_theta, nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, ring_blk=pd%ring_blk,          &
                            ring_q=ring_q, zmean=zmean, eddy=eddy)
   call MPI_ALLREDUCE(MPI_IN_PLACE, eddy, n_ed, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   deallocate(ring_q)
#endif

   call pd%process_and_write(it=it, time=time, gz_code=gz, units=units, &
                             spec_global=spec, zmean_global=zmean, eddy_global=eddy)
   deallocate(spec, zmean, eddy)
   endsubroutine evaluate_polar_step

   subroutine configure_case(hemisphere, r_min, r_max, nr_bins, nz_bins, m_max, p, pd)
   !< Build `[planetary]` and `[polar_diagnostics]` objects from an in-memory INI string.
   character(*),                  intent(in)  :: hemisphere
   real(R8P),                     intent(in)  :: r_min, r_max
   integer(I4P),                  intent(in)  :: nr_bins, nz_bins, m_max
   type(flume_planetary_object),  intent(out) :: p
   type(flume_polar_diag_object), intent(out) :: pd
   type(file_ini)                             :: fini
   character(len=1), parameter                :: NL = new_line('a')
   character(:), allocatable                  :: ini_str

   ini_str = '[planetary]'//NL//                                                  &
             'metric = conformal'//NL//                                           &
             'hemisphere = '//trim(hemisphere)//NL//                              &
             'a = '//trim(str(SAT_A))//NL//                                       &
             'b = '//trim(str(SAT_B))//NL//                                       &
             'min_latitude_deg = 45.0'//NL//                                      &
             'rotation_period = '//trim(str(SATURN_PERIOD_HEX_S))//NL//           &
             'deep_rotation_period = '//trim(str(SATURN_PERIOD_INT_S))//NL//      &
             '[polar_diagnostics]'//NL//                                          &
             'save_frequency = 50'//NL//                                          &
             'r_min = '//trim(str(r_min))//NL//                                   &
             'r_max = '//trim(str(r_max))//NL//                                   &
             'nr_bins = '//trim(str(nr_bins, .true.))//NL//                       &
             'nz_bins = '//trim(str(nz_bins, .true.))//NL//                       &
             'n_theta = 128'//NL//                                                &
             'm_max = '//trim(str(m_max, .true.))//NL//                           &
             'p_ref = '//trim(str(P_REF))//NL
   call fini%load(source=ini_str)
   call p%load_from_file(file_parameters=fini, eos='ideal')
   call pd%load_from_file(file_parameters=fini, planetary=p, model=MODEL_EULER, default_p_ref=P_REF)
   call pd%setup_grid(domain_emin=[-L_XY, -L_XY, 0.0_R8P], domain_emax=[L_XY, L_XY, L_Z], &
                      null_xyz=[.false., .false., .false.], nk_block=NK_B, ngc=NGC_B, planetary=p)
   endsubroutine configure_case

   pure subroutine synth_baroclinic_wave_state(hem_sgn, x, y, z, t, p, r_ref, w_r, om6, om10, q_cell, &
                                               ul6_ex, ul10_ex, ur6_ex, pv_point)
   !< Exact smooth 3-D baroclinic rotating `m = 6` + `m = 10` state and analytic conformal Ertel PV `Q_E` at `(x,y,z,t)`.
   real(R8P),                    intent(in)  :: hem_sgn, x, y, z, t, r_ref, w_r, om6, om10
   type(flume_planetary_object), intent(in)  :: p
   real(R8P),                    intent(out) :: q_cell(NV_B)
   real(R8P),                    intent(out) :: ul6_ex, ul10_ex, ur6_ex, pv_point
   real(R8P), parameter                      :: RHO_B = 1.20_R8P, H_RHO = 1.20e5_R8P
   real(R8P), parameter                      :: TH_0  = 140.0_R8P, B_Z = 0.35_R8P, B_R = 0.12_R8P, R_S = 1.50e7_R8P
   real(R8P), parameter                      :: OM_J  = 6.0e-6_R8P, A_Z = 0.25_R8P
   real(R8P), parameter                      :: AMP6_UL = 18.0_R8P, AMP10_UL = 9.5_R8P, AMP6_UR = 6.0_R8P
   real(R8P), parameter                      :: PHI6_0 = 0.35_R8P, PHI10_0 = -0.60_R8P
   real(R8P)                                 :: r2, r, rc2, tap, dtap_dr, g_env, dg_dr, z_fac, dz_fac
   real(R8P)                                 :: rho_v, th_v, thx, thy, thz, p_v, ct, st, lam
   real(R8P)                                 :: ph6, ph10, c6, s6, c10, s10
   real(R8P)                                 :: ur_v, vt_v, u_v, v_v, w_v
   real(R8P)                                 :: dur_dr, dur_dth, dvt_dr, dvt_dth, du_dr, du_dth, dv_dr, dv_dth
   real(R8P)                                 :: ux, uy, uz, vx, vy, vz, m_map, mx, my, f_cor, zeta_x, zeta_y, zeta_z

   r2      = x * x + y * y
   r       = sqrt(r2)
   rc2     = (0.20_R8P * r_ref)**2
   tap     = (r2 / (r2 + rc2))**6
   g_env   = tap * exp(-((r - r_ref) / w_r)**2)
   z_fac   = 1.0_R8P + A_Z * (z / L_Z)
   dz_fac  = A_Z / L_Z

   ul6_ex  = AMP6_UL  * g_env * z_fac
   ul10_ex = AMP10_UL * g_env * (1.0_R8P - 0.15_R8P * (z / L_Z))
   ur6_ex  = AMP6_UR  * g_env * z_fac

   rho_v = RHO_B * exp(-z / H_RHO)
   th_v  = TH_0 * (1.0_R8P + B_Z * (z / L_Z) + B_R * (r2 / (R_S * R_S)))
   thx   = TH_0 * (2.0_R8P * B_R * x / (R_S * R_S))
   thy   = TH_0 * (2.0_R8P * B_R * y / (R_S * R_S))
   thz   = TH_0 * (B_Z / L_Z)
   p_v   = P_REF * ((rho_v * R_GAS * th_v / P_REF)**GAMMA_GAS)

   if (r > 1.0e-6_R8P * r_ref) then
      ct      = x / r
      st      = y / r
      lam     = hem_sgn * atan2(y, x)
      dtap_dr = 12.0_R8P * r * rc2 * (r2**5) / ((r2 + rc2)**7)
      dg_dr   = dtap_dr * exp(-((r - r_ref) / w_r)**2) - g_env * (2.0_R8P * (r - r_ref) / (w_r * w_r))

      ph6  = 6.0_R8P  * (lam - om6  * t) - PHI6_0
      ph10 = 10.0_R8P * (lam - om10 * t) - PHI10_0
      c6   = cos(ph6)  ; s6  = sin(ph6)
      c10  = cos(ph10) ; s10 = sin(ph10)

      ur_v = AMP6_UR * g_env * z_fac * c6
      vt_v = hem_sgn * (OM_J * r * z_fac + AMP6_UL * g_env * z_fac * c6 + &
                        AMP10_UL * g_env * (1.0_R8P - 0.15_R8P * (z / L_Z)) * c10)
      u_v  = ur_v * ct - vt_v * st
      v_v  = ur_v * st + vt_v * ct
      w_v  = 0.0_R8P

      dur_dr  = AMP6_UR * dg_dr * z_fac * c6
      dur_dth = -6.0_R8P * hem_sgn * AMP6_UR * g_env * z_fac * s6
      dvt_dr  = hem_sgn * (OM_J * z_fac + AMP6_UL * dg_dr * z_fac * c6 + &
                           AMP10_UL * dg_dr * (1.0_R8P - 0.15_R8P * (z / L_Z)) * c10)
      dvt_dth = -(6.0_R8P * AMP6_UL * g_env * z_fac * s6 + &
                  10.0_R8P * AMP10_UL * g_env * (1.0_R8P - 0.15_R8P * (z / L_Z)) * s10)

      du_dr  = dur_dr * ct - dvt_dr * st
      du_dth = dur_dth * ct - ur_v * st - dvt_dth * st - vt_v * ct
      dv_dr  = dur_dr * st + dvt_dr * ct
      dv_dth = dur_dth * st + ur_v * ct + dvt_dth * ct - vt_v * st

      ux = ct * du_dr - (st / r) * du_dth
      uy = st * du_dr + (ct / r) * du_dth
      vx = ct * dv_dr - (st / r) * dv_dth
      vy = st * dv_dr + (ct / r) * dv_dth
      uz = (AMP6_UR * g_env * dz_fac * c6) * ct - &
           hem_sgn * (OM_J * r * dz_fac + AMP6_UL * g_env * dz_fac * c6 - &
                      0.15_R8P * AMP10_UL * g_env * c10 / L_Z) * st
      vz = (AMP6_UR * g_env * dz_fac * c6) * st + &
           hem_sgn * (OM_J * r * dz_fac + AMP6_UL * g_env * dz_fac * c6 - &
                      0.15_R8P * AMP10_UL * g_env * c10 / L_Z) * ct
   else
      u_v = 0.0_R8P ; v_v = 0.0_R8P ; w_v = 0.0_R8P
      ux  = 0.0_R8P ; uy  = -hem_sgn * OM_J * z_fac ; uz = 0.0_R8P
      vx  = hem_sgn * OM_J * z_fac ; vy = 0.0_R8P   ; vz = 0.0_R8P
   endif

   call planetary_metric_point(x=x, y=y, x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2,                  &
                               two_omega_sgn=p%two_omega_sgn, is_conformal=p%is_conformal, cm=p%cm,&
                               cdm=p%cdm, cs=p%cs, m_map=m_map, mx=mx, my=my, f_cor=f_cor)
   zeta_x   = -vz
   zeta_y   =  uz
   zeta_z   = f_cor + m_map * (vx - uy) - v_v * mx + u_v * my
   pv_point = (zeta_x * (m_map * thx) + zeta_y * (m_map * thy) + zeta_z * thz) / rho_v

   q_cell(IQ_R)  = rho_v
   q_cell(IQ_RU) = rho_v * u_v
   q_cell(IQ_RV) = rho_v * v_v
   q_cell(IQ_RW) = rho_v * w_v
   q_cell(IQ_RE) = p_v / (GAMMA_GAS - 1.0_R8P) + 0.5_R8P * rho_v * (u_v * u_v + v_v * v_v + w_v * w_v)
   endsubroutine synth_baroclinic_wave_state

   subroutine test_north_rotating_m6_m10_and_ertel_pv(dump_csv, prefix)
   !< Oracle 1 & 3: North 78.33 deg N multi-ring rotating `m = 6` + `m = 10` wave amplitudes, dual-frame phase speeds
   !< (`Omega_hex` and `Omega_int`), and full 3-D baroclinic Ertel PV `Q_E` recovery (`rel_err <= 1e-6`, `|dcp| <= 1e-4`).
   logical,      intent(in)      :: dump_csv
   character(*), intent(in)      :: prefix
   type(flume_planetary_object)  :: p
   type(flume_polar_diag_object) :: pd
   type(flume_reference_object)  :: units
   real(R8P), allocatable        :: dxyz(:,:), x_cell(:,:), y_cell(:,:), z_cell(:,:), q_host(:,:,:,:,:)
   real(R8P)                     :: phi_ref, r_ref, s_ref, w_r, cp6_ref, cp10_ref, om6, om10, dt_step, t_cur
   real(R8P)                     :: ul6_ex, ul10_ex, ur6_ex, pv_pt, q_dum(NV_B), lam_n, c6_pv, s6_pv, m0_pv
   real(R8P)                     :: err_a6, err_a10, err_ur6, err_leak, err_cp6_hex, err_cp6_int
   real(R8P)                     :: err_cp10_hex, err_cp10_int, err_pv0, err_pv6
   real(R8P)                     :: cp6_hex_ex, cp6_int_ex, cp10_hex_ex, cp10_int_ex, d_om
   integer(I4P)                  :: nb_loc, step, b, k, j, i, ik, ir, itheta, m, u_json

   phi_ref  = 78.33_R8P * PI / 180.0_R8P
   r_ref    = snyder_stereographic_radius(a=SAT_A, b=SAT_B, phi_abs=phi_ref)
   s_ref    = snyder_axis_distance(a=SAT_A, b=SAT_B, phi_abs=phi_ref)
   w_r      = 2.60e6_R8P
   cp6_ref  =  3.25_R8P
   cp10_ref = -7.50_R8P
   om6      = cp6_ref  / s_ref
   om10     = cp10_ref / s_ref
   dt_step  = 900.0_R8P

   call build_distributed_grid(nb_loc=nb_loc, dxyz=dxyz, x_cell=x_cell, y_cell=y_cell, z_cell=z_cell)
   call configure_case(hemisphere='north', r_min=r_ref - 1.50e6_R8P, r_max=r_ref + 1.50e6_R8P, &
                       nr_bins=7_I4P, nz_bins=4_I4P, m_max=14_I4P, p=p, pd=pd)
   if (dump_csv .and. len_trim(prefix) > 0) call pd%open_files(output_basename=prefix, is_restart=.false.)

   allocate(q_host(NV_B, 1 - NGC_B:NI_B + NGC_B, 1 - NGC_B:NJ_B + NGC_B, 1 - NGC_B:NK_B + NGC_B, max(1_I4P, nb_loc)))
   q_host = 1.0_R8P

   do step = 0, 4
      t_cur = real(step, R8P) * dt_step
      do b = 1, nb_loc
         do k = 1 - NGC_B, NK_B + NGC_B
            do j = 1 - NGC_B, NJ_B + NGC_B
               do i = 1 - NGC_B, NI_B + NGC_B
                  call synth_baroclinic_wave_state(hem_sgn=1.0_R8P, x=x_cell(i, b), y=y_cell(j, b), z=z_cell(k, b), &
                                                   t=t_cur, p=p, r_ref=r_ref, w_r=w_r, om6=om6, om10=om10,          &
                                                   q_cell=q_host(:, i, j, k, b), ul6_ex=ul6_ex, ul10_ex=ul10_ex,    &
                                                   ur6_ex=ur6_ex, pv_point=pv_pt)
               enddo
            enddo
         enddo
      enddo
      call evaluate_polar_step(pd=pd, p=p, units=units, it=step * 50_I4P, time=t_cur, gz=G_Z, nb_loc=nb_loc, &
                               dxyz=dxyz, x_cell=x_cell, y_cell=y_cell, z_cell=z_cell, q_host=q_host)
   enddo

   d_om         = pd%omega_frame - pd%omega_int
   err_a6       = 0.0_R8P ; err_a10      = 0.0_R8P ; err_ur6  = 0.0_R8P ; err_leak = 0.0_R8P
   err_cp6_hex  = 0.0_R8P ; err_cp6_int  = 0.0_R8P
   err_cp10_hex = 0.0_R8P ; err_cp10_int = 0.0_R8P
   err_pv0      = 0.0_R8P ; err_pv6      = 0.0_R8P

   do ik = 1, pd%nz_bins
      do ir = 1, pd%nr_bins
         call synth_baroclinic_wave_state(hem_sgn=1.0_R8P, x=pd%r_ring(ir), y=0.0_R8P, z=pd%z_lev(ik), t=t_cur, &
                                          p=p, r_ref=r_ref, w_r=w_r, om6=om6, om10=om10, q_cell=q_dum,          &
                                          ul6_ex=ul6_ex, ul10_ex=ul10_ex, ur6_ex=ur6_ex, pv_point=pv_pt)
         err_a6  = max(err_a6,  abs(pd%last_amp(2, 6,  ir, ik) - ul6_ex)  / ul6_ex)
         err_a10 = max(err_a10, abs(pd%last_amp(2, 10, ir, ik) - ul10_ex) / ul10_ex)
         err_ur6 = max(err_ur6, abs(pd%last_amp(1, 6,  ir, ik) - ur6_ex)  / ur6_ex)
         do m = 1, pd%m_max
            if (m /= 6_I4P .and. m /= 10_I4P) err_leak = max(err_leak, pd%last_amp(2, m, ir, ik) / ul6_ex)
         enddo

         cp6_hex_ex  = om6  * pd%s_cyl_ring(ir)
         cp6_int_ex  = cp6_hex_ex  + d_om * pd%s_cyl_ring(ir)
         cp10_hex_ex = om10 * pd%s_cyl_ring(ir)
         cp10_int_ex = cp10_hex_ex + d_om * pd%s_cyl_ring(ir)

         err_cp6_hex  = max(err_cp6_hex,  abs(pd%last_cp_hex(2, 6,  ir, ik) - cp6_hex_ex))
         err_cp6_int  = max(err_cp6_int,  abs(pd%last_cp_int(2, 6,  ir, ik) - cp6_int_ex))
         err_cp10_hex = max(err_cp10_hex, abs(pd%last_cp_hex(2, 10, ir, ik) - cp10_hex_ex))
         err_cp10_int = max(err_cp10_int, abs(pd%last_cp_int(2, 10, ir, ik) - cp10_int_ex))

         ! Exact analytic Ertel PV Fourier modes m = 0 and m = 6 around the ring
         m0_pv = 0.0_R8P ; c6_pv = 0.0_R8P ; s6_pv = 0.0_R8P
         do itheta = 1, pd%n_theta
            lam_n = 2.0_R8P * PI * real(itheta - 1_I4P, R8P) / real(pd%n_theta, R8P)
            call synth_baroclinic_wave_state(hem_sgn=1.0_R8P, x=pd%x_pt(itheta, ir), y=pd%y_pt(itheta, ir), &
                                             z=pd%z_lev(ik), t=t_cur, p=p, r_ref=r_ref, w_r=w_r, om6=om6,   &
                                             om10=om10, q_cell=q_dum, ul6_ex=ul6_ex, ul10_ex=ul10_ex,       &
                                             ur6_ex=ur6_ex, pv_point=pv_pt)
            m0_pv = m0_pv + pv_pt
            c6_pv = c6_pv + pv_pt * cos(6.0_R8P * lam_n)
            s6_pv = s6_pv + pv_pt * sin(6.0_R8P * lam_n)
         enddo
         m0_pv   = m0_pv / real(pd%n_theta, R8P)
         c6_pv   = 2.0_R8P * c6_pv / real(pd%n_theta, R8P)
         s6_pv   = 2.0_R8P * s6_pv / real(pd%n_theta, R8P)
         err_pv0 = max(err_pv0, abs(pd%last_amp(4, 0, ir, ik) - m0_pv) / abs(m0_pv))
         err_pv6 = max(err_pv6, abs(pd%last_amp(4, 6, ir, ik) - hypot(c6_pv, s6_pv)) / hypot(c6_pv, s6_pv))
      enddo
   enddo

   if (mpih%myrank == 0_I4P) then
      print '(A,4(A,ES11.4))', 'NORTH_AMP', ' rel_m6=', err_a6, ' rel_m10=', err_a10, &
                               ' rel_ur6=', err_ur6, ' leak=', err_leak
      print '(A,4(A,ES11.4))', 'NORTH_CP ', ' dcp6_hex=', err_cp6_hex, ' dcp6_int=', err_cp6_int, &
                               ' dcp10_hex=', err_cp10_hex, ' dcp10_int=', err_cp10_int
      print '(A,2(A,ES11.4))', 'NORTH_PV ', ' rel_pv0=', err_pv0, ' rel_pv6=', err_pv6
   endif

   call check(err_a6       <= 1.0e-6_R8P, 'North m=6 azimuthal amplitude rel_err <= 1e-6')
   call check(err_a10      <= 1.0e-6_R8P, 'North m=10 azimuthal amplitude rel_err <= 1e-6')
   call check(err_ur6      <= 1.0e-6_R8P, 'North m=6 radial velocity amplitude rel_err <= 1e-6')
   call check(err_leak     <= 1.0e-7_R8P, 'North unseeded mode spectral leakage <= 1e-7')
   call check(err_cp6_hex  <= 1.0e-4_R8P, 'North m=6 phase speed error in Omega_hex <= 1e-4 m/s')
   call check(err_cp6_int  <= 1.0e-4_R8P, 'North m=6 phase speed error in Omega_int <= 1e-4 m/s')
   call check(err_cp10_hex <= 1.0e-4_R8P, 'North m=10 phase speed error in Omega_hex <= 1e-4 m/s')
   call check(err_cp10_int <= 1.0e-4_R8P, 'North m=10 phase speed error in Omega_int <= 1e-4 m/s')
   call check(err_pv0      <= 1.0e-6_R8P, 'North 3-D baroclinic Ertel PV zonal-mean rel_err <= 1e-6')
   call check(err_pv6      <= 1.0e-6_R8P, 'North 3-D baroclinic Ertel PV m=6 wave rel_err <= 1e-6')

   if (dump_csv .and. len_trim(prefix) > 0 .and. mpih%myrank == 0_I4P) then
      open(newunit=u_json, file=trim(prefix)//'-exact_summary.json', status='replace', action='write')
      write(u_json, '(A)') '{'
      write(u_json, '(A,ES23.15E3,A)') '  "r_ref_m": ', r_ref, ','
      write(u_json, '(A,ES23.15E3,A)') '  "s_ref_m": ', s_ref, ','
      write(u_json, '(A,ES23.15E3,A)') '  "w_r_m": ', w_r, ','
      write(u_json, '(A,ES23.15E3,A)') '  "cp6_ref_hex_ms": ', cp6_ref, ','
      write(u_json, '(A,ES23.15E3,A)') '  "cp6_ref_int_ms": ', cp6_ref + d_om * s_ref, ','
      write(u_json, '(A,ES23.15E3,A)') '  "cp10_ref_hex_ms": ', cp10_ref, ','
      write(u_json, '(A,ES23.15E3,A)') '  "cp10_ref_int_ms": ', cp10_ref + d_om * s_ref, ','
      write(u_json, '(A,ES23.15E3,A)') '  "err_amp_m6": ', err_a6, ','
      write(u_json, '(A,ES23.15E3,A)') '  "err_amp_m10": ', err_a10, ','
      write(u_json, '(A,ES23.15E3,A)') '  "err_cp6_hex_ms": ', err_cp6_hex, ','
      write(u_json, '(A,ES23.15E3,A)') '  "err_cp6_int_ms": ', err_cp6_int, ','
      write(u_json, '(A,ES23.15E3,A)') '  "err_cp10_hex_ms": ', err_cp10_hex, ','
      write(u_json, '(A,ES23.15E3,A)') '  "err_cp10_int_ms": ', err_cp10_int, ','
      write(u_json, '(A,ES23.15E3,A)') '  "err_pv0": ', err_pv0, ','
      write(u_json, '(A,ES23.15E3)')   '  "err_pv6": ', err_pv6
      write(u_json, '(A)') '}'
      close(u_json)
   endif

   call pd%destroy()
   deallocate(dxyz, x_cell, y_cell, z_cell, q_host)
   endsubroutine test_north_rotating_m6_m10_and_ertel_pv

   subroutine test_south_hemisphere_m10_parity()
   !< Oracle 2: South hemisphere (`hemisphere = south`, `70.0 deg S`) eastward longitude & phase-speed sign parity.
   type(flume_planetary_object)  :: p
   type(flume_polar_diag_object) :: pd
   type(flume_reference_object)  :: units
   real(R8P), allocatable        :: dxyz(:,:), x_cell(:,:), y_cell(:,:), z_cell(:,:), q_host(:,:,:,:,:)
   real(R8P)                     :: phi_ref, r_ref, s_ref, w_r, cp6_ref, cp10_ref, om6, om10, t_cur, d_om
   real(R8P)                     :: ul6_ex, ul10_ex, ur6_ex, pv_pt, q_dum(NV_B), err_a10, err_cp10_hex, err_cp10_int
   integer(I4P)                  :: nb_loc, step, b, k, j, i

   phi_ref  = 74.0_R8P * PI / 180.0_R8P
   r_ref    = snyder_stereographic_radius(a=SAT_A, b=SAT_B, phi_abs=phi_ref)
   s_ref    = snyder_axis_distance(a=SAT_A, b=SAT_B, phi_abs=phi_ref)
   w_r      = 2.60e6_R8P
   cp6_ref  = -2.10_R8P
   cp10_ref =  5.40_R8P
   om6      = cp6_ref  / s_ref
   om10     = cp10_ref / s_ref

   call build_distributed_grid(nb_loc=nb_loc, dxyz=dxyz, x_cell=x_cell, y_cell=y_cell, z_cell=z_cell)
   call configure_case(hemisphere='south', r_min=r_ref, r_max=r_ref, nr_bins=1_I4P, nz_bins=2_I4P, &
                       m_max=12_I4P, p=p, pd=pd)
   allocate(q_host(NV_B, 1 - NGC_B:NI_B + NGC_B, 1 - NGC_B:NJ_B + NGC_B, 1 - NGC_B:NK_B + NGC_B, max(1_I4P, nb_loc)))
   q_host = 1.0_R8P

   do step = 0, 1
      t_cur = real(step, R8P) * 800.0_R8P
      do b = 1, nb_loc
         do k = 1 - NGC_B, NK_B + NGC_B
            do j = 1 - NGC_B, NJ_B + NGC_B
               do i = 1 - NGC_B, NI_B + NGC_B
                  call synth_baroclinic_wave_state(hem_sgn=-1.0_R8P, x=x_cell(i, b), y=y_cell(j, b), z=z_cell(k, b), &
                                                   t=t_cur, p=p, r_ref=r_ref, w_r=w_r, om6=om6, om10=om10,           &
                                                   q_cell=q_host(:, i, j, k, b), ul6_ex=ul6_ex, ul10_ex=ul10_ex,     &
                                                   ur6_ex=ur6_ex, pv_point=pv_pt)
               enddo
            enddo
         enddo
      enddo
      call evaluate_polar_step(pd=pd, p=p, units=units, it=step * 50_I4P, time=t_cur, gz=G_Z, nb_loc=nb_loc, &
                               dxyz=dxyz, x_cell=x_cell, y_cell=y_cell, z_cell=z_cell, q_host=q_host)
   enddo

   d_om = pd%omega_frame - pd%omega_int
   call synth_baroclinic_wave_state(hem_sgn=-1.0_R8P, x=r_ref, y=0.0_R8P, z=pd%z_lev(1), t=t_cur, p=p, r_ref=r_ref, &
                                    w_r=w_r, om6=om6, om10=om10, q_cell=q_dum, ul6_ex=ul6_ex, ul10_ex=ul10_ex,      &
                                    ur6_ex=ur6_ex, pv_point=pv_pt)
   err_a10      = abs(pd%last_amp(2, 10, 1, 1) - ul10_ex) / ul10_ex
   err_cp10_hex = abs(pd%last_cp_hex(2, 10, 1, 1) - cp10_ref)
   err_cp10_int = abs(pd%last_cp_int(2, 10, 1, 1) - (cp10_ref + d_om * s_ref))
   if (mpih%myrank == 0_I4P) print '(A,3(A,ES11.4))', 'SOUTH_M10', ' rel_m10=', err_a10, &
                                   ' dcp10_hex=', err_cp10_hex, ' dcp10_int=', err_cp10_int
   call check(err_a10      <= 1.0e-6_R8P, 'South m=10 azimuthal amplitude rel_err <= 1e-6')
   call check(err_cp10_hex <= 1.0e-4_R8P, 'South m=10 eastward phase speed error in Omega_hex <= 1e-4 m/s')
   call check(err_cp10_int <= 1.0e-4_R8P, 'South m=10 eastward phase speed error in Omega_int <= 1e-4 m/s')

   call pd%destroy()
   deallocate(dxyz, x_cell, y_cell, z_cell, q_host)
   endsubroutine test_south_hemisphere_m10_parity

   subroutine test_lorenz_energy_budget_exact()
   !< Oracle 4: Closed-form verification of Lorenz zonal-mean KE, eddy KE, barotropic Reynolds-stress conversion,
   !< baroclinic buoyancy & vertical-shear conversions, and stratospheric upward pressure-work flux.
   type(flume_planetary_object)  :: p
   type(flume_polar_diag_object) :: pd
   type(flume_reference_object)  :: units
   real(R8P), allocatable        :: dxyz(:,:), x_cell(:,:), y_cell(:,:), z_cell(:,:), q_host(:,:,:,:,:)
   real(R8P), parameter          :: RHO_0   = 0.85_R8P, RHO_A = -0.04_R8P
   real(R8P), parameter          :: P_0     = 6.50e4_R8P, P_A = 450.0_R8P
   real(R8P), parameter          :: OM_0    = 5.0e-6_R8P, ALP_R = 1.8e-12_R8P, ALP_Z = 2.5e-11_R8P
   real(R8P), parameter          :: A_R     = 4.0_R8P, A_L = 7.5_R8P, AW_1 = 0.60_R8P, AW_2 = 0.80_R8P
   real(R8P)                     :: r_c, x, y, z, r2, r, tap, phi_a, s_r, ct, st, lam, c6, s6
   real(R8P)                     :: rho_v, p_v, ur_v, ul_bar, ul_v, w_v, u_v, v_v, wf_bar, dv_phys
   real(R8P)                     :: kz_ex, ke_ex, cbt_ex, cbcb_ex, cbcs_ex, fp_ex
   real(R8P)                     :: e_kz, e_ke, e_cbt, e_cbcb, e_cbcs, e_fp
   integer(I4P)                  :: nb_loc, b, k, j, i, ir, ik

   r_c = 1.35e7_R8P
   call build_distributed_grid(nb_loc=nb_loc, dxyz=dxyz, x_cell=x_cell, y_cell=y_cell, z_cell=z_cell)
   call configure_case(hemisphere='north', r_min=1.15e7_R8P, r_max=1.55e7_R8P, nr_bins=8_I4P, nz_bins=6_I4P, &
                       m_max=8_I4P, p=p, pd=pd)
   allocate(q_host(NV_B, 1 - NGC_B:NI_B + NGC_B, 1 - NGC_B:NJ_B + NGC_B, 1 - NGC_B:NK_B + NGC_B, max(1_I4P, nb_loc)))
   q_host = 1.0_R8P

   do b = 1, nb_loc
      do k = 1 - NGC_B, NK_B + NGC_B
         z = z_cell(k, b)
         do j = 1 - NGC_B, NJ_B + NGC_B
            y = y_cell(j, b)
            do i = 1 - NGC_B, NI_B + NGC_B
               x  = x_cell(i, b)
               r2 = x * x + y * y
               r  = sqrt(r2)
               if (r > 1.0e5_R8P) then
                  ct    = x / r
                  st    = y / r
                  lam   = atan2(y, x)
                  phi_a = snyder_phi_abs_of_radius(a=SAT_A, b=SAT_B, r=r)
                  s_r   = snyder_axis_distance(a=SAT_A, b=SAT_B, phi_abs=phi_a)
                  tap   = 1.0_R8P
                  if (r < 6.0e6_R8P) tap = (r / 6.0e6_R8P)**8
                  c6 = tap * cos(6.0_R8P * lam)
                  s6 = tap * sin(6.0_R8P * lam)
                  rho_v  = RHO_0 + RHO_A * s6
                  p_v    = P_0   + P_A   * s6
                  ul_bar = s_r * (OM_0 + ALP_R * (r - r_c) + ALP_Z * z)
                  ur_v   = A_R * c6
                  ul_v   = ul_bar + A_L * c6
                  w_v    = AW_1 * c6 + AW_2 * s6
                  u_v    = ur_v * ct - ul_v * st
                  v_v    = ur_v * st + ul_v * ct
               else
                  rho_v = RHO_0 ; p_v = P_0
                  u_v   = 0.0_R8P ; v_v = 0.0_R8P ; w_v = 0.0_R8P
               endif
               q_host(IQ_R,  i, j, k, b) = rho_v
               q_host(IQ_RU, i, j, k, b) = rho_v * u_v
               q_host(IQ_RV, i, j, k, b) = rho_v * v_v
               q_host(IQ_RW, i, j, k, b) = rho_v * w_v
               q_host(IQ_RE, i, j, k, b) = p_v / (GAMMA_GAS - 1.0_R8P) + &
                                           0.5_R8P * rho_v * (u_v * u_v + v_v * v_v + w_v * w_v)
            enddo
         enddo
      enddo
   enddo

   call evaluate_polar_step(pd=pd, p=p, units=units, it=0_I4P, time=0.0_R8P, gz=G_Z, nb_loc=nb_loc, &
                            dxyz=dxyz, x_cell=x_cell, y_cell=y_cell, z_cell=z_cell, q_host=q_host)

   wf_bar  = 0.5_R8P * RHO_A * AW_2 / RHO_0
   kz_ex   = 0.0_R8P ; ke_ex   = 0.0_R8P ; cbt_ex = 0.0_R8P
   cbcb_ex = 0.0_R8P ; cbcs_ex = 0.0_R8P ; fp_ex  = 0.0_R8P
   do ik = 1, pd%nz_bins
      do ir = 1, pd%nr_bins
         dv_phys = pd%darea_ring(ir) * pd%dz_bin
         s_r     = pd%s_cyl_ring(ir)
         ul_bar  = s_r * (OM_0 + ALP_R * (pd%r_ring(ir) - r_c) + ALP_Z * pd%z_lev(ik))
         kz_ex   = kz_ex   + 0.5_R8P * RHO_0 * (ul_bar * ul_bar) * dv_phys
         ke_ex   = ke_ex   + 0.5_R8P * (0.5_R8P * RHO_0 * (A_R**2 + A_L**2 + AW_1**2 + AW_2**2) - &
                                        RHO_0 * (wf_bar**2)) * dv_phys
         cbt_ex  = cbt_ex  - (0.5_R8P * RHO_0 * A_R * A_L) * s_r * pd%m_map_ring(ir) * ALP_R * dv_phys
         cbcb_ex = cbcb_ex + G_Z * (0.5_R8P * RHO_A * AW_2) * dv_phys
         cbcs_ex = cbcs_ex - (0.5_R8P * RHO_0 * A_L * AW_1) * (ALP_Z * s_r) * dv_phys
         if (ik == pd%ik_flux_ref) fp_ex = fp_ex + (0.5_R8P * P_A * AW_2) * pd%darea_ring(ir)
      enddo
   enddo

   e_kz   = abs(pd%last_budget(1) - kz_ex)   / abs(kz_ex)
   e_ke   = abs(pd%last_budget(2) - ke_ex)   / abs(ke_ex)
   e_cbt  = abs(pd%last_budget(3) - cbt_ex)  / abs(cbt_ex)
   e_cbcb = abs(pd%last_budget(4) - cbcb_ex) / abs(cbcb_ex)
   e_cbcs = abs(pd%last_budget(5) - cbcs_ex) / abs(cbcs_ex)
   e_fp   = abs(pd%last_budget(7) - fp_ex)   / abs(fp_ex)

   if (mpih%myrank == 0_I4P) then
      print '(A,6(A,ES11.4))', 'BUDGET_ERR', ' kz=', e_kz, ' ke=', e_ke, ' c_bt=', e_cbt, &
                               ' c_bc_b=', e_cbcb, ' c_bc_s=', e_cbcs, ' fp=', e_fp
   endif
   call check(e_kz   <= 1.0e-5_R8P, 'Lorenz zonal-mean kinetic energy K_Z rel_err <= 1e-5')
   call check(e_ke   <= 1.0e-5_R8P, 'Lorenz eddy kinetic energy K_E rel_err <= 1e-5')
   call check(e_cbt  <= 1.0e-5_R8P, 'Lorenz barotropic conversion C_BT rel_err <= 1e-5')
   call check(e_cbcb <= 1.0e-5_R8P, 'Lorenz baroclinic buoyancy conversion C_BC_buoy rel_err <= 1e-5')
   call check(e_cbcs <= 1.0e-5_R8P, 'Lorenz baroclinic shear conversion C_BC_shear rel_err <= 1e-5')
   call check(e_fp   <= 1.0e-5_R8P, 'Stratospheric wave pressure-work flux F_p rel_err <= 1e-5')

   call pd%destroy()
   deallocate(dxyz, x_cell, y_cell, z_cell, q_host)
   endsubroutine test_lorenz_energy_budget_exact

endprogram test_polar_diag
