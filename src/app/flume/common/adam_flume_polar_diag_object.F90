!< ADAM, FLUME in-situ polar azimuthal FFT, phase-drift, Ertel PV, and Lorenz energy-budget diagnostics (#186, 4.1).
module adam_flume_polar_diag_object
!< ADAM, FLUME in-situ polar azimuthal FFT, phase-drift, Ertel PV, and Lorenz energy-budget diagnostics (#186, 4.1).
!<
!< Optional `[polar_diagnostics]` section computing ring-wise azimuthal Fourier spectra (`m = 0..m_max`), unwrapped
!< modal phases, simultaneous vertex phase speeds `c_{p,m}` in the simulation rotating frame (`Omega_hex`) and the
!< deep-interior frame (`Omega_int`), 3-D oblate conformal Ertel potential vorticity `Q_E = (zeta_a . grad theta)/rho`
!< (or 2-D shallow-water PV `(f_cor + zeta_z)/H` on barotropic/isothermal RSW), and annulus-integrated Lorenz
!< barotropic/baroclinic eddy-mean kinetic-energy conversion budgets directly in place on CPU or GPU device memory,
!< streaming compact CSV rows to `<output_basename>-polar_spectra.csv` and `<output_basename>-polar_budget.csv`.

use :: adam_ini_library,             only : ini_check, ini_get
use :: adam_mpih_global,             only : mpih
use :: adam_flume_parameters,        only : has_inert_energy
use :: adam_flume_planetary_library, only : PLANETARY_NCOEF, snyder_axis_distance, snyder_conformal_factor, &
                                            snyder_phi_abs_of_radius
use :: adam_flume_planetary_object,  only : flume_planetary_object
use :: adam_flume_reference_object,  only : flume_reference_object
use :: finer,                        only : file_ini
use :: mpi
use :: penf,                         only : I4P, R8P, str

implicit none
private
public :: POLAR_NFLD
public :: POLAR_NSAMP
public :: POLAR_NZM
public :: POLAR_NEDDY
public :: POLAR_STENCIL_MAX
public :: flume_polar_diag_object
public :: lagrange_weights_1d
public :: polar_diag_finalize_zmean

integer(I4P),      parameter :: POLAR_NFLD        = 4_I4P  !< Spectral fields: `1=u_r, 2=u_east, 3=p_or_H, 4=PV`.
integer(I4P),      parameter :: POLAR_NSAMP       = 7_I4P  !< Ring samples: `1=rho, 2=u_r, 3=u_east, 4=w, 5=p, 6=theta, 7=PV`.
integer(I4P),      parameter :: POLAR_NZM         = 6_I4P  !< Zonal means: `1=rho, 2=u_r, 3=u_east, 4=w, 5=p, 6=w_vol`.
integer(I4P),      parameter :: POLAR_NEDDY       = 7_I4P  !< Eddy moments: `ke, ru_ru_l, ru_r2, ru_lw, ru_rw, rhop_w, pp_w`.
integer(I4P),      parameter :: POLAR_STENCIL_MAX = 8_I4P  !< Maximum 1-D Lagrange interpolation stencil width (`ngc >= 4`).
character(len=17), parameter :: INI_SECTION_NAME  = 'polar_diagnostics' !< INI section name.
real(R8P),         parameter :: PI                = acos(-1.0_R8P)      !< Pi.

type :: flume_polar_diag_object
   !< FLUME in-situ polar azimuthal FFT, phase-drift, Ertel PV, and energy-budget configuration and host state.
   logical               :: is_active=.false.          !< Diagnostic enabled (`save_frequency > 0`).
   logical               :: is_2d=.false.              !< 2-D horizontal run (`null_z` or `nk == 1`).
   logical               :: is_rsw=.false.             !< Barotropic/isothermal shallow-water PV mode (`(f + zeta)/H`).
   logical               :: has_prev=.false.           !< Previous diagnostic snapshot available for `c_p` unwrapping.
   integer(I4P)          :: save_frequency=0_I4P       !< Diagnostic sampling cadence in steps (`<= 0`: disabled).
   integer(I4P)          :: nr_bins=16_I4P             !< Number of stereographic radial rings (`1..128`).
   integer(I4P)          :: nz_bins=0_I4P              !< Number of vertical diagnostic planes (`1..160`).
   integer(I4P)          :: n_theta=128_I4P            !< Uniform azimuthal nodes per ring (`16..512`, even).
   integer(I4P)          :: m_max=12_I4P               !< Highest azimuthal wavenumber recorded (`1..32`).
   integer(I4P)          :: ik_flux_ref=1_I4P          !< Vertical bin index nearest `z_flux_ref`.
   integer(I4P)          :: mapped_build=-1_I4P        !< `maps%ghost_maps_build` for which `ring_blk` was built.
   integer(I4P)          :: spectra_unit=0_I4P         !< CSV file unit for `<basename>-polar_spectra.csv` (rank 0).
   integer(I4P)          :: budget_unit=0_I4P          !< CSV file unit for `<basename>-polar_budget.csv` (rank 0).
   real(R8P)             :: r_min=0.0_R8P              !< Inner stereographic ring radius.
   real(R8P)             :: r_max=0.0_R8P              !< Outer stereographic ring radius.
   real(R8P)             :: dr_bin=0.0_R8P             !< Radial annulus width `(r_max - r_min) / nr_bins`.
   real(R8P)             :: dz_bin=1.0_R8P             !< Vertical bin thickness `(emax_z - emin_z) / nz_bins`.
   real(R8P)             :: p_ref=1.0_R8P              !< Reference pressure `p_0` in `theta = T (p_0 / p)^(R/cp)`.
   real(R8P)             :: z_flux_ref=0.0_R8P         !< Target altitude for upward wave flux `int <p' w'> dA`.
   logical               :: has_z_flux_ref=.false.     !< True when `z_flux_ref` was explicitly set in INI.
   real(R8P)             :: omega_frame=0.0_R8P        !< Simulation rotating-frame angular speed (`Omega_hex`).
   real(R8P)             :: omega_int=0.0_R8P          !< Deep-interior reference angular speed (`Omega_int`).
   real(R8P)             :: prev_time=0.0_R8P          !< Code time of previous diagnostic sample.
   real(R8P), allocatable :: r_ring(:)                 !< Ring stereographic radii `[1:nr_bins]`.
   real(R8P), allocatable :: lat_deg_ring(:)           !< Ring signed planetographic latitudes [deg] `[1:nr_bins]`.
   real(R8P), allocatable :: s_cyl_ring(:)             !< Ring cylindrical spin-axis distances `s(r)` `[1:nr_bins]`.
   real(R8P), allocatable :: m_map_ring(:)             !< Ring conformal map factors `m_map(r)` `[1:nr_bins]`.
   real(R8P), allocatable :: darea_ring(:)             !< Ring physical annulus areas `2 pi r dr / m_map^2` `[1:nr_bins]`.
   real(R8P), allocatable :: z_lev(:)                  !< Vertical plane coordinates `[1:nz_bins]`.
   real(R8P), allocatable :: x_pt(:,:)                 !< Ring point x coordinates `[1:n_theta, 1:nr_bins]`.
   real(R8P), allocatable :: y_pt(:,:)                 !< Ring point y coordinates `[1:n_theta, 1:nr_bins]`.
   real(R8P), allocatable :: ct_pt(:)                  !< Chart `cos(theta_n)` at ring points `[1:n_theta]`.
   real(R8P), allocatable :: st_pt(:)                  !< Chart `sin(theta_n)` at ring points `[1:n_theta]`.
   real(R8P), allocatable :: cos_tab(:,:)              !< DFT `cos(m lambda_n)` table `[1:n_theta, 0:m_max]`.
   real(R8P), allocatable :: sin_tab(:,:)              !< DFT `sin(m lambda_n)` table `[1:n_theta, 0:m_max]`.
   integer(I4P), allocatable :: ring_blk(:,:,:)        !< Unique local owning block (`0` if non-local) `[n_theta, nr, nz]`.
   real(R8P), allocatable :: prev_spec(:,:,:,:,:)      !< Previous `(C_m, S_m)` `[2, POLAR_NFLD, 0:m_max, nr, nz]`.
   real(R8P), allocatable :: last_amp(:,:,:,:)         !< Latest modal amplitudes `[POLAR_NFLD, 0:m_max, nr, nz]`.
   real(R8P), allocatable :: last_phase(:,:,:,:)       !< Latest modal phases [rad] `[POLAR_NFLD, 0:m_max, nr, nz]`.
   real(R8P), allocatable :: last_cp_hex(:,:,:,:)      !< Latest `c_p` in `Omega_hex` `[POLAR_NFLD, 0:m_max, nr, nz]`.
   real(R8P), allocatable :: last_cp_int(:,:,:,:)      !< Latest `c_p` in `Omega_int` `[POLAR_NFLD, 0:m_max, nr, nz]`.
   real(R8P)             :: last_budget(8)=0.0_R8P     !< Latest `(K_Z, K_E, C_BT, C_BC_buoy, C_BC_sh, C_BC, F_p, z_f)`.
   contains
      procedure, pass(self) :: close_files       !< Close open CSV files on rank 0.
      procedure, pass(self) :: description       !< Return pretty-printed configuration summary.
      procedure, pass(self) :: destroy           !< Deallocate all host tables and close files.
      procedure, pass(self) :: load_from_file    !< Parse `[polar_diagnostics]` options.
      procedure, pass(self) :: open_files        !< Open CSV files and write headers on rank 0.
      procedure, pass(self) :: process_and_write !< Unwrap phase speeds, integrate Lorenz budgets, and write CSV rows.
      procedure, pass(self) :: rebuild_ring_map  !< Build MPI-unique `(itheta, ir, ik) -> block` ownership table.
      procedure, pass(self) :: setup_grid        !< Build ring geometry and DFT trigonometric tables once `[grid]` exists.
endtype flume_polar_diag_object

contains
   pure subroutine lagrange_weights_1d(npts, xi, w, dw)
   !< Compute 1-D Lagrange interpolation weights `w(1..npts)` and first-derivative weights `dw(1..npts)` (unit grid
   !< spacing) on integer stencil nodes `t_a = real(a - 1, R8P)` (`a = 1..npts`) at local coordinate `xi`, using the
   !< singularity-free sum-of-products derivative form (exact even when `xi` lands directly on a stencil node).
   integer(I4P), intent(in)  :: npts                  !< Active stencil points (`1 <= npts <= POLAR_STENCIL_MAX`).
   real(R8P),    intent(in)  :: xi                    !< Evaluation offset from node `1` in cell units.
   real(R8P),    intent(out) :: w(POLAR_STENCIL_MAX)  !< Interpolation weights (`1..npts`).
   real(R8P),    intent(out) :: dw(POLAR_STENCIL_MAX) !< First-derivative weights (`1..npts`, unit spacing).
   real(R8P)                 :: ta, tb, tc, inv_den, prod_w, prod_d, sum_d
   integer(I4P)              :: a, b, c
   !$acc routine seq
   !$omp declare target

   do a = 1, POLAR_STENCIL_MAX
      w(a)  = 0.0_R8P
      dw(a) = 0.0_R8P
   enddo
   if (npts <= 1_I4P) then
      w(1) = 1.0_R8P
      return
   endif
   do a = 1, npts
      ta      = real(a - 1_I4P, R8P)
      inv_den = 1.0_R8P
      prod_w  = 1.0_R8P
      do b = 1, npts
         if (b /= a) then
            tb      = real(b - 1_I4P, R8P)
            inv_den = inv_den / (ta - tb)
            prod_w  = prod_w * (xi - tb)
         endif
      enddo
      w(a) = prod_w * inv_den
      sum_d = 0.0_R8P
      do c = 1, npts
         if (c /= a) then
            tc     = real(c - 1_I4P, R8P)
            prod_d = 1.0_R8P
            do b = 1, npts
               if (b /= a .and. b /= c) then
                  tb     = real(b - 1_I4P, R8P)
                  prod_d = prod_d * (xi - tb)
               endif
            enddo
            sum_d = sum_d + prod_d
         endif
      enddo
      dw(a) = sum_d * inv_den
   enddo
   endsubroutine lagrange_weights_1d

   function description(self) result(desc)
   !< Return pretty-formatted `[polar_diagnostics]` summary.
   class(flume_polar_diag_object), intent(in) :: self             !< Polar diagnostics object.
   character(len=:), allocatable              :: desc             !< Description string.
   character(len=1), parameter                :: NL=new_line('a') !< Newline character.

   if (.not.self%is_active) then
      desc = mpih%myrankstr//'  polar_diag:      none'
      return
   endif
   desc = mpih%myrankstr//'  polar_diag:      every '//trim(str(self%save_frequency, .true.))//' steps, nr '// &
          trim(str(self%nr_bins, .true.))//' in ['//trim(str(self%r_min))//', '//trim(str(self%r_max))//       &
          '], nz '//trim(str(self%nz_bins, .true.))//', n_theta '//trim(str(self%n_theta, .true.))//           &
          ', m_max '//trim(str(self%m_max, .true.))//NL//                                                      &
          mpih%myrankstr//'  polar_diag frames: omega_hex '//trim(str(self%omega_frame))//                     &
          ', omega_int '//trim(str(self%omega_int))
   endfunction description

   subroutine load_from_file(self, file_parameters, planetary, model, default_p_ref)
   !< Parse `[polar_diagnostics]` options and bind reference rotation rates `Omega_hex` and `Omega_int`.
   class(flume_polar_diag_object), intent(inout) :: self            !< Polar diagnostics object.
   type(file_ini),                 intent(in)    :: file_parameters !< Loaded INI handler.
   type(flume_planetary_object),   intent(in)    :: planetary       !< Loaded `[planetary]` object.
   integer(I4P),                   intent(in)    :: model           !< FLUME physical model id.
   real(R8P),                      intent(in)    :: default_p_ref   !< Fallback reference pressure `p_0`.
   real(R8P), parameter                          :: UNSET = -0.5_R8P * huge(1.0_R8P)
   real(R8P)                                     :: p_in, per_int, om_int, z_in
   logical                                       :: has_per, has_om

   call self%destroy()
   if (.not.file_parameters%has_section(section_name=INI_SECTION_NAME)) return

   call ini_get(file_parameters, INI_SECTION_NAME, 'save_frequency',           self%save_frequency, default=0_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'r_min',                    self%r_min,          default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'r_max',                    self%r_max,          default=0.0_R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'nr_bins',                  self%nr_bins,        default=16_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'nz_bins',                  self%nz_bins,        default=0_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'n_theta',                  self%n_theta,        default=128_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'm_max',                    self%m_max,          default=12_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'p_ref',                    p_in,                default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'z_flux_ref',               z_in,                default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'interior_rotation_period', per_int,             default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'interior_omega',           om_int,              default=UNSET)
   call ini_check()

   if (self%save_frequency <= 0_I4P) return
   if (.not.planetary%is_active) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] requires an active [planetary] section (issue #186, 4.1)')
   if (.not.(self%r_min > 0.0_R8P .and. self%r_max >= self%r_min)) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] requires 0 < r_min <= r_max')
   if (self%nr_bins < 1_I4P .or. self%nr_bins > 128_I4P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(nr_bins) must lie in 1..128')
   if (self%nr_bins > 1_I4P .and. .not.(self%r_max > self%r_min)) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] nr_bins > 1 requires r_max > r_min')
   if (self%nz_bins < 0_I4P .or. self%nz_bins > 160_I4P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(nz_bins) must lie in 0..160')
   if (self%n_theta < 16_I4P .or. self%n_theta > 512_I4P .or. mod(self%n_theta, 2_I4P) /= 0_I4P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(n_theta) must be an even integer in 16..512')
   if (self%m_max < 1_I4P .or. self%m_max > 32_I4P .or. 2_I4P * self%m_max >= self%n_theta) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(m_max) must lie in 1..min(32, n_theta/2 - 1)')

   self%is_active = .true.
   self%is_rsw    = has_inert_energy(model)
   if (p_in > 0.5_R8P * UNSET) then
      if (.not.(p_in > 0.0_R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(p_ref) must be > 0')
      self%p_ref = p_in
   else
      self%p_ref = merge(default_p_ref, 1.0_R8P, default_p_ref > 0.0_R8P)
   endif
   self%has_z_flux_ref = z_in > 0.5_R8P * UNSET
   if (self%has_z_flux_ref) self%z_flux_ref = z_in

   has_per = per_int > 0.5_R8P * UNSET
   has_om  = om_int  > 0.5_R8P * UNSET
   if (has_per .and. has_om) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] takes either interior_rotation_period or interior_omega, not both')
   self%omega_frame = planetary%omega_frame
   if (has_per) then
      if (.not.(per_int > 0.0_R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(interior_rotation_period) must be > 0')
      self%omega_int = 2.0_R8P * PI / per_int
   elseif (has_om) then
      if (om_int < 0.0_R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(interior_omega) must be >= 0')
      self%omega_int = om_int
   else
      self%omega_int = planetary%omega_frame + planetary%delta_omega_deep
   endif
   endsubroutine load_from_file

   subroutine setup_grid(self, domain_emin, domain_emax, null_xyz, nk_block, ngc, planetary)
   !< Build stereographic ring coordinates, oblate Snyder latitude/axis-distance tables, and azimuthal DFT basis tables.
   class(flume_polar_diag_object), intent(inout) :: self           !< Polar diagnostics object.
   real(R8P),                      intent(in)    :: domain_emin(3) !< Domain minimum corner.
   real(R8P),                      intent(in)    :: domain_emax(3) !< Domain maximum corner.
   logical,                        intent(in)    :: null_xyz(3)    !< Grid null-axis flags.
   integer(I4P),                   intent(in)    :: nk_block, ngc  !< Block `nk` and ghost width `ngc`.
   type(flume_planetary_object),   intent(in)    :: planetary      !< `[planetary]` metric configuration.
   real(R8P)                                     :: r_box_x, r_box_y, r_box, phi_abs, lam_n, th_n, dz_dom
   integer(I4P)                                  :: ir, ik, itheta, m, ierr

   if (.not.self%is_active) return
   if (ngc < 2_I4P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] requires [grid].(ngc) >= 2')
   r_box_x = min(abs(domain_emin(1) - planetary%x0), abs(domain_emax(1) - planetary%x0))
   r_box_y = min(abs(domain_emin(2) - planetary%y0), abs(domain_emax(2) - planetary%y0))
   r_box   = min(r_box_x, r_box_y)
   if (self%r_max >= r_box) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(r_max) must lie strictly inside the x-y domain box')

   self%is_2d = null_xyz(3) .or. (nk_block <= 1_I4P)
   dz_dom     = domain_emax(3) - domain_emin(3)
   if (self%is_2d) then
      self%nz_bins = 1_I4P
      self%dz_bin  = dz_dom
   else
      if (self%nz_bins <= 0_I4P) self%nz_bins = min(nk_block, 16_I4P)
      self%dz_bin = dz_dom / real(self%nz_bins, R8P)
   endif

   if (self%nr_bins == 1_I4P .and. self%r_max == self%r_min) then
      self%dr_bin = max(1.0e-3_R8P * self%r_min, 1.0e-12_R8P)
   else
      self%dr_bin = (self%r_max - self%r_min) / real(self%nr_bins, R8P)
   endif

   allocate(self%r_ring(self%nr_bins), self%lat_deg_ring(self%nr_bins), self%s_cyl_ring(self%nr_bins),          &
            self%m_map_ring(self%nr_bins), self%darea_ring(self%nr_bins), self%z_lev(self%nz_bins),             &
            self%x_pt(self%n_theta, self%nr_bins), self%y_pt(self%n_theta, self%nr_bins),                       &
            self%ct_pt(self%n_theta), self%st_pt(self%n_theta),                                                 &
            self%cos_tab(self%n_theta, 0:self%m_max), self%sin_tab(self%n_theta, 0:self%m_max),                 &
            self%ring_blk(self%n_theta, self%nr_bins, self%nz_bins),                                            &
            self%prev_spec(2, POLAR_NFLD, 0:self%m_max, self%nr_bins, self%nz_bins),                            &
            self%last_amp(POLAR_NFLD, 0:self%m_max, self%nr_bins, self%nz_bins),                                &
            self%last_phase(POLAR_NFLD, 0:self%m_max, self%nr_bins, self%nz_bins),                              &
            self%last_cp_hex(POLAR_NFLD, 0:self%m_max, self%nr_bins, self%nz_bins),                             &
            self%last_cp_int(POLAR_NFLD, 0:self%m_max, self%nr_bins, self%nz_bins), stat=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate [polar_diagnostics] host tables')

   do ir = 1, self%nr_bins
      if (self%nr_bins == 1_I4P .and. self%r_max == self%r_min) then
         self%r_ring(ir) = self%r_min
      else
         self%r_ring(ir) = self%r_min + (real(ir, R8P) - 0.5_R8P) * self%dr_bin
      endif
      if (planetary%is_conformal) then
         phi_abs = snyder_phi_abs_of_radius(a=planetary%a, b=planetary%b, r=self%r_ring(ir))
         self%lat_deg_ring(ir) = planetary%hemisphere_sign * phi_abs * 180.0_R8P / PI
         self%s_cyl_ring(ir)   = snyder_axis_distance(a=planetary%a, b=planetary%b, phi_abs=phi_abs)
         self%m_map_ring(ir)   = snyder_conformal_factor(a=planetary%a, b=planetary%b, phi_abs=phi_abs)
      else
         self%lat_deg_ring(ir) = planetary%hemisphere_sign * planetary%ref_latitude_deg
         self%s_cyl_ring(ir)   = self%r_ring(ir)
         self%m_map_ring(ir)   = 1.0_R8P
      endif
      self%darea_ring(ir) = (2.0_R8P * PI * self%r_ring(ir) * self%dr_bin) / (self%m_map_ring(ir)**2)
   enddo

   do ik = 1, self%nz_bins
      if (self%is_2d) then
         self%z_lev(ik) = 0.5_R8P * (domain_emin(3) + domain_emax(3))
      else
         self%z_lev(ik) = domain_emin(3) + (real(ik, R8P) - 0.5_R8P) * self%dz_bin
      endif
   enddo
   if (.not.self%has_z_flux_ref) self%z_flux_ref = domain_emin(3) + 0.65_R8P * dz_dom
   self%ik_flux_ref = 1_I4P
   do ik = 2, self%nz_bins
      if (abs(self%z_lev(ik) - self%z_flux_ref) < abs(self%z_lev(self%ik_flux_ref) - self%z_flux_ref)) &
         self%ik_flux_ref = ik
   enddo

   ! Sample uniformly in physical eastward longitude `lambda_n = 2 pi (n - 1) / n_theta`, mapped to chart angle
   ! `theta_n = hemisphere_sign * lambda_n` so `cos(m lambda - Phi_m)` has Eastward `c_p > 0` in BOTH hemispheres.
   do itheta = 1, self%n_theta
      lam_n              = 2.0_R8P * PI * real(itheta - 1_I4P, R8P) / real(self%n_theta, R8P)
      th_n               = planetary%hemisphere_sign * lam_n
      self%ct_pt(itheta) = cos(th_n)
      self%st_pt(itheta) = sin(th_n)
      do ir = 1, self%nr_bins
         self%x_pt(itheta, ir) = planetary%x0 + self%r_ring(ir) * self%ct_pt(itheta)
         self%y_pt(itheta, ir) = planetary%y0 + self%r_ring(ir) * self%st_pt(itheta)
      enddo
      do m = 0, self%m_max
         self%cos_tab(itheta, m) = cos(real(m, R8P) * lam_n)
         self%sin_tab(itheta, m) = sin(real(m, R8P) * lam_n)
      enddo
   enddo

   self%ring_blk     = 0_I4P
   self%prev_spec    = 0.0_R8P
   self%last_amp     = 0.0_R8P
   self%last_phase   = 0.0_R8P
   self%last_cp_hex  = 0.0_R8P
   self%last_cp_int  = 0.0_R8P
   self%last_budget  = 0.0_R8P
   self%has_prev     = .false.
   self%mapped_build = -1_I4P
   endsubroutine setup_grid

   subroutine rebuild_ring_map(self, ni, nj, nk, ngc, blocks_number, dxyz, x_cell, y_cell, z_cell, ghost_maps_build)
   !< Assign each `(itheta, ir, ik)` polar sample point to strictly one global `(rank, local_block)` owner across
   !< `MPI_COMM_WORLD`, eliminating any floating-point tie or gap on shared block faces.
   class(flume_polar_diag_object), intent(inout) :: self                         !< Polar diagnostics object.
   integer(I4P),                   intent(in)    :: ni, nj, nk, ngc              !< Block dimensions and ghost width.
   integer(I4P),                   intent(in)    :: blocks_number                !< Local active leaf blocks.
   real(R8P),                      intent(in)    :: dxyz(1:,1:)                  !< Block spacings `[3, nb]`.
   real(R8P),                      intent(in)    :: x_cell(1-ngc:,1:)            !< Cell centers x.
   real(R8P),                      intent(in)    :: y_cell(1-ngc:,1:)            !< Cell centers y.
   real(R8P),                      intent(in)    :: z_cell(1-ngc:,1:)            !< Cell centers z.
   integer(I4P),                   intent(in)    :: ghost_maps_build             !< Current `maps%ghost_maps_build`.
   integer(I4P), allocatable                     :: cand_blk(:,:,:), win_rank(:,:,:)
   real(R8P)                                     :: xb0, xb1, yb0, yb1, zb0, zb1, eps_x, eps_y, eps_z, xp, yp, zp
   integer(I4P)                                  :: b, ik, ir, itheta, ntot, n_missing, ierr

   if (.not.self%is_active) return
   ntot = self%n_theta * self%nr_bins * self%nz_bins
   allocate(cand_blk(self%n_theta, self%nr_bins, self%nz_bins), &
            win_rank(self%n_theta, self%nr_bins, self%nz_bins))
   cand_blk = 0_I4P
   win_rank = huge(1_I4P)

   do b = 1, blocks_number
      eps_x = 1.0e-11_R8P * dxyz(1, b)
      eps_y = 1.0e-11_R8P * dxyz(2, b)
      eps_z = 1.0e-11_R8P * dxyz(3, b)
      xb0   = x_cell(1,  b) - 0.5_R8P * dxyz(1, b) - eps_x
      xb1   = x_cell(ni, b) + 0.5_R8P * dxyz(1, b) + eps_x
      yb0   = y_cell(1,  b) - 0.5_R8P * dxyz(2, b) - eps_y
      yb1   = y_cell(nj, b) + 0.5_R8P * dxyz(2, b) + eps_y
      zb0   = z_cell(1,  b) - 0.5_R8P * dxyz(3, b) - eps_z
      zb1   = z_cell(nk, b) + 0.5_R8P * dxyz(3, b) + eps_z
      do ik = 1, self%nz_bins
         zp = self%z_lev(ik)
         if (.not.self%is_2d .and. (zp < zb0 .or. zp > zb1)) cycle
         do ir = 1, self%nr_bins
            do itheta = 1, self%n_theta
               if (cand_blk(itheta, ir, ik) /= 0_I4P) cycle
               xp = self%x_pt(itheta, ir)
               yp = self%y_pt(itheta, ir)
               if (xp >= xb0 .and. xp <= xb1 .and. yp >= yb0 .and. yp <= yb1) then
                  cand_blk(itheta, ir, ik) = b
                  win_rank(itheta, ir, ik) = mpih%myrank
               endif
            enddo
         enddo
      enddo
   enddo

   call MPI_ALLREDUCE(MPI_IN_PLACE, win_rank, ntot, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr)
   n_missing = count(win_rank == huge(1_I4P))
   if (n_missing > 0_I4P) &
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] '//trim(str(n_missing, .true.))// &
                               ' ring sample points fell outside all grid blocks')

   self%ring_blk = 0_I4P
   where (win_rank == mpih%myrank) self%ring_blk = cand_blk
   self%mapped_build = ghost_maps_build
   deallocate(cand_blk, win_rank)
   endsubroutine rebuild_ring_map

   subroutine open_files(self, output_basename, is_restart)
   !< Open `<output_basename>-polar_spectra.csv` and `<output_basename>-polar_budget.csv` on rank 0.
   class(flume_polar_diag_object), intent(inout) :: self            !< Polar diagnostics object.
   character(*),                   intent(in)    :: output_basename !< Simulation output basename.
   logical,                        intent(in)    :: is_restart      !< Append without rewriting headers on restart.

   if (.not.self%is_active) return
   if (mpih%myrank /= 0_I4P) return
   if (is_restart) then
      open(newunit=self%spectra_unit, file=trim(output_basename)//'-polar_spectra.csv', &
           status='unknown', position='append', action='write')
      open(newunit=self%budget_unit, file=trim(output_basename)//'-polar_budget.csv', &
           status='unknown', position='append', action='write')
   else
      open(newunit=self%spectra_unit, file=trim(output_basename)//'-polar_spectra.csv', &
           status='replace', action='write')
      write(self%spectra_unit, '(A)') 'it,time,ir,ik,r,lat_deg,s_cyl,z,m,amp_ur,amp_utheta,amp_p,amp_pv,'// &
                                      'phase_utheta,phase_pv,cp_hex_utheta,cp_int_utheta,cp_hex_pv,cp_int_pv'
      open(newunit=self%budget_unit, file=trim(output_basename)//'-polar_budget.csv', &
           status='replace', action='write')
      write(self%budget_unit, '(A)') 'it,time,kz,ke,c_bt,c_bc_buoy,c_bc_shear,c_bc,fp_strat,z_strat'
   endif
   endsubroutine open_files

   subroutine close_files(self)
   !< Close open CSV units on rank 0.
   class(flume_polar_diag_object), intent(inout) :: self    !< Polar diagnostics object.
   logical                                       :: is_open !< Unit open state.

   if (mpih%myrank /= 0_I4P) return
   if (self%spectra_unit /= 0_I4P) then
      inquire(unit=self%spectra_unit, opened=is_open)
      if (is_open) close(self%spectra_unit)
      self%spectra_unit = 0_I4P
   endif
   if (self%budget_unit /= 0_I4P) then
      inquire(unit=self%budget_unit, opened=is_open)
      if (is_open) close(self%budget_unit)
      self%budget_unit = 0_I4P
   endif
   endsubroutine close_files

   subroutine process_and_write(self, it, time, gz_code, units, spec_global, zmean_global, eddy_global)
   !< Compute modal amplitudes, unwrapped phases, dual-frame vertex phase speeds (`Omega_hex` and `Omega_int`), and
   !< volume-integrated Lorenz barotropic/baroclinic energy conversions from MPI-reduced ring tables, and stream CSVs.
   class(flume_polar_diag_object), intent(inout) :: self                            !< Polar diagnostics object.
   integer(I4P),                   intent(in)    :: it                              !< Time iteration.
   real(R8P),                      intent(in)    :: time                            !< Code time.
   real(R8P),                      intent(in)    :: gz_code                         !< Vertical gravity `g_z` (code units).
   type(flume_reference_object),   intent(in)    :: units                           !< Reference units converter.
   real(R8P),                      intent(in)    :: spec_global(2,POLAR_NFLD,0:self%m_max,self%nr_bins,self%nz_bins)
   real(R8P),                      intent(in)    :: zmean_global(POLAR_NZM,self%nr_bins,self%nz_bins)
   real(R8P),                      intent(in)    :: eddy_global(POLAR_NEDDY,self%nr_bins,self%nz_bins)
   real(R8P)                                     :: f_len, f_time, f_vel, f_p, f_pv, f_energy, f_power
   real(R8P)                                     :: dt_samp, d_om, cn, sn, co, so, dphi, s_r, dv_phys
   real(R8P)                                     :: om_bar(self%nr_bins, self%nz_bins)
   real(R8P)                                     :: ur_bar(self%nr_bins, self%nz_bins)
   real(R8P)                                     :: ul_bar(self%nr_bins, self%nz_bins)
   real(R8P)                                     :: dom_dr, dur_dr, dul_dz, dur_dz
   real(R8P)                                     :: kz, ke, c_bt, c_bc_b, c_bc_s, c_bc, fp_st, t_out
   integer(I4P)                                  :: ik, ir, m, iv
   logical                                       :: can_unwrap

   if (.not.self%is_active) return

   f_len    = units%length_output()
   f_time   = units%time_output()
   f_vel    = units%variable_output('u')
   f_p      = merge(units%variable_output('r'), units%variable_output('p'), self%is_rsw)
   f_pv     = 1.0_R8P
   f_energy = 1.0_R8P
   f_power  = 1.0_R8P
   if (units%dimensional_output) then
      if (self%is_rsw) then
         f_pv = units%velocity / (units%density * units%length)
      else
         f_pv = (units%velocity**3) / (units%density * (units%length**2) * units%gas_constant)
      endif
      f_energy = units%scale([3_I4P, 2_I4P, 2_I4P])
      f_power  = units%scale([2_I4P, 3_I4P, 2_I4P])
   endif

   dt_samp    = time - self%prev_time
   can_unwrap = self%has_prev .and. (dt_samp > 1.0e-14_R8P)
   d_om       = self%omega_frame - self%omega_int

   do ik = 1, self%nz_bins
      do ir = 1, self%nr_bins
         s_r = self%s_cyl_ring(ir)
         do iv = 1, POLAR_NFLD
            self%last_amp(iv, 0, ir, ik)    = spec_global(1, iv, 0, ir, ik)
            self%last_phase(iv, 0, ir, ik)  = 0.0_R8P
            self%last_cp_hex(iv, 0, ir, ik) = 0.0_R8P
            self%last_cp_int(iv, 0, ir, ik) = 0.0_R8P
            do m = 1, self%m_max
               cn = spec_global(1, iv, m, ir, ik)
               sn = spec_global(2, iv, m, ir, ik)
               self%last_amp(iv, m, ir, ik)   = hypot(cn, sn)
               self%last_phase(iv, m, ir, ik) = atan2(sn, cn)
               if (can_unwrap) then
                  co   = self%prev_spec(1, iv, m, ir, ik)
                  so   = self%prev_spec(2, iv, m, ir, ik)
                  dphi = atan2(sn * co - cn * so, cn * co + sn * so)
                  self%last_cp_hex(iv, m, ir, ik) = s_r * dphi / (real(m, R8P) * dt_samp)
                  self%last_cp_int(iv, m, ir, ik) = self%last_cp_hex(iv, m, ir, ik) + d_om * s_r
               else
                  self%last_cp_hex(iv, m, ir, ik) = 0.0_R8P
                  self%last_cp_int(iv, m, ir, ik) = 0.0_R8P
               endif
            enddo
         enddo

         ur_bar(ir, ik) = zmean_global(2, ir, ik)
         ul_bar(ir, ik) = zmean_global(3, ir, ik)
         om_bar(ir, ik) = ul_bar(ir, ik) / max(s_r, 1.0e-30_R8P)
      enddo
   enddo

   ! Lorenz annulus-integrated kinetic-energy and barotropic/baroclinic conversion budgets (code units -> output units)
   kz     = 0.0_R8P
   ke     = 0.0_R8P
   c_bt   = 0.0_R8P
   c_bc_b = 0.0_R8P
   c_bc_s = 0.0_R8P
   fp_st  = 0.0_R8P

   do ik = 1, self%nz_bins
      do ir = 1, self%nr_bins
         dv_phys = self%darea_ring(ir) * self%dz_bin
         kz      = kz + 0.5_R8P * zmean_global(1, ir, ik) * (ur_bar(ir, ik)**2 + ul_bar(ir, ik)**2) * dv_phys
         ke      = ke + 0.5_R8P * eddy_global(1, ir, ik) * dv_phys

         if (self%nr_bins >= 2_I4P .and. self%dr_bin > 0.0_R8P) then
            dom_dr = diff_1d(arr=om_bar(:, ik), n=self%nr_bins, idx=ir, h=self%dr_bin)
            dur_dr = diff_1d(arr=ur_bar(:, ik), n=self%nr_bins, idx=ir, h=self%dr_bin)
            c_bt   = c_bt - (eddy_global(2, ir, ik) * self%s_cyl_ring(ir) * self%m_map_ring(ir) * dom_dr + &
                             eddy_global(3, ir, ik) * self%m_map_ring(ir) * dur_dr) * dv_phys
         endif

         if (.not.self%is_2d) then
            c_bc_b = c_bc_b + gz_code * eddy_global(6, ir, ik) * dv_phys
            if (self%nz_bins >= 2_I4P .and. self%dz_bin > 0.0_R8P) then
               dul_dz = diff_1d(arr=ul_bar(ir, :), n=self%nz_bins, idx=ik, h=self%dz_bin)
               dur_dz = diff_1d(arr=ur_bar(ir, :), n=self%nz_bins, idx=ik, h=self%dz_bin)
               c_bc_s = c_bc_s - (eddy_global(4, ir, ik) * dul_dz + eddy_global(5, ir, ik) * dur_dz) * dv_phys
            endif
         endif
         if (ik == self%ik_flux_ref) fp_st = fp_st + eddy_global(7, ir, ik) * self%darea_ring(ir)
      enddo
   enddo
   c_bc = c_bc_b + c_bc_s

   ! Scale cached diagnostics and output rows into `[reference] output_units`
   self%last_amp(1, :, :, :) = self%last_amp(1, :, :, :) * f_vel
   self%last_amp(2, :, :, :) = self%last_amp(2, :, :, :) * f_vel
   self%last_amp(3, :, :, :) = self%last_amp(3, :, :, :) * f_p
   self%last_amp(4, :, :, :) = self%last_amp(4, :, :, :) * f_pv
   self%last_cp_hex          = self%last_cp_hex * f_vel
   self%last_cp_int          = self%last_cp_int * f_vel
   self%last_budget          = [kz * f_energy, ke * f_energy, c_bt * f_power, c_bc_b * f_power, &
                                c_bc_s * f_power, c_bc * f_power, fp_st * f_power,              &
                                self%z_lev(self%ik_flux_ref) * f_len]

   if (mpih%myrank == 0_I4P) then
      t_out = time * f_time
      if (self%spectra_unit /= 0_I4P) then
         do ik = 1, self%nz_bins
            do ir = 1, self%nr_bins
               do m = 0, self%m_max
                  write(self%spectra_unit, '(I0,",",ES23.15E3,2(",",I0),4(",",ES23.15E3),",",I0,9(",",ES23.15E3),",",ES23.15E3)') &
                     it, t_out, ir, ik, self%r_ring(ir) * f_len, self%lat_deg_ring(ir),                    &
                     self%s_cyl_ring(ir) * f_len, self%z_lev(ik) * f_len, m,                               &
                     self%last_amp(1, m, ir, ik), self%last_amp(2, m, ir, ik),                             &
                     self%last_amp(3, m, ir, ik), self%last_amp(4, m, ir, ik),                             &
                     self%last_phase(2, m, ir, ik), self%last_phase(4, m, ir, ik),                         &
                     self%last_cp_hex(2, m, ir, ik), self%last_cp_int(2, m, ir, ik),                       &
                     self%last_cp_hex(4, m, ir, ik), self%last_cp_int(4, m, ir, ik)
               enddo
            enddo
         enddo
         flush(self%spectra_unit)
      endif
      if (self%budget_unit /= 0_I4P) then
         write(self%budget_unit, '(I0,",",ES23.15E3,8(",",ES23.15E3))') it, t_out, self%last_budget
         flush(self%budget_unit)
      endif
   endif

   self%prev_spec = spec_global
   self%prev_time = time
   self%has_prev  = .true.
   endsubroutine process_and_write

   pure subroutine polar_diag_finalize_zmean(nr_bins, nz_bins, zmean)
   !< Convert MPI-summed momentum densities `zmean(2:4) = <rho u>` into Favre velocity means `<rho u> / <rho>` in place.
   integer(I4P), intent(in)    :: nr_bins, nz_bins
   real(R8P),    intent(inout) :: zmean(POLAR_NZM, nr_bins, nz_bins)
   integer(I4P)                :: ik, ir

   do ik = 1, nz_bins
      do ir = 1, nr_bins
         if (zmean(1, ir, ik) > 1.0e-30_R8P) then
            zmean(2, ir, ik) = zmean(2, ir, ik) / zmean(1, ir, ik)
            zmean(3, ir, ik) = zmean(3, ir, ik) / zmean(1, ir, ik)
            zmean(4, ir, ik) = zmean(4, ir, ik) / zmean(1, ir, ik)
         else
            zmean(2, ir, ik) = 0.0_R8P
            zmean(3, ir, ik) = 0.0_R8P
            zmean(4, ir, ik) = 0.0_R8P
         endif
      enddo
   enddo
   endsubroutine polar_diag_finalize_zmean

   pure function diff_1d(arr, n, idx, h) result(df)
   !< 4th-order interior / 2nd-order boundary derivative on a uniform 1-D grid `arr(1..n)` of spacing `h`.
   integer(I4P), intent(in) :: n, idx !< Grid length (`n >= 2`) and node index (`1..n`).
   real(R8P),    intent(in) :: arr(n) !< Function values.
   real(R8P),    intent(in) :: h      !< Uniform grid spacing (`> 0`).
   real(R8P)                :: df     !< Derivative `d(arr)/dx` at `idx`.

   if (n == 2_I4P) then
      df = (arr(2) - arr(1)) / h
   elseif (idx == 1_I4P) then
      df = (-3.0_R8P * arr(1) + 4.0_R8P * arr(2) - arr(3)) / (2.0_R8P * h)
   elseif (idx == n) then
      df = (3.0_R8P * arr(n) - 4.0_R8P * arr(n - 1_I4P) + arr(n - 2_I4P)) / (2.0_R8P * h)
   elseif (n >= 5_I4P .and. idx >= 3_I4P .and. idx <= n - 2_I4P) then
      df = (-arr(idx + 2_I4P) + 8.0_R8P * arr(idx + 1_I4P) - 8.0_R8P * arr(idx - 1_I4P) + &
             arr(idx - 2_I4P)) / (12.0_R8P * h)
   else
      df = (arr(idx + 1_I4P) - arr(idx - 1_I4P)) / (2.0_R8P * h)
   endif
   endfunction diff_1d

   subroutine destroy(self)
   !< Free all host arrays and close CSV units.
   class(flume_polar_diag_object), intent(inout) :: self !< Polar diagnostics object.

   call self%close_files()
   if (allocated(self%r_ring))       deallocate(self%r_ring)
   if (allocated(self%lat_deg_ring)) deallocate(self%lat_deg_ring)
   if (allocated(self%s_cyl_ring))   deallocate(self%s_cyl_ring)
   if (allocated(self%m_map_ring))   deallocate(self%m_map_ring)
   if (allocated(self%darea_ring))   deallocate(self%darea_ring)
   if (allocated(self%z_lev))        deallocate(self%z_lev)
   if (allocated(self%x_pt))         deallocate(self%x_pt)
   if (allocated(self%y_pt))         deallocate(self%y_pt)
   if (allocated(self%ct_pt))        deallocate(self%ct_pt)
   if (allocated(self%st_pt))        deallocate(self%st_pt)
   if (allocated(self%cos_tab))      deallocate(self%cos_tab)
   if (allocated(self%sin_tab))      deallocate(self%sin_tab)
   if (allocated(self%ring_blk))     deallocate(self%ring_blk)
   if (allocated(self%prev_spec))    deallocate(self%prev_spec)
   if (allocated(self%last_amp))     deallocate(self%last_amp)
   if (allocated(self%last_phase))   deallocate(self%last_phase)
   if (allocated(self%last_cp_hex))  deallocate(self%last_cp_hex)
   if (allocated(self%last_cp_int))  deallocate(self%last_cp_int)
   self%is_active      = .false.
   self%is_2d          = .false.
   self%is_rsw         = .false.
   self%has_prev       = .false.
   self%save_frequency = 0_I4P
   self%mapped_build   = -1_I4P
   self%last_budget    = 0.0_R8P
   endsubroutine destroy

endmodule adam_flume_polar_diag_object
